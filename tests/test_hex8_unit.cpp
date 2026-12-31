#include "common/fields.hpp"
#include "cpu/explicit_hex8_cpu.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/explicit_hex8_gpu.hpp"
#endif

#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <type_traits>

namespace {
using namespace fhy;

void expect(bool ok, const char* name) {
    if (!ok) throw std::runtime_error(name);
}

void check(double value, double reference, double tolerance, const char* name) {
    if (!(std::abs(value - reference) < tolerance)) {
        std::cerr << std::setprecision(17) << name << " got " << value << " expected "
                  << reference << " absolute tolerance " << tolerance << '\n';
        throw std::runtime_error(name);
    }
}

template<class T>
constexpr double limit = std::is_same<T, double>::value ? 1e-12 : 1e-5;

template<class T>
Vec<T> vec(double a, double b, double c) {
    return {static_cast<T>(a), static_cast<T>(b), static_cast<T>(c)};
}

template<class T>
double component(Vec<T> a, int i) {
    return i == 0 ? a.x : (i == 1 ? a.y : a.z);
}

constexpr int signs[8][3] = {
    {-1,-1,-1}, {1,-1,-1}, {1,1,-1}, {-1,1,-1},
    {-1,-1, 1}, {1,-1, 1}, {1,1, 1}, {-1,1, 1}
};

template<class T>
void cube(Vec<T>* x, double h) {
    for (int a = 0; a < 8; ++a) {
        x[a] = vec<T>(signs[a][0] * h / 2 + h / 2, signs[a][1] * h / 2 + h / 2,
                      signs[a][2] * h / 2 + h / 2);
    }
}

// Independent 2x2x2 Gauss integration of det(J) and cof(J) * dN/dxi.
// A constant-strain patch alone cannot distinguish a center Jacobian
// approximation from the exact integrated gradients on a warped cell.
template<class T>
void check_geometry(const Vec<T>* x, const Geometry<T>& g) {
    double volume = 0;
    double b[8][3]{};
    for (const auto& point : signs) {
        double d[8][3]{}, jac[3][3]{}, cof[3][3]{};
        for (int a = 0; a < 8; ++a) {
            for (int j = 0; j < 3; ++j) {
                d[a][j] = signs[a][j] / 8.0;
                for (int k = 0; k < 3; ++k) {
                    if (k != j) d[a][j] *= 1 + signs[a][k] * point[k] / std::sqrt(3.0);
                }
                for (int i = 0; i < 3; ++i) jac[i][j] += component(x[a], i) * d[a][j];
            }
        }
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                const int r = (i + 1) % 3, s = (i + 2) % 3;
                const int u = (j + 1) % 3, v = (j + 2) % 3;
                cof[i][j] = jac[r][u] * jac[s][v] - jac[r][v] * jac[s][u];
                for (int a = 0; a < 8; ++a) b[a][i] += cof[i][j] * d[a][j];
            }
            volume += jac[i][0] * cof[i][0];
        }
    }
    const double tol = 32 * std::numeric_limits<T>::epsilon();
    check(g.volume, volume, tol * volume, "Gauss volume");
    for (int j = 0; j < 3; ++j) {
        double sum = 0, moment[3]{};
        for (int a = 0; a < 8; ++a) {
            const double bj = component(g.grad[a], j) * g.volume;
            check(bj, b[a][j], tol * volume, "Gauss gradient integral");
            sum += bj;
            for (int i = 0; i < 3; ++i) moment[i] += component(x[a], i) * bj;
        }
        check(sum, 0, tol * volume, "sum b");
        for (int i = 0; i < 3; ++i) {
            check(moment[i], i == j ? g.volume : 0, tol * volume, "x tensor b");
        }
    }
}

template<class T>
void patch() {
    SolverConfig cfg;
    cfg.q1 = cfg.q2 = 0;
    const Material<T> mat(cfg);
    constexpr double dt = 1e-5;
    std::mt19937 rng(321u);
    std::uniform_real_distribution<double> random(-1., 1.);
    for (int trial = 0; trial < 48; ++trial) {
        Vec<T> x[8], v[8], f[8];
        cube(x, 1);
        double L[3][3]{};
        for (auto& row : L) for (double& c : row) c = random(rng);
        for (int a = 0; a < 8; ++a) {
            const auto p = x[a];
            const double warp = trial % 2 && a != 0 ? 0.12 : 0.;
            x[a] = vec<T>(p.x + 0.2*p.y + warp*random(rng), p.y - 0.3*p.z + warp*random(rng),
                          p.z + 0.1*p.x + warp*random(rng));
            const auto affine = [&](int i) {
                return 0.25 + L[i][0]*x[a].x + L[i][1]*x[a].y + L[i][2]*x[a].z;
            };
            v[a] = vec<T>(affine(0), affine(1), affine(2));
        }
        const auto g = geometry(x);
        check_geometry(x, g);
        State<T> state{};
        advance_element(x, v, g, mat, dt, state, f);
        const double tr = L[0][0] + L[1][1] + L[2][2];
        const double tol = limit<T> * cfg.young * dt;
        for (int i = 0; i < 3; ++i) {
            const int j = (i + 1) % 3;
            check(state.stress[i], (mat.lambda*tr + 2*mat.shear*L[i][i])*dt, tol, "patch normal");
            check(state.stress[i+3], mat.shear*(L[i][j]+L[j][i])*dt, tol, "patch shear");
            for (const auto& q : state.Q) check(component(q, i), 0, tol, "affine hourglass");
        }
    }
}

template<class T>
void rotation() {
    const SolverConfig cfg;
    const Material<T> mat(cfg);
    Vec<T> x[8], v[8], f[8];
    State<T> state{};
    // Superpose instantaneous rigid spin on exact rotated configurations
    // through 180 degrees. A chord velocity would introduce artificial strain.
    const double dt = std::acos(-1.) / 64;
    for (int k = 1; k <= 64; ++k) {
        cube(x, 1);
        const double c = std::cos(k * dt), s = std::sin(k * dt);
        for (int a = 0; a < 8; ++a) {
            const auto p = x[a];
            x[a] = vec<T>(c*p.x - s*p.y, s*p.x + c*p.y, p.z);
            v[a] = {-x[a].y, x[a].x, 0};
        }
        advance_element(x, v, geometry(x), mat, dt, state, f);
        const double tol = limit<T> * cfg.young;
        for (T sigma : state.stress) check(sigma, 0, tol, "rigid spin stress");
        for (int i = 0; i < 3; ++i) {
            for (const auto& q : state.Q) check(component(q, i), 0, tol, "rigid spin Q");
            for (const auto& force : f) check(component(force, i), 0, tol, "rigid spin force");
        }
    }
    // Nonzero initial stress makes the sign of the Jaumann term observable.
    cube(x, 1);
    for (int a = 0; a < 8; ++a) v[a] = {-x[a].y, x[a].x, 0};
    State<T> loaded{};
    loaded.stress[0] = T(3e6);
    loaded.stress[1] = T(1e6);
    advance_element(x, v, geometry(x), mat, 0.01, loaded, f);
    check(loaded.stress[3], 2e4, limit<T> * 2e4, "Jaumann shear");
}

template<class T>
void hourglass() {
    constexpr int modes[4][8] = {
        { 1, 1,-1,-1,-1,-1, 1, 1}, { 1,-1,-1, 1,-1, 1, 1,-1},
        { 1,-1, 1,-1, 1,-1, 1,-1}, {-1, 1,-1, 1, 1,-1, 1,-1}
    };
    const SolverConfig cfg;
    const Material<T> mat(cfg);
    constexpr double h = 0.5, dt = 1e-5;
    const double M = cfg.young * (1 - cfg.poisson) / ((1 + cfg.poisson) * (1 - 2*cfg.poisson));
    // With gamma=Gamma/8 the modal stiffness is 6*QM*M*h, not a nodal stiffness.
    const double k = 6 * cfg.qm * M * h;
    Vec<T> x[8], v[8], f[8];
    cube(x, h);
    const auto g = geometry(x);
    check(g.length, h, limit<T>, "cube CFL length");
    const auto rate = vec<T>(0.75, -0.5, 0.25);
    for (int m = 0; m < 4; ++m) {
        State<T> state{};
        for (int a = 0; a < 8; ++a) v[a] = rate * T(modes[m][a]);
        advance_element(x, v, g, mat, dt, state, f);
        const double energy = 0.5 * k * dt * dt * (0.75*0.75 + 0.5*0.5 + 0.25*0.25);
        check(state.hg, energy, limit<T> * energy, "positive hourglass energy");
        for (T sigma : state.stress) check(sigma, 0, limit<T> * M * dt, "pure hourglass stress");
        for (int i = 0; i < 3; ++i) {
            const double Q = k * dt * component(rate, i);
            for (int n = 0; n < 4; ++n) {
                check(component(state.Q[n], i), n == m ? Q : 0, limit<T>*std::abs(Q), "modal force");
            }
            for (int a = 0; a < 8; ++a) {
                check(component(f[a], i), Q*modes[m][a]/8, limit<T>*std::abs(Q)/8, "nodal HG force");
            }
        }
        for (auto& vel : v) vel = vel * T(-1);
        advance_element(x, v, g, mat, dt, state, f);
        check(state.hg, 0, limit<T> * energy, "reversible HG work");
    }
}

template<class T>
void damaged_hourglass() {
    SolverConfig cfg;
    cfg.material=MaterialModel::CSCM;
    cfg.cscm.generate(35.e6,.019,4);
    Vec<T> x[8], v[8], f[8];
    cube(x,.5);
    const auto g=geometry(x);
    for (int i=0; i<8; ++i) v[i]={mode_sign<T>(0,i),0,0};
    State<T> intact{}, cracked{};
    advance_element(x,v,g,Material<T>(cfg),1.e-6,intact,f);
    cfg.cscm.pred=.75;
    const Material<T> mat(cfg);
    advance_element(x,v,g,mat,0,cracked,f);
    advance_element(x,v,g,mat,1.e-6,cracked,f);
    const double q=.25*intact.Q[0].x;
    check(cracked.Q[0].x,q,limit<T>*q,"degraded HG tangent");
    advance_element(x,v,g,mat,0,cracked,f);
    check(cracked.Q[0].x,q,limit<T>*q,"HG zero-step reload");
    advance_element(x,v,g,mat,1.e-6,cracked,f);
    check(cracked.Q[0].x,2*q,limit<T>*q,"HG force degraded twice");
}

template<class T>
void viscosity() {
    const SolverConfig cfg;
    const Material<T> mat(cfg);
    constexpr double h = 0.5, dt = 1e-5;
    const double bulk = cfg.young / (3 * (1 - 2*cfg.poisson));
    const double cp = std::sqrt((cfg.young * (1 - cfg.poisson)) /
                                (cfg.rho * (1 + cfg.poisson) * (1 - 2*cfg.poisson)));
    Vec<T> x[8], v[8], f[8];
    cube(x, h);
    const auto g = geometry(x);
    constexpr double rates[] = {-40., 40.};
    for (double rate : rates) {
        State<T> state{};
        for (int a = 0; a < 8; ++a) v[a] = x[a] * T(rate);
        advance_element(x, v, g, mat, dt, state, f);
        const double tr = 3 * rate;
        const double q = cfg.rho*h*((tr < 0 ? cfg.q1*h*tr*tr : 0.) - cfg.q2*cp*tr);
        const double stress = bulk * tr * dt;
        const double work = (0.5*stress - q) * tr * dt * h*h*h;
        for (int i = 0; i < 3; ++i) {
            check(state.stress[i], stress, limit<T>*std::abs(stress), "elastic stress excludes q");
            for (int a = 0; a < 8; ++a) {
                const double expected = (stress - q) * signs[a][i] * h*h/4;
                check(component(f[a], i), expected, limit<T>*std::abs(expected), "viscous force");
            }
        }
        check(state.ie, work, limit<T>*work, "midpoint internal work");
    }
}

void variable_steps() {
    SolverConfig cfg;
    cfg.tssfac = 0.5;
    cfg.tend = 0.005;
    Step step{};
    step.stable_dt = 0.004;
    expect(step.next(cfg), "startup");
    check(step.kick, 0.001, 1e-16, "initial half kick");
    const double u = step.prescribed_u;
    step.stable_dt = 0.008;
    expect(step.next(cfg), "second step");
    check(step.kick, 0.0025, 1e-16, "variable kick");
    check(step.dt, 0.003, 1e-16, "clipped final step");
    check(step.prescribed_v, (step.prescribed_u - u)/0.003, 1e-15, "prescribed half velocity");
    expect(step.finished(cfg), "end time");
    step = Step{};
    cfg.dt = 1.e-6;
    cfg.tend = 0.020;
    for (int n = 0; n < 20000; ++n) expect(step.next(cfg), "fixed time grid");
    expect(step.finished(cfg) && step.time == cfg.tend, "no roundoff tail step");
    check(step.dt, cfg.dt, 1.e-16, "fixed grid final dt");
}

void local_fp32_edge() {
    // Deliberately store a large coordinate here, even though make_bar
    // additionally factors the origin out of its reference lattice.
    constexpr float h = 1.0f/64, du = -1.e-8f;
    float y[2] = {3,3+h}, zero[2]{}, u[2] = {0,du};
    Fields<float> fields{};
    fields.X0 = fields.Z0 = zero;
    fields.Y0 = y;
    fields.u = {zero,u,zero};
    const float edge = fields.local_position(1,0).y;
    expect(edge < h && edge == h+du, "FP32 sub-ULP update at y=3 m");
}

template<class T>
void startup_load() {
    Grid grid;
    grid.nx = grid.ny = grid.nz = 2;
    auto mesh = make_bar<T>(grid);
    const int mid = mesh.probes.middle;
    expect(mesh.node_count() == 27 && mesh.element_count() == 8, "mesh size");
    int seen[64]{};
    for (int n = 0; n < 27; ++n) {
        for (int j = mesh.node_corner_ptr[n]; j < mesh.node_corner_ptr[n+1]; ++j) {
            const int slot = mesh.node_corner_idx[j];
            expect(slot >= 0 && slot < 64 && mesh.nodes[slot] == n, "CSR corner index");
            ++seen[slot];
        }
    }
    for (int count : seen) expect(count == 1, "CSR corner multiplicity");

    SolverConfig cfg;
    cfg.delta = 0;
    cfg.steps = 1;
    mesh.load_y.resize(27);
    mesh.load_y[mid] = 12;
    // Eight cells meet at mid. The central lump is one cell mass, 12 kg.
    const double expected_dt = cfg.tssfac * 0.1 / Material<double>(cfg).cp;
    const auto verify = [&](const Result& run) {
        expect(!run.samples.empty(), "startup output");
        const auto& s = run.samples.back();
        check(s.dt, expected_dt, limit<T>*expected_dt, "startup CFL");
        check(s.mid_uy, 0.5*s.dt*s.dt, limit<T>*s.dt*s.dt, "mass and startup acceleration");
    };
    verify(solve_cpu(mesh, cfg));
#ifdef FHY_HAS_CUDA
    verify(solve_gpu(mesh, cfg));
#endif
}

// Compare complete sampled histories. The support may have received no wave
// yet, so use the driven face as the reaction scale for both ends.
void compare_history(const Result& a, const Result& b, double tolerance) {
    expect(!a.samples.empty() && a.samples.size() == b.samples.size(), "sample count");
    for (std::size_t i = 0; i < a.samples.size(); ++i) {
        const auto& s = a.samples[i];
        const auto& t = b.samples[i];
        expect(s.step == t.step && s.time == t.time && s.dt == t.dt, "sample time");
        const auto compare = [tolerance](double actual, double ref, double scale, const char* name) {
            if (scale == 0 || tolerance == 0) expect(actual == ref, name);
            else check(actual, ref, tolerance * std::abs(scale), name);
        };
        compare(t.top_uy, s.top_uy, s.top_uy, "top uy history");
        compare(t.mid_uy, s.mid_uy, s.top_uy, "mid uy history");
        compare(t.bottom_uy, s.bottom_uy, s.top_uy, "bottom uy history");
        compare(t.expansion, s.expansion, s.top_uy, "width history");
        compare(t.top_force, s.top_force, s.top_force, "top reaction history");
        compare(t.bottom_force, s.bottom_force, s.top_force, "bottom reaction history");
        compare(t.ie, s.ie, s.ie, "IE history");
        compare(t.ke, s.ke, s.ie + s.ke, "KE history");
        compare(t.hg, s.hg, s.ie, "HG history");
    }
}

template<class T>
void tiny_steps(bool single) {
    Grid grid;
    grid.nx = grid.nz = single ? 1 : 2;
    grid.ny = single ? 1 : 5;
    SolverConfig cfg;
    cfg.steps = 384;
    cfg.dt = 1e-6;
    cfg.sample_every = 32;
    const auto original = solve_cpu(make_bar<T>(grid), cfg);
    expect(!original.samples.empty() && original.samples.back().step == cfg.steps, "fixed steps");
    expect(original.samples.back().top_force > 0, "nonzero top reaction");
    for (const auto& s : original.samples) {
        if (s.step == 0) continue;
        const double r = s.time/cfg.ramp;
        const double u = -cfg.delta * r*r*r * (10 - 15*r + 6*r*r);
        check(s.top_uy, u, limit<T>*std::abs(u), "analytic top uy");
    }
    grid.y_offset = 3;
    const auto shifted = make_bar<T>(grid);
    expect(shifted.origin_y + shifted.Y0.front() == 3 &&
           shifted.origin_y + shifted.Y0.back() == 4, "translated endpoints");
    const auto translated = solve_cpu(shifted, cfg);
    compare_history(original, translated, 1e-6);
    grid.y_offset = 100;
    compare_history(original, solve_cpu(make_bar<T>(grid), cfg), 1e-6);
    cfg.assembly = AssemblyMode::Atomic;
    compare_history(original, solve_cpu(shifted, cfg), 0);
    cfg.assembly = AssemblyMode::Gather;
#ifdef FHY_HAS_CUDA
    const auto gpu = solve_gpu(shifted, cfg);
    const double tol = std::is_same<T, double>::value ? 1e-10 : 1e-4;
    compare_history(translated, gpu, tol);
    if (!single) compare_history(gpu, solve_gpu(shifted, cfg), 0);
    cfg.assembly = AssemblyMode::Atomic;
    compare_history(translated, solve_gpu(shifted, cfg), tol);
#endif
    const auto& end = translated.samples.back();
    std::cout << (single ? "single cell" : "2x5x2 mesh") << " y=0,3,100 m: top uy="
              << end.top_uy << " m, reaction=" << end.top_force << " N\n";
}

template<class T>
void cfl_sampling() {
    Grid grid;
    grid.nx = grid.nz = 2;
    grid.ny = 10;
    const auto mesh = make_bar<T>(grid);
    SolverConfig cfg;
    cfg.cfl_every = 3;
    cfg.sample_every = 4;
    cfg.steps = 10;
    cfg.ramp = 0.001;
    const auto cpu = solve_cpu(mesh, cfg);
    const auto& samples = cpu.samples;
    expect(samples.size() == 3 && samples[0].step == 4 && samples[1].step == 8 &&
           samples[2].step == 10, "CFL and output cadence");
    expect(samples[2].dt < samples[0].dt, "CFL reacts to compression");
#ifdef FHY_HAS_CUDA
    compare_history(cpu, solve_gpu(mesh, cfg), std::is_same<T, double>::value ? 1e-10 : 1e-4);
#endif
}

template<class T>
void run_tests() {
    std::cout << (std::is_same<T, double>::value ? "FP64" : "FP32") << '\n';
    patch<T>();
    rotation<T>();
    hourglass<T>();
    damaged_hourglass<T>();
    viscosity<T>();
    startup_load<T>();
    tiny_steps<T>(true);
    tiny_steps<T>(false);
    cfl_sampling<T>();
}
} // namespace

int main() {
    try {
        variable_steps();
        local_fp32_edge();
        run_tests<double>();
        run_tests<float>();
    } catch (const std::exception& e) {
        std::cerr << "Hex8 test failed: " << e.what() << '\n';
        return 1;
    }
}
