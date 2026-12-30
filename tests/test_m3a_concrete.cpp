#include "m3a_restart.hpp"

namespace {
using namespace fhy;
using m3a_restart::require;

void range(double v, double lo, double hi, const char* name) {
    if (!(lo <= v && v <= hi)) {
        std::cerr << name << " = " << v << ", expected [" << lo << ", " << hi << "]\n";
        throw std::runtime_error(name);
    }
}

SolverConfig concrete() {
    SolverConfig c;
    c.material = MaterialModel::KCConcrete;
    c.ramp = c.tend = .010;
    c.sample_every = 1;
    return c;
}

template<class T>
Mesh<T> cube(double side = .01, double offset = 0) {
    auto m = make_bar<T>({1,1,1,offset,side,side,side});
    for (int n = 0; n < 8; ++n) {
        if (m.X0[n] < 0) m.bc[n] |= LockX;
        if (m.Z0[n] < 0) m.bc[n] |= LockZ;
    }
    return m;
}

struct Curve {
    double peak, end, ux, delta, post;
};

Curve axial(double side, double strain, double confinement = 0) {
    auto mesh = cube<double>(side);
    auto c = concrete();
    c.q1 = c.q2 = 0; // Reactions then measure Cauchy stress without viscosity.
    c.delta = -strain*side;
    if (confinement) {
        c.damping = 2000; // Attenuate waves from the initial lateral load step.
        mesh.load_x.resize(8);
        mesh.load_z.resize(8);
        for (int n = 0; n < 8; ++n) {
            const double f = -confinement*side*side/4;
            if (mesh.X0[n] > 0) mesh.load_x[n] = f;
            if (mesh.Z0[n] > 0) mesh.load_z[n] = f;
        }
    }
    Checkpoint<double> end;
    const auto result = solve_cpu(mesh,c,nullptr,&end);
    Curve out{};
    for (const auto& s : result.samples) {
        // Symmetry gives equal width and depth. Use the current face area.
        const double width = side+s.expansion;
        const double syy = -s.top_force/(width*width)*1e-6;
        if (syy*strain > out.peak*strain) out.peak = syy;
        if (s.top_uy/side <= .00035) out.post = syy;
    }
    out.end = end.stress[1]*1e-6;
    out.ux = result.samples.back().expansion*1000;
    out.delta = kc_delta(c.kc,end.kc_lam[0]);
    std::cout << "edge_mm=" << side*1000 << " strain=" << strain
              << " confinement_MPa=" << confinement*1e-6 << " peak_MPa=" << out.peak
              << " end_MPa=" << out.end << " ux_mm=" << out.ux << " delta=" << out.delta << '\n';
    return out;
}

void strengths() {
    const auto comp = axial(.01,-.006);
    range(comp.peak,-41.,-39.8,"Unconfined peak MPa");
    range(comp.end,-32.5,-29.5,"Unconfined post-peak MPa");
    require(comp.ux > .050,"Dilatant expansion");
    range(comp.delta,1.82,1.88,"Scaled damage");
    const auto tension = axial(.01,.0025);
    range(tension.peak,3.45,3.60,"Tension peak MPa");
    require(std::abs(tension.end) < .05,"Tension softening");
    const auto large = axial(.05,.0025);
    range(large.peak,3.45,3.60,"Regularized tension peak MPa");
    require(large.post >= 0 && large.post < tension.post && tension.post < tension.peak,
            "Regularized tensile response at 0.035% strain");
    const auto confined = axial(.01,-.010,1e7);
    range(confined.peak,-97.,-91.,"Triaxial peak MPa");
    range(confined.end,-97.,-91.,"Triaxial final MPa");
    require(confined.end/comp.peak > 2.2,"Confinement effect");
}

// Prescribe isotropic states through the production geometry and field path.
// The effective length must recover the changing wave speed, including unload.
void compaction() {
    const auto c = concrete();
    const Material<double> mat(c);
    const auto m = cube<double>();
    Checkpoint<double> s;
    s.material = c.material;
    s.resize(8,1);
    double stable;
    const auto mass = lump_mass(m,mat,stable,s.kc_V0.data());
    const auto a = s.host_fields(m,mass.data());
    constexpr double ev_min = -.094940983;
    double previous = 1.;
    auto pressure = [&](double ev, double Ku) {
        const double scale = std::exp(ev/3);
        for (int n = 0; n < 8; ++n) {
            const Vec<double> x{m.X0[n],m.Y0[n],m.Z0[n]};
            a.u.set(n,x*(scale-1));
            a.v.set(n,x*(scale-previous));
        }
        previous = scale;
        Vec<double> force[8];
        const double length = a.evaluate(0,mat,1.,force);
        const double dt = .01*scale/std::sqrt(2*Ku/2400.);
        require(std::abs(length/mat.cp/dt-1) < 1e-12,"Dynamic concrete CFL");
        require(std::abs(s.stress[0]-s.stress[1]) < 1.e-5 &&
                std::abs(s.stress[0]-s.stress[2]) < 1.e-5,"Hydrostatic deviator");
        return -s.stress[0];
    };
    const double Ku = 3.052e10+(6.866e10-3.052e10)*(-ev_min-.0943)/(.174-.0943);
    range(pressure(-.0015,1.672e10),2.508e7-.001,2.508e7+.001,"First EOS knot");
    const double p = pressure(ev_min,Ku);
    range(p*1e-6,566.25,568.25,"Compaction MPa");
    const double p1 = pressure(ev_min+.01,Ku);
    const double slope = (p-p1)/.01;
    require(slope > p/(-ev_min) && std::abs(slope/Ku-1) < 1e-12,"Unloading modulus");
    require(std::abs(pressure(ev_min+.005,Ku)-(p+p1)*.5) < .001,"Reload branch");
    require(std::abs(pressure(ev_min,Ku)-p) < .001,"Return to virgin envelope");
    const double cap = pressure(ev_min+(p+c.kc.ft)/Ku+1e-5,Ku);
    require(std::abs(cap+c.kc.ft) < .001 && s.kc_ev_p[0] > 0 &&
            std::abs(s.kc_ev_min[0]-ev_min) < 1e-14, "Hydrostatic tensile cutoff");
    const double softened = pressure(ev_min+(p+c.kc.ft)/Ku+.0005,Ku);
    require(s.kc_lam[0] > c.kc.lam_base[4] && softened > cap && softened < 0,
            "Post-peak hydrostatic cutoff");
    std::cout << "compaction_MPa=" << p*1e-6 << " unload_GPa=" << slope*1e-9
              << " cutoff_MPa=" << cap*1e-6 << '\n';
}

template<class T>
void spin() {
    const auto c = concrete();
    const Material<T> mat(c);
    constexpr Vec<T> x[] = {{0,0,0},{1,0,0},{1,1,0},{0,1,0},
                            {0,0,1},{1,0,1},{1,1,1},{0,1,1}};
    const auto g = geometry(x);
    State<T> s{};
    s.kc.V0 = 1;
    s.kc.lam = T(.0002);
    const T lam = s.kc.lam;
    s.stress[0] = -3e7;
    Vec<T> v[8], force[8];
    for (int i = 0; i < 8; ++i) v[i] = cross(Vec<T>{1,1,0},x[i]);
    const double dt = std::acos(-1.)/(std::sqrt(2.)*128);
    for (int i = 1; i <= 128; ++i) {
        advance_element(x,v,g,mat,dt,s,force);
        require(s.kc.lam == lam && !s.kc.ev_p && !s.ie,"Pure spin changed material history");
        if (i != 64 && i != 128) continue;
        const double r = -.5/std::sqrt(2.);
        const double half[] = {.25,.25,.5,.25,r,r};
        for (int j = 0; j < 6; ++j) {
            const double target = i == 64 ? half[j] : double(j == 1);
            require(std::abs(s.stress[j]/(-3e7)-target) < (sizeof(T)==4 ? 1e-5 : 1e-12),
                    "Rigid spin orientation");
        }
    }
}

void translation() {
    auto c = concrete();
    c.delta = .00006;
    Checkpoint<float> base, shifted;
    solve_cpu(cube<float>(),c,nullptr,&base);
    solve_cpu(cube<float>(.01,3.),c,nullptr,&shifted);
    require(base.kc_lam[0] > c.kc.lam_base[4],"Expected post-peak FP32 state");
    m3a_restart::exact(base,shifted);
    std::cout << "180 degree spin and 3 m FP32 translation passed\n";
}

template<class T>
void erosion(m3a_restart::Solver<T> solve, AssemblyMode mode, bool volumetric) {
    auto m = cube<T>();
    // Constrain the lateral directions so ev = log(lambda_max) is known
    // exactly. Give the two criteria distinct crossing times.
    for (auto& mask : m.bc) mask |= LockX | LockZ;
    auto c = concrete();
    c.assembly = mode;
    c.delta = -.015;
    c.ramp = c.tend = .002;
    if (volumetric) c.voleps = .3;
    const double limit = volumetric ? c.voleps : c.mxeps;
    Checkpoint<T> end;
    const auto result = solve(m,c,nullptr,&end);
    bool crossed = false;
    double prior_ie = 0;
    for (const auto& s : result.samples) {
        require(std::isfinite(s.ie+s.hg+s.ke) && s.dt > 0,"Invalid energy or step after erosion");
        if (std::log1p(s.top_uy/.01) < limit) {
            prior_ie = s.ie;
        } else {
            crossed = true;
            require(s.top_force == 0 && s.bottom_force == 0 && s.ie == prior_ie,
                    "Erosion left forces or changed internal energy");
        }
    }
    const auto& forces = mode == AssemblyMode::Gather ? end.corner : end.f;
    require(crossed && prior_ie > 0 && end.alive[0] == 0 && end.step.time == c.tend &&
            end.step.stable_dt > 0 && end.step.stable_dt < 1e-5 && !forces.empty(),
            "Erosion did not complete on a finite CFL grid");
    for (T v : forces) require(v == 0,"Eroded force");
    for (T v : end.stress) require(v == 0,"Eroded stress");
    m3a_restart::TempFile file;
    save_checkpoint(file.path,end);
    c.steps = end.step.step + 3;
    const auto loaded = load_checkpoint(file.path,m,c);
    solve(m,c,&loaded,&end);
    require(end.step.step == c.steps && !end.alive[0] && end.ie == loaded.ie &&
            end.step.stable_dt == loaded.step.stable_dt,"Restart reactivated a deleted element");
    c.steps = 0;
    c.enable_erosion = false;
    solve(m,c,nullptr,&end);
    require(end.alive[0] == 1,"Disabled erosion");
}

void check_erosion() {
    erosion<double>(solve_cpu<double>,AssemblyMode::Gather,false);
    erosion<float>(solve_cpu<float>,AssemblyMode::Atomic,true);
#ifdef FHY_HAS_CUDA
    erosion<double>(solve_gpu<double>,AssemblyMode::Gather,false);
    erosion<float>(solve_gpu<float>,AssemblyMode::Atomic,true);
#endif
    // A rotated simple shear has det(F)=1 and max stretch (1+sqrt(5))/2.
    const auto m = cube<double>();
    Vec<double> ref[8], x[8];
    for (int i = 0; i < 8; ++i) {
        const int n = m.nodes[i];
        ref[i] = {m.X0[n],m.Y0[n],m.Z0[n]};
        x[i] = {-ref[i].y,ref[i].x+ref[i].y,ref[i].z};
    }
    const double e = kc_detail::principal_strain(x,ref);
    require(std::abs(e-std::asinh(.5)) < 1e-13,"Objective maximum principal strain");
    // A collapsed element must be deleted before the velocity gradient is
    // formed, leaving the adjacent intact element as the sole CFL constraint.
    const auto bar = make_bar<double>({1,2,1,0,.01,.02,.01});
    const auto c = concrete();
    const Material<double> mat(c);
    Checkpoint<double> s;
    s.material = c.material;
    s.resize(bar.node_count(),bar.element_count());
    const auto mass = lump_mass(bar,mat,s.step.stable_dt,s.kc_V0.data());
    const auto a = s.host_fields(bar,mass.data());
    for (int n = 0; n < bar.node_count(); ++n)
        if (bar.Y0[n] == 0) a.u.y[n] = .01;
    Vec<double> forces[8];
    require(a.evaluate(0,mat,1.e-6,forces) == DBL_MAX && !s.alive[0] &&
            std::abs(a.evaluate(1,mat,1.e-6,forces)-.01) < 1.e-14 && s.alive[1],
            "Deleted element contributed to the CFL minimum");
    std::cout << "Principal and volumetric erosion, retained energy and CFL passed\n";
}

} // namespace

int main() {
    try {
        strengths();
        compaction();
        spin<double>();
        spin<float>();
        translation();
        check_erosion();
        test_m3a_restarts();
    } catch (const std::exception& e) {
        std::cerr << "M3a failed: " << e.what() << '\n';
        return 1;
    }
}
