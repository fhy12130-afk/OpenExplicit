#include "m2_material.hpp"
#include "cpu/explicit_hex8_cpu.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/explicit_hex8_gpu.hpp"
#endif
#include <chrono>
#include <cstdio>
#include <iomanip>
#include <iterator>
#include <numeric>

namespace {
using namespace fhy;

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

template<class F>
void rejected(F attempt) {
    try { attempt(); }
    catch (const std::runtime_error&) { return; }
    throw std::runtime_error("Invalid checkpoint accepted");
}

struct TempFile {
    const std::string path = "m2-" +
        std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + ".bin";
    ~TempFile() { std::remove(path.c_str()); }
};

template<class T>
using Solver = Result (*)(const Mesh<T>&, const SolverConfig&, const Checkpoint<T>*, Checkpoint<T>*);

template<class T>
void exact(const std::vector<T>& a, const std::vector<T>& b, const char* name) {
    require(a.size() == b.size() &&
            (a.empty() || !std::memcmp(a.data(), b.data(), a.size()*sizeof(T))), name);
}

template<class T>
void exact(const Checkpoint<T>& a, const Checkpoint<T>& b) {
    require(!std::memcmp(&a.step,&b.step,sizeof(Step)) && a.until_cfl == b.until_cfl,
            "Restart changed clock or CFL phase");
    exact(a.u,b.u,"u"); exact(a.v,b.v,"v");
    exact(a.f,b.f,"f"); exact(a.corner,b.corner,"corner");
    exact(a.stress,b.stress,"stress"); exact(a.Q,b.Q,"Q");
    exact(a.ie,b.ie,"ie"); exact(a.hg,b.hg,"hg");
    exact(a.epsp,b.epsp,"epsp"); exact(a.back,b.back,"back");
}

void exact(const Sample& a, const Sample& b) {
    static_assert(sizeof(Sample) == 14*sizeof(double), "Check sample layout");
    if (std::memcmp(&a,&b,sizeof(a))) {
        std::cerr << "Mismatch at step " << a.step << " vs " << b.step << '\n';
        throw std::runtime_error("Non-identical restart history");
    }
}

#ifdef FHY_HAS_CUDA
void compare(const Sample& ref, const Sample& test, double limit, bool atomic) {
    require(ref.step == test.step && ref.time == test.time, "Comparison time");
    double worst = 0;
    const auto check = [&](double x, double y, double scale, const char* label) {
        const double error = std::abs((x-y)/scale);
        if (!(error < limit)) {
            std::cerr << label << " scaled error=" << error << " limit=" << limit << '\n';
            throw std::runtime_error("CUDA comparison failed");
        }
        worst = std::max(worst,error);
    };
    check(test.top_force,ref.top_force,ref.top_force,"top force");
    check(test.bottom_force,ref.bottom_force,ref.bottom_force,"bottom force");
    check(test.top_uy,ref.top_uy,ref.top_uy,"top displacement");
    check(test.mid_uy,ref.mid_uy,ref.mid_uy,"mid displacement");
    check(test.expansion,ref.expansion,ref.expansion,"expansion");
    check(test.ie,ref.ie,ref.ie,"IE");
    // Atomic addition order varies. As in M1 compare residual energy fractions.
    check(test.ke,ref.ke,atomic ? ref.ie : ref.ke,"KE");
    check(test.hg,ref.hg,atomic ? ref.ie : ref.hg,"HG");
    check(test.max_epsp,ref.max_epsp,ref.max_epsp,"max epsp");
    check(test.mean_epsp,ref.mean_epsp,ref.mean_epsp,"mean epsp");
    std::cout << "  max scaled difference=" << worst << " limit=" << limit << '\n';
}

template<class T>
void compare_field(const std::vector<T>& ref, const std::vector<T>& test, double limit) {
    require(ref.size() == test.size(), "CUDA comparison size");
    double norm = 0, err = 0;
    for (std::size_t i = 0; i < ref.size(); ++i) {
        const double dx = double(test[i]) - ref[i];
        err += dx*dx;
        norm += double(ref[i])*ref[i];
    }
    require(std::sqrt(err/norm) < limit, "CUDA full field relative L2 error");
}

template<class T>
void single_cuda() {
    const auto mesh = make_bar<T>({1,1,1});
    SolverConfig c;
    c.material = MaterialModel::J2Plastic;
    c.profile = LoadProfile::Cyclic;
    c.dt = 1e-5;
    c.delta = 0.002;
    c.sample_every = 25;
    Checkpoint<T> cpu, gpu;
    const auto a = solve_cpu(mesh,c,nullptr,&cpu);
    const auto b = solve_gpu(mesh,c,nullptr,&gpu);
    require(a.samples.size() == b.samples.size() && cpu.epsp[0] > 0, "Single J2 cell");
    const double limit = sizeof(T) == 4 ? 1e-4 : 1e-10;
    for (std::size_t i = 0; i < a.samples.size(); ++i) {
        const auto& s = a.samples[i];
        const auto& t = b.samples[i];
        require(s.step == t.step && s.time == t.time &&
                std::abs(s.top_force-t.top_force) < limit*c.sigy*0.04 &&
                std::abs(s.mean_epsp-t.mean_epsp) < limit*c.delta, "Single J2 cell history");
    }
    compare_field(cpu.stress,gpu.stress,limit);
    compare_field(cpu.epsp,gpu.epsp,limit);
    compare_field(cpu.back,gpu.back,limit);
}
#endif

template<class T>
void theory(const Sample& s, const Checkpoint<T>& state) {
    require(s.time == 0.020 && std::abs(s.top_uy+0.002) < 1e-10 && !s.bottom_uy, "Bar boundary");
    require(state.epsp.size() == 5000 && state.back.size() == 30000, "J2 history size");
    const auto mean = [](auto begin, auto end) { return std::accumulate(begin,end,0.)/(end-begin); };
    const double sigma = mean(state.stress.begin()+5000,state.stress.begin()+10000);
    std::cout << " steps=" << s.step << " top_kN=" << s.top_force/1e3
              << " bottom_kN=" << s.bottom_force/1e3 << " width_mm=" << s.expansion*1e3
              << " mean_yy_MPa=" << sigma/1e6 << " mean_epsp=" << s.mean_epsp
              << " max_epsp=" << s.max_epsp << " IE_J=" << s.ie << '\n';
    const auto close = [](double actual, double expected) { return std::abs(actual/expected-1) <= 0.01; };
    require(close(s.top_force,960000) && close(s.bottom_force,960000), "J2 bar force");
    require(close(sigma,-24e6), "J2 axial stress");
    require(close(s.expansion,0.000152), "J2 lateral expansion");
    require(close(s.mean_epsp,0.0012) && close(s.max_epsp,0.0012), "J2 equivalent strain");
    require(*std::max_element(state.epsp.begin(),state.epsp.end()) == s.max_epsp &&
            std::abs(mean(state.epsp.begin(),state.epsp.end())-s.mean_epsp) < 1e-15,
            "Plastic reductions");
}

// Verify that the checkpoint exercises a moving, viscous state. Compute the
// volumetric rate independently from the saved velocity and current positions.
template<class T>
void check_midpoint(const Mesh<T>& m, const Checkpoint<T>& s) {
    require(s.step.time == 0.010 && s.step.prescribed_v != 0 && s.epsp[0] > 0 &&
            s.back[0] != 0, "Expected plastic flow at half ramp");
    const int nn = m.node_count();
    Vec<T> x[8], v[8];
    for (int a = 0; a < 8; ++a) {
        const int n = m.nodes[a*m.element_count()];
        x[a] = {m.X0[n]+s.u[n], m.Y0[n]+s.u[n+nn], m.Z0[n]+s.u[n+2*nn]};
        v[a] = {s.v[n],s.v[n+nn],s.v[n+2*nn]};
    }
    const auto g = geometry(x);
    double div = 0;
    for (int a = 0; a < 8; ++a) div += dot(v[a],g.grad[a]);
    require(div < 0, "Expected nonzero compressive bulk viscosity");
}

template<class T>
Sample bar(Solver<T> solve, const char* name, bool atomic = false) {
    const auto mesh = make_bar<T>({});
    SolverConfig c;
    c.material = MaterialModel::J2Plastic;
    c.assembly = atomic ? AssemblyMode::Atomic : AssemblyMode::Gather;
    c.delta = 0.002;
    c.sample_every = 1;
    Checkpoint<T> ref, end;
    const auto full = solve(mesh,c,nullptr,&ref);
    require(full.samples.size() == full.executed_steps && !full.samples.empty(), "Full run history");
    std::cout << name;
    theory(full.samples.back(),ref);

    TempFile file;
    {
        SolverConfig half = c;
        half.tend = 0.010;
        half.sample_every = 0;
        Checkpoint<T> mid;
        const auto first = solve(mesh,half,nullptr,&mid);
        check_midpoint(mesh,mid);
        if (!atomic) exact(full.samples.at(std::size_t(mid.step.step)-1),first.samples.back());
        save_checkpoint(file.path,mid);
    }
    const auto loaded = load_checkpoint(file.path,mesh,c);
    const auto resumed = solve(mesh,c,&loaded,&end);
    const auto offset = std::size_t(loaded.step.step);
    require(resumed.executed_steps == full.executed_steps - loaded.step.step &&
            resumed.samples.size() == resumed.executed_steps && !resumed.samples.empty(),
            "Wrong segment step count");
    if (!atomic) {
        for (std::size_t i = 0; i < resumed.samples.size(); ++i)
            exact(full.samples.at(offset+i),resumed.samples[i]);
        exact(ref,end);
        std::cout << "  step " << offset+1 << " through " << end.step.step
                  << " bit-exact, including all final fields\n";
    }
#ifdef FHY_HAS_CUDA
    else {
        compare(full.samples.at(offset),resumed.samples.front(),1e-5,true);
        compare(full.samples.back(),resumed.samples.back(),1e-5,true);
        compare_field(ref.epsp,end.epsp,1e-5);
        compare_field(ref.back,end.back,1e-5);
    }
#endif
    return full.samples.back();
}

void corruptions() {
    TempFile file;
    const Grid grid{2,3,2};
    const auto m = make_bar<double>(grid);
    SolverConfig c;
    c.material = MaterialModel::J2Plastic;
    c.steps = 5;
    Checkpoint<double> s;
    solve_cpu(m,c,nullptr,&s);
    save_checkpoint(file.path,s);
    exact(s,load_checkpoint(file.path,m,c));
    rejected([&] { load_checkpoint(file.path,make_bar<float>(grid),c); });
    rejected([&] { load_checkpoint(file.path,make_bar<double>({1,1,1}),c); });
    auto changed = m;
    changed.bc[0] ^= LockX;
    rejected([&] { load_checkpoint(file.path,changed,c); });
    changed = m;
    std::swap(changed.nodes[0],changed.nodes[1]);
    rejected([&] { load_checkpoint(file.path,changed,c); });
    changed = m;
    changed.X0[1] += 0.001;
    rejected([&] { load_checkpoint(file.path,changed,c); });
    auto wrong = c;
    wrong.material = MaterialModel::Elastic;
    rejected([&] { load_checkpoint(file.path,m,wrong); });
    wrong = c;
    wrong.beta = 1;
    rejected([&] { load_checkpoint(file.path,m,wrong); });

    std::ifstream in(file.path,std::ios::binary);
    std::string bytes((std::istreambuf_iterator<char>(in)),{});
    in.close();
    require(bytes.size() > 108 && bytes.substr(0,8) == "FHYCKPT1", "Checkpoint magic");
    const auto bad = [&](const std::string& data) {
        std::ofstream out(file.path,std::ios::binary);
        out.write(data.data(),std::streamsize(data.size()));
        out.close();
        require(bool(out), "Corruption fixture");
        rejected([&] { load_checkpoint(file.path,m,c); });
    };
    for (auto pos : {std::size_t(0),std::size_t(8),bytes.size()/2,bytes.size()-1}) {
        bytes[pos] ^= 1;
        bad(bytes);
        bytes[pos] ^= 1;
    }
    bad(bytes.substr(0,bytes.size()-1));
    bad(bytes+"x");
    std::cout << "Rejected header, payload, footer, length, precision, mesh and material changes\n";
}

template<class T>
void cadence(Solver<T> solve) {
    const auto mesh = make_bar<T>({2,5,2});
    SolverConfig c;
    c.material = MaterialModel::J2Plastic;
    c.profile = LoadProfile::Cyclic;
    c.delta = 0.002;
    c.ramp = 0.003;
    c.cfl_every = 7;
    c.steps = 80;
    Checkpoint<T> ref, mid, end;
    solve(mesh,c,nullptr,&ref);
    constexpr int stops[] = {32,35};
    for (int stop : stops) {
        auto first = c;
        first.steps = stop;
        solve(mesh,first,nullptr,&mid);
        require(mid.until_cfl == 7-stop%7, "CFL phase");
        const auto result = solve(mesh,c,&mid,&end);
        require(result.executed_steps == 80-stop, "Step-limited segment");
        exact(ref,end);
    }

    // The half-ramp can lie exactly on a fixed step or between steps.
    c.steps = 0;
    c.ramp = c.tend = 0.020;
    constexpr double steps[] = {1e-5,1.1e-5};
    for (double dt : steps) {
        c.dt = dt;
        solve(mesh,c,nullptr,&ref);
        auto first = c;
        first.tend = 0.010;
        solve(mesh,first,nullptr,&mid);
        require(mid.step.time == first.tend, "Fixed-grid split");
        solve(mesh,c,&mid,&end);
        exact(ref,end);
    }
}

void elastic_and_conversion() {
    const auto m = make_bar<float>({2,5,2});
    SolverConfig c;
    c.steps = 40;
    c.dt = 1e-5;
    Checkpoint<float> ref, mid, end;
    const auto r = solve_cpu(m,c,nullptr,&ref);
    require(ref.epsp.empty() && ref.back.empty() && !r.samples.back().mean_epsp &&
            !r.samples.back().max_epsp, "Elastic allocated plastic state");
    TempFile file;
    for (auto mode : {AssemblyMode::Gather,AssemblyMode::Atomic}) {
        c.steps = 19;
        c.assembly = mode;
        solve_cpu(m,c,nullptr,&mid);
        save_checkpoint(file.path,mid);
        c.steps = 40;
        c.assembly = mode == AssemblyMode::Gather ? AssemblyMode::Atomic : AssemblyMode::Gather;
        const auto loaded = load_checkpoint(file.path,m,c);
        const auto resumed = solve_cpu(m,c,&loaded,&end);
        exact(r.samples.back(),resumed.samples.back());
        exact(ref.u,end.u,"Assembly conversion");
    }
}

template<class T>
void run() {
    constexpr bool fp64 = sizeof(T) == 8;
    cadence<T>(solve_cpu<T>);
    [[maybe_unused]] const Sample cpu = bar<T>(solve_cpu<T>,fp64 ? "CPU FP64" : "CPU FP32");
#ifdef FHY_HAS_CUDA
    single_cuda<T>();
    cadence<T>(solve_gpu<T>);
    const Sample gpu = bar<T>(solve_gpu<T>,fp64 ? "CUDA FP64 Gather" : "CUDA FP32 Gather");
    compare(cpu,gpu,fp64 ? 1e-10 : 1e-4,false);
    if (!fp64) bar<T>(solve_gpu<T>,"CUDA FP32 Atomic",true);
#endif
}
} // namespace

int main() {
    try {
        std::cout << std::setprecision(12);
        test_m2_material();
        corruptions();
        elastic_and_conversion();
        run<double>();
        run<float>();
    } catch (const std::exception& e) {
        std::cerr << "M2 failed: " << e.what() << '\n';
        return 1;
    }
}
