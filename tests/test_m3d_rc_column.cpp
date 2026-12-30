#include "common/rc_column.hpp"
#include "cpu/structural_cpu.hpp"
#include "structural_exact.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include <chrono>
#include <cstdio>
#include <iostream>

namespace {
using namespace fhy;
using test_detail::require;

struct TemporaryCheckpoint {
    std::string path = "m3d-" + std::to_string(
        std::chrono::steady_clock::now().time_since_epoch().count()) + ".bin";
    ~TemporaryCheckpoint() { std::remove(path.c_str()); }
};

template<class T, class Solve>
void restart(StructuralModel<T> m, const StructuralResult<T>& full, Solve solve) {
    // Interrupt on the actual step grid, after the peak and while in contact.
    m.cfg.steps = std::floor(full.state.step.step*.55);
    const auto part = solve(m,nullptr);
    require(part.state.contact.plate.normal_force>0, "crater restart missed contact");
    TemporaryCheckpoint file;
    save_structural_checkpoint(file.path,part.state);
    m.cfg.steps = 0;
    const auto s = load_structural_checkpoint(file.path,m);
    test_detail::exact_state(s,part.state);
    const auto resumed = solve(m,&s);
    test_detail::exact_state(resumed.state,full.state);
    require(std::max(part.peak_normal_force,resumed.peak_normal_force)==full.peak_normal_force,
            "crater restart changed peak force");
}

struct Metrics {
    double peak, theta, concrete, steel;
    double steel_share() const { return steel/(concrete+steel); }
};

template<class T>
Metrics metrics(const StructuralResult<T>& result) {
    const auto& end = result.samples.back();
    require(end.time==.015 && end.plate.uy==T(-.004), "incomplete pushdown");
    require(end.sections.size()==3, "missing material cuts");
    const auto& mid = end.sections[1];
    require(mid.concrete_axial_force>0 && mid.rebar_axial_force>0,
            "missing compressive mid-height section forces");
    return {result.peak_normal_force,end.plate.theta_z,
            mid.concrete_axial_force,mid.rebar_axial_force};
}

#ifdef FHY_HAS_CUDA
void parity(const Metrics& cpu, const Metrics& gpu) {
    require(std::abs(gpu.peak-cpu.peak)<.005*cpu.peak, "crater peak differs on CUDA");
    require(std::abs(gpu.theta-cpu.theta)<.005*std::abs(cpu.theta), "crater RZ differs on CUDA");
    require(std::abs(gpu.concrete-cpu.concrete)<.005*cpu.concrete,
            "crater mid-height concrete force differs on CUDA");
    require(std::abs(gpu.steel-cpu.steel)<.005*cpu.steel,
            "crater mid-height rebar force differs on CUDA");
}
#endif

template<class T>
void pushdown() {
    const auto intact = make_rc_column<T>(RCDamagePreset::Intact);
    const auto damaged = make_rc_column<T>(RCDamagePreset::PreDamaged);
    auto crater = make_rc_column<T>(RCDamagePreset::Crater);
    require(intact.solid.element_count()==192 && damaged.solid.element_count()==192 &&
            crater.solid.element_count()==160, "wrong column topology");
    require(crater.beam_x.size()==52 && crater.beams.size()==68 &&
            std::count(crater.beam_part_id.begin(),crater.beam_part_id.end(),3)==20,
            "wrong reinforcement topology");
    require(std::count_if(damaged.initial_solid_data.begin(),damaged.initial_solid_data.end(),
                          [](const auto& h){ return h.kc.lam==T(3.5e-4); })==48,
            "incorrect pre-damage footprint");

    const auto a = metrics(solve_structural_cpu(intact));
    const auto b = metrics(solve_structural_cpu(damaged));
    const auto full = solve_structural_cpu(crater);
    const auto c = metrics(full);
    std::cout << 8*sizeof(T) << "-bit peak forces (kN) " << a.peak*.001 << ' '
              << b.peak*.001 << ' ' << c.peak*.001 << ", final intact/crater RZ (rad) "
              << a.theta << ' ' << c.theta << ", steel shares "
              << a.steel_share() << ' ' << c.steel_share() << '\n';
    require(a.peak>b.peak && b.peak>c.peak && c.peak>0, "residual capacity ordering");
    // Positive X descends under a negative right-handed rotation about Z.
    require(std::abs(a.theta)<1.e-6 && -c.theta>10*std::abs(a.theta),
            "plate must tilt down towards the +X void");
    require(c.steel_share()>a.steel_share(), "missing redistribution to exposed rebar");
    restart(crater,full,solve_structural_cpu<T>);
#ifdef FHY_HAS_CUDA
    const auto gpu = solve_structural_gpu(crater);
    parity(c,metrics(gpu));
    restart(crater,gpu,solve_structural_gpu<T>);
    crater.cfg.assembly = AssemblyMode::Atomic;
    const auto atomic_cpu = metrics(solve_structural_cpu(crater));
    parity(atomic_cpu,metrics(solve_structural_gpu(crater)));
#endif
}

} // namespace

int main() {
    try {
        pushdown<double>();
        pushdown<float>();
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "M3d failure: " << e.what() << '\n';
        return 1;
    }
}
