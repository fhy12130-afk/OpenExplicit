#include "cpu/explicit_hex8_cpu.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/explicit_hex8_gpu.hpp"
#endif

#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <type_traits>

namespace {
using namespace fhy;

Sample check_bar(const Result& run, const char* name) {
    if (run.samples.empty()) throw std::runtime_error("Missing bar output");
    const Sample s = run.samples.back();
    std::cout << std::setprecision(12) << name << " steps=" << s.step << " t=" << s.time
              << " top_kN=" << s.top_force / 1e3 << " bottom_kN=" << s.bottom_force / 1e3
              << " width_change_mm=" << 1e3 * s.expansion << " IE_J=" << s.ie
              << " KE/IE=" << s.ke / s.ie << " HG/IE=" << s.hg / s.ie << '\n';

    const auto check = [name](bool ok, const char* what) {
        if (!ok) throw std::runtime_error(std::string(name) + " failed " + what);
    };
    check(s.step > 0 && std::abs(s.time - 0.020) < 1e-14, "termination");
    check(std::abs(s.top_uy + 1e-3) < 1e-10 && s.bottom_uy == 0, "end constraints");
    check(std::abs(s.top_force / 1.2e6 - 1) <= 0.005, "top reaction");
    check(std::abs(s.bottom_force / 1.2e6 - 1) <= 0.005, "bottom reaction");
    check(std::abs(s.expansion / 4e-5 - 1) <= 0.005, "lateral expansion");
    check(std::abs(s.ie / 600 - 1) <= 0.005, "internal energy");
    check(s.ke >= 0 && s.ke / s.ie < 0.01, "kinetic energy");
    check(std::abs(s.hg / s.ie) < 0.005, "hourglass energy");
    return s;
}

#ifdef FHY_HAS_CUDA
void compare(const Sample& cpu, const Sample& gpu, double tolerance, bool gather) {
    if (gpu.step != cpu.step) throw std::runtime_error("CPU/GPU step count mismatch");
    double worst = 0;
    const auto test = [&](double difference, double scale, const char* name) {
        const double error = std::abs(difference / scale);
        if (!(error < tolerance)) {
            std::cerr << name << " scaled CPU/GPU error=" << error << '\n';
            throw std::runtime_error("CPU/GPU mismatch");
        }
        if (error > worst) worst = error;
    };
    test(gpu.top_force - cpu.top_force, cpu.top_force, "top force");
    test(gpu.bottom_force - cpu.bottom_force, cpu.bottom_force, "bottom force");
    test(gpu.expansion - cpu.expansion, cpu.expansion, "expansion");
    test(gpu.ie - cpu.ie, cpu.ie, "IE");
    test(gpu.top_uy - cpu.top_uy, cpu.top_uy, "top uy");
    test(gpu.mid_uy - cpu.mid_uy, cpu.mid_uy, "mid uy");
    // Require relative agreement even for the tiny nonzero Gather energies.
    // Atomic sums vary in order, so compare their residual energy fractions.
    test(gpu.ke - cpu.ke, gather ? cpu.ke : cpu.ie, "KE");
    test(gpu.hg - cpu.hg, gather ? cpu.hg : cpu.ie, "HG");
    std::cout << "  max scaled CPU/GPU error=" << worst << " limit=" << tolerance << '\n';
}
#endif

template<class T>
void run_bar() {
    constexpr bool fp64 = std::is_same<T, double>::value;
    Grid grid;
    grid.nx = grid.nz = 10;
    grid.ny = 50;
    const auto mesh = make_bar<T>(grid);
    SolverConfig cfg;
    cfg.tend = cfg.ramp = 0.020;
    cfg.delta = 0.001;
    cfg.young = 3.0e10;
    cfg.poisson = 0.20;
    cfg.rho = 2400;
    [[maybe_unused]] const auto cpu = check_bar(solve_cpu(mesh, cfg), fp64 ? "CPU FP64" : "CPU FP32");
#ifdef FHY_HAS_CUDA
    cfg.assembly = AssemblyMode::Gather;
    const auto gpu = check_bar(solve_gpu(mesh, cfg), fp64 ? "CUDA FP64 Gather" : "CUDA FP32 Gather");
    compare(cpu, gpu, fp64 ? 1e-10 : 1e-4, true);
    if (!fp64) {
        cfg.assembly = AssemblyMode::Atomic;
        const auto atomic = check_bar(solve_gpu(mesh, cfg), "CUDA FP32 Atomic");
        compare(cpu, atomic, 1e-4, false);
    }
#endif
}
} // namespace

int main() {
    try {
        run_bar<double>();
        run_bar<float>();
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
