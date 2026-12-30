#include "cpu/explicit_hex8_cpu.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/explicit_hex8_gpu.hpp"
#endif

#include <charconv>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <system_error>

namespace {
using namespace fhy;

constexpr char usage[] = R"(Usage: fhy_gpufem_bench [options]
  --mesh s|l|custom            Default s (10x50x10), l (50x250x50) in x,y,z order
  --nx N --ny N --nz N         Required for custom; y is the axial direction
  --backend cpu|gpu            Default cpu
  --prec fp32|fp64             Default fp64
  --assembly gather|atomic     Default gather
  --steps N                    Run exactly N cycles, or use --tend when N=0 (default)
  --tend S                     End time in seconds (default 0.020)
  --y-offset M                 Reference translation in metres (default 0)
  --dt S                       Fixed time step in seconds (default 0 selects CFL)
  --cfl-every K --tssfac F     Recompute every K steps (1), using scale F (0.8)
  --damping C                  Mass damping coefficient in 1/s (default 0)
  --qm Q --q1 A --q2 B         Hourglass (0.05), quadratic (1.5) and linear (0.06) viscosity
  --sample-every N             Default 100 with --csv, otherwise 0 (final only)
  --csv PATH                   Sample history, always including the final step
  --json PATH                  Run parameters, final state and timing summary
)";

struct Options {
    Grid grid;
    SolverConfig config;
    std::string mesh = "s", backend = "cpu", precision = "fp64";
    std::string csv, json;
};

Options parse(int argc, char** argv) {
    Options o;
    auto& g = o.grid;
    auto& c = o.config;
    g.nx = g.ny = g.nz = 0;
    bool sampling_set = false;
    for (int i = 1; i < argc; i += 2) {
        const std::string key = argv[i];
        if (i + 1 == argc || !*argv[i + 1] || std::string(argv[i + 1]).find("--") == 0)
            throw std::invalid_argument("Missing value for " + key);
        const std::string value = argv[i + 1];
        auto invalid = [&]() {
            return std::invalid_argument("Invalid option or value: " + key + " " + value);
        };
        auto integer = [&](int minimum) {
            int n = 0;
            const auto end = value.data() + value.size();
            const auto parsed = std::from_chars(value.data(), end, n);
            if (parsed.ec != std::errc{} || parsed.ptr != end || n < minimum) throw invalid();
            return n;
        };
        auto real = [&]() {
            std::size_t used = 0;
            double x;
            try {
                x = std::stod(value, &used);
            } catch (const std::exception&) {
                throw invalid();
            }
            if (used != value.size() || !std::isfinite(x)) throw invalid();
            return x;
        };
        if (key == "--mesh" && (value == "s" || value == "l" || value == "custom")) o.mesh = value;
        else if (key == "--nx") g.nx = integer(1);
        else if (key == "--ny") g.ny = integer(1);
        else if (key == "--nz") g.nz = integer(1);
        else if (key == "--backend" && (value == "cpu" || value == "gpu")) o.backend = value;
        else if (key == "--prec" && (value == "fp32" || value == "fp64")) o.precision = value;
        else if (key == "--assembly" && value == "gather") c.assembly = AssemblyMode::Gather;
        else if (key == "--assembly" && value == "atomic") c.assembly = AssemblyMode::Atomic;
        else if (key == "--steps") c.steps = integer(0);
        else if (key == "--tend") c.tend = real();
        else if (key == "--y-offset") g.y_offset = real();
        else if (key == "--dt") c.dt = real();
        else if (key == "--cfl-every") c.cfl_every = integer(1);
        else if (key == "--tssfac") c.tssfac = real();
        else if (key == "--damping") c.damping = real();
        else if (key == "--qm") c.qm = real();
        else if (key == "--q1") c.q1 = real();
        else if (key == "--q2") c.q2 = real();
        else if (key == "--sample-every") {
            c.sample_every = integer(0);
            sampling_set = true;
        } else if (key == "--csv") o.csv = value;
        else if (key == "--json") o.json = value;
        else throw invalid();
    }
    if (o.mesh == "custom") {
        if (!g.nx || !g.ny || !g.nz)
            throw std::invalid_argument("--mesh custom requires --nx, --ny and --nz");
    } else {
        if (g.nx || g.ny || g.nz)
            throw std::invalid_argument("Use --mesh custom to specify dimensions");
        g.nx = g.nz = o.mesh == "s" ? 10 : 50;
        g.ny = 5 * g.nx;
    }
    if (!o.csv.empty() && o.csv == o.json)
        throw std::invalid_argument("--csv and --json require different paths");
    if (!sampling_set && !o.csv.empty()) c.sample_every = 100;
    c.validate();
#ifndef FHY_HAS_CUDA
    if (o.backend == "gpu") throw std::invalid_argument("This build has no CUDA backend");
#endif
    return o;
}

template <class Real>
Result run(const Options& o) {
    const auto mesh = make_bar<Real>(o.grid);
#ifdef FHY_HAS_CUDA
    if (o.backend == "gpu") return solve_gpu(mesh, o.config);
#endif
    return solve_cpu(mesh, o.config);
}

// A zero-energy initial sample has no defined energy ratios.
std::optional<double> ratio(double energy, double ie) {
    if (ie == 0.0) return std::nullopt;
    return energy / ie;
}

template <class Emit>
void sample_fields(const Sample& s, Emit emit) {
    emit("steps", s.step);
    emit("time_s", s.time);
    emit("dt_s", s.dt);
    emit("top_force_n", s.top_force);
    emit("bottom_force_n", s.bottom_force);
    emit("top_uy_m", s.top_uy);
    emit("mid_uy_m", s.mid_uy);
    emit("bottom_uy_m", s.bottom_uy);
    emit("expansion_m", s.expansion);
    emit("ie_j", s.ie);
    emit("ke_j", s.ke);
    emit("hg_j", s.hg);
    emit("ke_over_ie", ratio(s.ke, s.ie));
    emit("hg_over_ie", ratio(s.hg, s.ie));
}

std::ofstream output_file(const std::string& path) {
    std::ofstream file(path);
    if (!file) throw std::runtime_error("Cannot open " + path);
    file.exceptions(std::ios::badbit | std::ios::failbit);
    file << std::setprecision(std::numeric_limits<double>::max_digits10);
    return file;
}

void write_csv(const std::string& path, const Result& r) {
    auto out = output_file(path);
    auto row = [&](const Sample& s, bool header) {
        bool first = true;
        sample_fields(s, [&](const char* name, std::optional<double> value) {
            if (!first) out << ',';
            first = false;
            if (header) out << name;
            else if (value) out << *value;
        });
        out << '\n';
    };
    row(r.samples.front(), true);
    for (const auto& s : r.samples) row(s, false);
    out.close();
}

void report(const Options& o, const Result& r) {
    if (r.samples.empty() || !(r.samples.back().step > 0))
        throw std::runtime_error("No completed steps to report");
    for (const auto& sample : r.samples) {
        sample_fields(sample, [](const char* name, std::optional<double> value) {
            if (value && !std::isfinite(*value))
                throw std::runtime_error(std::string("Non-finite result for ") + name);
        });
    }
    const auto& g = o.grid;
    const auto& c = o.config;
    const auto& s = r.samples.back();
    const auto assembly = c.assembly == AssemblyMode::Gather ? "gather" : "atomic";
    const auto zones = static_cast<long long>(g.nx) * g.ny * g.nz;
    const double ns = r.loop_seconds * 1e9 / (static_cast<double>(zones) * s.step);
    std::cout << std::setprecision(10) << o.backend << ' ' << o.precision << ' ' << assembly
              << " | " << g.nx << 'x' << g.ny << 'x' << g.nz << " (x,y,z), " << zones
              << " zones | y offset " << g.y_offset << " m\n"
              << "| steps | t (s) | top (kN) | bottom (kN) | expansion (mm) | IE (J) | KE/IE "
                 "| HG/IE | loop (s) | ns/zone-cycle | end-to-end (s) | device bytes |\n"
              << "|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n"
              << "| " << s.step << " | " << s.time << " | " << s.top_force * 1e-3
              << " | " << s.bottom_force * 1e-3 << " | " << s.expansion * 1e3 << " | " << s.ie;
    for (auto value : {ratio(s.ke, s.ie), ratio(s.hg, s.ie)}) {
        std::cout << " | ";
        if (value) std::cout << *value;
        else std::cout << "n/a";
    }
    std::cout << " | " << r.loop_seconds << " | " << ns << " | " << r.wall_seconds
              << " | " << r.device_bytes << " |\n";

    if (!o.csv.empty()) write_csv(o.csv, r);
    if (o.json.empty()) return;
    auto out = output_file(o.json);
    out << "{\n  \"mesh\": \"" << o.mesh << "\", \"nx\": " << g.nx << ", \"ny\": " << g.ny
        << ", \"nz\": " << g.nz << ", \"zones\": " << zones
        << ",\n  \"backend\": \"" << o.backend << "\", \"prec\": \"" << o.precision
        << "\", \"assembly\": \"" << assembly << "\",\n  \"y_offset_m\": " << g.y_offset
        << ", \"requested_steps\": " << c.steps << ", \"tend_s\": " << c.tend
        << ",\n  \"fixed_dt_s\": " << c.dt << ", \"tssfac\": " << c.tssfac
        << ", \"cfl_every\": " << c.cfl_every << ", \"sample_every\": " << c.sample_every
        << ",\n  \"damping\": " << c.damping << ", \"qm\": " << c.qm
        << ", \"q1\": " << c.q1 << ", \"q2\": " << c.q2;
    sample_fields(s, [&](const char* name, std::optional<double> value) {
        out << ",\n  \"" << name << "\": ";
        if (value) out << *value;
        else out << "null";
    });
    out << ",\n  \"loop_seconds\": " << r.loop_seconds << ", \"wall_seconds\": " << r.wall_seconds
        << ",\n  \"ns_per_zone_cycle\": " << ns << ", \"device_bytes\": " << r.device_bytes << "\n}\n";
    out.close();
}
} // namespace

int main(int argc, char** argv) {
    try {
        if (argc == 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h")) {
            std::cout << usage;
            return 0;
        }
        const auto options = parse(argc, argv);
        const auto result = options.precision == "fp32" ? run<float>(options) : run<double>(options);
        report(options, result);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "fhy_gpufem_bench: " << error.what() << '\n';
        return 1;
    }
}
