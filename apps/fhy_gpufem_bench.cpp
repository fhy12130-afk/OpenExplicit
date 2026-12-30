#include "common/checkpoint.hpp"
#include "cpu/explicit_hex8_cpu.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/explicit_hex8_gpu.hpp"
#endif

#include <charconv>
#include <chrono>
#include <cmath>
#include <filesystem>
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

constexpr char usage_body[] = R"( [options]
  --mesh s|l|custom            Default s (10x50x10), l (50x250x50) in x,y,z order
  --nx N --ny N --nz N         Required for custom; y is the axial direction
  --backend cpu|gpu            Default cpu
  --prec fp32|fp64             Default fp64
  --assembly gather|atomic     Default gather
  --material elastic|j2        Default elastic
  --sigy S --etan ET --beta B  J2 yield (2e7 Pa), tangent (3e9 Pa), isotropic fraction (0.5)
  --profile monotonic|cyclic   Default monotonic
  --delta M --ramp S           Stroke (0.001 m) and loading duration (0.020 s)
  --steps N                    Cumulative target cycle, or use --tend when N=0 (default)
  --tend S                     End time in seconds (default 0.020)
  --y-offset M                 Reference translation in metres (default 0)
  --dt S                       Fixed time step in seconds (default 0 selects CFL)
  --cfl-every K --tssfac F     Recompute every K steps (1), using scale F (0.8)
  --damping C                  Mass damping coefficient in 1/s (default 0)
  --qm Q --q1 A --q2 B         Hourglass (0.05), quadratic (1.5) and linear (0.06) viscosity
  --sample-every N             Default 100 with --csv, otherwise 0 (final only)
  --load-ckpt PATH             Resume with matching mesh, precision and physical inputs
  --save-ckpt PATH             Save final state including the next kick's resistance
  --csv PATH                   Sample history, always including the final step
  --json PATH                  Run parameters, final state and timing summary
)";

struct Options {
    Grid grid;
    SolverConfig config;
    std::string mesh = "s", backend = "cpu", precision = "fp64";
    std::string csv, json, load_ckpt, save_ckpt;
};

bool same_path(const std::string& a, const std::string& b) {
    if (a.empty() || b.empty()) return false;
    namespace fs = std::filesystem;
    std::error_code error;
    return fs::equivalent(a, b, error) ||
           fs::weakly_canonical(fs::absolute(a)) == fs::weakly_canonical(fs::absolute(b));
}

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
        else if (key == "--material" && value == "elastic") c.material = MaterialModel::Elastic;
        else if (key == "--material" && value == "j2") c.material = MaterialModel::J2Plastic;
        else if (key == "--profile" && value == "monotonic") c.profile = LoadProfile::Monotonic;
        else if (key == "--profile" && value == "cyclic") c.profile = LoadProfile::Cyclic;
        else if (key == "--sigy") c.sigy = real();
        else if (key == "--etan") c.etan = real();
        else if (key == "--beta") c.beta = real();
        else if (key == "--delta") c.delta = real();
        else if (key == "--ramp") c.ramp = real();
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
        else if (key == "--load-ckpt") o.load_ckpt = value;
        else if (key == "--save-ckpt") o.save_ckpt = value;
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
    if (same_path(o.csv, o.json))
        throw std::invalid_argument("--csv and --json require different paths");
    for (const auto& path : {o.load_ckpt, o.save_ckpt})
        if (same_path(path, o.csv) || same_path(path, o.json))
            throw std::invalid_argument("Checkpoint paths must differ from CSV and JSON paths");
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
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    Checkpoint<Real> initial, final;
    if (!o.load_ckpt.empty()) {
        initial = load_checkpoint(o.load_ckpt, mesh, o.config);
        if (initial.step.finished(o.config))
            throw std::invalid_argument("Restart requires a later --steps or --tend target");
    }
    auto solve = solve_cpu<Real>;
#ifdef FHY_HAS_CUDA
    if (o.backend == "gpu") solve = solve_gpu<Real>;
#endif
    auto result = solve(mesh, o.config, o.load_ckpt.empty() ? nullptr : &initial,
                        o.save_ckpt.empty() ? nullptr : &final);
    if (!o.save_ckpt.empty()) save_checkpoint(o.save_ckpt, final);
    result.wall_seconds = std::chrono::duration<double>(Clock::now() - start).count();
    return result;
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
    emit("max_epsp", s.max_epsp);
    emit("mean_epsp", s.mean_epsp);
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
    if (r.samples.empty() || !(r.executed_steps > 0))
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
    const auto material = c.material == MaterialModel::Elastic ? "elastic" : "j2";
    const auto profile = c.profile == LoadProfile::Monotonic ? "monotonic" : "cyclic";
    const auto zones = static_cast<long long>(g.nx) * g.ny * g.nz;
    const double ns = r.loop_seconds * 1e9 / (static_cast<double>(zones) * r.executed_steps);
    std::cout << std::setprecision(10) << o.backend << ' ' << o.precision << ' ' << assembly
              << ' ' << material << ' ' << profile
              << " | " << g.nx << 'x' << g.ny << 'x' << g.nz << " (x,y,z), " << zones
              << " zones | y offset " << g.y_offset << " m\n"
              << "| steps | executed_steps | t (s) | top (kN) | bottom (kN) | expansion (mm) "
                 "| IE (J) | KE/IE | HG/IE | max_epsp | mean_epsp | loop (s) | ns/zone-cycle "
                 "| end-to-end (s) | device bytes |\n"
              << "|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n"
              << "| " << s.step << " | " << r.executed_steps << " | " << s.time
              << " | " << s.top_force * 1e-3
              << " | " << s.bottom_force * 1e-3 << " | " << s.expansion * 1e3 << " | " << s.ie;
    for (auto value : {ratio(s.ke, s.ie), ratio(s.hg, s.ie)}) {
        std::cout << " | ";
        if (value) std::cout << *value;
        else std::cout << "n/a";
    }
    std::cout << " | " << s.max_epsp << " | " << s.mean_epsp
              << " | " << r.loop_seconds << " | " << ns << " | " << r.wall_seconds
              << " | " << r.device_bytes << " |\n";

    if (!o.csv.empty()) write_csv(o.csv, r);
    if (o.json.empty()) return;
    auto out = output_file(o.json);
    out << "{\n  \"mesh\": \"" << o.mesh << "\", \"nx\": " << g.nx << ", \"ny\": " << g.ny
        << ", \"nz\": " << g.nz << ", \"zones\": " << zones
        << ",\n  \"backend\": \"" << o.backend << "\", \"prec\": \"" << o.precision
        << "\", \"assembly\": \"" << assembly << "\",\n  \"y_offset_m\": " << g.y_offset
        << ",\n  \"material\": \"" << material << "\", \"profile\": \"" << profile << '"'
        << ", \"sigy_pa\": " << c.sigy << ", \"etan_pa\": " << c.etan << ", \"beta\": " << c.beta
        << ",\n  \"delta_m\": " << c.delta << ", \"ramp_s\": " << c.ramp
        << ", \"requested_steps\": " << c.steps << ", \"tend_s\": " << c.tend
        << ", \"executed_steps\": " << r.executed_steps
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
    const std::string prog = (argc > 0 && argv[0] && *argv[0])
        ? std::filesystem::path(argv[0]).filename().string()
        : std::string("openexplicit");
    try {
        if (argc == 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h")) {
            std::cout << "Usage: " << prog << usage_body;
            return 0;
        }
        const auto options = parse(argc, argv);
        const auto result = options.precision == "fp32" ? run<float>(options) : run<double>(options);
        report(options, result);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << prog << ": " << error.what() << '\n';
        return 1;
    }
}
