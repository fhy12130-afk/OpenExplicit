#include "common/rc_column.hpp"
#include "common/dynain_io.hpp"
#include "cpu/explicit_hex8_cpu.hpp"
#include "cpu/structural_cpu.hpp"
#include "cpu/thread_pool.hpp"
#include "implicit/unified_solver.hpp"
#include "io/deck_reader.hpp"
#include "io/vtu_writer.hpp"
#include "io/output_writer.hpp"
#include "common/hardware_info.hpp"
#include "gpu/cuda_plugin_loader.hpp"
#ifdef FHY_HAS_METAL
#include "gpu/metal_backend.hpp"
#endif
#ifdef FHY_HAS_CUDA
#include "gpu/explicit_hex8_gpu.hpp"
#include "gpu/structural_gpu.hpp"
#endif

#include <cstdint>
#include <algorithm>
#include <charconv>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <type_traits>
#include <utility>
#include <vector>

namespace {
using namespace fhy;

constexpr char usage_body[] = R"( [options]
  --version                    Print OpenExplicit release version
  --detect-hardware [--json]   CPU, RAM, CUDA and Apple Metal availability
  --peek-lines FILE:LINE[:RADIUS]  Raw source context as JSON (1-based line, default radius 3)
  --check-deck FILE [--json [PATH]]  Preflight, exit 2 for blockers; bare --json writes stdout
  --mesh-quality FILE [--json [PATH]]  Inspect geometry, CFL bottlenecks and DT2MS budgets
  --export-initial-vtu OUT.vtu Write undeformed 1x mesh with --mesh-quality
  --deck FILE                  Structural run from LS-DYNA, Abaqus .inp or Gmsh .msh
  --gmsh-config [FILE.json]    Gmsh bindings, bare flag selects <stem>.oe.json (required for solve)
  --rc-column PRESET           intact, pre_damaged or crater (4 mm stroke in 0.015 s)
  --mesh s|l|custom            Default s (10x50x10), l (50x250x50) in x,y,z order
  --nx N --ny N --nz N         Required for custom; y is the axial direction
  --backend cpu|gpu|cuda|metal|auto
                               Default cpu. gpu prefers CUDA, then Metal.
                               auto permits fallback to multi-thread CPU.
  --subcycle [N]               CPU/CUDA Gather solid tiers, 0 off, 2/4/8/16 (bare or auto selects 8)
  --arc-length [DL0]           Static Crisfield continuation (bare selects automatic length)
  --max-load-factor LPF        Stop continuation at a positive load factor
  --implicit-solver auto|ldl|pcg  Linear solves for implicit equilibrium (default auto)
  --eigout PATH                Modal/buckling tables and PATH.csv (default eigout)
  --d3eigv PATH                Binary mode shapes at 1x (default d3eigv)
  --post-modal N               Compare N intact and final modes (default JSON at eigout.json)
  --threads N|auto             CPU threads (default 1, auto or 0 uses hardware concurrency)
  --prec fp32|fp64             Default fp64. Apple Metal uses fp32 only.
  --assembly gather|atomic     Default gather
  --material elastic|j2|kc     Default elastic, kc uses K&C 40.43 MPa concrete
  --sigy S --etan ET --beta B  J2 yield (2e7 Pa), tangent (3e9 Pa), isotropic fraction (0.5)
  --voleps V --mxeps M         K&C erosion limits, log volume (1.50) and principal strain (0.80)
  --no-erosion [0|1]           Disable K&C erosion (bare flag means 1)
  --profile monotonic|cyclic   Default monotonic
  --delta M --ramp S           Stroke (0.001 m) and loading duration (0.020 s)
  --steps N                    Cumulative target cycle, or use --tend when N=0 (default)
  --tend S                     End time in seconds (default 0.020)
  --y-offset M                 Reference translation in metres (default 0)
  --dt S                       Fixed time step in seconds (default 0 selects CFL)
  --cfl-every K --tssfac F     Recompute every K steps (1), using scale F (0.8)
  --damping C                  Mass damping coefficient in 1/s (default 0)
  --rayleigh-alpha A --rayleigh-beta B   C = A M + B K (1/s, s)
  --response-spectrum FILE.csv  period_s or freq_hz, then sa_mps2
  --spectrum-dir X|Y|Z|dx,dy,dz  Base excitation direction (default X)
  --cqc-damping ZETA --spectrum-out PATH  Default 0.05 and rsa.json
  --frf FMIN:FMAX:NPTS         Steady-state harmonic sweep in Hz
  --frf-method modal|direct --frf-damping ZETA --frf-out PATH (default frf.csv)
  --qm Q --q1 A --q2 B         Hourglass (0.05), quadratic (1.5) and linear (0.06) viscosity
  --sample-every N             Default 100 with --csv, 10 for RC, otherwise 0 (final only)
  --load-ckpt PATH             Resume with matching mesh, precision and physical inputs
  --save-ckpt PATH             Save final state including the next kick's resistance
  --load-dynain PATH           Import K&C stress/history at t=0 or overlay on --load-ckpt
  --save-dynain PATH           Export 1x deformed nodes and material histories for next stage
  --save-restart-deck DIR      Export deformed topology, velocities and history (LS-DYNA input only)
  --d3plot PATH                Native LS-DYNA plot family, uses the PVD clock
  --d3plot-prec sp|dp          Four- or eight-byte words (default sp)
  --d3plot-max-mb N            Maximum volume in MiB (default 1024, states never split)
  --binout PATH                Native binary LSDA histories (e.g. out/binout0000)
  --lsdyna-ascii-dir DIR       LS-DYNA ASCII histories, thermal thout and d3hsp
  --ipc-jsonl PATH             Live status stream, use - for stderr
  --control-file PATH          Command mailbox (pause, resume, sw1, sw2, sw3, stop)
  --vtu PATH.vtu               Final binary XML unstructured grid at true 1x deformation
  --pvd PATH.pvd               ParaView time series, includes initial and final states
  --plot-dt S | --plot-every N Plot interval (default D3PLOT DT, sample cadence or 100 steps)
  --db-dir DIR                 Write eight split LS-DYNA-style CSV histories
  --db-dt S                    Global database interval (overrides deck DT and --sample-every)
  --vtk PATH                   Final unstructured grid at true 1x deformation
  --csv PATH                   Sample history, always including the final step
  --json PATH                  Run summary or structured --check-deck report
)";

struct Options {
    Grid grid;
    SolverConfig config;
    std::string mesh = "s", requested_backend = "cpu", backend = "cpu", precision = "fp64";
    std::string csv, json, load_ckpt, save_ckpt, load_dynain, save_dynain;
    std::string deck, check_deck, rc_column, vtk, vtu, gmsh_config, initial_vtu;
    std::string spectrum_file, frf_range;
    SpectralConfig spectral;
    std::string implicit_solver="auto", eigout, d3eigv;
    int post_modal=0;
    double arclen=0, max_load_factor=0;
    bool json_stdout=false;
    OutputOptions output;
    std::set<std::string> supplied;
    bool has(const char* flag) const { return supplied.count(flag)!=0; }
    bool structural() const { return !deck.empty() || !rc_column.empty(); }
    bool uses_cuda() const { return backend=="cuda" || backend=="gpu"; }
};

void fallback_to_cpu(Options& o, const std::string& reason) {
    bool allowed = o.requested_backend=="auto";
#ifdef FHY_DYNAMIC_CUDA_PLUGIN
    // Preserve the portable CLI's fallback when the optional plugin is absent.
    allowed = allowed || o.requested_backend=="gpu";
#endif
    if (!allowed) throw std::invalid_argument(reason);
    std::cerr << reason << ". Falling back to CPU\n";
    o.backend = "cpu";
    if (!o.has("--prec")) o.precision = "fp64";
    // Also override the default thread count of models loaded from decks.
    if (o.supplied.insert("--threads").second) o.config.threads = 0;
}

void select_backend(Options& o) {
    const auto& request = o.requested_backend;
    if (request=="cpu") return;
    if (request!="metal" && cuda_backend(CudaProbe::FirstUsable).available()) {
        // Keep the existing "gpu" label in CUDA summaries for that alias.
        o.backend = request=="gpu" ? "gpu" : "cuda";
        return;
    }
    if (request=="cuda")
        throw std::invalid_argument("CUDA backend unavailable. Check the CUDA build, driver and device");
#ifdef FHY_HAS_METAL
    if (request=="metal" || metal_gpu_available()) {
        if (o.config.subcycle_max_ratio>1)
            return fallback_to_cpu(o,"--subcycle requires CPU or CUDA Gather");
        if (o.has("--prec") && o.precision!="fp32") {
            const char* reason = "Metal supports FP32 only. Use --prec fp32 or --backend cpu for FP64";
            if (request=="auto") return fallback_to_cpu(o,reason);
            throw std::invalid_argument(reason);
        }
        o.backend = "metal";
        o.precision = "fp32";
        if (o.post_modal) return fallback_to_cpu(o,"Metal v2 does not support --post-modal");
        // Structural support depends on the assembled model. Validate it
        // before loading checkpoints or opening any output files.
        if (!o.structural()) {
            std::string reason;
            if (!metal_supports_bar(o.config,&reason)) return fallback_to_cpu(o,reason);
            if (request=="metal" && !metal_gpu_available())
                throw std::runtime_error("No Apple Silicon Metal GPU is available");
        }
        return;
    }
#else
    if (request=="metal")
        throw std::invalid_argument("This build has no Metal backend. Enable OPENEXPLICIT_ENABLE_METAL on macOS");
#endif
    fallback_to_cpu(o,"No usable GPU backend is available");
}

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
    for (int i = 1; i < argc;) {
        const std::string key = argv[i++];
        o.supplied.insert(key);
        if (key=="--detect-hardware") continue;
        if ((key=="--arc-length" || key=="--subcycle") &&
            (i==argc || std::string(argv[i]).find("--")==0)) {
            if (key=="--subcycle") c.subcycle_max_ratio=8;
            continue;
        }
        if (key=="--gmsh-config" && (i==argc || std::string(argv[i]).find("--")==0)) continue;
        if (key=="--json" && (i==argc || std::string(argv[i]).find("--")==0)) {
            o.json_stdout=true;
            continue;
        }
        if (key=="--no-erosion" && (i==argc || std::string(argv[i]).find("--")==0)) {
            c.enable_erosion = false;
            continue;
        }
        if (i == argc || !*argv[i] || std::string(argv[i]).find("--") == 0)
            throw std::invalid_argument("Missing value for " + key);
        const std::string value = argv[i++];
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
        else if (key == "--deck") o.deck = value;
        else if (key == "--check-deck" || key=="--mesh-quality") o.check_deck = value;
        else if (key == "--gmsh-config") o.gmsh_config = value;
        else if (key == "--export-initial-vtu") o.initial_vtu = value;
        else if (key=="--implicit-solver" && (value=="auto" || value=="ldl" || value=="pcg"))
            o.implicit_solver=value;
        else if (key=="--subcycle") {
            const int ratio=value=="auto"?8:integer(0);
            if (ratio!=0 && ratio!=2 && ratio!=4 && ratio!=8 && ratio!=16) throw invalid();
            c.subcycle_max_ratio=ratio;
        } else if (key=="--arc-length") {
            o.arclen=real();
            if (o.arclen<0) throw invalid();
        } else if (key=="--max-load-factor") {
            o.max_load_factor=real();
            if (o.max_load_factor<=0) throw invalid();
        }
        else if (key=="--eigout") o.eigout=value;
        else if (key=="--d3eigv") o.d3eigv=value;
        else if (key=="--post-modal") o.post_modal=integer(1);
        else if (key == "--rc-column" &&
                 (value == "intact" || value == "pre_damaged" || value == "crater")) o.rc_column = value;
        else if (key == "--vtk") o.vtk = value;
        else if (key == "--vtu") o.vtu=value;
        else if (key == "--pvd") o.output.pvd=value;
        else if (key == "--save-restart-deck") o.output.restart_dir=value;
        else if (key == "--d3plot") o.output.d3plot=value;
        else if (key == "--d3plot-prec" && (value=="sp" || value=="dp")) o.output.d3plot_dp=value=="dp";
        else if (key == "--d3plot-max-mb") {
            const double bytes=real()*1048576;
            if (!(bytes>=1 && bytes<double(std::numeric_limits<std::uint64_t>::max()))) throw invalid();
            o.output.d3plot_max_bytes=std::uint64_t(bytes);
        }
        else if (key == "--binout") o.output.binout=value;
        else if (key == "--lsdyna-ascii-dir") o.output.lsdyna_ascii_dir=value;
        else if (key == "--ipc-jsonl") o.output.ipc_jsonl=value;
        else if (key == "--control-file") o.output.control_file=value;
        else if (key == "--plot-every") o.output.plot_every=integer(1);
        else if (key == "--plot-dt" || key == "--db-dt") {
            const double dt=real();
            if (!(dt>0)) throw invalid();
            (key=="--plot-dt" ? o.output.plot_dt : o.output.db_dt)=dt;
        }
        else if (key == "--db-dir") o.output.db_dir=value;
        else if (key == "--threads") c.threads = value=="auto" ? 0 : integer(0);
        else if (key == "--nx") g.nx = integer(1);
        else if (key == "--ny") g.ny = integer(1);
        else if (key == "--nz") g.nz = integer(1);
        else if (key == "--backend" && (value=="cpu" || value=="gpu" || value=="cuda" ||
                                        value=="metal" || value=="auto")) o.requested_backend = value;
        else if (key == "--prec" && (value == "fp32" || value == "fp64")) o.precision = value;
        else if (key == "--assembly" && value == "gather") c.assembly = AssemblyMode::Gather;
        else if (key == "--assembly" && value == "atomic") c.assembly = AssemblyMode::Atomic;
        else if (key == "--material" && value == "elastic") c.material = MaterialModel::Elastic;
        else if (key == "--material" && value == "j2") c.material = MaterialModel::J2Plastic;
        else if (key == "--material" && value == "kc") c.material = MaterialModel::KCConcrete;
        else if (key == "--voleps") c.voleps = real();
        else if (key == "--mxeps") c.mxeps = real();
        else if (key == "--no-erosion" && (value == "0" || value == "1"))
            c.enable_erosion = value == "0";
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
        else if (key=="--rayleigh-alpha") c.rayleigh_alpha=real();
        else if (key=="--rayleigh-beta") c.rayleigh_beta=real();
        else if (key=="--response-spectrum") o.spectrum_file=value;
        else if (key=="--spectrum-dir") o.spectral.direction=parse_spectrum_direction(value);
        else if (key=="--spectrum-out") o.spectral.spectrum_out=value;
        else if (key=="--cqc-damping") o.spectral.cqc_damping=real();
        else if (key=="--frf") o.frf_range=value;
        else if (key=="--frf-out") o.spectral.frf_out=value;
        else if (key=="--frf-method") o.spectral.frf_method=value;
        else if (key=="--frf-damping") {
            o.spectral.frf_damping=real();
            if (o.spectral.frf_damping<0) throw invalid();
        }
        else if (key == "--qm") c.qm = real();
        else if (key == "--q1") c.q1 = real();
        else if (key == "--q2") c.q2 = real();
        else if (key == "--sample-every") c.sample_every = integer(0);
        else if (key == "--csv") o.csv = value;
        else if (key == "--json") o.json = value;
        else if (key == "--load-ckpt") o.load_ckpt = value;
        else if (key == "--save-ckpt") o.save_ckpt = value;
        else if (key == "--load-dynain") o.load_dynain = value;
        else if (key == "--save-dynain") o.save_dynain = value;
        else throw invalid();
    }
    if (o.has("--detect-hardware")) {
        for (const auto& flag : o.supplied)
            if (!o.json.empty() || (flag!="--detect-hardware" && flag!="--json" && flag!="--backend"))
                throw std::invalid_argument("Expected [--backend NAME] --detect-hardware [--json]");
        return o; // Report the complete inventory even when the requested backend is absent.
    }
    if (o.has("--gmsh-config")) {
        const auto& path=o.check_deck.empty() ? o.deck : o.check_deck;
        if (deck_format(path)!="gmsh") throw std::invalid_argument("--gmsh-config requires a .msh input");
        if (o.gmsh_config.empty()) o.gmsh_config=std::filesystem::path(path).replace_extension(".oe.json").string();
    }
    const bool quality=o.has("--mesh-quality");
    if (o.has("--export-initial-vtu") && !quality)
        throw std::invalid_argument("--export-initial-vtu requires --mesh-quality");
    if (o.json_stdout && (o.check_deck.empty() || !o.json.empty()))
        throw std::invalid_argument("Bare --json requires --check-deck, --mesh-quality or --detect-hardware");
    if (!o.check_deck.empty()) {
        for (const auto& flag : o.supplied)
            if (flag!=(quality ? "--mesh-quality" : "--check-deck") && flag!="--json" &&
                flag!="--gmsh-config" && flag!="--export-initial-vtu")
                throw std::invalid_argument("Incompatible preflight option: "+flag);
        if (same_path(o.initial_vtu,o.json))
            throw std::invalid_argument("Initial VTU and JSON paths must differ");
        return o;
    }
    if (!o.structural()) {
        for (const char* flag:{"--response-spectrum","--spectrum-dir","--spectrum-out","--cqc-damping",
                              "--frf","--frf-method","--frf-damping","--frf-out"})
            if (o.has(flag)) throw std::invalid_argument(std::string(flag)+" requires a structural model");
    }
    if (!o.structural() && (o.has("--arc-length") || o.has("--max-load-factor") || o.has("--subcycle")))
        throw std::invalid_argument("Arc length and subcycling require a structural deck or --rc-column");
    if (o.structural()) {
        if (!o.rc_column.empty() && !o.deck.empty())
            throw std::invalid_argument("Choose one of --deck and --rc-column");
        const char* bar_only[] = {"--mesh","--nx","--ny","--nz","--material","--sigy","--etan",
                                  "--beta","--profile","--y-offset","--cfl-every","--load-dynain"};
        for (const auto* key : bar_only)
            if (o.has(key)) throw std::invalid_argument(std::string(key)+" requires bar mode");
        if (!o.deck.empty() && (o.has("--delta") || o.has("--ramp")))
            throw std::invalid_argument("Plate motion is defined by the input deck");
    } else if (o.mesh == "custom") {
        if (!g.nx || !g.ny || !g.nz)
            throw std::invalid_argument("--mesh custom requires --nx, --ny and --nz");
    } else {
        if (g.nx || g.ny || g.nz)
            throw std::invalid_argument("Use --mesh custom to specify dimensions");
        g.nx = g.nz = o.mesh == "s" ? 10 : 50;
        g.ny = 5 * g.nx;
    }
    if (o.output.plot_dt && o.output.plot_every)
        throw std::invalid_argument("Choose --plot-dt or --plot-every");
    if ((o.output.plot_dt || o.output.plot_every) && o.output.pvd.empty() && o.output.d3plot.empty())
        throw std::invalid_argument("Plot intervals require --pvd or --d3plot");
    if ((o.has("--d3plot-prec") || o.has("--d3plot-max-mb")) && o.output.d3plot.empty())
        throw std::invalid_argument("d3plot precision and volume size require --d3plot");
    if (o.output.db_dt && !o.output.databases())
        throw std::invalid_argument("--db-dt requires --db-dir, --binout or --lsdyna-ascii-dir");
    if (!o.output.restart_dir.empty() && (o.deck.empty() || deck_format(o.deck)!="lsdyna"))
        throw std::invalid_argument("--save-restart-deck requires an LS-DYNA --deck");
    if (o.post_modal && o.json.empty()) o.json=o.eigout.empty() ? "eigout.json" : o.eigout+".json";
    o.output.checkpoint=o.save_ckpt;
    o.output.dynain=o.save_dynain;
    // sw3 can copy and rewrite only keyword decks. Other inputs export
    // a standalone dynain snapshot, like the built-in structural models.
    if (deck_format(o.deck)=="lsdyna") o.output.deck_path=o.deck;
    o.output.vtu=o.vtu;
    if (o.has("--sample-every")) o.output.sample_every=c.sample_every;
    if (same_path(o.csv, o.json))
        throw std::invalid_argument("--csv and --json require different paths");
    const std::string* paths[] = {&o.csv,&o.json,&o.load_ckpt,&o.save_ckpt,&o.load_dynain,&o.save_dynain};
    for (auto path : paths)
        if (same_path(o.vtk,*path) || same_path(o.deck,*path))
            throw std::invalid_argument("Deck and VTK paths must differ from other file paths");
    if (same_path(o.deck,o.vtk)) throw std::invalid_argument("Cannot overwrite the input deck");
    for (const auto& path : {o.load_ckpt, o.save_ckpt})
        if (same_path(path, o.csv) || same_path(path, o.json))
            throw std::invalid_argument("Checkpoint paths must differ from CSV and JSON paths");
    for (const auto& path : {o.load_dynain, o.save_dynain}) {
        if (path.empty()) continue;
        if (!o.load_dynain.empty() && c.material!=MaterialModel::KCConcrete)
            throw std::invalid_argument("--load-dynain requires --material kc");
        if (same_path(path, o.csv) || same_path(path, o.json) ||
            same_path(path, o.load_ckpt) || same_path(path, o.save_ckpt))
            throw std::invalid_argument("dynain paths must differ from CSV, JSON and checkpoint paths");
    }
    if (!o.has("--sample-every") && !o.csv.empty()) c.sample_every = 100;
    if (!o.structural()) c.validate();
    select_backend(o);
    return o;
}

void configure_implicit(const Options& o,ImplicitConfig& c) {
    if (o.has("--arc-length")) {
        if (!c.arc_length()) c.nsolvr=9;
        c.enabled=true;
        c.imflag=1;
        c.iform=2;
        c.arclen=o.arclen;
    }
    if (o.has("--max-load-factor")) {
        if (!c.arc_length()) throw std::invalid_argument("--max-load-factor requires arc length");
        c.arcalf=o.max_load_factor;
    }
    auto& sp=c.spectral;
    if (!o.spectrum_file.empty()) read_spectrum_csv(o.spectrum_file,sp);
    if (o.has("--spectrum-dir")) sp.direction=o.spectral.direction;
    if (o.has("--cqc-damping")) sp.cqc_damping=o.spectral.cqc_damping;
    if (o.has("--spectrum-out")) sp.spectrum_out=o.spectral.spectrum_out;
    if (!sp.spectrum.empty()) sp.spectrum_vtu=o.vtu;
    else if (o.has("--spectrum-out") || o.has("--cqc-damping"))
        throw std::invalid_argument("A response spectrum is required");
    if (!o.frf_range.empty()) {
        sp.frf_damping=o.spectral.frf_damping;
        sp.frf_method=o.spectral.frf_method;
        sp.frf_out=o.spectral.frf_out;
        parse_frf_range(o.frf_range,sp);
    } else if (o.has("--frf-method") || o.has("--frf-out") || o.has("--frf-damping"))
        throw std::invalid_argument("FRF options require --frf");
    if (sp.active()) {
        if (c.arc_length() || c.buckling_modes || c.imflag<0 || c.imflag==2 || c.imass)
            throw std::invalid_argument("Incompatible spectral analysis procedure");
        c.enabled=true;
        c.imflag=1;
        if (!c.neig) c.neig=12;
        sp.validate();
    } else if (o.has("--spectrum-dir"))
        throw std::invalid_argument("--spectrum-dir requires a response spectrum or --frf");
    c.solver=o.implicit_solver;
    c.post_modal=o.post_modal;
    if (c.post_modal && (c.neig || c.buckling_modes))
        throw std::invalid_argument("--post-modal requires a time-domain run");
    if (c.neig || c.buckling_modes || c.post_modal) {
        c.eigout=o.eigout.empty() ? "eigout" : o.eigout;
        c.d3eigv=o.d3eigv.empty() ? "d3eigv" : o.d3eigv;
    } else if (!o.eigout.empty() || !o.d3eigv.empty()) {
        throw std::invalid_argument("--eigout and --d3eigv require modal, buckling or --post-modal analysis");
    }
    c.validate();
}

// Check all derived outputs too. In particular a springback include must
// never be truncated by the default "dynain" name during a subsequent run.
void check_outputs(const Options& o,const std::string& dynain,const ImplicitConfig& c,
                   const std::vector<std::string>& input={}) {
    namespace fs=std::filesystem;
    const auto& out=o.output;
    std::vector<std::string> paths{o.csv,o.json,o.vtk,o.vtu,out.pvd,o.save_ckpt,dynain,out.d3plot,
                                  out.binout,out.control_file,c.eigout,c.d3eigv};
    if (!c.spectral.spectrum.empty()) paths.push_back(c.spectral.spectrum_out);
    if (c.spectral.frf()) paths.push_back(c.spectral.frf_out);
    if (!c.eigout.empty()) paths.push_back(c.eigout+".csv");
    if (out.ipc_jsonl!="-") paths.push_back(out.ipc_jsonl);
    const char* const tables[]={"glstat","matsum","spcforc","rcforc","rbdout","nodout","secforc","elout"};
    for (const auto* name : tables) {
        if (!out.db_dir.empty()) paths.push_back((fs::path(out.db_dir)/(std::string(name)+".csv")).string());
        if (!out.lsdyna_ascii_dir.empty()) paths.push_back((fs::path(out.lsdyna_ascii_dir)/name).string());
    }
    if (!out.lsdyna_ascii_dir.empty()) paths.push_back((fs::path(out.lsdyna_ascii_dir)/"d3hsp").string());
    if (!out.db_dir.empty()) {
        paths.push_back((fs::path(out.db_dir)/"thout.csv").string());
        paths.push_back((fs::path(out.db_dir)/"poreout.csv").string());
    }
    if (!out.lsdyna_ascii_dir.empty()) paths.push_back((fs::path(out.lsdyna_ascii_dir)/"thout").string());
    fs::path restart=out.restart_dir;
    if (!out.control_file.empty()) {
        if (o.save_ckpt.empty()) paths.emplace_back("openexplicit_sw1.bin");
        if (o.vtu.empty() && out.pvd.empty() && out.d3plot.empty()) paths.emplace_back("openexplicit_sw2.vtu");
        if (!out.deck_path.empty() && restart.empty()) restart="openexplicit_sw3";
        if (out.deck_path.empty() && o.save_dynain.empty()) paths.emplace_back("openexplicit_sw3.dynain");
    }
    if (!restart.empty()) {
        const char* const files[]={"dynain","base_model.k","continue_in_lsdyna.k","velocities.k"};
        for (const auto* name : files) paths.push_back((restart/name).string());
    }
    const auto file=fs::path(o.output.pvd);
    const auto frames=file.parent_path()/(file.stem().string()+"_frames");
    const auto reserved=[&](const std::string& p) {
        if (p.empty()) return false;
        const auto target=fs::absolute(p);
        const auto name=target.filename().string();
        for (const auto* family : {&out.d3plot,&c.d3eigv}) {
            if (family->empty()) continue;
            const auto base=fs::absolute(*family);
            const auto stem=base.filename().string();
            if (name.size()>=stem.size()+2 && name.compare(0,stem.size(),stem)==0 &&
                name.find_first_not_of("0123456789",stem.size())==std::string::npos &&
                same_path(target.parent_path().string(),base.parent_path().string())) return true;
        }
        if (!restart.empty() && name.find("base_model_")==0 && target.extension()==".k" &&
            same_path(target.parent_path().string(),restart.string())) return true;
        return !out.pvd.empty() && name.find("frame_")==0 && target.extension()==".vtu" &&
               same_path(fs::absolute(target).parent_path().string(),frames.string());
    };
    if (reserved(o.load_ckpt) || reserved(o.load_dynain))
        throw std::invalid_argument("Restart input overlaps generated output");
    for (const auto& src : input)
        if (reserved(src)) throw std::invalid_argument("Deck overlaps generated output: "+src);
    for (std::size_t i=0; i<paths.size(); ++i) {
        const auto& p=paths[i];
        if (p.empty()) continue;
        if (reserved(p) || (p!=o.save_ckpt && same_path(p,o.load_ckpt)) ||
            (p!=dynain && same_path(p,o.load_dynain)))
            throw std::invalid_argument("Conflicting output path: "+p);
        for (const auto& src : input) if (same_path(src,p))
            throw std::invalid_argument("Cannot overwrite input deck or include: "+p);
        for (std::size_t j=0; j<i; ++j) if (same_path(p,paths[j]))
            throw std::invalid_argument("Output paths must differ: "+p);
    }
}

struct BarResult {
    Result history;
    ImplicitConfig implicit;
    std::vector<EigenMode> modes;
    std::vector<double> intact;
};

template <class Real>
BarResult run(const Options& o) {
    StructuralModel<Real> bar;
    configure_implicit(o,bar.implicit);
    check_outputs(o,o.save_dynain,bar.implicit);
    bar.cfg=o.config;
    bar.solid=make_bar<Real>(o.grid);
    const auto& mesh=bar.solid;
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    Checkpoint<Real> initial, final;
    if (!o.load_ckpt.empty()) {
        initial = load_checkpoint(o.load_ckpt, mesh, o.config);
        if (initial.step.finished(o.config))
            throw std::invalid_argument("Restart requires a later --steps or --tend target");
    }
    if (!o.load_dynain.empty()) apply_dynain_solid_state(initial,mesh,o.config,o.load_dynain);
    BarWriter<Real> writer(bar,o.output);
    auto solve = solve_cpu_stream<Real>;
#ifdef FHY_DYNAMIC_CUDA_PLUGIN
    if (o.uses_cuda()) solve = solve_plugin_bar<Real>;
#elif defined(FHY_HAS_CUDA)
    if (o.uses_cuda()) solve = solve_gpu_stream<Real>;
#endif
#ifdef FHY_HAS_METAL
    if constexpr (std::is_same_v<Real,float>)
        if (o.backend=="metal") solve = solve_metal_bar_fp32;
#endif
    const bool load = !o.load_ckpt.empty() || !o.load_dynain.empty();
    const bool save = !o.save_ckpt.empty() || !o.save_dynain.empty() || !o.vtk.empty() || !o.vtu.empty() ||
                      o.post_modal;
    auto result = solve(mesh, o.config, load ? &initial : nullptr, save ? &final : nullptr,
                        (writer.schedule.enabled || writer.control) ? &writer : nullptr);
    if (!o.vtu.empty()) write_vtu(o.vtu,mesh,o.config,final);
    if (!o.save_ckpt.empty()) save_checkpoint(o.save_ckpt, final);
    if (!o.save_dynain.empty()) {
        if (o.config.material==MaterialModel::KCConcrete)
            write_dynain_solid_state(o.save_dynain,final,mesh,o.config,true);
        else write_structural_dynain(o.save_dynain,bar,bar_snapshot(mesh,final,0));
    }
    if (!o.vtk.empty()) write_vtk_unstructured(o.vtk,mesh,o.config,final);
    writer.close();
    StructuralResult<Real> modal;
    if (o.post_modal) {
        // The bar kernel prescribes the top Y motion. Its incremental
        // displacement is homogeneous in both tangent eigenproblems.
        for (const auto mask : mesh.bc) {
            unsigned char fixed=0;
            if (mask&LockX) fixed|=FixX;
            if (mask&LockZ) fixed|=FixZ;
            if (mask&(Bottom|Top)) fixed|=FixY;
            bar.solid_bc.push_back(fixed);
        }
        modal.state=bar_snapshot(mesh,final,0.);
        post_modal(bar,modal);
    }
    result.wall_seconds = std::chrono::duration<double>(Clock::now() - start).count();
    return {std::move(result),std::move(bar.implicit),std::move(modal.modes),std::move(modal.intact_frequencies)};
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

std::string json_string(const std::string& s);

void modal_json(std::ostream& out,const ImplicitConfig& cfg,const std::vector<EigenMode>& modes,
                const std::vector<double>& intact) {
    if (modes.empty()) return;
    out << ",\n  \"eigen_solver\": \"block_shift_invert_lanczos\""
        << ",\n  \"mode_count\": " << modes.size()
        << ",\n  \"eigout\": " << json_string(cfg.eigout)
        << ",\n  \"d3eigv\": " << json_string(cfg.d3eigv);
    const auto series=[&](const char* key,const auto& entries,auto extract) {
        out << ",\n  \"" << key << "\": [";
        for (std::size_t i=0; i<entries.size(); ++i) {
            const double value=extract(entries[i]);
            if (!std::isfinite(value)) throw std::runtime_error("Nonfinite eigenvalue result");
            out << (i ? ", " : "") << value;
        }
        out << ']';
    };
    const auto value=[](const EigenMode& mode) { return mode.eigenvalue; };
    const auto hz=[](const EigenMode& mode) { return mode.frequency; };
    if (cfg.buckling_modes) series("buckling_factors",modes,value);
    else if (cfg.post_modal) {
        series("intact_frequencies_hz",intact,[](double frequency) { return frequency; });
        series("damaged_frequencies_hz",modes,hz);
    } else {
        series("eigenvalues",modes,value);
        series("frequencies_hz",modes,hz);
    }
}

void print_modes(const ImplicitConfig& cfg,const std::vector<EigenMode>& modes) {
    if (modes.empty()) return;
    std::cout << (cfg.buckling_modes ? "Buckling load factors:" : "Frequencies (Hz):");
    for (const auto& mode : modes)
        std::cout << ' ' << (cfg.buckling_modes ? mode.eigenvalue : mode.frequency);
    std::cout << '\n';
}

void report(const Options& o, const BarResult& run_result) {
    const auto& r=run_result.history;
    if (r.samples.empty())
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
    const auto material = c.material == MaterialModel::Elastic ? "elastic" :
                          c.material == MaterialModel::J2Plastic ? "j2" : "kc";
    const auto profile = c.profile == LoadProfile::Monotonic ? "monotonic" : "cyclic";
    const auto zones = static_cast<long long>(g.nx) * g.ny * g.nz;
    const double ns = r.executed_steps>0 ? r.loop_seconds*1e9 / (double(zones)*r.executed_steps) : 0;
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

    print_modes(run_result.implicit,run_result.modes);
    if (!o.csv.empty()) write_csv(o.csv, r);
    if (o.json.empty()) return;
    auto out = output_file(o.json);
    out << "{\n  \"mesh\": \"" << o.mesh << "\", \"nx\": " << g.nx << ", \"ny\": " << g.ny
        << ", \"nz\": " << g.nz << ", \"zones\": " << zones
        << ",\n  \"threads\": " << ThreadPool::resolve(c.threads)
        << ",\n  \"backend\": \"" << o.backend << "\", \"prec\": \"" << o.precision
        << "\", \"assembly\": \"" << assembly << "\",\n  \"y_offset_m\": " << g.y_offset
        << ",\n  \"material\": \"" << material << "\", \"profile\": \"" << profile << '"';
    if (c.material == MaterialModel::KCConcrete) {
        out << ", \"fc_pa\": " << c.kc.fc << ", \"ft_pa\": " << c.kc.ft
            << ",\n  \"voleps\": " << c.voleps << ", \"mxeps\": " << c.mxeps
            << ", \"enable_erosion\": " << (c.enable_erosion ? "true" : "false");
    } else {
        out << ", \"sigy_pa\": " << c.sigy << ", \"etan_pa\": " << c.etan << ", \"beta\": " << c.beta;
    }
    out << ",\n  \"delta_m\": " << c.delta << ", \"ramp_s\": " << c.ramp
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
    modal_json(out,run_result.implicit,run_result.modes,run_result.intact);
    out << ",\n  \"loop_seconds\": " << r.loop_seconds << ", \"wall_seconds\": " << r.wall_seconds
        << ",\n  \"ns_per_zone_cycle\": " << ns << ", \"device_bytes\": " << r.device_bytes << "\n}\n";
    out.close();
}

std::string json_string(const std::string& s) {
    std::string out = "\"";
    for (unsigned char c : s) {
        if (c<32) {
            constexpr char hex[] = "0123456789abcdef";
            out += "\\u00";
            out += hex[c/16];
            out += hex[c%16];
        } else {
            if (c=='"' || c=='\\') out += '\\';
            out += char(c);
        }
    }
    return out+'"';
}

void report_hardware(bool json) {
    const auto h = hardware_info();
    const auto& cuda = cuda_backend();
    if (!json) {
        std::cout << h.os << ' ' << h.arch << " | " << h.cpu_cores << " logical CPUs | RAM "
                  << h.ram_available_mb << " / " << h.ram_total_mb << " MiB available\n"
                  << "CUDA driver: " << (cuda.driver_available ? "found" : "unavailable")
                  << ", plugin: " << (cuda.plugin_loaded ? "loaded" : "not loaded")
                  << ", CUDA backend: " << (cuda.available() ? "ready" : "unavailable") << '\n';
        for (const auto& gpu : cuda.devices)
            std::cout << '[' << gpu.index << "] " << gpu.name << " | VRAM " << gpu.vram_free_mb
                      << " / " << gpu.vram_total_mb << " MiB free | SM " << gpu.compute_major
                      << '.' << gpu.compute_minor << '\n';
#ifdef FHY_HAS_METAL
        std::cout << "Metal backend: " << (h.metal_available ? "ready" : "unavailable") << '\n';
        for (const auto& gpu : h.metal_gpus)
            std::cout << '[' << gpu.index << "] " << gpu.name << " | Metal FP32 | "
                      << gpu.recommended_working_set_mb << " MiB recommended working set"
                      << (gpu.unified_memory ? " (unified)" : "") << " | "
                      << gpu.max_threads_per_group << " threads/group\n";
#endif
        return;
    }
    std::cout << "{\"cpu_cores\":" << h.cpu_cores << ",\"ram_total_mb\":" << h.ram_total_mb
              << ",\"ram_available_mb\":" << h.ram_available_mb << ",\"os\":" << json_string(h.os)
              << ",\"arch\":" << json_string(h.arch) << std::boolalpha
              << ",\"cuda_driver_available\":" << cuda.driver_available
              << ",\"cuda_plugin_loaded\":" << cuda.plugin_loaded
              << ",\"cuda_available\":" << cuda.available()
              << ",\"metal_available\":" << h.metal_available << ",\"gpus\":[";
    bool first = true;
    for (const auto& gpu : cuda.devices) {
        std::cout << (first ? "" : ",") << "{\"index\":" << gpu.index << ",\"name\":" << json_string(gpu.name)
                  << ",\"backend\":\"cuda\",\"vram_total_mb\":" << gpu.vram_total_mb
                  << ",\"vram_free_mb\":" << gpu.vram_free_mb
                  << ",\"compute_cap\":\"" << gpu.compute_major << '.' << gpu.compute_minor << "\"}";
        first = false;
    }
    // A shared working-set recommendation is not an allocation of dedicated
    // VRAM. Leave CUDA-specific free VRAM and compute capability absent.
    std::string metal;
#ifdef FHY_HAS_METAL
    std::ostringstream list;
    for (std::size_t i=0; i<h.metal_gpus.size(); ++i) {
        const auto& gpu = h.metal_gpus[i];
        if (i) list << ',';
        list << "{\"index\":" << gpu.index << ",\"name\":" << json_string(gpu.name)
             << ",\"backend\":\"metal\",\"vram_total_mb\":" << gpu.recommended_working_set_mb
             << ",\"unified_memory\":" << std::boolalpha << gpu.unified_memory
             << ",\"max_threads_per_group\":" << gpu.max_threads_per_group << '}';
    }
    metal = list.str();
#endif
    if (!first && !metal.empty()) std::cout << ',';
    std::cout << metal << "],\"metal_gpus\":[" << metal << "]}\n";
}

void peek_lines(std::string path) {
    // Parse numeric suffixes from the right, preserving Windows drive letters.
    const auto take_number = [&path](std::size_t& n) {
        const auto pos = path.rfind(':');
        if (pos == std::string::npos) return false;
        const auto end = path.data() + path.size();
        const auto parsed = std::from_chars(path.data() + pos + 1, end, n);
        if (parsed.ec != std::errc{} || parsed.ptr != end) return false;
        path.resize(pos);
        return true;
    };
    std::size_t last = 0, line = 0, radius = 3;
    if (!take_number(last)) throw std::invalid_argument("Expected FILE:LINE[:RADIUS]");
    if (take_number(line)) radius = last;
    else line = last;
    if (path.empty() || !line || radius > std::numeric_limits<std::size_t>::max() - line)
        throw std::invalid_argument("Invalid file, line or radius");
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Cannot open " + path);
    const auto start = line > radius ? line - radius : 1;
    std::ostringstream result;
    result << "{\"file\":" << json_string(path) << ",\"line\":" << line
           << ",\"start_line\":" << start << ",\"lines\":[";
    std::string raw;
    std::size_t n = 0;
    while (n < line + radius && std::getline(input, raw)) {
        if (++n < start) continue;
        if (!raw.empty() && raw.back() == '\r') raw.pop_back();
        result << (n == start ? "" : ",") << "{\"num\":" << n << ",\"text\":" << json_string(raw)
               << ",\"highlight\":" << (n == line ? "true" : "false") << '}';
    }
    if (n < line || input.bad()) throw std::runtime_error("Cannot read requested line in " + path);
    std::cout << result.str() << "]}\n";
}

int report_deck(const Options& o,const DeckCheckReport& report) {
    const auto& supported = report.supported;
    const auto& ignored = report.compat_ignored;
    const auto& blockers = report.unsupported_blockers;
    if (!o.json_stdout) {
        std::cout << o.check_deck << (blockers.empty() ? "  OK\n" : "  BLOCKED\n")
                  << "| Raw nodes | Solids | Beams | Shells | Discretes | Masses | Parts | Curves | Blockers |\n"
                  << "|----------:|-------:|------:|-------:|----------:|-------:|------:|-------:|---------:|\n"
                  << "| " << report.raw_node_count << " | " << report.raw_solid_count
                  << " | " << report.raw_beam_count << " | " << report.raw_shell_count
                  << " | " << report.raw_discrete_count << " | " << report.raw_mass_count << " | " << report.part_count
                  << " | " << report.curve_count << " | " << blockers.size() << " |\n"
                  << "| Support | Keyword | Count or location |\n|:---|:---|:---|\n";
        for (const auto& k : supported)
            std::cout << "| Supported | " << k.first << " | " << k.second << " |\n";
        for (const auto& k : ignored)
            std::cout << "| CompatIgnored | " << k.first << " | " << k.second << " |\n";
        for (const auto& k : blockers)
            std::cout << "| UnsupportedBlocker | " << k.keyword << ' ' << k.reason
                      << " | " << k.file << ':' << k.line << " |\n";
    }
    if (!o.json.empty() || o.json_stdout) {
        std::ofstream file;
        if (!o.json_stdout) {
            file = output_file(o.json);
        }
        std::ostream& out = o.json_stdout ? std::cout : file;
        const auto memory = estimate_memory(report);
        out << "{\n  \"deck\": " << json_string(o.check_deck)
            << ",\n  \"deck_format\": " << json_string(report.deck_format)
            << ",\n  \"raw_node_count\": " << report.raw_node_count
            << ",\n  \"raw_element_count\": " << report.raw_element_count
            << ",\n  \"raw_solid_count\": " << report.raw_solid_count
            << ",\n  \"raw_beam_count\": " << report.raw_beam_count
            << ",\n  \"raw_shell_count\": " << report.raw_shell_count
            << ",\n  \"raw_discrete_count\": " << report.raw_discrete_count
            << ",\n  \"raw_mass_count\": " << report.raw_mass_count
            << ",\n  \"part_count\": " << report.part_count
            << ",\n  \"curve_count\": " << report.curve_count
            << ",\n  \"counts\": {\"nodes\": " << report.raw_node_count
            << ", \"elements\": " << report.raw_element_count << ", \"solids\": " << report.raw_solid_count
            << ", \"beams\": " << report.raw_beam_count << ", \"shells\": " << report.raw_shell_count
            << ", \"discretes\": " << report.raw_discrete_count << ", \"masses\": " << report.raw_mass_count
            << ", \"parts\": " << report.part_count << ", \"curves\": " << report.curve_count << '}'
            << ",\n  \"estimated_cpu_ram_mb\": " << memory.cpu_ram_mb
            << ",\n  \"estimated_gpu_vram_fp32_mb\": " << memory.gpu_vram_fp32_mb
            << ",\n  \"estimated_gpu_vram_fp64_mb\": " << memory.gpu_vram_fp64_mb;
        const auto counts = [&](const char* label, const auto& group) {
            out << ",\n  \"" << label << "\": {";
            bool first = true;
            for (const auto& k : group) {
                out << (first ? "" : ", ") << json_string(k.first) << ": " << k.second;
                first = false;
            }
            out << '}';
        };
        counts("supported",supported);
        counts("compat_ignored",ignored);
        out << ",\n  \"unsupported_blockers\": [";
        for (std::size_t i=0; i<blockers.size(); ++i) {
            const auto& k = blockers[i];
            out << (i ? "," : "") << "\n    {\"keyword\": " << json_string(k.keyword)
                << ", \"file\": " << json_string(k.file) << ", \"line\": " << k.line
                << ", \"reason\": " << json_string(k.reason) << '}';
        }
        out << "]\n}\n";
        if (file.is_open()) file.close();
    }
    return blockers.empty() ? 0 : 2;
}

void quality_json(std::ostream& out,const Options& o,const MeshQuality& q) {
    out << std::setprecision(std::numeric_limits<double>::max_digits10)
        << "{\n  \"deck\": " << json_string(o.check_deck)
        << ",\n  \"deck_format\": " << json_string(deck_format(o.check_deck))
        << ",\n  \"wave_speed_source\": \"" << q.wave_speed_source << "\""
        << ",\n  \"total_elements\": " << q.total_elements
        << ",\n  \"inverted_count\": " << q.inverted_count
        << ",\n  \"poor_jacobian_count\": " << q.poor_jacobian_count
        << ",\n  \"high_aspect_count\": " << q.high_aspect_count
        << ",\n  \"min_dt_s\": " << q.min_dt_s
        << ",\n  \"p05_dt_s\": " << q.p05_dt_s
        << ",\n  \"median_dt_s\": " << q.median_dt_s
        << ",\n  \"p95_dt_s\": " << q.p95_dt_s
        << ",\n  \"max_dt_s\": " << q.max_dt_s
        << ",\n  \"cfl_ratio_median_to_min\": " << q.cfl_ratio_median_to_min
        << ",\n  \"dt2ms_recommendations\": [";
    bool first=true;
    for (const auto& r:q.dt2ms_recommendations) {
        out << (first ? "" : ",") << "\n    {\"mass_budget_pct\": " << r.mass_budget_pct
            << ", \"recommended_dt2ms_s\": " << r.recommended_dt2ms_s
            << ", \"dt_target_s\": " << r.dt_target_s
            << ", \"predicted_speedup\": " << r.predicted_speedup
            << ", \"scaled_element_count\": " << r.scaled_element_count
            << ", \"actual_added_mass_pct\": " << r.actual_added_mass_pct << '}';
        first=false;
    }
    const auto rows=[&](const char* label,const std::vector<ElementQuality>& list,bool ranked) {
        out << "],\n  \"" << label << "\": [";
        for (std::size_t i=0;i<list.size();++i) {
            const auto& e=list[i];
            out << (i ? "," : "") << "\n    {\"eid\": " << e.eid << ", \"part_id\": " << e.part_id
                << ", \"kind\": \"" << e.kind << "\", \"min_jacobian\": " << e.min_jacobian
                << ", \"centroid\": [" << e.centroid.x << ", " << e.centroid.y << ", " << e.centroid.z << ']';
            if (ranked) out << ", \"rank\": " << i+1 << ", \"dt_cfl_s\": " << e.dt_cfl_s
                << ", \"char_length_m\": " << e.char_length_m << ", \"wave_speed_m_s\": " << e.wave_speed_m_s
                << ", \"aspect_ratio\": " << e.aspect_ratio
                << ", \"slowdown_vs_median\": " << q.median_dt_s/e.dt_cfl_s;
            out << '}';
        }
    };
    rows("top_cfl_bottlenecks",q.top_cfl_bottlenecks,true);
    rows("inverted_elements",q.inverted_elements,false);
    out << "]\n}\n";
}

int inspect_deck(const Options& o) {
    const auto report=check_deck(o.check_deck,o.gmsh_config);
    for (const auto& path:report.files)
        if (same_path(o.json,path) || same_path(o.initial_vtu,path))
            throw std::invalid_argument("Cannot overwrite input deck, include or configuration: "+path);
    if (!o.has("--mesh-quality") || !report.unsupported_blockers.empty()) return report_deck(o,report);
    const auto m=load_deck<double>(o.check_deck,nullptr,o.gmsh_config,DeckPurpose::Inspect);
    const auto q=inspect_mesh_quality(m);
    if (!o.initial_vtu.empty()) write_initial_vtu(o.initial_vtu,m,q);
    // After creation equivalent() also recognizes case aliases of new files.
    if (same_path(o.initial_vtu,o.json))
        throw std::invalid_argument("Initial VTU and JSON paths must differ");
    if (o.json_stdout) {
        quality_json(std::cout,o,q);
        return 0;
    }
    if (!o.json.empty()) {
        auto out=output_file(o.json);
        quality_json(out,o,q);
        out.close();
    }
    std::cout << o.check_deck << "  " << report.deck_format << "  " << q.total_elements
              << " deformable elements, wave speed from " << q.wave_speed_source << '\n'
              << "Inverted: " << q.inverted_count << "  Jacobian < 0.2: " << q.poor_jacobian_count
              << "  Aspect > 10: " << q.high_aspect_count << '\n';
    for (const auto& e:q.inverted_elements)
        std::cout << "  Inverted EID " << e.eid << " (" << e.kind << "), Jacobian " << e.min_jacobian << '\n';
    if (q.top_cfl_bottlenecks.empty()) {
        std::cout << "No positive wave CFL intervals. DT2MS estimates unavailable.\n";
        return 0;
    }
    std::cout << "CFL seconds (min / p05 / median / p95 / max): " << q.min_dt_s << " / " << q.p05_dt_s
              << " / " << q.median_dt_s << " / " << q.p95_dt_s << " / " << q.max_dt_s
              << "  median/min " << q.cfl_ratio_median_to_min << "x\n";
    for (const auto& r:q.dt2ms_recommendations)
        std::cout << r.mass_budget_pct << "% budget: DT2MS " << r.recommended_dt2ms_s << " s, "
                  << r.predicted_speedup << "x, " << r.scaled_element_count << " scaled, +"
                  << r.actual_added_mass_pct << "% mass\n";
    std::cout << "Top CFL bottlenecks\nRank  EID  PID  Kind  dt(s)  Jacobian  Aspect  Slowdown\n";
    int rank=0;
    for (const auto& e:q.top_cfl_bottlenecks)
        std::cout << ++rank << "  " << e.eid << "  " << e.part_id << "  " << e.kind << "  " << e.dt_cfl_s
                  << "  " << e.min_jacobian << "  " << e.aspect_ratio << "  " << q.median_dt_s/e.dt_cfl_s << "x\n";
    return 0;
}

template<class T, class Emit>
void structural_fields(const StructuralSample<T>& s, Emit emit) {
    const auto& p = s.plate;
    const auto cut = s.sections.empty() ? SectionForce{} : s.sections[s.sections.size()/2];
    emit("steps",s.step);
    emit("time_s",s.time);
    emit("dt_s",s.dt);
    emit("plate_uy_m",p.uy);
    emit("plate_vy_m_s",p.vy);
    emit("plate_rz_rad",p.theta_z);
    emit("plate_omega_z_rad_s",p.omega_z);
    emit("plate_fn_n",p.normal_force);
    emit("plate_fx_n",p.force.x);
    emit("plate_mz_nm",p.moment_z);
    emit("mid_concrete_n",cut.concrete_axial_force);
    emit("mid_rebar_n",cut.rebar_axial_force);
    emit("applied_fx",s.applied_force.x);
    emit("applied_fy",s.applied_force.y);
    emit("applied_fz",s.applied_force.z);
    emit("probe_ux_m",s.beam_u.x); emit("probe_uy_m",s.beam_u.y); emit("probe_uz_m",s.beam_u.z);
    emit("probe_fx_n",s.beam_force.x); emit("probe_fy_n",s.beam_force.y); emit("probe_fz_n",s.beam_force.z);
    for (std::size_t i=0; i<s.contact_resultants.size(); ++i) {
        const auto prefix="contact_"+std::to_string(i+1);
        const auto f=s.contact_resultants[i];
        emit((prefix+"_fx_n").c_str(),f.x);
        emit((prefix+"_fy_n").c_str(),f.y);
        emit((prefix+"_fz_n").c_str(),f.z);
    }
}

template<class T>
void report_structural(const Options& o, const StructuralModel<T>& m, const StructuralResult<T>& r,
                       const DeckInfo& info, double parse_s, double wall_s, double executed) {
    if (r.samples.empty()) throw std::runtime_error("No completed steps to report");
    const auto& c = m.cfg;
    const auto& s = r.samples.back();
    const auto& p = s.plate;
    const auto mid = s.sections.empty() ? SectionForce{} : s.sections[s.sections.size()/2];
    const auto& a = r.state;
    const auto eroded = std::count(a.solid_alive.begin(),a.solid_alive.end(),0);
    const auto failed = std::count(a.beam_alive.begin(),a.beam_alive.end(),0);
    const auto assembly = c.assembly==AssemblyMode::Gather ? "gather" : "atomic";
    const auto material = !m.solid.element_count() ? "per-element" :
                          m.solid_materials.size()>1 ? "mixed" :
                          c.material==MaterialModel::KCConcrete ? "kc" :
                          c.material==MaterialModel::CSCM ? "cscm" :
                          c.material==MaterialModel::JohnsonCook ? "johnson_cook" :
                          c.material==MaterialModel::SoilFoam ? "soil_and_foam" :
                          c.material==MaterialModel::MohrCoulomb ? "mohr_coulomb" :
                          c.material==MaterialModel::DruckerPrager ? "drucker_prager" :
                          c.material==MaterialModel::GeologicCap ? "geologic_cap_model" :
                          c.material==MaterialModel::MooneyRivlin ? "mooney_rivlin_rubber" :
                          c.material==MaterialModel::Ogden ? "ogden_rubber" :
                          c.material==MaterialModel::CrushableFoam ? "crushable_foam" :
                          c.material==MaterialModel::LowDensityFoam ? "low_density_foam" :
                          c.material==MaterialModel::BrittleDamage ? "brittle_damage" :
                          !c.hardening.empty() ? "mat024" :
                          c.material==MaterialModel::J2Plastic ? "j2" : "elastic";
    const auto es = m.solid.element_count();
    const auto count = std::size_t(es)+m.beams.size()+m.shells.size()+m.discrete.size();
    const double ns = count && executed>0 ? r.loop_seconds*1e9 / (double(count)*executed) : 0;
    for (const auto& sample : r.samples)
        structural_fields(sample,[](const char* name, double value) {
            if (!std::isfinite(value)) throw std::runtime_error(std::string("Non-finite result for ")+name);
        });

    std::cout << std::setprecision(10) << o.backend << ' ' << o.precision << ' ' << assembly
              << " | " << (o.deck.empty()?o.rc_column:o.deck) << " | " << es << (es==1 ? " solid, " : " solids, ")
              << m.beams.size() << (m.beams.size()==1 ? " beam" : " beams");
    const auto items=[](std::size_t n,const char* singular,const char* plural) {
        if (n) std::cout << ", " << n << ' ' << (n==1 ? singular : plural);
    };
    items(m.shells.size(),"shell","shells");
    items(m.discrete.size(),"discrete element","discrete elements");
    items(m.point_masses.size(),"point mass","point masses");
    items(m.rigid_bodies.size(),"rigid body","rigid bodies");
    items(m.contacts.size(),"contact interface","contact interfaces");
    if (o.backend=="cpu") std::cout << " | " << ThreadPool::resolve(c.threads) << " threads";
    std::cout << "\n| steps | t (s) | plate_uy (mm) | plate_rz (rad) | plate_Fn (kN) | peak_Fn (kN) "
                 "| conc_mid (kN) | rebar_mid (kN) | eroded_solids | failed_beams | added_mass (kg) "
                 "| loop (s) | ns/elem-cycle | end-to-end (s) | device bytes |"
              << (o.deck.empty()?"":" parse (s) |") << '\n'
              << "|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"
              << (o.deck.empty()?"":"---:|") << "\n| " << s.step << " | " << s.time
              << " | " << p.uy*1e3 << " | " << p.theta_z << " | " << p.normal_force*1e-3
              << " | " << r.peak_normal_force*1e-3 << " | " << mid.concrete_axial_force*1e-3
              << " | " << mid.rebar_axial_force*1e-3 << " | " << eroded << " | " << failed
              << " | " << r.added_mass << " | " << r.loop_seconds << " | " << ns << " | " << wall_s
              << " | " << r.device_bytes << " |";
    if (!o.deck.empty()) std::cout << ' ' << parse_s << " |";
    std::cout << '\n';
    print_modes(m.implicit,r.modes);

    if (!m.contacts.empty()) {
        std::cout << "| interface | CID | Fx (N) | Fy (N) | Fz (N) | peak abs Fx | peak abs Fy | peak abs Fz |\n"
                     "|---:|---:|---:|---:|---:|---:|---:|---:|\n";
        for (std::size_t i=0; i<m.contacts.size(); ++i) {
            const auto f=s.contact_resultants[i], peak=r.peak_contact_force[i];
            std::cout << "| " << i+1 << " | " << m.contacts[i].id << " | " << f.x << " | " << f.y
                      << " | " << f.z << " | " << peak.x << " | " << peak.y << " | " << peak.z << " |\n";
        }
    }

    if (!o.csv.empty()) {
        auto out = output_file(o.csv);
        auto row = [&](const StructuralSample<T>& sample, bool header) {
            bool first = true;
            structural_fields(sample,[&](const char* name, double value) {
                if (!first) out << ',';
                if (header) out << name;
                else out << value;
                first = false;
            });
            out << '\n';
        };
        row(s,true);
        for (const auto& sample : r.samples) row(sample,false);
        out.close();
    }
    if (o.json.empty()) return;
    auto out = output_file(o.json);
    out << "{\n  \"backend\": " << json_string(o.backend);
    auto emit = [&](const char* name, const auto& value) {
        out << ",\n  \"" << name << "\": " << value;
    };
    out << std::boolalpha;
    emit("prec",json_string(o.precision));
    emit("assembly",json_string(assembly));
    emit("material",json_string(material));
    emit("threads",ThreadPool::resolve(c.threads));
    emit("requested_threads",c.threads);
    if (o.deck.empty()) {
        emit("rc_column",json_string(o.rc_column));
        emit("delta_m",c.delta);
        emit("ramp_s",c.ramp);
    } else {
        emit("deck",json_string(o.deck));
        emit("deck_format",json_string(deck_format(o.deck)));
        emit("title",json_string(info.title));
        emit("raw_node_count",info.raw_node_count);
        emit("rigid_solid_count",info.rigid_solid_count);
        emit("rigid_beam_count",info.rigid_beam_count);
        emit("imported_solid_stress_count",info.imported_solid_stress_count);
        emit("imported_beam_stress_count",info.imported_beam_stress_count);
        emit("imported_shell_stress_count",info.imported_shell_stress_count);
    }
    emit("solid_node_count",m.solid.node_count());
    emit("beam_node_count",m.beam_x.size());
    emit("deformable_solid_count",es);
    if (!a.node_temp.empty()) {
        const database_detail::ThermalHistory heat(m,a);
        emit("min_temperature_k",heat.temperature.low);
        emit("max_temperature_k",heat.temperature.high);
        emit("thermal_energy_j",heat.energy);
        emit("plastic_heat_j",heat.plastic_heat);
    }
    if (!a.node_pore_pressure.empty()) {
        const database_detail::PoreHistory water(m,a);
        emit("min_pore_pressure_pa",water.pressure.low);
        emit("max_pore_pressure_pa",water.pressure.high);
        if (water.ru.count) emit("max_ru",water.ru.high);
    }
    emit("ext_history_bytes",a.ext_history.size()*sizeof(T));
    if (!a.ext_history.empty()) {
        double temp=0, damage=0, epsp=0;
        for (int e=0;e<es;++e) {
            const auto& law=m.material(e);
            epsp=std::max(epsp,double(a.solid_state[e].epsp));
            if (!strength_slots(law.material) || finite_solid(law.material)) continue;
            const int n=std::max(1,solid_extra_ips(m.solid.form(e)));
            for (int k=0;k<n;++k) {
                const int ep=law.material==MaterialModel::SoilFoam || law.material==MaterialModel::GeologicCap ? 1 : 0;
                epsp=std::max(epsp,double(a.ext_value(e,k,ep)));
                if (law.material!=MaterialModel::JohnsonCook) continue;
                temp=std::max(temp,double(a.ext_value(e,k,2)));
                damage=std::max(damage,double(a.ext_value(e,k,1)));
            }
        }
        if (m.solid_materials.empty()) emit("eos_model",int(c.eos_model()));
        emit("max_solid_epsp",epsp);
        emit("max_solid_jc_damage",damage);
        emit("max_solid_jc_temperature",temp);
    }
    emit("beam_count",m.beams.size());
    emit("shell_count",m.shells.size()); emit("rigid_shell_count",info.rigid_shell_count);
    emit("discrete_count",m.discrete.size()); emit("mass_count",m.point_masses.size());
    emit("shared_node_count",m.shared_nodes.size());
    emit("eroded_shells",std::count(a.shell_alive.begin(),a.shell_alive.end(),0));
    emit("requested_steps",c.steps);
    emit("executed_steps",executed);
    if (o.has("--subcycle")) {
        const auto& sc=r.subcycling;
        std::ostringstream tiers;
        tiers<<"{";
        for (std::size_t j=0;j<sc.tier_counts.size();++j)
            tiers<<(j?",":"")<<'"'<<(1u<<j)<<"\":"<<sc.tier_counts[j];
        tiers<<"}";
        emit("subcycling_active",sc.enabled);
        emit("subcycle_tier_counts",tiers.str());
        emit("subcycle_eval_savings_pct",sc.eval_savings_pct);
        out<<",\n  \"subcycling\": {\"enabled\":"<<sc.enabled<<",\"max_ratio\":"<<sc.max_ratio
           <<",\"requested_ratio\":"<<c.subcycle_max_ratio<<",\"tier_counts\":"<<tiers.str()
           <<",\"evaluations\":"<<sc.evaluations<<",\"eval_savings_pct\":"<<sc.eval_savings_pct
           <<",\"diagnostic\":"<<json_string(sc.diagnostic)<<"}";
    }
    if (m.preload || m.implicit.enabled || m.implicit.post_modal || m.multiphysics.soln==1) {
        const auto& u=a.unified;
        const char* phase=m.multiphysics.soln==1 ? "thermal" : m.implicit.buckling_modes ? "buckling" : m.implicit.neig ? "modal" :
                          u.phase==UnifiedState::Phase::Static ? "implicit_static" :
                          u.phase==UnifiedState::Phase::Dynamic ? "implicit_dynamic" : "explicit";
        emit("imflag",m.preload && !m.implicit.enabled?5:m.implicit.imflag);
        if (m.preload) emit("preload_duration_s",m.preload->cfg.tend);
        emit("imass",m.implicit.imass);
        emit("implicit_steps",u.implicit_steps);
        emit("implicit_dt_s",u.implicit_dt);
        emit("load_factor",u.load_factor);
        if (m.implicit.arc_length()) {
            emit("peak_load_factor",u.peak_load_factor);
            emit("post_peak_steps",u.post_peak_steps);
            out<<",\n  \"load_factors\": [";
            for (std::size_t i=0;i<r.load_factors.size();++i) out<<(i?",":"")<<r.load_factors[i];
            out<<"],\n  \"arc_length\": {\"peak_load_factor\":"<<u.peak_load_factor
               <<",\"final_load_factor\":"<<u.load_factor<<",\"post_peak_steps\":"<<u.post_peak_steps
               <<",\"max_relative_residual\":"<<r.max_arc_residual<<"}";
        }
        emit("solver_phase",json_string(phase));
        emit("requested_implicit_solver",json_string(m.implicit.solver));
        if (!r.implicit_solver.empty()) emit("implicit_solver",json_string(r.implicit_solver));
        const auto energy=database_detail::Samples<T>(m).energy(a);
        emit("ie_j",energy.all.ie);
        emit("ke_j",energy.all.ke);
        modal_json(out,m.implicit,r.modes,r.intact_frequencies);
    }
    emit("tend_s",c.tend);
    emit("fixed_dt_s",c.dt);
    emit("tssfac",c.tssfac);
    emit("dt2ms_s",m.dt2ms);
    emit("sample_every",c.sample_every);
    emit("qm",c.qm); emit("q1",c.q1); emit("q2",c.q2);
    emit("damping",c.damping);
    emit("rayleigh_alpha",c.rayleigh_alpha);
    emit("rayleigh_beta",c.rayleigh_beta);
    emit("cbis",m.cbis); emit("ncoup",m.ncoup);
    emit("contact",m.contact || !m.contacts.empty());
    if (!m.contacts.empty()) {
        emit("contact_interfaces","[");
        for (std::size_t i=0; i<m.contacts.size(); ++i) {
            const auto& f=r.peak_contact_force[i];
            out << (i ? "," : "") << "{\"index\":" << i+1 << ",\"id\":" << m.contacts[i].id
                << ",\"peak_abs_n\":[" << f.x << ',' << f.y << ',' << f.z << "]"
                << ",\"hit_exposed_face\":" << (r.exposed_contacts[i]!=0) << "}";
        }
        out << ']';
    }
    if (m.contact) {
        auto point = [&](const char* name, Vec<T> x) {
            emit(name,"[");
            out << x.x << ',' << x.y << ',' << x.z << ']';
        };
        point("plate_center_m",m.plate.center);
        point("plate_half_m",m.plate.half);
        emit("plate_nx",m.plate.nx); emit("plate_nz",m.plate.nz);
        emit("plate_mass_kg",m.plate.mass); emit("plate_izz_kg_m2",m.plate.Izz);
        emit("free_rz",m.plate.free_rz);
        emit("mu",m.plate.mu); emit("vdc",m.plate.vdc); emit("sofscl",m.plate.sofscl);
    }
    if (c.material==MaterialModel::KCConcrete) {
        emit("fc_pa",c.kc.fc); emit("ft_pa",c.kc.ft);
        emit("rho_kg_m3",c.kc.rho); emit("poisson",c.kc.nu);
        emit("enable_erosion",c.enable_erosion);
        emit("voleps",c.voleps); emit("mxeps",c.mxeps);
    } else if (es) {
        emit("young_pa",c.young); emit("poisson",c.poisson); emit("rho_kg_m3",c.rho);
        if (c.material==MaterialModel::J2Plastic) {
            emit("sigy_pa",c.sigy); emit("etan_pa",c.etan); emit("beta",c.beta);
        }
    }
    auto curve = [&](const char* name, const TimeCurve& data) {
        emit(name,"[");
        for (std::size_t i=0; i<data.size(); ++i)
            out << (i?", ":"") << '[' << data[i].time << ',' << data[i].value << ']';
        out << ']';
    };
    curve("plate_uy",m.plate_uy); curve("plate_vy",m.plate_vy);
    curve("damping_global",m.damping_global);
    curve("load_body_x",m.load_body_x); curve("load_body_y",m.load_body_y); curve("load_body_z",m.load_body_z);
    emit("load_body_psid",m.load_body_psid);
    emit("rigid_bodies","[");
    for (std::size_t i=0; i<a.rigid_bodies.size(); ++i) {
        const auto& b = a.rigid_bodies[i];
        out << (i ? "," : "") << "{\"pid\":" << m.rigid_bodies[i].pid;
        const auto vector = [&](const char* name, Vec<double> v) {
            out << ",\"" << name << "\":[" << v.x << ',' << v.y << ',' << v.z << ']';
        };
        vector("u_cm_m",b.u_cm); vector("v_cm_m_s",b.v_cm); vector("omega_rad_s",b.omega);
        vector("force_n",b.force); vector("moment_nm",b.moment);
        out << ",\"q_wxyz\":[" << b.q[0] << ',' << b.q[1] << ',' << b.q[2] << ',' << b.q[3] << "]}";
    }
    out << ']';
    emit("section_y_m","[");
    for (std::size_t i=0; i<m.section_y.size(); ++i) out << (i?",":"") << m.section_y[i];
    out << ']';
    if (!m.section_y.empty()) emit("mid_section_y_m",m.section_y[m.section_y.size()/2]);
    structural_fields(s,emit);
    emit("peak_fn_n",r.peak_normal_force);
    emit("eroded_solids",eroded); emit("failed_beams",failed);
    emit("physical_mass_kg",r.physical_mass); emit("added_mass_kg",r.added_mass);
    emit("parse_seconds",parse_s); emit("loop_seconds",r.loop_seconds);
    emit("wall_seconds",wall_s); emit("ns_per_elem_cycle",ns); emit("device_bytes",r.device_bytes);
    out << "\n}\n";
    out.close();
}

template<class T>
void run_structural(Options o) {
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    auto elapsed = [&] { return std::chrono::duration<double>(Clock::now()-start).count(); };
    StructuralModel<T> m;
    DeckInfo info;
    double parse_s = 0;
    const auto& a = o.config;
    if (!o.deck.empty()) {
        m = load_deck<T>(o.deck,&info,o.gmsh_config);
        parse_s = elapsed();
    } else {
        RCColumnSpec spec;
        if (o.has("--delta")) spec.delta = a.delta;
        if (o.has("--ramp")) spec.ramp = a.ramp;
        const auto preset = o.rc_column=="intact" ? RCDamagePreset::Intact :
            o.rc_column=="pre_damaged" ? RCDamagePreset::PreDamaged : RCDamagePreset::Crater;
        m = make_rc_column<T>(preset,spec);
    }
    auto& c = m.cfg;
    if (o.has("--tend")) { c.tend = a.tend; c.steps = 0; }
    if (o.has("--steps")) c.steps = a.steps;
    if (o.has("--dt")) c.dt = a.dt;
    if (o.has("--tssfac")) c.tssfac = a.tssfac;
    if (o.has("--threads")) c.threads = a.threads;
    if (o.has("--assembly")) c.assembly = a.assembly;
    if (o.has("--subcycle")) c.subcycle_max_ratio=a.subcycle_max_ratio;
    if (o.has("--sample-every") || !o.csv.empty()) c.sample_every = a.sample_every;
    const auto apply_material_overrides = [&](SolverConfig& cfg) {
        if (o.has("--no-erosion")) cfg.enable_erosion = a.enable_erosion;
        if (o.has("--mxeps")) cfg.mxeps = a.mxeps;
        if (o.has("--voleps")) cfg.voleps = a.voleps;
        if (o.has("--qm")) cfg.qm = a.qm;
        if (o.has("--q1")) cfg.q1 = a.q1;
        if (o.has("--q2")) cfg.q2 = a.q2;
    };
    apply_material_overrides(c);
    for (auto& cfg : m.solid_materials) apply_material_overrides(cfg);
    if (o.has("--damping")) { m.damping_global.clear(); c.damping = a.damping; }
    if (o.has("--rayleigh-alpha")) { m.part_rayleigh_alpha.clear(); c.rayleigh_alpha=a.rayleigh_alpha; }
    if (o.has("--rayleigh-beta")) { m.part_rayleigh_beta.clear(); c.rayleigh_beta=a.rayleigh_beta; }
    c.validate();

    if (o.uses_cuda() && c.subcycle_max_ratio>1)
        if (const auto* reason=subcycle_incompatibility(m))
            throw std::invalid_argument(std::string("CUDA subcycling unavailable: ")+reason);
    if (m.preload && o.has("--arc-length") && !m.implicit.arc_length())
        throw std::invalid_argument("Cannot replace the second procedure with --arc-length");
    const bool frequency_step=m.implicit.neig>0;
    configure_implicit(o,m.implicit);
    if (m.implicit.spectral.active() &&
        (m.multiphysics.thermal() || m.multiphysics.pore || (m.preload && !frequency_step) ||
         o.has("--subcycle") || !o.load_ckpt.empty()))
        throw std::invalid_argument("Spectral analysis requires a mechanical modal model");
    if (!o.spectrum_file.empty()) info.input_files.push_back(o.spectrum_file);
#ifdef FHY_HAS_METAL
    if constexpr (std::is_same_v<T,float>) {
        if (o.backend=="metal") {
            std::string reason;
            if (!metal_supports_structural(m,&reason)) {
                fallback_to_cpu(o,reason);
                if (o.precision=="fp64") {
                    // Parse again at CPU precision rather than widening FP32 input.
                    m = {};
                    return run_structural<double>(std::move(o));
                }
                c.threads = o.config.threads;
            } else if (o.requested_backend=="metal" && !metal_gpu_available()) {
                throw std::runtime_error("No Apple Silicon Metal GPU is available");
            }
        }
    }
#endif
    const std::string dynain=m.springback && o.save_dynain.empty() ? "dynain" : o.save_dynain;
    check_outputs(o,dynain,m.implicit,info.input_files);
    StructuralState<T> initial;
    if (!o.load_ckpt.empty()) initial = load_structural_checkpoint(o.load_ckpt,m);
    StructuralWriter<T> writer(m,o.output);
    if (m.implicit.arc_length()) m.database.enabled=true;
    auto solve = solve_structural_cpu_stream<T>;
#ifdef FHY_DYNAMIC_CUDA_PLUGIN
    if (o.uses_cuda()) solve = solve_plugin_structural<T>;
#elif defined(FHY_HAS_CUDA)
    if (o.uses_cuda()) solve = solve_structural_gpu_stream<T>;
#endif
#ifdef FHY_HAS_METAL
    if constexpr (std::is_same_v<T,float>)
        if (o.backend=="metal") solve = solve_metal_structural_fp32;
#endif
    auto result = solve(m,o.load_ckpt.empty() ? nullptr : &initial,(writer.schedule.enabled || writer.control) ? &writer : nullptr);
    if (c.subcycle_max_ratio>1 && !result.subcycling.enabled) {
        const auto* reason=subcycle_incompatibility(m);
        if (reason && result.subcycling.diagnostic.empty()) result.subcycling.diagnostic=reason;
        std::cerr<<"Subcycling inactive, using single rate. "<<result.subcycling.diagnostic<<'\n';
    }
    if (!dynain.empty()) write_structural_dynain(dynain,m,result.state);
    if (!o.vtu.empty() && m.implicit.spectral.spectrum.empty()) write_vtu(o.vtu,m,result.state);
    if (!o.save_ckpt.empty()) save_structural_checkpoint(o.save_ckpt,result.state);
    if (!o.vtk.empty()) write_vtk_unstructured(o.vtk,m,result.state);
    if (!o.output.restart_dir.empty())
        write_structural_restart_package(o.output.restart_dir,o.deck,m,result.state);
    report_structural(o,m,result,info,parse_s,elapsed(),result.state.step.step-initial.step.step);
    writer.close();
}
} // namespace

int main(int argc, char** argv) {
    const std::string prog = (argc > 0 && argv[0] && *argv[0])
        ? std::filesystem::path(argv[0]).filename().string()
        : std::string("openexplicit");
    try {
        if (argc==2 && std::string(argv[1])=="--version") {
            std::cout<<"OpenExplicit 3.0.0\n";
            return 0;
        }
        if (argc == 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h")) {
            std::cout << "Usage: " << prog << usage_body;
            return 0;
        }
        if (argc == 3 && std::string(argv[1]) == "--peek-lines") {
            peek_lines(argv[2]);
            return 0;
        }
        const auto options = parse(argc, argv);
        if (options.has("--detect-hardware")) {
            report_hardware(options.json_stdout);
            return 0;
        }
        if (!options.check_deck.empty()) return inspect_deck(options);
        if (options.structural()) {
            if (options.precision=="fp32") run_structural<float>(options);
            else run_structural<double>(options);
        } else {
            const auto result = options.precision == "fp32" ? run<float>(options) : run<double>(options);
            report(options, result);
        }
        return 0;
    } catch (const fhy::UnsupportedAbaqusBlocker& error) {
        std::cerr << prog << ": " << error.what() << '\n';
        return 2;
    } catch (const std::exception& error) {
        std::cerr << prog << ": " << error.what() << '\n';
        return 1;
    }
}
