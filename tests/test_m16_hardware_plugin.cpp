#include "common/hardware_info.hpp"
#include "gpu/cuda_plugin_loader.hpp"
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#ifndef _WIN32
#include <sys/wait.h>
#endif

namespace {
namespace fs = std::filesystem;
void require(bool ok, const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}

std::string read(const std::string& path) {
    std::ifstream file(path);
    require(bool(file), "Missing " + path);
    return std::string(std::istreambuf_iterator<char>(file), {});
}

int command(std::string cmd) {
#ifdef _WIN32
    return std::system(("\"" + cmd + "\"").c_str());
#else
    const int rc = std::system(cmd.c_str());
    return rc >= 0 && WIFEXITED(rc) ? WEXITSTATUS(rc) : -1;
#endif
}

std::string run(const std::string& args, int expected = 0) {
    const int rc = command("\"" M16_CLI "\" " + args + " > stdout.txt 2> stderr.txt");
    require(rc == expected, args + " returned " + std::to_string(rc) + ": " + read("stderr.txt"));
    return read("stdout.txt");
}

double field(const std::string& json, const std::string& key) {
    const auto pos = json.find("\"" + key + "\"");
    require(pos != std::string::npos, "Missing " + key);
    return std::stod(json.substr(json.find(':', pos) + 1));
}

void hardware() {
    const auto json = run("--detect-hardware --json");
    require(field(json, "cpu_cores") > 0 && field(json, "ram_total_mb") > 0 &&
            field(json, "ram_available_mb") <= field(json, "ram_total_mb"), "Invalid CPU/RAM");
    const auto& backend = fhy::cuda_backend();
    require((json.find("\"cuda_plugin_loaded\":true") != std::string::npos) == backend.plugin_loaded,
            "Plugin status mismatch");
    std::ofstream("hardware.json") << json;
#ifdef M16_PYTHON
    std::ofstream("schema.py") << R"PY(import json, pathlib, subprocess, sys
h = json.load(open("hardware.json"))
assert h["os"] and h["arch"] and isinstance(h["gpus"], list)
assert all(isinstance(h[k], bool) for k in ("cuda_plugin_loaded","cuda_driver_available","cuda_available","metal_available"))
assert h["metal_gpus"] == [d for d in h["gpus"] if d["backend"] == "metal"]
assert h["metal_available"] == bool(h["metal_gpus"])
for d in h["gpus"]:
    assert d["name"] and d["index"] >= 0
    if d["backend"] == "metal":
        assert d["unified_memory"] is True and d["vram_total_mb"] > 0 and d["max_threads_per_group"] > 0
    else:
        assert d["backend"] == "cuda" and float(d["compute_cap"]) > 0
        assert 0 <= d["vram_free_mb"] <= d["vram_total_mb"]
p = json.load(open("peek.json"))
assert [l["highlight"] for l in p["lines"]] == [False,True,False] and p["lines"][1]["text"] == "*MAT_999"
c = json.load(open("blocked.json"))
assert c["unsupported_blockers"][0]["line"] == 2 and c["counts"]["nodes"] == 0
# Exercise the exact file and physical line returned by nested includes.
nested = pathlib.Path("\u6a21\u578b with spaces.k").absolute()
nested.write_text('*KEYWORD\n$ "comment"\\\\\n*MAT_999\n1\n*END\n', encoding="utf-8")
pathlib.Path("parent.k").write_text("*KEYWORD\n*INCLUDE\n" + nested.name + "\n*END\n", encoding="utf-8")
result = subprocess.run([sys.argv[1], "--check-deck", "parent.k", "--json"], stdout=subprocess.PIPE)
assert result.returncode == 2
b = json.loads(result.stdout)["unsupported_blockers"][0]
assert pathlib.Path(b["file"]).samefile(nested) and b["line"] == 3
context = subprocess.check_output([sys.argv[1], "--peek-lines", f'{b["file"]}:{b["line"]}:1'])
assert json.loads(context)["lines"][1] == {"num":3,"text":"*MAT_999","highlight":True}
)PY";
    require(command("\"" M16_PYTHON "\" schema.py \"" M16_CLI "\"") == 0, "CLI JSON schema");
#endif
}

void preflight() {
    std::ofstream("bad deck.k") << "*KEYWORD\n*MAT_999\n1\n*END\n";
    const auto bad = run("--check-deck \"bad deck.k\" --json", 2);
    require(field(bad, "line") == 2, "Blocker location");
    run("--check-deck \"bad deck.k\" --json blocked.json", 2);
    require(read("blocked.json") == bad, "stdout and file reports differ");
    run("--check-deck missing.k --json", 1);
    run("--check-deck \"bad deck.k\" --json \"bad deck.k\"", 1);
    const auto peek = run("--peek-lines \"bad deck.k:2:1\"");
    std::ofstream("peek.json") << peek;
    require(field(peek, "start_line") == 1 && peek.find("\"highlight\":true") != std::string::npos,
            "Missing source context");
    run("--peek-lines \"bad deck.k:0\"", 1);
    run("--peek-lines \"bad deck.k:9:0\"", 1);
    const auto small_report = run("--check-deck \"" M16_EXAMPLES "/m9_impact.k\" --json");
    require(field(small_report, "nodes") == 21 && field(small_report, "elements") == 8 &&
            field(small_report, "estimated_cpu_ram_mb") == 16, "Small deck");
    const auto mesh = [](int n) {
        // Preflight accepts fragments. Use unique EIDs without assembling a model.
        std::ofstream deck("mesh.k");
        deck << "*KEYWORD\n*ELEMENT_SOLID\n";
        for (int i=1; i<=n; ++i) deck << i << ",1,1,2,3,4,5,6,7,8\n";
        deck << "*END\n";
        deck.close();
        return run("--check-deck mesh.k --json");
    };
    const auto one = mesh(32768), two = mesh(65536);
    for (const auto* key : {"estimated_cpu_ram_mb", "estimated_gpu_vram_fp32_mb", "estimated_gpu_vram_fp64_mb"})
        require(field(one, key) > 16 && field(two, key) == 2*field(one, key), key);
    fhy::DeckCheckReport r;
    r.raw_node_count = r.raw_solid_count = 1200000;
    r.raw_beam_count = 17774;
    const auto e = fhy::estimate_memory(r);
    require(e.cpu_ram_mb > 1500 && e.cpu_ram_mb < 1700 && e.gpu_vram_fp32_mb > 940 &&
            e.gpu_vram_fp32_mb < 990 && e.gpu_vram_fp64_mb > 1750 && e.gpu_vram_fp64_mb < 1900,
            "MirrorFull planning budget");
}

#ifdef FHY_DYNAMIC_CUDA_PLUGIN
void dynamic() {
    const auto& cuda = fhy::cuda_backend();
#ifdef FHY_BUNDLED_CUDA_PLUGIN
    if (!cuda.devices.empty()) require(cuda.plugin_loaded, "Bundled plugin missing on GPU host");
#endif
    if (cuda.plugin_loaded) {
        for (const std::string prec : {"fp32", "fp64"}) {
            const auto args = "--mesh custom --nx 2 --ny 8 --nz 2 --steps 20 --prec " + prec;
            run(args + " --backend cpu --json cpu.json");
            run(args + " --backend gpu --json gpu.json");
            const auto gpu = read("gpu.json"), cpu = read("cpu.json");
            require(field(gpu, "device_bytes") > 0, "GPU request fell back");
            for (const auto* key : {"ie_j", "ke_j", "top_force_n"}) {
                const auto x = field(cpu,key), y = field(gpu,key);
                require(std::abs(x-y) <= (prec=="fp32" ? 1e-4 : 1e-8)*std::max(1.0,std::abs(x)), key);
            }
            run("--deck \"" M16_EXAMPLES "/m9_impact.k\" --steps 120 --prec " + prec +
                " --backend gpu --json impact.json");
            require(field(read("impact.json"), "device_bytes") > 0, "GPU structural dispatch");
        }
    }
#ifdef _WIN32
    _putenv_s("OPENEXPLICIT_CUDA_PLUGIN_PATH", "missing-plugin.dll");
#else
    setenv("OPENEXPLICIT_CUDA_PLUGIN_PATH", "missing-plugin.so", 1);
#endif
    const auto missing = run("--detect-hardware --json");
    require(missing.find("\"cuda_plugin_loaded\":false") != std::string::npos, "Missing plugin");
    run("--deck \"" M16_EXAMPLES "/m9_impact.k\" --steps 2 --backend gpu --json fallback.json");
    const auto fallback = read("fallback.json");
    require(fallback.find("\"backend\": \"cpu\"") != std::string::npos &&
            field(fallback,"threads") == fhy::hardware_info().cpu_cores, "CPU fallback");
}
#endif
} // namespace

int main() {
    try {
        fs::create_directories("m16_cli");
        fs::current_path("m16_cli");
        preflight();
        hardware();
#ifdef FHY_DYNAMIC_CUDA_PLUGIN
        dynamic();
#endif
        std::cout << "M16 preflight and hardware checks passed\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
