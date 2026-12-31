#include "gpu/cuda_plugin_loader.hpp"

#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#elif defined(__linux__)
#include <dlfcn.h>
#endif

#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <string>
#include <utility>

namespace fhy {
namespace {

#if defined(_WIN32) || defined(__linux__)
namespace fs = std::filesystem;
#ifdef _WIN32
using Module = HMODULE;
#define OE_DRIVER_CALL WINAPI
Module load_driver() {
    // Restrict the driver lookup to the system directory, even for a portable install.
    wchar_t path[32768];
    const auto n = GetSystemDirectoryW(path, 32768);
    if (!n || n >= 32768) return nullptr;
    return LoadLibraryW((fs::path(path) / L"nvcuda.dll").c_str());
}
#else
using Module = void*;
#define OE_DRIVER_CALL
Module load_driver() { return dlopen("libcuda.so.1", RTLD_NOW | RTLD_LOCAL); }
#endif

template<class Fn>
Fn symbol(Module module, const char* name) {
#ifdef _WIN32
    auto address = GetProcAddress(module, name);
#else
    auto address = dlsym(module, name);
#endif
    // Avoid nonportable function-pointer casts (including MSVC C4191).
    static_assert(sizeof(Fn) == sizeof(address), "Unexpected function pointer size");
    Fn result;
    std::memcpy(&result, &address, sizeof(result));
    return result;
}

#ifdef FHY_DYNAMIC_CUDA_PLUGIN
Module load_plugin() {
    fs::path path;
#ifdef _WIN32
    constexpr auto filename = L"openexplicit_cuda.dll";
    wchar_t buffer[32768];
    const auto n = GetEnvironmentVariableW(L"OPENEXPLICIT_CUDA_PLUGIN_PATH", buffer, 32768);
    if (n >= 32768) return nullptr;
    if (n) path = buffer;
    else {
        const auto len = GetModuleFileNameW(nullptr, buffer, 32768);
        if (!len || len >= 32768) return nullptr;
        path = fs::path(buffer).parent_path() / filename;
    }
#else
    constexpr auto filename = "libopenexplicit_cuda.so";
    const auto* override_path = std::getenv("OPENEXPLICIT_CUDA_PLUGIN_PATH");
    if (override_path && *override_path) path = override_path;
    else path = fs::read_symlink("/proc/self/exe").parent_path() / filename;
#endif
    if (fs::is_directory(path)) path /= filename;
    // Never fall back to the working directory or the system search path.
    path = fs::absolute(path);
    if (!fs::is_regular_file(path)) return nullptr;
#ifdef _WIN32
    return LoadLibraryW(path.c_str());
#else
    return dlopen(path.c_str(), RTLD_NOW | RTLD_LOCAL);
#endif
}
#endif

// The stable CUDA driver API is sufficient for inventory when the plugin is
// absent. No toolkit headers, import library, or runtime dependency in the CLI.
template<class... Args>
using DriverCall = int (OE_DRIVER_CALL *)(Args...);
#undef OE_DRIVER_CALL

void inventory(Module driver, int count, std::vector<CudaDeviceSummary>& devices) {
    using Context = void*;
    const auto device = symbol<DriverCall<int*, int>>(driver, "cuDeviceGet");
    const auto name = symbol<DriverCall<char*, int, int>>(driver, "cuDeviceGetName");
    const auto capacity = symbol<DriverCall<std::size_t*, int>>(driver, "cuDeviceTotalMem_v2");
    const auto attr = symbol<DriverCall<int*, int, int>>(driver, "cuDeviceGetAttribute");
    const auto retain = symbol<DriverCall<Context*, int>>(driver, "cuDevicePrimaryCtxRetain");
    const auto release = symbol<DriverCall<int>>(driver, "cuDevicePrimaryCtxRelease_v2");
    const auto push = symbol<DriverCall<Context>>(driver, "cuCtxPushCurrent_v2");
    const auto pop = symbol<DriverCall<Context*>>(driver, "cuCtxPopCurrent_v2");
    const auto memory = symbol<DriverCall<std::size_t*, std::size_t*>>(driver, "cuMemGetInfo_v2");
    if (!device || !name || !capacity || !attr) return;
    for (int i = 0; i < count; ++i) {
        CudaDeviceSummary d{};
        int id = 0;
        std::size_t total = 0, free_bytes = 0;
        if (device(&id, i) || name(d.name, int(sizeof(d.name)), id) || capacity(&total, id)) continue;
        d.index = i;
        // CU_DEVICE_ATTRIBUTE_COMPUTE_CAPABILITY_MAJOR / MINOR.
        attr(&d.compute_major, 75, id);
        attr(&d.compute_minor, 76, id);
        Context context{};
        if (retain && release && push && pop && memory && !retain(&context, id)) {
            if (!push(context)) {
                memory(&free_bytes, &total);
                pop(&context);
            }
            release(id);
        }
        d.vram_total_mb = total >> 20;
        d.vram_free_mb = free_bytes >> 20;
        devices.push_back(d);
    }
}

void detect(CudaBackend& backend, CudaProbe probe) {
    // Keep modules resident for the lifetime of the process: result vectors,
    // virtual writers and implicit solver callbacks may outlive a single run.
    const Module driver = load_driver();
    if (!driver) return;
    backend.driver_available = true;
    const auto init = symbol<DriverCall<unsigned>>(driver, "cuInit");
    const auto count_devices = symbol<DriverCall<int*>>(driver, "cuDeviceGetCount");
    int count = 0;
    if (!init || !count_devices || init(0) || count_devices(&count) || count <= 0) return;

    const OpenExplicitCudaVtable* api = nullptr;
#ifdef FHY_DYNAMIC_CUDA_PLUGIN
    if (const auto module = load_plugin()) {
        if (const auto entry = symbol<OpenExplicitCudaEntry>(module, "openexplicit_cuda_api"))
            api = entry();
    }
#elif defined(FHY_HAS_CUDA)
    api = openexplicit_cuda_api();
#endif
    if (api && api->abi_version == OPENEXPLICIT_CUDA_ABI_VERSION && api->probe_gpus &&
        api->run_bar_fp64 && api->run_bar_fp32 && api->run_structural_fp64 &&
        api->run_structural_fp32 && api->get_implicit_gpu_ops) {
        const int limit = probe == CudaProbe::All ? count : 1;
        std::vector<CudaDeviceSummary> summaries(static_cast<std::size_t>(limit));
        const int n = api->probe_gpus(summaries.data(), limit);
        if (n > 0 && n <= limit) {
            summaries.resize(static_cast<std::size_t>(n));
            backend.devices = std::move(summaries);
            backend.api = api;
#ifdef FHY_DYNAMIC_CUDA_PLUGIN
            backend.plugin_loaded = true;
#endif
            return;
        }
    }
    if (probe == CudaProbe::All) inventory(driver, count, backend.devices);
}
#endif
} // namespace

const CudaBackend& cuda_backend(CudaProbe probe) noexcept {
    const auto load = []([[maybe_unused]] CudaProbe mode) {
        CudaBackend result;
#if defined(_WIN32) || defined(__linux__)
        try {
            detect(result, mode);
        } catch (...) {
            // Invalid paths, filesystem errors or failed probes cannot block CPU use.
            result.api = nullptr;
            result.plugin_loaded = false;
        }
#endif
        return result;
    };
    if (probe == CudaProbe::FirstUsable) {
        static const CudaBackend selected = load(CudaProbe::FirstUsable);
        return selected;
    }
    static const CudaBackend all = load(CudaProbe::All);
    return all;
}

} // namespace fhy
