#pragma once

#include "io/k_preprocessor.hpp"
#ifdef FHY_HAS_METAL
#include "gpu/metal_backend.hpp"
#include <vector>
#endif
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <sstream>
#include <string>
#include <thread>

#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#elif defined(__APPLE__)
#include <mach/mach.h>
#include <sys/sysctl.h>
#elif defined(__linux__)
#include <unistd.h>
#endif

namespace fhy {

struct HardwareInfo {
    unsigned cpu_cores = std::max(1u, std::thread::hardware_concurrency());
    std::uint64_t ram_total_mb = 0, ram_available_mb = 0;
    bool metal_available = false;
#ifdef FHY_HAS_METAL
    std::vector<MetalDeviceSummary> metal_gpus;
#endif
#if defined(_WIN32)
    const char* os = "Windows";
#elif defined(__APPLE__)
    const char* os = "macOS";
#elif defined(__linux__)
    const char* os = "Linux";
#else
    const char* os = "unknown";
#endif
#if defined(__aarch64__) || defined(_M_ARM64)
    const char* arch = "arm64";
#elif defined(__x86_64__) || defined(_M_X64)
    const char* arch = "x86_64";
#elif defined(__i386__) || defined(_M_IX86)
    const char* arch = "x86";
#else
    const char* arch = "unknown";
#endif
};

inline HardwareInfo hardware_info() {
    HardwareInfo h;
    constexpr std::uint64_t mib = 1024 * 1024;
#if defined(_WIN32)
    MEMORYSTATUSEX mem{};
    mem.dwLength = sizeof(mem);
    if (GlobalMemoryStatusEx(&mem)) {
        h.ram_total_mb = mem.ullTotalPhys / mib;
        h.ram_available_mb = mem.ullAvailPhys / mib;
    }
#elif defined(__APPLE__)
    std::uint64_t bytes = 0;
    std::size_t size = sizeof(bytes);
    if (sysctlbyname("hw.memsize", &bytes, &size, nullptr, 0) == 0)
        h.ram_total_mb = bytes / mib;
    const auto host = mach_host_self();
    vm_statistics64_data_t stats{};
    mach_msg_type_number_t count = HOST_VM_INFO64_COUNT;
    vm_size_t page = 0;
    // Inactive pages are potentially reclaimable, not guaranteed allocations.
    if (host_page_size(host, &page) == KERN_SUCCESS &&
        host_statistics64(host, HOST_VM_INFO64, reinterpret_cast<host_info64_t>(&stats), &count) == KERN_SUCCESS)
        h.ram_available_mb = (std::uint64_t(stats.free_count) + stats.inactive_count) * page / mib;
    mach_port_deallocate(mach_task_self(), host);
#elif defined(__linux__)
    std::ifstream mem("/proc/meminfo");
    std::string line, key;
    bool have_available = false;
    while (std::getline(mem, line)) {
        std::istringstream fields(line);
        std::uint64_t kib = 0;
        if (!(fields >> key >> kib)) continue;
        if (key == "MemTotal:") h.ram_total_mb = kib / 1024;
        if (key == "MemAvailable:") {
            h.ram_available_mb = kib / 1024;
            have_available = true;
        }
    }
    const auto pages_mb = [=](int name) -> std::uint64_t {
        const auto n = sysconf(name), page = sysconf(_SC_PAGESIZE);
        return n > 0 && page > 0 ? std::uint64_t(n) * std::uint64_t(page) / mib : 0;
    };
    if (!h.ram_total_mb) h.ram_total_mb = pages_mb(_SC_PHYS_PAGES);
    if (!have_available) h.ram_available_mb = pages_mb(_SC_AVPHYS_PAGES);
#endif
    h.ram_available_mb = std::min(h.ram_available_mb, h.ram_total_mb);
#ifdef FHY_HAS_METAL
    h.metal_gpus = probe_metal_gpus();
    h.metal_available = !h.metal_gpus.empty();
#endif
    return h;
}

struct MemoryEstimate {
    std::uint64_t cpu_ram_mb, gpu_vram_fp32_mb, gpu_vram_fp64_mb;
};

// Planning weights in bytes per raw record for explicit dynamics, including
// nodal buffers, topology and element history. FP64 still uses 32-bit indices.
// Sparse factorization, contacts, material-specific histories and output
// buffers depend on the assembled model and can exceed these estimates.
inline MemoryEstimate estimate_memory(const DeckCheckReport& r) {
    const auto mb = [&](std::uint64_t node, std::uint64_t solid, std::uint64_t beam,
                        std::uint64_t shell, std::uint64_t discrete, std::uint64_t mass) {
        const auto bytes = node*r.raw_node_count + solid*r.raw_solid_count + beam*r.raw_beam_count
                         + shell*r.raw_shell_count + discrete*r.raw_discrete_count + mass*r.raw_mass_count;
        return std::max<std::uint64_t>(16, (bytes + 1048575) / 1048576);
    };
    return {mb(352, 1024, 1152, 1536, 256, 128),
            mb(224, 608, 640, 896, 160, 64),
            mb(424, 1152, 1104, 1664, 288, 96)};
}

} // namespace fhy
