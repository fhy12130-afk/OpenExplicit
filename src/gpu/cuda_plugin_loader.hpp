#pragma once

#include "gpu/cuda_plugin_api.hpp"

#include <vector>

#ifdef FHY_DYNAMIC_CUDA_PLUGIN
#include "gpu/explicit_hex8_gpu.hpp"
#include "gpu/structural_gpu.hpp"
#include <stdexcept>
#include <type_traits>
#endif

namespace fhy {

struct CudaBackend {
    bool driver_available = false;
    bool plugin_loaded = false;
    // Devices can be visible to the driver even if no matching solver is installed.
    std::vector<CudaDeviceSummary> devices;
    const OpenExplicitCudaVtable* api = nullptr;
    bool available() const noexcept { return api != nullptr && !devices.empty(); }
};

// Only --detect-hardware needs the full inventory. During a solve, avoid
// reserving a primary CUDA context (and VRAM) on each of the other GPUs.
enum class CudaProbe { All, FirstUsable };
const CudaBackend& cuda_backend(CudaProbe probe = CudaProbe::All) noexcept;

#ifdef FHY_DYNAMIC_CUDA_PLUGIN
template<class T>
Result solve_plugin_bar(const Mesh<T>& mesh, const SolverConfig& config,
                        typename Checkpoint<T>::Input initial,
                        typename Checkpoint<T>::Output final_state, BarOutput<T>* writer) {
    const auto& backend = cuda_backend(CudaProbe::FirstUsable);
    if (!backend.available()) throw std::runtime_error("CUDA backend unavailable");
    const auto run = std::is_same_v<T, double> ? backend.api->run_bar_fp64 : backend.api->run_bar_fp32;
    Result result{};
    char error[OPENEXPLICIT_CUDA_ERROR_SIZE]{};
    if (run(&mesh, &config, initial, final_state, writer, &result, error))
        throw std::runtime_error(error);
    return result;
}

template<class T>
StructuralResult<T> solve_plugin_structural(const StructuralModel<T>& model,
                                            const StructuralState<T>* initial, StructuralOutput<T>* writer) {
    const auto& backend = cuda_backend(CudaProbe::FirstUsable);
    if (!backend.available()) throw std::runtime_error("CUDA backend unavailable");
    const auto run = std::is_same_v<T, double> ? backend.api->run_structural_fp64
                                               : backend.api->run_structural_fp32;
    StructuralResult<T> result{};
    char error[OPENEXPLICIT_CUDA_ERROR_SIZE]{};
    if (run(&model, initial, writer, &result, error))
        throw std::runtime_error(error);
    return result;
}
#endif

} // namespace fhy
