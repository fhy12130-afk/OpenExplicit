#include "gpu/cuda_plugin_api.hpp"
#include "gpu/explicit_hex8_gpu.hpp"
#include "gpu/implicit_gpu.hpp"
#include "gpu/structural_gpu.hpp"

#include <cuda_runtime.h>
#include <cstdio>
#include <exception>

namespace {
using namespace fhy;

int probe_gpus(CudaDeviceSummary* out, int max_count) noexcept {
    int count = 0;
    if (cudaGetDeviceCount(&count) != cudaSuccess || count <= 0) return 0;
    if (!out) return count;
    int original = 0, written = 0;
    if (cudaGetDevice(&original) != cudaSuccess) return 0;
    for (int i = 0; i < count && written < max_count; ++i) {
        cudaDeviceProp props{};
        std::size_t free_bytes = 0, total_bytes = 0;
        if (cudaGetDeviceProperties(&props, i) != cudaSuccess ||
            cudaSetDevice(i) != cudaSuccess || cudaMemGetInfo(&free_bytes, &total_bytes) != cudaSuccess)
            continue;
        auto& device = out[written++];
        device.index = i;
        std::snprintf(device.name, sizeof(device.name), "%s", props.name);
        device.vram_total_mb = total_bytes >> 20;
        device.vram_free_mb = free_bytes >> 20;
        device.compute_major = props.major;
        device.compute_minor = props.minor;
    }
    if (written && cudaSetDevice(out[0].index) != cudaSuccess) return 0;
    if (!written) cudaSetDevice(original);
    return written;
}

template<class F>
int guarded(char* error, F fn) noexcept {
    try {
        fn();
        return 0;
    } catch (const std::exception& e) {
        std::snprintf(error, OPENEXPLICIT_CUDA_ERROR_SIZE, "%s", e.what());
    } catch (...) {
        std::snprintf(error, OPENEXPLICIT_CUDA_ERROR_SIZE, "Unknown CUDA solver failure");
    }
    return 1;
}

template<class T>
int bar(const void* mesh, const void* config, const void* initial, void* final_state,
        void* writer, void* result, char* error) noexcept {
    return guarded(error, [&] {
        *static_cast<Result*>(result) = solve_gpu_stream<T>(
            *static_cast<const Mesh<T>*>(mesh), *static_cast<const SolverConfig*>(config),
            static_cast<const Checkpoint<T>*>(initial), static_cast<Checkpoint<T>*>(final_state),
            static_cast<BarOutput<T>*>(writer));
    });
}

template<class T>
int structural(const void* model, const void* initial, void* writer,
               void* result, char* error) noexcept {
    return guarded(error, [&] {
        *static_cast<StructuralResult<T>*>(result) = solve_structural_gpu_stream<T>(
            *static_cast<const StructuralModel<T>*>(model),
            static_cast<const StructuralState<T>*>(initial), static_cast<StructuralOutput<T>*>(writer));
    });
}

const void* implicit_ops() noexcept {
    try {
        static const auto ops = implicit_gpu_ops();
        return &ops;
    } catch (...) {
        return nullptr;
    }
}
} // namespace

extern "C" const OpenExplicitCudaVtable* openexplicit_cuda_api() {
    static const OpenExplicitCudaVtable table{
        OPENEXPLICIT_CUDA_ABI_VERSION, probe_gpus, bar<double>, bar<float>,
        structural<double>, structural<float>, implicit_ops
    };
    return &table;
}
