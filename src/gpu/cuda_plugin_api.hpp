#pragma once

#include <stdint.h>

// C entry point and POD table. Solver objects travel by opaque address only.
// Ship host and plugin from the same build (in particular the same C++ CRT,
// STL and iterator debug mode). Bump the ABI for changes to object layouts.
// M22 changes the C++ config/model passed through the opaque pointers.
// Keep the vtable shape, but never load a v2 plugin with these objects.
#define OPENEXPLICIT_CUDA_ABI_VERSION 3u
#define OPENEXPLICIT_CUDA_ERROR_SIZE 1024

#ifdef __cplusplus
extern "C" {
#endif

typedef struct CudaDeviceSummary {
    int index;
    char name[256];
    uint64_t vram_total_mb, vram_free_mb;
    int compute_major, compute_minor;
} CudaDeviceSummary;

// Inputs and outputs belong to the caller. No exceptions cross this boundary.
// On failure the return value is nonzero and error is a null-terminated string.
typedef int (*OpenExplicitBarRun)(const void* mesh, const void* config, const void* initial,
                                  void* final_state, void* writer, void* result, char* error);
typedef int (*OpenExplicitStructuralRun)(const void* model, const void* initial,
                                         void* writer, void* result, char* error);

typedef struct OpenExplicitCudaVtable {
    uint32_t abi_version;
    // Null output queries count. Otherwise returns the number of entries written.
    int (*probe_gpus)(CudaDeviceSummary* out, int max_count);
    OpenExplicitBarRun run_bar_fp64, run_bar_fp32;
    OpenExplicitStructuralRun run_structural_fp64, run_structural_fp32;
    // Borrowed fhy::ImplicitGpuOps, valid for the lifetime of the module.
    const void* (*get_implicit_gpu_ops)(void);
} OpenExplicitCudaVtable;

typedef const OpenExplicitCudaVtable* (*OpenExplicitCudaEntry)(void);
#if defined(FHY_EXPORT_CUDA_PLUGIN) && defined(_WIN32)
__declspec(dllexport)
#elif defined(FHY_EXPORT_CUDA_PLUGIN) && defined(__GNUC__)
__attribute__((visibility("default")))
#endif
const OpenExplicitCudaVtable* openexplicit_cuda_api(void);

#ifdef __cplusplus
}
#endif
