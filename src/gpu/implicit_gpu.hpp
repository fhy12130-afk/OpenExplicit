#pragma once

#include <cstddef>
#include <functional>
#include <vector>

namespace fhy {

struct CsrMatrix;

// PCG needs p^T A p immediately after SpMV. Keep CSR resident and fuse the
// first reduction pass with SpMV. A bound function owns its CUDA workspace.
using ImplicitGpuProduct = std::function<double(const std::vector<double>&,
                                                 std::vector<double>&)>;
struct ImplicitGpuOps {
    std::function<ImplicitGpuProduct(const CsrMatrix&)> prepare;
    std::function<std::size_t()> device_bytes=[](){ return std::size_t(0); };
};

#ifdef FHY_HAS_CUDA
ImplicitGpuOps implicit_gpu_ops();
// One cache per scalar equation, owned by a single explicit trajectory.
ImplicitGpuOps implicit_scalar_gpu_ops();
#endif

} // namespace fhy
