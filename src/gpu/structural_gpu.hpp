#pragma once
#include "common/structural_checkpoint.hpp"

namespace fhy {
bool structural_gpu_available();

template<class T>
StructuralResult<T> solve_structural_gpu_stream(const StructuralModel<T>& model,
                                               const StructuralState<T>* initial,
                                               StructuralOutput<T>* output);

template<class T>
StructuralResult<T> solve_structural_gpu(const StructuralModel<T>& model,
                                        const StructuralState<T>* initial = nullptr) {
    return solve_structural_gpu_stream<T>(model,initial,nullptr);
}
} // namespace fhy
