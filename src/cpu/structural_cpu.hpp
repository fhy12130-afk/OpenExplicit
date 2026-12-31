#pragma once
#include "common/structural_checkpoint.hpp"

namespace fhy {
template<class T>
StructuralResult<T> solve_structural_cpu_stream(const StructuralModel<T>& model,
                                               const StructuralState<T>* initial,
                                               StructuralOutput<T>* output);

template<class T>
StructuralResult<T> solve_structural_cpu(const StructuralModel<T>& model,
                                        const StructuralState<T>* initial = nullptr) {
    return solve_structural_cpu_stream<T>(model,initial,nullptr);
}
} // namespace fhy
