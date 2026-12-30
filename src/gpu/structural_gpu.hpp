#pragma once
#include "common/structural_checkpoint.hpp"

namespace fhy {
template<class T>
StructuralResult<T> solve_structural_gpu(const StructuralModel<T>& model,
                                        const StructuralState<T>* initial = nullptr);
} // namespace fhy
