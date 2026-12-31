#pragma once
#include "common/structural_model.hpp"
#include "gpu/implicit_gpu.hpp"

namespace fhy {
template<class T>
using StructuralBackend=StructuralResult<T>(*)(const StructuralModel<T>&,
                                               const StructuralState<T>*,StructuralOutput<T>*);
template<class T>
StructuralResult<T> solve_unified(const StructuralModel<T>& m,const StructuralState<T>* initial,
                                  StructuralOutput<T>* output,StructuralBackend<T> explicit_solve,
                                  const ImplicitGpuOps* gpu);

template<class T>
void post_modal(const StructuralModel<T>& model,StructuralResult<T>& result);
} // namespace fhy
