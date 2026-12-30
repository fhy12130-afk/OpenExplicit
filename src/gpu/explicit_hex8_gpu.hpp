#pragma once

#include "common/mesh.hpp"

namespace fhy {

template<class T>
Result solve_gpu(const Mesh<T>& mesh, const SolverConfig& config);

} // namespace fhy
