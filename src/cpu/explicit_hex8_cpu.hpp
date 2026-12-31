#pragma once

#include "common/checkpoint.hpp"

namespace fhy {

template<class T>
Result solve_cpu_stream(const Mesh<T>& mesh, const SolverConfig& config,
                        typename Checkpoint<T>::Input initial_state,
                        typename Checkpoint<T>::Output final_state, BarOutput<T>* output);

template<class T>
Result solve_cpu(const Mesh<T>& mesh, const SolverConfig& config,
                 typename Checkpoint<T>::Input initial_state = nullptr,
                 typename Checkpoint<T>::Output final_state = nullptr);

} // namespace fhy
