#pragma once

#include "common/structural_model.hpp"

namespace fhy {

// No Objective-C or SDK types cross the public C++ boundary.
struct MetalDeviceSummary {
    int index;
    char name[128];
    std::size_t recommended_working_set_mb;
    bool unified_memory;
    int max_threads_per_group;
};

bool metal_gpu_available();
std::vector<MetalDeviceSummary> probe_metal_gpus();
bool metal_supports_bar(const SolverConfig&, std::string* reason = nullptr);
bool metal_supports_structural(const StructuralModel<float>&, std::string* reason = nullptr);

Result solve_metal_bar_fp32(const Mesh<float>&, const SolverConfig&,
                            const Checkpoint<float>* initial = nullptr,
                            Checkpoint<float>* final_state = nullptr,
                            BarOutput<float>* output = nullptr);

StructuralResult<float> solve_metal_structural_fp32(const StructuralModel<float>&,
                            const StructuralState<float>* initial = nullptr,
                            StructuralOutput<float>* output = nullptr);

} // namespace fhy
