#pragma once

#include "common/coupled_solid.hpp"
#include "thermal_solver.hpp"

namespace fhy {
namespace structural_detail {

// Split at the drift, before evaluating the new internal force. The
// centered velocity already includes prescribed motion and contact. Keep
// thermal feedback from plastic flow local to the accepted increment.
template<class T>
struct ExplicitCoupling {
    std::vector<T> previous;
    std::vector<CoupledSolid> fields;
    std::vector<double> work;

    explicit ExplicitCoupling(const StructuralModel<T>& m) {
        if (m.multiphysics.soln==2 || m.multiphysics.pore) fields.resize(m.solid.element_count());
        if (m.multiphysics.soln==2) work.resize(fields.size());
    }

    void prepare(const StructuralModel<T>& m,StructuralState<T>& s,const std::vector<T>& reference,
                 const Step& step,bool initial,const ImplicitGpuOps* gpu) {
        previous=s.node_temp;
        for (std::size_t i=0;i<s.thermal_lag.size();++i) previous[i]-=s.thermal_lag[i];
        if (!initial) advance_scalars(m,s,step.dt,step.time,s.solid_v,gpu);
        const std::vector<T> no_lag;
        for (int e=0;e<m.solid.element_count();++e)
            fields[e]=coupled_solid(m,s,previous,no_lag,reference,e);
    }
};

} // namespace structural_detail
} // namespace fhy
