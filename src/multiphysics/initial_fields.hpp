#pragma once

#include "common/structural_model.hpp"
#include <optional>

namespace fhy {

// Use the same, compression-positive projection in the initial reference
// stress and in poreout. Exclude dry material and orphaned nodes.
template<class T>
std::optional<double> vertical_effective_stress(const StructuralModel<T>& m,
                                                 const StructuralState<T>& s,int node) {
    const auto& a=m.solid;
    double sum=0,volume=0;
    for (int k=a.node_corner_ptr[node];k<a.node_corner_ptr[node+1];++k) {
        const int e=a.node_corner_idx[k]%a.element_count();
        if (!s.solid_alive[e] || !m.multiphysics.permeability.count(
                m.solid_part_id.empty() ? 1 : m.solid_part_id[e])) continue;
        const double v=double(s.solid_state[e].kc.V0)/a.corners(e);
        volume+=v;
        sum-=v*s.solid_state[e].stress[2];
    }
    if (volume==0) return std::nullopt;
    return sum/volume;
}

// Rebuild stress-free temperatures from the original mesh also on restart.
// A jump in prescribed temperature acts over the first step, not at setup.
template<class T>
void initialize_scalars(const StructuralModel<T>& m,StructuralState<T>& s,
                        std::vector<T>& reference,bool restart) {
    const auto& c=m.multiphysics;
    if (!c.thermal() && !c.pore) return;
    const auto& a=m.solid;
    const int n=a.node_count(),ne=a.element_count();
    if (!ne || c.soln<0 || c.soln>2 || (c.soln==1 && c.pore))
        throw std::invalid_argument("Multiphysics requires solid elements and a compatible SOLN");
    auto assign=[](std::vector<T>& field,const auto& values) {
        for (const auto& entry:values)
            field.at(entry.node)=T(scalar_value(entry.value,0));
    };
    if (c.thermal()) {
        if (c.thermal_material.empty() || !(c.tip>=.5 && c.tip<=1 && c.eqheat>0 &&
            c.fwork>=0 && c.fwork<=1 && c.cgtol>0))
            throw std::invalid_argument("Invalid thermal solver or missing thermal material");
        reference.assign(n,T(0));
        for (int e=0;e<ne;++e) {
            if (!c.thermal_material.count(m.solid_part_id.empty()?1:m.solid_part_id[e])) continue;
            const auto& law=m.material(e);
            for (int j=0;j<a.corners(e);++j) {
                auto& t=reference[a.nodes[j*ne+e]];
                if (law.material==MaterialModel::JohnsonCook) t=T(law.extended().jc.tr);
                else if (!t) t=T(293.15);
            }
        }
        assign(reference,c.initial_temp);
        if (!restart) s.node_temp=reference;
    }
    if (!c.pore || restart) return;
    if (c.permeability.empty()) throw std::invalid_argument("Missing saturated soil material");
    assign(s.node_pore_pressure,c.initial_pore);
    assign(s.node_pore_pressure,c.pore_bc);
    // Compression is positive in the ru denominator. Use the supplied
    // geostatic stress or a tributary-volume average of the initial skeleton.
    for (int i=0;i<n;++i) {
        const auto stress=vertical_effective_stress(m,s,i);
        if (stress) s.vertical_effective_reference[i]=T(c.sigv0>0 ? c.sigv0 : std::max(0.,*stress));
    }
}
} // namespace fhy
