#pragma once

#include "structural_model.hpp"
#include <algorithm>
#include <cmath>

namespace fhy {

// Integrate the piecewise-linear coefficient exactly, including cooling
// through one or more tabulated breakpoints.
inline double thermal_expansion(const TimeCurve& alpha,double from,double to) {
    const structural_detail::Curve c{0,int(alpha.size())};
    return from<=to ? c.integral(alpha.data(),from,to) : -c.integral(alpha.data(),to,from);
}

// Constant cell pressure is work-conjugate to the mean volumetric strain
// in the Biot equation. The same projection is used in both integrators.
template<class T>
CoupledSolid coupled_solid(const StructuralModel<T>& m,const StructuralState<T>& s,
                           const std::vector<T>& previous,const std::vector<T>& lag,
                           const std::vector<T>& reference,int e) {
    CoupledSolid c{};
    const auto& cfg=m.multiphysics;
    const int pid=m.solid_part_id.empty() ? 1 : m.solid_part_id[e];
    const int n=m.solid.corners(e), ne=m.solid.element_count();
    if (cfg.pore) {
        const auto it=cfg.permeability.find(pid);
        if (it!=cfg.permeability.end()) {
            const auto& p=it->second;
            for (int i=0;i<n;++i) c.pore+=s.node_pore_pressure[m.solid.nodes[i*ne+e]];
            c.pore*=p.biot/n;
            const double storage=pore_storage(cfg,p);
            if (!(storage>0 && std::isfinite(storage)))
                throw std::invalid_argument("Invalid pore-fluid storage");
            c.undrained=p.biot*p.biot/storage;
        }
    }
    if (cfg.soln!=2) return c;
    const auto it=cfg.thermal_material.find(pid);
    if (it==cfg.thermal_material.end()) return c;
    const auto& law=it->second;
    c.thermal=true;
    double before=0,initial=0;
    for (int i=0;i<n;++i) {
        const int j=m.solid.nodes[i*ne+e];
        c.temperature+=s.node_temp[j];
        before+=double(previous[j])-(lag.empty() ? 0. : double(lag[j]));
        initial+=reference[j];
    }
    c.temperature/=n;
    before/=n;
    initial/=n;
    double volume=0;
    for (int k=0;k<3;++k) {
        const auto& alpha=law.alpha[law.alpha[k].empty() ? 0 : k];
        c.strain[k]=thermal_expansion(alpha,before,c.temperature);
        volume+=thermal_expansion(alpha,initial,c.temperature);
    }
    c.volume_factor=std::exp(-volume);
    // Retain a positive predictor for a fully degraded material (modal
    // and implicit sparse systems require positive stiffness).
    const auto factor=[](const TimeCurve& curve,double t) {
        return std::max(1.e-12,scalar_value(curve,t,1.));
    };
    c.modulus=factor(law.modulus,c.temperature);
    c.yield=factor(law.yield,c.temperature);
    c.modulus_change=c.modulus/factor(law.modulus,before);
    c.yield_change=c.yield/factor(law.yield,before);
    return c;
}

// PoreStep builds G on the material mesh. Evaluate the matching -G^T p
// here, also when the mechanical integrator uses updated coordinates.
template<class T>
FHY_HD inline void add_pore_force(SolidForm kind,const Vec<T>* ref,double pressure,Vec<T>* f) {
    const auto g=solid_geometry(kind,ref);
    const auto bulk=kind==SolidForm::Hex8_8Pt ? solid_detail::hex_point(ref,-1) : g;
    for (int i=0;i<solid_corners(kind);++i) f[i]=f[i]-bulk.grad[i]*T(pressure*g.volume);
}

// Stress is stored in physical units. At fixed elastic strain a changing
// modulus rescales existing stress before the constitutive increment. The
// J2 backstress is a reference quantity and is scaled in the return itself.
template<class T>
FHY_HD inline void prepare_coupled(CoupledSolid& c,Material<T>& mat,SolidHistory<T>& ext,
                                    State<T>& cell,State<T>* ips,int nip,double dt) {
    if (!c.thermal) return;
    ext.thermal=&c;
    mat.lambda*=T(c.modulus);
    mat.shear*=T(c.modulus);
    mat.cp*=T(sqrt(c.modulus));
    if (dt<=0.) return;
    for (int j=0;j<(nip ? nip : 1);++j) {
        auto& h=nip ? ips[j] : cell;
        for (int k=0;k<6;++k) {
            h.stress[k]*=T(c.modulus_change);
            if (mat.cscm) {
                h.cscm.vp[k]*=T(c.modulus_change);
                h.cscm.back[k]*=T(c.yield_change);
            }
        }
        if (mat.cscm) h.cscm.kappa*=T(c.yield_change);
    }
    if (!nip) for (auto& q:cell.Q) q=q*T(c.modulus_change);
}

} // namespace fhy
