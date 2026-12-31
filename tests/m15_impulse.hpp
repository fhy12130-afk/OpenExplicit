#pragma once

#include "cpu/structural_cpu.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace m15_impulse {

// Three soil layers at 30 kPa isotropic effective confinement. An oblique
// impulse raises the vertical traction by 150 kPa, with a superposed shear
// excursion during the plateau. Vertical compression is a free response.
inline fhy::StructuralModel<double> specimen(bool wet,bool drained) {
    using namespace fhy;
    StructuralModel<double> m;
    constexpr double h=.06,w=.4;
    m.solid=make_bar<double>({1,1,3,0,w,w,h});
    auto& c=m.cfg;
    c.material=MaterialModel::MohrCoulomb;
    c.rho=1900; c.poisson=.4; c.young=70e6;
    auto& g=c.extended().geo;
    g.phi=.5; g.cval=15.e3; g.psi=0; g.et=3.e6;
    c.dt=4.e-6; c.tssfac=.5; c.tend=.006; c.damping=4000;
    m.initial_solid_data.resize(3);
    for (auto& s:m.initial_solid_data)
        for (int k=0;k<3;++k) s.stress[k]=-30.e3;
    m.applied.curves={{{0,30.e3},{.00005,180.e3},{.001,180.e3},{.0015,30.e3}}};
    auto& p=m.multiphysics;
    p.pore=wet;
    if (wet) p.permeability[1]={{1.e-4,1.e-4,1.e-4},.35,1,.001};
    for (int i=0;i<m.solid.node_count();++i) {
        const double z=m.solid.Z0[i]+h/2;
        const bool base=z<.01*h;
        m.solid_bc.push_back(static_cast<unsigned char>(base ? FixX|FixY|FixZ : int(FixY)));
        if (!base)
            m.solid_motion.push_back({i,0,{{0,0},{.0004,0},{.0009,.003*z},{.0013,0}}});
        if (z>.99*h) {
            m.applied.nodes.push_back({i,2,0,-w*w/4});
            if (wet && drained) p.pore_bc.push_back({i,{{0,0}}});
        }
    }
    return m;
}

struct Trace final : fhy::StructuralOutput<double> {
    double peak=0,plateau=0,confinement=0,plastic=0;
    Trace() { schedule.enabled=fhy::OutputSchedule::plot; schedule.every[8]=20; }
    void append(const fhy::StructuralState<double>& s,const std::vector<fhy::SectionForce>&,
                unsigned) override {
        for (double v:s.node_pore_pressure) peak=std::max(peak,v);
        if (s.step.step!=240) return; // 0.96 ms, before axial unloading
        if (!s.node_pore_pressure.empty()) plateau=s.node_pore_pressure.front();
        for (const auto& h:s.solid_state) {
            confinement-=(h.stress[0]+h.stress[1]+h.stress[2])/9.;
            plastic+=h.epsp/3.;
        }
    }
};

inline void compare(const Trace& a,const Trace& b,const fhy::StructuralState<double>& u,
                    const fhy::StructuralState<double>& v) {
    if (!(std::abs(a.peak-b.peak)<.1 && std::abs(a.plateau-b.plateau)<.1 &&
          std::abs(a.confinement-b.confinement)<.1 && std::abs(a.plastic-b.plastic)<1.e-9 &&
          u.step.step==v.step.step && u.node_pore_pressure.size()==v.node_pore_pressure.size()))
        throw std::runtime_error("M15 dynamic Biot pressure or effective stress history mismatch");
    for (std::size_t i=0;i<u.node_pore_pressure.size();++i)
        if (!(std::abs(u.node_pore_pressure[i]-v.node_pore_pressure[i])<.1 &&
              std::abs(u.solid_u[i].z-v.solid_u[i].z)<1.e-9))
            throw std::runtime_error("M15 dynamic Biot drainage or settlement mismatch");
}

} // namespace m15_impulse

inline void test_m15_impulse() {
    using namespace m15_impulse;
    Trace dry,wet,sealed,iterative;
    auto m=specimen(true,true);
    fhy::solve_structural_cpu_stream<double>(specimen(false,false),nullptr,&dry);
    fhy::solve_structural_cpu_stream<double>(specimen(true,false),nullptr,&sealed);
    const auto s=fhy::solve_structural_cpu_stream<double>(m,nullptr,&wet).state;
    if (!(wet.peak>140.e3 && wet.plateau>50.e3 && wet.confinement<.9*dry.confinement &&
          wet.plastic>1.e-4 && wet.plastic>5*dry.plastic))
        throw std::runtime_error("M15 saturated impulse did not reduce confinement and amplify shear");
    // The two saturated runs have identical applied tractions, damping and
    // permeability. Drainage alone distinguishes them during the plateau.
    if (!(sealed.plateau>140.e3 && wet.plateau<.65*sealed.plateau))
        throw std::runtime_error("M15 sealed and drained impulse responses indistinguishable");
    for (double v:s.node_pore_pressure) if (!(std::abs(v)<.02*wet.peak))
        throw std::runtime_error("M15 residual pore pressure after unloading");
    m.implicit.solver="pcg";
    const auto pcg=fhy::solve_structural_cpu_stream<double>(m,nullptr,&iterative).state;
    compare(wet,iterative,s,pcg);
#ifdef FHY_HAS_CUDA
    if (fhy::structural_gpu_available()) {
        Trace device;
        const auto gpu=fhy::solve_structural_gpu_stream<double>(m,nullptr,&device).state;
        compare(wet,device,s,gpu);
    }
#endif
}
