#pragma once

#include "cpu/structural_cpu.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <stdexcept>

namespace m15_coupling {
using namespace fhy;

inline void near(double value,double target,double tolerance,const char* name) {
    if (!(std::abs(value-target)<tolerance)) {
        std::cerr << name << " got " << value << " expected " << target << '\n';
        throw std::runtime_error(name);
    }
}

inline StructuralModel<double> bar(const Grid& grid) {
    StructuralModel<double> m;
    m.cfg.young=210.e9; m.cfg.poisson=.3; m.cfg.rho=7800;
    m.cfg.q1=m.cfg.q2=0.;
    m.solid=make_bar<double>(grid);
    m.multiphysics.soln=2;
    auto& mat=m.multiphysics.thermal_material[1];
    mat.rho=m.cfg.rho; mat.cp=460.; mat.k=45.;
    for (int i=0;i<m.solid.node_count();++i)
        m.multiphysics.initial_temp.push_back({i,{{0.,300.}}});
    return m;
}

inline void expansion(bool clamp,bool implicit) {
    auto m=bar({1,1,1,0,.2,1.,.2});
    // The integral from 300 to 500 K equals 200 * 6e-6, including the
    // interior kink. All lateral surfaces are traction-free.
    auto& mat=m.multiphysics.thermal_material.at(1);
    mat.alpha[0]={{300.,4.e-6},{400.,7.e-6},{500.,6.e-6}};
    const double strain=200.*6.e-6;
    m.cfg.dt=1.e-5; m.cfg.tend=.010; m.cfg.damping=10000.;
    m.implicit.enabled=implicit; m.implicit.imflag=1; m.implicit.iform=1;
    m.implicit.dt0=m.cfg.tend;
    for (int i=0;i<m.solid.node_count();++i) {
        unsigned char mask=0;
        if (m.solid.X0[i]<0) mask|=FixX;
        if (m.solid.Z0[i]<0) mask|=FixZ;
        if (m.solid.Y0[i]==0 || clamp) mask|=FixY;
        m.solid_bc.push_back(mask);
        m.multiphysics.temp_bc.push_back({i,{{0.,300.},{.001,500.}}});
    }
    const auto s=solve_structural_cpu(m).state;
    const auto& sig=s.solid_state.front().stress;
    const double top=s.solid_u[m.solid.probes.top].y;
    near(top,clamp?0.:strain,implicit?1.e-12:1.e-6,"Thermal axial extension");
    // Ramp and damping allow the physical lateral transients to die out
    // before comparing the dynamic solution with the static one.
    if (clamp) near(sig[1]/(-m.cfg.young*strain),1.,.005,"Clamped thermal stress");
    for (int j=0;j<6;++j) if (!clamp || j!=1)
        near(sig[j],0.,.01,"Unconstrained thermal stress (Pa)");
}

inline void plastic(bool jc,bool gpu) {
    constexpr double h=.01,dt=5.e-7,compression=.04,yield=400.e6;
    auto m=bar({1,2,1,0,h,2*h,h});
    m.cfg.dt=dt; m.cfg.steps=1;
    m.cfg.material=jc ? MaterialModel::JohnsonCook : MaterialModel::J2Plastic;
    auto& mat=m.multiphysics.thermal_material.at(1);
    if (jc) {
        auto& j=m.cfg.extended().jc;
        j.a=yield; j.tr=300.; j.tm=1200.; j.m=1.;
        j.cp=mat.cp; // legacy adiabatic feedback must not be added twice
    } else {
        m.cfg.hardening={{0.,yield},{1.,yield}};
        mat.yield={{300.,1.},{1200.,0.}};
    }
    // Prescribe high-rate uniaxial strain only in the lower cell, then
    // hold every displacement fixed through the long diffusion stage.
    for (int i=0;i<m.solid.node_count();++i) {
        const bool bottom=m.solid.Y0[i]==0;
        m.solid_bc.push_back(static_cast<unsigned char>(bottom ? FixX|FixZ : FixX|FixZ|FixY));
        if (bottom) m.solid_motion.push_back({i,1,{{0.,0.},{dt,compression*h},{2*dt,.05*h}}});
    }
    auto run=[&](const StructuralState<double>* start) {
#ifdef FHY_HAS_CUDA
        if (gpu) return solve_structural_gpu(m,start).state;
#else
        (void)gpu;
#endif
        return solve_structural_cpu(m,start).state;
    };
    const auto first=run(nullptr);
    // Closed-form radial return at the end-of-drift configuration.
    const double shear=m.cfg.young/(2*(1+m.cfg.poisson));
    const double dp=(2*shear*compression/(1-compression)-yield)/(3*shear);
    const double q=.9*yield*dp*(1-compression)*h*h*h;
    const double capacity=mat.rho*mat.cp*h*h*h;
    const double rise=q/capacity;
    near(first.solid_state[0].epsp,dp,1.e-12,"Plastic strain");
    near(std::accumulate(first.plastic_heat.begin(),first.plastic_heat.end(),0.),q,1.e-9,"Plastic heat");
    const auto p=m.solid.probes;
    near(first.node_temp[p.bottom]-300.,rise,1.e-9,"Adiabatic temperature rise");
    near(first.node_temp[p.middle]-300.,rise/2,1.e-9,"Interface temperature rise");
    near(first.node_temp[p.top],300.,1.e-10,"Remote initial temperature");
    m.cfg.steps=2;
    const auto second=run(&first);
    const auto& stress=second.solid_state[0].stress;
    const double flow=stress[0]-stress[1];
    near(flow/yield,1.-.75*rise/900.,1.e-8,"Temperature-dependent return");
    // Use the same model and histories in static hold. Exchange of heat
    // between cells cannot change the integrated thermal energy.
    m.implicit.enabled=true; m.implicit.imflag=1; m.implicit.dt0=1.;
    m.cfg.steps=0; m.cfg.tend=60.;
    const auto end=run(&second);
    const auto& t=end.node_temp;
    near(t[p.top]-t[p.bottom],0.,1.e-5,"Conduction equalization");
    const double heat=std::accumulate(end.plastic_heat.begin(),end.plastic_heat.end(),0.);
    const double average=.25*(t[p.bottom]+2*t[p.middle]+t[p.top]);
    near(2*capacity*(average-300.),heat,1.e-7,"Insulated plastic heat balance");
}

inline void restrained_solid(MaterialModel model) {
    auto m=bar({1,1,1,0,1.,1.,1.});
    m.solid.forms={SolidForm::Hex8_8Pt};
    m.cfg.material=model;
    m.cfg.dt=1.e-5; m.cfg.steps=1;
    m.cfg.q1=1.5; m.cfg.q2=.06;
    if (model==MaterialModel::CSCM) m.cfg.cscm.generate(40.e6,.019,4);
    auto& mat=m.multiphysics.thermal_material.at(1);
    mat.alpha[0]={{0.,1.e-5}};
    mat.modulus={{300.,1.},{305.,.66}};
    mat.yield={{300.,1.},{305.,.81}};
    for (int i=0;i<8;++i) {
        m.solid_bc.push_back(FixX|FixY|FixZ);
        m.multiphysics.temp_bc.push_back({i,{{0.,300.},{m.cfg.dt,305.}}});
    }
    const auto s=solve_structural_cpu(m).state;
    const Material<double> reference(m.cfg);
    const double pressure=.66*(3*reference.lambda+2*reference.shear)*5.e-5;
    for (const auto& point:s.solid_ip_state) {
        for (int j=0;j<3;++j)
            near(-point.stress[j]/pressure,1.,1.e-9,"Reduced bulk modulus");
        near(point.kc.visc_p,0.,1.e-12,"No thermal artificial viscosity");
    }
    // The body is at rest. Artificial bulk viscosity may not affect
    // the boundary reaction even for a rapid temperature jump.
    double force=0.;
    for (int i=0;i<8;++i) if (m.solid.Y0[i]==1.) force-=s.solid_force[i].y;
    near(force/pressure,1.,1.e-9,"Thermal reaction without viscous loading");
}
} // namespace m15_coupling

inline void test_m15_coupling() {
    for (bool clamp:{false,true}) for (bool implicit:{false,true})
        m15_coupling::expansion(clamp,implicit);
    for (auto model:{fhy::MaterialModel::Elastic,fhy::MaterialModel::J2Plastic,
                     fhy::MaterialModel::KCConcrete,fhy::MaterialModel::CSCM})
        m15_coupling::restrained_solid(model);
    for (bool jc:{false,true}) {
        m15_coupling::plastic(jc,false);
#ifdef FHY_HAS_CUDA
        if (fhy::structural_gpu_available()) m15_coupling::plastic(jc,true);
#endif
    }
}
