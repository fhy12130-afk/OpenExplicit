#pragma once

#include "cpu/structural_cpu.hpp"
#include "structural_exact.hpp"
#include <chrono>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <sstream>

namespace m19_multirate {
using namespace fhy;
using test_detail::require;

// Axial motion, SI units. Poisson ratio zero leaves the lateral faces
// traction-free. Turn off artificial viscosity/hourglass damping so that
// energy closure tests the integration of the wave and actuator work.
inline StructuralModel<double> graded(int side,int coarse,bool free_wave) {
    StructuralModel<double> m;
    auto& c=m.cfg;
    c.young=1.e9;
    c.rho=1000.;
    c.poisson=c.q1=c.q2=c.qm=0.;
    c.steps=256;
    c.dt=2.5e-6; // half the initial 5 us CFL
    m.database.enabled=true;
    Grid grid;
    grid.nx=grid.nz=side;
    grid.ny=2+coarse;
    grid.width=grid.depth=.05*side;
    grid.height=.01+coarse*.05;
    auto& a=m.solid;
    a=make_bar<double>(grid);
    const int plane=(side+1)*(side+1);
    m.solid_bc.assign(a.node_count(),0);
    m.solid_v.resize(a.node_count());
    TimeCurve ramp;
    for (int j=0;j<=100;++j) ramp.push_back({.0005*j/100,.1*smooth_step(double(j)/100.)});
    for (int i=0;i<a.node_count();++i) {
        const int layer=i/plane;
        const double y=layer<=2 ? .005*layer : .01+.05*(layer-2);
        a.Y0[i]=y;
        if (free_wave) {
            if (y<.5) m.solid_v[i].y=.05*(1+std::cos(std::acos(-1.)*y/.5));
        } else if (layer==0) {
            m.solid_motion.push_back({i,1,ramp,true});
        } else if (layer==grid.ny) m.solid_bc[i]=FixY;
    }
    return m;
}

struct Measures {
    double uy=0,reaction=0,ie=0,energy_error=0,initial_momentum=0,momentum=0;
};

inline Measures measure(const StructuralModel<double>& m,const StructuralResult<double>& r) {
    const auto& s=r.state;
    Measures q;
    double ke=0,initial=0,work=0;
    for (const auto& e:s.solid_state) q.ie+=e.ie;
    for (int i=0;i<m.solid.node_count();++i) {
        const double mass=r.solid_mass[i];
        ke+=.5*mass*dot(s.solid_v[i],s.solid_v[i]);
        initial+=.5*mass*dot(m.solid_v[i],m.solid_v[i]);
        q.initial_momentum+=mass*m.solid_v[i].y;
        q.momentum+=mass*s.solid_v[i].y;
        work+=s.dynamics.nodes[i].work;
        if (m.solid.bc[i]&Bottom) q.reaction+=s.dynamics.nodes[i].reaction.y;
        // A free interior node two full cells beyond the refinement,
        // so that this probes transmitted motion, not the imposed BC.
        if (std::abs(m.solid.Y0[i]-.11)<1.e-10) q.uy=s.solid_u[i].y;
    }
    q.energy_error=(ke+q.ie-initial-work)/(initial+work);
    return q;
}

inline void exact(const StructuralState<double>& a,const StructuralState<double>& b) {
    test_detail::exact_state(a,b);
    test_detail::exact(a.subcycle_force,b.subcycle_force,"subcycling corner traction restart");
    test_detail::exact(a.subcycle_stable,b.subcycle_stable,"subcycling CFL restart");
}

inline void benchmark() {
    auto m=graded(10,200,false);
    const auto timed=[&](int ratio,double& seconds) {
        m.cfg.subcycle_max_ratio=ratio;
        const auto start=std::chrono::steady_clock::now();
        auto result=solve_structural_cpu(m);
        seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        return result;
    };
    double single_seconds=0,multi_seconds=0;
    const auto ref=measure(m,timed(0,single_seconds));
    const auto result=timed(8,multi_seconds);
    const auto& stats=result.subcycling;
    const auto q=measure(m,result);
    const double speedup=single_seconds/multi_seconds;
    std::ostringstream log;
    log.precision(10);
    log<<"M19 20,200 Hex8, 1 thread, 256 ticks: wall(s) "<<single_seconds<<" / "<<multi_seconds
       <<", speedup "<<speedup<<"x, evaluations "<<stats.evaluations<<", saved "<<stats.eval_savings_pct
       <<"%, u(m) "<<ref.uy<<" / "<<q.uy<<", force(N) "<<ref.reaction<<" / "<<q.reaction
       <<", IE(J) "<<ref.ie<<" / "<<q.ie<<", energy imbalance(%) "<<100*q.energy_error;
    std::cout<<log.str()<<std::endl;
    require(stats.enabled && stats.max_ratio==8 &&
            stats.tier_counts==std::array<std::uint64_t,5>{200,100,100,19800,0},
            "M19 smooth tiers on graded mesh");
    require(stats.evaluations==704000 && stats.eval_savings_pct>=60.,"M19 element evaluation savings");
#if defined(__SANITIZE_ADDRESS__) || defined(__SANITIZE_THREAD__)
    constexpr bool instrumented=true;
#elif defined(__has_feature)
    constexpr bool instrumented=__has_feature(address_sanitizer) || __has_feature(thread_sanitizer);
#else
    constexpr bool instrumented=false;
#endif
    if (!instrumented) require(speedup>=2.,"M19 measured single-thread wall-clock speedup below 2x");
    require(std::abs(q.uy/ref.uy-1)<.005 && std::abs(q.reaction/ref.reaction-1)<.005 &&
            std::abs(q.ie/ref.ie-1)<.005,"M19 graded bar displacement, reaction or energy");
    require(std::abs(q.energy_error)<.005,"M19 graded bar energy balance");

    m.cfg.threads=4;
    exact(result.state,solve_structural_cpu(m).state);
    m.cfg.steps=128;
    const std::string path="m19_subcycle_restart.bin";
    save_structural_checkpoint(path,solve_structural_cpu(m).state);
    m.cfg.steps=256;
    m.cfg.threads=1;
    const auto resumed=load_structural_checkpoint(path,m);
    std::remove(path.c_str());
    exact(result.state,solve_structural_cpu(m,&resumed).state);

    m=graded(10,200,true);
    m.cfg.subcycle_max_ratio=8;
    const auto wave=measure(m,solve_structural_cpu(m));
    std::cout<<"M19 free wave momentum (kg m/s) "<<wave.initial_momentum<<", change "
             <<wave.momentum-wave.initial_momentum<<", energy imbalance(%) "<<100*wave.energy_error<<"\n";
    require(std::abs(wave.momentum/wave.initial_momentum-1)<1.e-12,"M19 free wave momentum balance");
    require(std::abs(wave.energy_error)<.005,"M19 free wave energy balance");
}

inline void clocks_and_guards() {
    auto m=graded(2,24,false);
    m.cfg.steps=0;
    m.cfg.dt=0;
    m.cfg.tend=1.37e-4;
    m.cfg.sample_every=11;
    m.cfg.damping=5.;
    m.load_body_y={{0,0},{.0001,1.}};
    m.applied.curves={{{0,0},{.0001,1.}}};
    m.applied.nodes.push_back({45,1,0,1});
    m.applied.faces.push_back({SurfaceLoad::Kind::Pressure,{0,1,4,3},0,-1,1.e3});
    const auto off=solve_structural_cpu(m);
    m.cfg.subcycle_max_ratio=1;
    exact(off.state,solve_structural_cpu(m).state);
    m.cfg.subcycle_max_ratio=8;
    const auto on=solve_structural_cpu(m);
    require(on.subcycling.enabled && on.state.step.time==m.cfg.tend &&
            !on.samples.empty() && on.samples[0].step==11,"M19 adaptive CFL, sample grid and termination");
    m.cfg.assembly=AssemblyMode::Atomic;
    const auto fallback=solve_structural_cpu(m);
    require(!fallback.subcycling.enabled && !fallback.subcycling.diagnostic.empty(),
            "M19 unsupported assembly diagnostic");
    m.cfg.subcycle_max_ratio=0;
    exact(fallback.state,solve_structural_cpu(m).state);
}

// Convert selected layers of a one-cell section to conforming prisms
// and tetrahedra. Include projected tets on both sides of ordinary cells.
inline void mixed_and_eroding() {
    auto m=graded(1,24,true);
    auto& a=m.solid;
    const int ne=a.element_count();
    std::vector<int> nodes;
    constexpr int wedges[][6]={{0,4,5,3,7,6},{0,5,1,3,6,2}};
    constexpr int tets[][4]={{0,1,2,6},{0,2,3,6},{0,3,7,6},
                             {0,7,4,6},{0,4,5,6},{0,5,1,6}};
    auto add=[&](int e,SolidForm form,const int* indices) {
        a.forms.push_back(form);
        for (int i=0;i<8;++i)
            nodes.push_back(i<solid_corners(form) ? a.nodes[(indices ? indices[i] : i)*ne+e] : -1);
    };
    for (int e=0;e<ne;++e) {
        if (e==8) {
            for (const auto& w:wedges) add(e,SolidForm::Wedge6_2Pt,w);
        } else if (e==6 || e==10 || e==12) {
            for (const auto& t:tets)
                add(e,e==10 ? SolidForm::Tet4_1Pt : SolidForm::Tet4_NodalPressure,t);
        } else add(e,e==1 ? SolidForm::Hex8_8Pt : SolidForm::Hex8_1Pt,nullptr);
    }
    a.nodes.resize(nodes.size());
    for (int e=0;e<a.element_count();++e)
        for (int i=0;i<8;++i) a.nodes[i*a.element_count()+e]=nodes[e*8+i];
    a.build_adjacency();
    for (auto& y:a.Y0) y=y<.01 ? y*.5 : y-.005;
    m.cfg.dt=0;
    m.cfg.tssfac=.25;
    m.cfg.steps=64;
    const auto baseline=solve_structural_cpu(m);
    for (int ratio:{2,4,8,16}) {
        m.cfg.subcycle_max_ratio=ratio;
        const auto r=solve_structural_cpu(m);
        require(r.subcycling.max_ratio==ratio,"M19 dyadic ratio cap on mixed mesh");
        const auto q=measure(m,r);
        require(std::abs(q.momentum/q.initial_momentum-1)<1.e-12,
                "M19 mixed Hex8, Wedge6, Tet4 and projected Tet4 momentum");
        const double ref=baseline.state.solid_state[6].stress[1];
        require(std::abs(r.state.solid_state[6].stress[1]/ref-1)<.02,"M19 projected tet stress");
    }

    // Timed erosion of the two thin cells releases eight orphan nodes.
    // Their velocities, inertia and free drift must survive a CFL increase.
    m.solid_v.assign(a.node_count(),Vec<double>{0,.25,0});
    m.solid_materials.assign(2,m.cfg);
    m.solid_materials[1].erosion.failtm=3.e-6;
    m.solid_material_id.assign(a.element_count(),0);
    m.solid_material_id[0]=m.solid_material_id[1]=1;
    const auto eroded=solve_structural_cpu(m);
    const auto& s=eroded.state;
    require(!s.solid_alive[0] && !s.solid_alive[1] && s.step.stable_dt>1.e-5 &&
            std::count(s.solid_alive.begin(),s.solid_alive.end(),0)==2,
            "M19 eroded cells must leave the CFL minimum");
    for (int i=0;i<8;++i)
        require(eroded.solid_mass[i]>0 && std::abs(s.solid_u[i].y-.25*s.step.time)<1.e-15 &&
                std::abs(s.solid_v[i].y-.25)<1.e-12,"M19 deleted-cell orphan drift");

    // With a rigid end cap the body and its member nodes are updated
    // together at the fine rate, including after their last host erodes.
    m.rigid_bodies.emplace_back();
    auto& body=m.rigid_bodies.back();
    body.solid_nodes={0,1,2,3};
    body.v_cm.y=.25;
    body.motions.push_back({1,0,{{0,.25},{1,.25}},1.1e-6,3.e-5});
    m.solid_materials[0].erosion.failtm=2.e-5;
    const auto all=solve_structural_cpu(m);
    require(all.subcycling.enabled &&
            std::count(all.state.solid_alive.begin(),all.state.solid_alive.end(),1)==0 &&
            std::abs(all.state.rigid_bodies[0].u_cm.y-.25*all.state.step.time)<1.e-15 &&
            std::abs(all.state.solid_u[0].y-.25*all.state.step.time)<1.e-15,
            "M19 rigid cap, event clipping and complete erosion");
}
} // namespace m19_multirate

inline void m19_subcycling() {
    m19_multirate::benchmark();
    m19_multirate::clocks_and_guards();
    m19_multirate::mixed_and_eroding();
}
