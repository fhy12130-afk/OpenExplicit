#pragma once

#include "common/structural_setup.hpp"
#include "common/subcycling.hpp"
#include "cpu/structural_cpu.hpp"
#ifdef FHY_ENABLE_CUDA
#include "gpu/structural_gpu.hpp"
#include "io/k_reader.hpp"
#endif
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>

namespace m22_multirate {
using namespace fhy;

inline void check(bool ok,const char* message) {
    if (!ok) throw std::runtime_error(message);
}

// Two thin layers transitioning to a uniform 50 mm mesh. Launch a free
// axial wave with no applied work, viscosity or hourglass damping.
template<class T>
StructuralModel<T> graded(int side,int coarse,double fine) {
    StructuralModel<T> m;
    m.cfg.rho=1000.;
    m.cfg.young=1.e9;
    m.cfg.poisson=m.cfg.q1=m.cfg.q2=m.cfg.qm=0;
    m.cfg.dt=.5*fine/1000.;
    m.cfg.steps=128;
    m.cfg.sample_every=0;
    m.database.enabled=true;
    auto& a=m.solid;
    a=make_bar<T>({side,coarse+2,side,0,.05*side,2*fine+.05*coarse,.05*side});
    m.solid_bc.assign(a.node_count(),0);
    m.solid_v.resize(a.node_count());
    for (int i=0;i<a.node_count();++i) {
        const int j=i/((side+1)*(side+1));
        const double y=j<=2 ? j*fine : 2*fine+(j-2)*.05;
        a.Y0[i]=T(y);
        if (y<.5) m.solid_v[i].y=T(.05*(1+std::cos(std::acos(-1.)*y/.5)));
    }
    return m;
}

struct HostMap {
    template<class V> auto operator()(V& v) const { return v.empty() ? nullptr : v.data(); }
    template<class U> U* scalar(U& x) const { return &x; }
};

template<class T>
double energy_error(const StructuralModel<T>& m,const StructuralResult<T>& r) {
    const auto& s=r.state;
    double initial=0,energy=0,work=0;
    for (const auto& e:s.solid_state) energy+=e.ie;
    for (std::size_t i=0;i<s.solid_v.size();++i) {
        const double mass=r.solid_mass[i];
        if (!m.solid_v.empty()) initial+=.5*mass*dot(m.solid_v[i],m.solid_v[i]);
        energy+=.5*mass*dot(s.solid_v[i],s.solid_v[i]);
        work+=s.dynamics.nodes.at(i).work;
    }
    return std::abs(energy-initial-work)/(initial+std::abs(work));
}

inline void common() {
    using namespace structural_detail;
    using Plan=Subcycling<double>;
    auto m=graded<double>(1,20,.005);
    m.cfg.subcycle_max_ratio=8;
    m.solid_bc[8]=FixX;
    HostMap map;
    Workspace<double> w(m,nullptr,1);
    const auto v=w.view(map);
    Plan p(m,v);
    w.clock.step.stable_dt=5.e-6;
    for (int e=0;e<v.es;++e) v.stable[e]=e<2 ? 5.e-6 : 5.e-5;
    const int cap=p.plan(v);
    check(cap==3 && p.classify(v,cap) && !p.classify(v,cap),"M22 unexpected tier rebuild");
    check(p.top()==3 && p.tier(0).elements.size()==2 && p.tier(1).elements.size()==1 &&
          p.tier(2).elements.size()==1 && p.tier(3).elements.size()==18,"M22 smoothed levels");
    for (int k=1;k<=p.top();++k) {
        const auto clock=p.interval(v,0,k);
        check(p.tier(k).finer.size()==4 && clock.step.dt==(1<<k)*m.cfg.dt &&
              clock.step.time==clock.step.dt && clock.start==0,"M22 interval or interface");
    }
    auto a=p.tier(1).finer.front();
    check(a.node==8,"M22 fine/coarse node ordering");
    const int* levels=p.element_levels().data();
    int corner=-1;
    for (int j=v.solid.ptr[a.node];j<v.solid.ptr[a.node+1];++j) {
        const int slot=v.solid.idx[j];
        if (levels[slot%v.es]==1) corner=slot;
        else v.corner_force[slot].x=17;
    }
    check(corner>=0,"M22 missing coarse resistance");
    a.first.x=2;
    v.solid.v[a.node].x=4;
    v.corner_force[corner].x=3;
    Plan::interface_velocity(v,levels,1,a,true);
    check(v.solid.v[a.node].x==3 && a.correction.x==3,"M22 midpoint velocity or split resistance");
    v.corner_force[corner].x=8;
    Plan::interface_velocity(v,levels,1,a,false);
    check(v.solid.v[a.node].x==4 && a.correction.x==5,"M22 interface delta");
    v.solid.force[a.node].x=25;
    Plan::correct(v,a,true);
    check(v.solid.force[a.node].x==30,"M22 missing impulse correction");
    v.dynamics.nodes[a.node].reaction.x=30;
    Plan::correct(v,a,false);
    check(v.solid.force[a.node].x==25 && v.dynamics.nodes[a.node].reaction.x==25,
          "M22 impulse leaked into output");
    v.alive[1]=0;
    v.stable[18]=5.e-6;
    check(p.classify(v,cap) && p.element_levels()[1]==-1 && p.element_levels()[18]==0 &&
          p.element_levels()[17]==1,"M22 erosion or CFL reclassification");
    check(Plan::candidate(true,true,1.,1.e-8,4)==0 && Plan::candidate(true,false,1.,1.e-8,4)==4,
          "M22 pinned or ratio-16 classification");

    auto wave=graded<double>(2,24,.0025);
    for (int k=1;k<=4;++k) {
        const int ratio=1<<k;
        wave.cfg.subcycle_max_ratio=ratio;
        const auto r=solve_structural_cpu(wave);
        // Two fine layers, k-1 transition layers, the rest on the
        // slowest grid. Each layer contains four independent cells.
        const auto expected=std::uint64_t(4*(2*ratio+(ratio-2)+(25-k))*(128/ratio));
        const auto& stats=r.subcycling;
        const auto balance=energy_error(wave,r);
        check(stats.enabled && stats.max_ratio==ratio && stats.evaluations==expected &&
              (ratio==2 ? std::abs(stats.eval_savings_pct-50.*24/26)<1.e-10 :
                          stats.eval_savings_pct>=60.) && balance<.005,
              "M22 CPU subcycle count, savings or energy balance");
        std::cout<<"M22 CPU graded mesh, ratio "<<ratio<<", saved "<<stats.eval_savings_pct
                 <<"%, energy imbalance "<<balance<<'\n';
    }
}

#ifdef FHY_ENABLE_CUDA
template<class T>
double field_error(const std::vector<Vec<T>>& ref,const std::vector<Vec<T>>& actual) {
    check(!ref.empty() && ref.size()==actual.size(),"M22 CUDA field dimensions");
    double error=0,scale=0;
    for (std::size_t i=0;i<ref.size();++i) {
        const auto diff=ref[i]-actual[i];
        const double d=dot(diff,diff),r=dot(ref[i],ref[i]);
        check(std::isfinite(d+r),"M22 nonfinite CUDA field");
        error=std::max(error,d);
        scale=std::max(scale,r);
    }
    return std::sqrt(error/(scale>0 ? scale : 1.));
}

template<class T>
void compare(StructuralModel<T> m,int limit,int fine_cells) {
    m.database.enabled=true;
    m.cfg.assembly=AssemblyMode::Gather;
    const double tol=sizeof(T)==8 ? 1.e-10 : 1.e-4;
    const auto base=solve_structural_gpu(m);
    for (int ratio=2;ratio<=limit;ratio*=2) {
        m.cfg.subcycle_max_ratio=ratio;
        const auto cpu=solve_structural_cpu(m);
        const auto gpu=solve_structural_gpu(m);
        const auto& stats=gpu.subcycling;
        const auto& c=cpu.state;
        const auto& g=gpu.state;
        check(stats.enabled && stats.max_ratio==ratio && stats.evaluations==cpu.subcycling.evaluations &&
              stats.tier_counts==cpu.subcycling.tier_counts && cpu.samples.size()==gpu.samples.size() &&
              c.step.time==g.step.time && c.solid_alive==g.solid_alive,"M22 CUDA tier or clock mismatch");
        // All coarse cells skip exactly half of the ticks at cap two.
        const double two_rate_limit=50.*(1.-double(fine_cells)/m.solid.element_count());
        check(ratio==2 ? std::abs(stats.eval_savings_pct-two_rate_limit)<1.e-10 :
                         stats.eval_savings_pct>=60.,"M22 CUDA evaluation savings");
        const double error=std::max({field_error(c.solid_u,g.solid_u),field_error(c.solid_v,g.solid_v),
                                      field_error(c.subcycle_force,g.subcycle_force)});
        const double balance=energy_error(m,gpu);
        std::cout<<"M22 CUDA FP"<<8*sizeof(T)<<", "<<m.solid.element_count()<<" cells, ratio "<<ratio
                 <<", relative field error "<<error<<", energy imbalance "<<balance
                 <<", saved "<<stats.eval_savings_pct<<"%, loop seconds "<<base.loop_seconds
                 <<" / "<<gpu.loop_seconds<<'\n';
        check(error<tol && balance<.005,"M22 CUDA field accuracy or energy imbalance");
        if (ratio==limit) {
            auto partial=m;
            partial.cfg.steps=g.step.step/2;
            const auto halfway=solve_structural_gpu(partial);
            const auto resumed=solve_structural_gpu(m,&halfway.state);
            check(field_error(g.solid_v,resumed.state.solid_v)<tol &&
                  field_error(g.subcycle_force,resumed.state.subcycle_force)<tol,
                  "M22 CUDA subcycle restart lost interface state");
        }
    }
}

template<class T>
void erosion() {
    auto m=graded<T>(1,24,.005);
    m.cfg.dt=0;
    m.cfg.tssfac=.4;
    m.cfg.steps=57;
    m.cfg.sample_every=11;
    m.cfg.subcycle_max_ratio=8;
    m.solid_materials.assign(2,m.cfg);
    m.solid_materials[1].erosion.failtm=4.7e-5;
    m.solid_material_id.assign(m.solid.element_count(),0);
    m.solid_material_id[0]=m.solid_material_id[1]=1;
    m.load_body_y={{0,0},{.00005,2.}};
    m.applied.curves={{{0,0},{.0001,1.}}};
    m.applied.nodes.push_back({45,1,0,1});
    const auto cpu=solve_structural_cpu(m);
    const auto gpu=solve_structural_gpu(m);
    const auto& s=gpu.state;
    const double tol=sizeof(T)==8 ? 1.e-10 : 1.e-4;
    check(gpu.subcycling.enabled && gpu.subcycling.evaluations==cpu.subcycling.evaluations &&
          !s.solid_alive[0] && !s.solid_alive[1] && s.step.stable_dt>1.e-5 &&
          gpu.samples.size()==6 && gpu.samples.front().step==11 && gpu.samples.back().step==57 &&
          field_error(cpu.state.solid_v,s.solid_v)<tol && field_error(cpu.state.solid_u,s.solid_u)<tol,
          "M22 CUDA adaptive CFL, sample clipping or erosion handoff");
}

template<class T>
void device() {
    auto m=load_k_deck<T>(std::string(M22_EXAMPLES)+"/m19_graded_subcycle.k");
    compare(m,8,2);
    compare(graded<T>(10,200,.0025),16,200);
    erosion<T>();
    m.cfg.assembly=AssemblyMode::Atomic;
    m.cfg.subcycle_max_ratio=4;
    bool rejected=false;
    try { (void)solve_structural_gpu(m); }
    catch (const std::invalid_argument&) { rejected=true; }
    check(rejected,"M22 CUDA Atomic subcycling accepted");
}
#endif
} // namespace m22_multirate

inline bool env_required_cuda() {
#ifdef _MSC_VER
    char* value=nullptr;
    std::size_t len=0;
    const bool ok=_dupenv_s(&value,&len,"OPENEXPLICIT_REQUIRE_CUDA")==0 && value && std::string(value)=="1";
    std::free(value);
    return ok;
#else
    const char* required=std::getenv("OPENEXPLICIT_REQUIRE_CUDA");
    return required && std::string(required)=="1";
#endif
}

inline void test_m22_cuda() {
    m22_multirate::common();
#ifdef FHY_ENABLE_CUDA
    if (fhy::structural_gpu_available()) {
        m22_multirate::device<double>();
        m22_multirate::device<float>();
        return;
    }
#endif
    if (env_required_cuda())
        throw std::runtime_error("OPENEXPLICIT_REQUIRE_CUDA=1 requires a CUDA build and a usable GPU");
    std::cout<<"M22 CUDA device tests skipped (CUDA build or device unavailable)\n";
}
