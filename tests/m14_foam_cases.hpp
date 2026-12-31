#pragma once

#include "common/brittle.hpp"
#include "common/foam.hpp"
#include "cpu/structural_cpu.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace m14_foam_test {
using namespace fhy;

inline void require(bool ok,const char* label) {
    if (!ok) throw std::runtime_error(std::string("M14 foam/brittle ")+label);
}
inline void close(double value,double exact,double atol,const char* label) {
    if (!(std::abs(value-exact)<=atol))
        throw std::runtime_error(std::string("M14 ")+label+" expected "+std::to_string(exact)+
                                 " got "+std::to_string(value));
}

constexpr double side=.125,dt=1./1048576.;

template<class T>
struct Trace final : StructuralOutput<T> {
    std::vector<double> stress,compaction,damage,energy,internal;
    Trace() {
        this->schedule.enabled=OutputSchedule::plot;
        this->schedule.every[8]=1;
    }
    void append(const StructuralState<T>& state,const std::vector<SectionForce>&,unsigned) override {
        require(state.solid_alive[0]!=0,"spurious deletion");
        const auto& ip=state.solid_state[0];
        require(std::size_t(state.step.step)==stress.size(),"missing solver step");
        stress.push_back(ip.stress[1]);
        compaction.push_back(state.ext_value(0,0,10));
        damage.push_back(ip.epsp);
        energy.push_back(state.ext_value(0,0,11));
        internal.push_back(ip.ie/(side*side*side));
    }
};

template<class T>
StructuralModel<T> cube(MaterialModel kind,int count,const TimeCurve& motion) {
    StructuralModel<T> m;
    Grid grid{1,1,1};
    grid.width=grid.height=grid.depth=side;
    m.solid=make_bar<T>(grid);
    for (int i=0;i<8;++i) {
        m.solid_bc.push_back(static_cast<unsigned char>(7));
        if (!motion.empty() && m.solid.Y0[i]>0) m.solid_motion.push_back({i,1,motion});
    }
    auto& c=m.cfg;
    c.material=kind;
    c.steps=count;
    c.dt=dt;
    c.rho=200.;
    c.poisson=0.;
    c.q1=c.q2=c.qm=0.;
    return m;
}

template<class T>
void simulate(const StructuralModel<T>& m,bool gpu,Trace<T>& history) {
#ifdef FHY_HAS_CUDA
    if (gpu) {
        solve_structural_gpu_stream<T>(m,nullptr,&history);
        return;
    }
#else
    (void)gpu;
#endif
    solve_structural_cpu_stream<T>(m,nullptr,&history);
}

template<class T>
std::vector<double> foam(MaterialModel kind,bool gpu) {
    constexpr int n=128;
    constexpr double e=1.e7,tc=3.e4;
    const bool crush=kind==MaterialModel::CrushableFoam;
    auto m=cube<T>(kind,2*n,{{0.,0.},{n*dt,-.5*side},{2*n*dt,0.}});
    m.cfg.young=e;
    m.cfg.extended().foam.tc=tc;
    m.cfg.extended().foam.hu=.3;
    m.cfg.hardening=crush ? TimeCurve{{0,78125.},{.25,117187.5},{.5,156250.}}
                          : TimeCurve{{0,0},{.125,250000.},{.25,300000.},{.5,750000.}};
    Trace<T> history;
    simulate(m,gpu,history);
    const auto& s=history.stress;
    require(s.size()==2*n+1,"incomplete foam unloading");
    if (crush) {
        for (int i=n/4;i<=n;++i) {
            const double expected=78125.*(1.+double(i)/n);
            close(-s[i]/expected,1.,.0099,"MAT_063 LCID plateau");
        }
        // Four elastic unloading increments at E return the stress to
        // zero at 48.4375% permanent compression. Further motion reaches TSC.
        close(s[n+1]-s[n],e*.5/n,50.,"MAT_063 elastic unloading");
        close(s[n+4],0.,50.,"MAT_063 permanent set");
        close(history.compaction.back(),.484375,1.e-5,"MAT_063 crush memory");
        close(s.back(),tc,1.,"MAT_063 TSC");
    } else {
        double load=0.,unload=0.;
        for (int i=1;i<=n;++i) {
            load-=.25*(s[i-1]+s[i])/n;
            unload-=.25*(s[n+i-1]+s[n+i])/n;
        }
        close(-s[n],750000.,10.,"MAT_057 LCID");
        require(s[3*n/2]>s[n/2] && s[3*n/2]<0,"MAT_057 unloading branch");
        require(unload>0 && unload<.7*load,"MAT_057 hysteresis");
        close(unload/load,.3,.001,"MAT_057 recovered work");
        close(history.energy.back(),.7*load,10.,"MAT_057 dissipation");
        close(history.internal[n],load,.2,"MAT_057 integrated loading work");
        close(history.internal.back(),.7*load,.2,"MAT_057 integrated loop area");
        close(s.back(),0.,10.,"MAT_057 complete recovery");
    }
    return s;
}

template<class T>
std::vector<double> brittle(bool gpu) {
    constexpr double e=1073741824.,fn=e/1024.,gf=fn*side/1024.;
    constexpr int n=16;
    const double u=side*fn/e;
    auto m=cube<T>(MaterialModel::BrittleDamage,9*n,
                   {{0.,0.},{4*n*dt,4*u},{9*n*dt,-u}});
    m.cfg.young=e;
    m.cfg.extended().brittle={fn,gf,.2,8.*fn,0.};
    Trace<T> history;
    simulate(m,gpu,history);
    const auto& s=history.stress;
    require(s.size()==9*n+1,"incomplete brittle reversal");
    close(*std::max_element(s.begin(),s.end())/fn,1.,.0099,"MAT_096 peak tension");
    for (int i=2;i<=4;++i)
        close(s[i*n]/fn,std::exp(-double(i-1)),.002,"MAT_096 fracture energy");
    require(history.damage.back()>.98,"MAT_096 lost crack history");
    close(s.back()/fn,-1.,.002,"MAT_096 closure");
    close((s[8*n+n/2]-s.back())/(.5*fn),1.,.002,"MAT_096 recovered stiffness");
    return s;
}

// A rotation must convect an existing crack, even as the uncracked
// transverse principal directions change. Exercise the shear and J2 bounds.
inline void crack_planes() {
    constexpr double e=1.e6,fn=1000.,fc=10000.;
    BrittleConfig law{fn,1.,.2,fc,500.};
    double history[27]{},s[6]{},epsp=0.;
    auto update=[&](const double* f) {
        require(brittle_update(law,e,0.,1.,f,{history,1},s,epsp),"MAT_096 polar decomposition");
    };
    const double open[]={1.004,0.,0.,0.,1.,0.,0.,0.,1.};
    update(open);
    const double rotated[]={0.,-1.,0.,1.004,0.,0.,0.,0.,1.};
    update(rotated);
    close(s[1],fn*std::exp(-3.),1.e-8,"MAT_096 rotating crack");
    const double shear[]={1.004,.001,0.,.001,1.,0.,0.,0.,1.};
    update(shear);
    close(s[3],law.fs*(.2+.8*.25*std::exp(-3.)),1.e-8,"MAT_096 shear retention");
    const double transverse[]={1.,0.,0.,0.,1.001,.001,0.,.001,1.001};
    update(transverse);
    close(history[19],2.*fn,1.e-8,"MAT_096 second crack");
    const double close_crack[]={.98,0.,0.,0.,1.,0.,0.,0.,1.};
    update(close_crack);
    close(s[1]-s[0],fc,1.e-8,"MAT_096 compression yield");

    // Under free uniaxial stress at nonzero Poisson ratio, a second
    // crack at 45 degrees in the YZ plane must leave the X normal fixed.
    double h[27]{},damage=0.;
    constexpr double nu=.25,extension=.002;
    const double lateral=1.-nu*extension,axial=1.+extension;
    const double f1[]={axial,0.,0.,0.,lateral,0.,0.,0.,lateral};
    const double a=.5*(axial+lateral),b=.5*(axial-lateral);
    const double f2[]={lateral,0.,0.,0.,a,b,0.,b,a};
    for (const auto* f:{f1,f2})
        require(brittle_update(law,e,nu,1.,f,{h,1},s,damage),"MAT_096 coupled stress");
    close(h[18],2.*fn,1.e-8,"MAT_096 retained X plane");
    close(h[19],2.*fn,1.e-8,"MAT_096 tilted YZ plane");
    close(h[20],0.,0.,"MAT_096 unexpected third crack");
    close(s[0],0.,1.e-8,"MAT_096 traction-free X");
    close(s[4],.5*fn*std::exp(-1.),1.e-8,"MAT_096 coupled shear");
}

inline void off_axis_foam() {
    const TimePoint curve[]={{0.,0.},{.5,100.},{0.,1.},{1.,2.}};
    DynamicStrength table{0.,0.,{0,2},{}};
    FoamConfig law{10.,.3,2.,0.};
    double h[15]{},s[6]{},epsp=0.;
    constexpr double e=1000.;
    const double old[]={1.,0.,0.,0.,1.,0.,0.,0.,1.};
    // Nominal-to-Cauchy conversion under transverse compression.
    const double f[]={.5,0.,0.,0.,1.,0.,0.,0.,1.2};
    require(foam_update(MaterialModel::LowDensityFoam,law,table,curve,e,old,f,1.,
                        {h,1},s,epsp),"MAT_057 biaxial stress");
    close(s[0],-100./1.2,1.e-10,"MAT_057 nominal to Cauchy");
    close(s[2],10.,1.e-10,"MAT_057 TC");
    close(h[10],25.*.3/(.3+2.*.7),1.e-10,"MAT_057 SHAPE");
    const double start[]={-.5,0.,0.},end[]={-.5,0.,.2};
    close(foam_detail::tensile_work(10.,e,start,end),5.*(.2-.0025),1.e-12,
          "MAT_057 capped tensile work");

    table.rate={2,4};
    law.damp=.1;
    double crushed[15]{};
    const double rotate[]={0.,-1.,0.,.5,0.,0.,0.,0.,1.};
    require(foam_update(MaterialModel::CrushableFoam,law,table,curve,e,old,rotate,1.,
                        {crushed,1},s,epsp,curve,.25),"MAT_063 rotated compression");
    close(s[1],-150.-12.5,1.e-10,"MAT_063 rate and damping");
    close(crushed[9],.35,1.e-10,"MAT_063 material-frame compaction");
}

// Four independent free vertical DOFs under uniform pressure. The load
// crosses the foam yield / slope break, so equilibrium requires an
// actual M12 tangent solve at all eight quadrature points.
template<class T>
void force_control(MaterialModel kind) {
    auto m=cube<T>(kind,0,{});
    m.solid.forms={SolidForm::Hex8_8Pt};
    m.applied.curves={{{0.,0.},{1.,1.}}};
    m.implicit.enabled=true; m.implicit.imflag=1; m.implicit.dt0=.25;
    m.implicit.nsolvr=2;
    m.cfg.tend=1.; m.cfg.young=1.e6;
    const bool brittle_case=kind==MaterialModel::BrittleDamage;
    const bool crush=kind==MaterialModel::CrushableFoam;
    const double strain=brittle_case ? .001 : .15;
    const double stress=brittle_case ? 1200. : crush ? 25000. : 12500.;
    if (brittle_case) {
        m.implicit.post_modal=1;
        m.cfg.extended().brittle={1000.,1.,.2,10000.,500.};
        m.cfg.poisson=.25;
    } else {
        m.cfg.extended().foam.tc=1.e5;
        m.cfg.hardening=crush ? TimeCurve{{0.,10000.},{.5,60000.}}
                              : TimeCurve{{0.,0.},{.1,10000.},{.5,30000.}};
    }
    for (int i=0;i<8;++i) if (m.solid.Y0[i]>0) {
        m.solid_bc[i]=static_cast<unsigned char>(FixX|FixZ);
        m.applied.nodes.push_back({i,1,0,-stress*side*side*.25});
    }
    auto verify=[&](const StructuralState<T>& state) {
        require(state.unified.implicit_steps==4 && state.solid_ip_state.size()==8,
                "implicit full integration");
        for (const auto& ip:state.solid_ip_state) {
            close(ip.kc.V0,side*side*side,1.e-8,"implicit reference volume");
            close(ip.stress[1]/stress,-1.,.001,"implicit coupon stress");
        }
        for (int i=0;i<8;++i) if (m.solid.Y0[i]>0)
            close(state.solid_u[i].y/(side*strain),-1.,.001,"implicit coupon displacement");
    };
    const auto cpu=solve_structural_cpu(m);
    verify(cpu.state);
    if (brittle_case)
        require(cpu.intact_frequencies.size()==1 && cpu.intact_frequencies[0]>0 &&
                cpu.modes.size()==1 && cpu.modes[0].frequency>0,"MAT_096 post-load modes");
#ifdef FHY_HAS_CUDA
    if (structural_gpu_available()) {
        m.implicit.solver="pcg";
        verify(solve_structural_gpu(m).state);
    }
#endif
}

template<class T>
void run() {
    for (auto kind:{MaterialModel::CrushableFoam,MaterialModel::LowDensityFoam,MaterialModel::BrittleDamage}) {
        force_control<T>(kind);
        auto test=[&](bool gpu) { return kind==MaterialModel::BrittleDamage ? brittle<T>(gpu) : foam<T>(kind,gpu); };
#ifdef FHY_HAS_CUDA
        const auto cpu=test(false);
        if (structural_gpu_available()) {
            const auto gpu=test(true);
            for (std::size_t i=0;i<cpu.size();++i)
                close(cpu[i],gpu[i],sizeof(T)==4 ? 1. : 1.e-5,"CPU/CUDA stress path");
        }
#else
        test(false);
#endif
    }
}
} // namespace m14_foam_test

inline void m14_foam_cases() {
    m14_foam_test::crack_planes();
    m14_foam_test::off_axis_foam();
    m14_foam_test::run<float>();
    m14_foam_test::run<double>();
}
