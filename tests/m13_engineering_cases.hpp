#pragma once

#include "cpu/structural_cpu.hpp"
#include "io/k_reader.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace m13_engineering {
using namespace fhy;

inline void require(bool condition,const char* message) {
    if (!condition) throw std::runtime_error(message);
}

template<class T>
StructuralModel<T> example(const char* name) {
    const auto path=(std::filesystem::path(M13_EXAMPLES)/name).string();
    const auto report=check_k_deck(path);
    require(report.unsupported_blockers.empty() && report.compat_ignored.empty(),
            "M13 example preflight");
    return load_k_deck<T>(path);
}

template<class T>
StructuralResult<T> run(const StructuralModel<T>& m,bool gpu,StructuralOutput<T>* trace=nullptr) {
#ifdef FHY_HAS_CUDA
    if (gpu) return solve_structural_gpu_stream<T>(m,nullptr,trace);
#else
    (void)gpu;
#endif
    return solve_structural_cpu_stream<T>(m,nullptr,trace);
}

// Sum physical kinetic, internal and hourglass work at completed steps.
// Neither prescribed work nor mass scaling is present in the Taylor deck.
template<class T>
struct TaylorEnergy final : StructuralOutput<T> {
    std::vector<T> mass;
    double initial=0, total=0, kinetic=0, drift=0;
    explicit TaylorEnergy(const StructuralModel<T>& m) {
        double dt=0;
        mass=lump_mass(m.solid,Material<T>(m.cfg),dt);
        this->schedule.enabled=OutputSchedule::plot;
        this->schedule.every[8]=50;
    }
    void append(const StructuralState<T>& s,const std::vector<SectionForce>&,unsigned) override {
        kinetic=0;
        for (std::size_t i=0;i<mass.size();++i)
            kinetic+=.5*mass[i]*dot(s.solid_v[i],s.solid_v[i]);
        total=kinetic;
        for (const auto& h:s.solid_state) total+=h.ie+h.hg;
        if (s.step.step==0) initial=kinetic;
        require(initial>0 && std::isfinite(total),"Taylor invalid energy");
        drift=std::max(drift,std::abs(total/initial-1));
    }
};

// Quarter cylinder with symmetry planes x=0, y=0. The z=0 face is free
// to slide radially on a rigid plane. Its initial axial rate is zero.
template<class T>
std::array<double,5> taylor(bool gpu) {
    auto m=example<T>("m13_taylor_jc.k");
    m.cfg.threads=2;
    require(m.cfg.material==MaterialModel::JohnsonCook && m.cfg.extended().eos.model==EosModel::Gruneisen,
            "Taylor material and EOS");
    TaylorEnergy<T> energy(m);
    const auto result=run<T>(m,gpu,&energy);
    const auto& s=result.state;
    double length=0,foot=0,temperature=0,plastic=0;
    for (int i=0;i<m.solid.node_count();++i) {
        const auto u=s.solid_u[i];
        length=std::max(length,double(m.solid.Z0[i])+u.z);
        if (m.solid.Z0[i]==0) {
            require(u.z==0,"Taylor support penetration");
            foot=std::max(foot,std::hypot(double(m.solid.X0[i])+u.x,double(m.solid.Y0[i])+u.y));
        }
    }
    for (int e=0;e<m.solid.element_count();++e) {
        require(s.solid_alive[e]!=0,"Taylor unexpected failure");
        for (int p=0;p<std::max(1,solid_extra_ips(m.solid.form(e)));++p) {
            temperature=std::max(temperature,double(s.ext_value(e,p,2))-m.cfg.extended().jc.tr);
            plastic=std::max(plastic,double(s.ext_value(e,p,0)));
        }
    }
    length/=.0324;
    foot/=.0032;
    std::cout<<"Taylor L/L0 "<<length<<" R/R0 "<<foot<<" dT "<<temperature
             <<" epsp "<<plastic<<" max energy drift "<<energy.drift<<'\n';
    require(length>=.65 && length<=.85 && foot>=1.35 && foot<=2.,"Taylor mushroom geometry");
    require(temperature>100 && plastic>0,"Taylor heating and plastic strain");
    require(energy.drift<.02 && energy.kinetic<.01*energy.initial,"Taylor energy and arrest");
    return {length,foot,temperature,plastic,energy.total};
}

// Clamped steel plate and a guided square-ended rigid steel striker.
// Use the same eroding two-pass contact engine as a keyword interface.
// Only the striker's z velocity is free. No prescribed impulse, initial
// damage, spall cutoff or supplementary strain deletion is applied.
template<class T>
std::array<double,4> plate(bool gpu) {
    constexpr double thick=.001, punch=.003, length=.010, speed=700, gap=.0001;
    StructuralModel<T> m;
    Grid grid;
    grid.nx=grid.ny=12;
    grid.nz=3;
    grid.width=grid.height=.012;
    grid.depth=thick;
    m.solid=make_bar<T>(grid);
    m.solid.forms.assign(m.solid.element_count(),SolidForm::Hex8_8Pt);
    for (int i=0;i<m.solid.node_count();++i) {
        m.solid.Y0[i]-=T(.5*grid.height);
        const bool rim=std::abs(m.solid.X0[i])==T(.5*grid.width) ||
                       std::abs(m.solid.Y0[i])==T(.5*grid.height);
        m.solid_bc.push_back(static_cast<unsigned char>(rim?7:0));
    }
    auto& c=m.cfg;
    c.material=MaterialModel::JohnsonCook;
    c.rho=7830; c.young=2.e11; c.poisson=.30;
    c.tend=6.e-6; c.tssfac=.20;
    auto& j=c.extended().jc;
    j.a=792.e6; j.b=510.e6; j.n=.26; j.c=.014; j.m=1.03; j.tm=1793; j.tr=293; j.cp=477;
    j.d1=.05; j.d2=3.44; j.d3=-2.12; j.d4=.002; j.d5=.61;
    auto& eos=c.extended().eos;
    eos.model=EosModel::Gruneisen;
    eos.sound=4570; eos.s1=1.49; eos.gamma=1.93; eos.a=.5;
    auto& b=m.rigid_bodies.emplace_back();
    b.pid=2;
    b.v_cm.z=-speed;
    b.locks=static_cast<unsigned char>(FixX|FixY|FixRX|FixRY|FixRZ);
    const double volume=punch*punch*length;
    for (int i=0;i<8;++i) {
        const Vec<double> x{punch*(i%4==1 || i%4==2?.5:-.5),punch*(i%4>=2?.5:-.5),
                            .5*thick+gap+(i>=4?length:0)};
        b.points.push_back({x,volume*c.rho/8});
    }
    for (int i=0;i<6;++i) {
        ContactFace face{};
        face.volume=volume;
        face.bulk=c.young/(3*(1-2*c.poisson));
        for (int k=0;k<4;++k) face.p[k]={contact_faces(8)[i][k],0};
        m.rigid_contact_faces.emplace_back(2,face);
    }
    auto& law=m.contacts.emplace_back();
    law.id=1; law.ssid=1; law.msid=2; law.sstyp=law.mstyp=3;
    law.eroding=true; law.soft=1;
    const auto r=run(m,gpu);
    const auto& s=r.state;
    double damage=0;
    int lost=0;
    for (int e=0;e<m.solid.element_count();++e) {
        double local=0;
        for (int p=0;p<8;++p) local=std::max(local,double(s.ext_value(e,p,1)));
        damage=std::max(damage,local);
        if (!s.solid_alive[e]) {
            require(local>=1,"Plate element eroded before J-C fracture");
            ++lost;
        }
    }
    // A drop in speed alone would also occur in a rebound. Require an
    // open central 2 x 2 mm section through all three layers of the plate.
    for (int layer=0;layer<grid.nz;++layer) {
        for (int y=grid.ny/2-1;y<=grid.ny/2;++y) for (int x=grid.nx/2-1;x<=grid.nx/2;++x)
            require(!s.solid_alive[x+grid.nx*(layer+grid.nz*y)],"Plate has no through-hole");
    }
    const auto& rigid=s.rigid_bodies.at(0);
    const double residual=-rigid.v_cm.z, travel=-rigid.u_cm.z;
    std::cout<<"Plate D "<<damage<<" eroded "<<lost<<" residual m/s "<<residual
             <<" travel m "<<travel<<'\n';
    require(damage>=1 && lost>0 && lost<m.solid.element_count(),"Plate fracture and erosion");
    require(r.peak_contact_force.at(0).z>0 && residual>0 && residual<speed && travel>gap+thick,
            "Plate perforation and striker deceleration");
    return {damage,double(lost),residual,travel};
}

template<class T>
struct Preload final : StructuralOutput<T> {
    StructuralState<T> gravity;
    Preload() {
        this->schedule.enabled=OutputSchedule::plot;
        this->schedule.every[8]=10;
    }
    void append(const StructuralState<T>& s,const std::vector<SectionForce>&,unsigned) override {
        if (s.unified.phase==UnifiedState::Phase::Static) gravity=s;
    }
};

// Only gravity and the impedance faces contribute external work on the
// four vertical sides. Subtract gravity work over the explicit interval
// to measure the net energy taken out by the non-reflecting boundaries.
template<class T>
std::array<double,4> ssi(bool gpu) {
    auto m=example<T>("m13_geotech_ssi.k");
    m.database.enabled=true;
    Preload<T> trace;
    const auto r=run<T>(m,gpu,&trace);
    const auto& s=r.state;
    const auto& pre=trace.gravity;
    require(pre.step.time==.01 && pre.unified.implicit_steps==4 &&
            s.unified.implicit_steps==4 && s.unified.phase==UnifiedState::Phase::Explicit &&
            s.step.time==m.cfg.tend,"SSI implicit gravity to explicit pulse handoff");
    double absorbed=0,settlement=0,tilt=0,plastic=0;
    for (int i=0;i<m.solid.node_count();++i) {
        const auto p=pre.solid_u[i], u=s.solid_u[i];
        if (std::max(std::abs(m.solid.X0[i]),std::abs(m.solid.Y0[i]))>T(.6)) {
            const double gravity_work=-9.81*r.solid_mass[i]*(u.z-p.z);
            absorbed+=gravity_work-(s.dynamics.nodes[i].work-pre.dynamics.nodes[i].work);
        }
        if (m.solid.Z0[i]>T(2)) {
            settlement-=.25*p.z;
            // Difference of mean vertical displacements on opposing
            // sides of the pile head, divided by its 0.25 m width.
            tilt+=(m.solid.X0[i]<0 ? .5 : -.5)*(u.z-p.z)/.25;
        }
    }
    for (int e=0;e<m.solid.element_count();++e) {
        if (m.material(e).material!=MaterialModel::MohrCoulomb) continue;
        for (int p=0;p<8;++p)
            plastic=std::max(plastic,double(s.ext_value(e,p,0))-pre.ext_value(e,p,0));
    }
    std::cout<<"SSI preload m "<<settlement<<" NRB J "<<absorbed
             <<" soil epsp "<<plastic<<" head rotation "<<tilt<<'\n';
    require(settlement>0 && absorbed>0 && plastic>0 && std::abs(tilt)>1.e-5,
            "SSI settlement, absorption, plastic flow and pile bending");
    return {settlement,absorbed,plastic,tilt};
}

struct Metrics {
    std::array<double,5> rod;
    std::array<double,4> target,soil;
};

template<class T>
Metrics suite(bool gpu) {
    std::cout<<(gpu?"CUDA":"CPU")<<" FP"<<sizeof(T)*8<<'\n';
    return {taylor<T>(gpu),plate<T>(gpu),ssi<T>(gpu)};
}

inline void parity(const Metrics& ref,const Metrics& test) {
    const auto compare=[](const auto& a,const auto& b,const char* message) {
        for (std::size_t i=0;i<a.size();++i)
            require(std::abs(a[i]-b[i])<.01*std::abs(a[i]),message);
    };
    compare(ref.rod,test.rod,"Taylor parity");
    compare(ref.target,test.target,"Plate parity");
    compare(ref.soil,test.soil,"SSI parity");
}
} // namespace m13_engineering

inline void test_m13_engineering() {
    using namespace m13_engineering;
    const auto ref=suite<double>(false);
    parity(ref,suite<float>(false));
#ifdef FHY_HAS_CUDA
    if (fhy::structural_gpu_available()) {
        parity(ref,suite<double>(true));
        parity(ref,suite<float>(true));
    }
#endif
}
