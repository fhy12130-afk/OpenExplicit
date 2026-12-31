#pragma once

#include "common/discrete.hpp"
#include <cmath>
#include <cstdint>
#include <stdexcept>

namespace m7_line {
using namespace fhy;
using V=Vec<double>;

inline void check(bool ok,const char* what) {
    if (!ok) throw std::runtime_error(what);
}

inline void near(double x,double ref,const char* what) {
    check(std::abs(x-ref)<=2e-10*std::max(1e-8,std::abs(ref)),what);
}

// Equal and opposite end rotations give uniform curvature without mean
// shear or axial stretch. Use an independent elastic and plastic section
// calculation, so a plausible transient alone cannot pass these checks.
inline V couple(const BeamMaterial<double>& m,V curvature) {
    const BeamElement<double> beam{0,1,m};
    const V chord{.05,0,0};
    auto state=make_beam_state(beam,chord);
    unsigned char alive=1;
    BeamForces<double> f{};
    const double step=advance_beam(beam,chord,curvature*(-.025),curvature*.025,
                                   1.,state,alive,f);
    check(alive && step>0 && std::isfinite(step),"beam section step");
    return f.moment[1];
}

inline void sections() {
    BeamMaterial<double> m;
    m.E=200.e9; m.nu=.3; m.rho=7850; m.sigy=350.e6; m.etan=0; m.fs_fail=0;
    m.cst=0; m.b=.04; m.h=.06; m.shrf=5./6;
    const double A=m.b*m.h, Iy=A*m.h*m.h/12, Iz=A*m.b*m.b/12;
    // Infinite Saint-Venant series for the 3:2 rectangle.
    const double J=7.517211220820938e-7;
    const double k=.001;
    const int rules[]={2,3,4,5};
    for (int qr : rules) {
        set_rectangular_quadrature(m,qr);
        near(m.area(),A,"rectangle area");
        near(m.torsion(),J,"rectangle Saint-Venant J");
        near(couple(m,{0,k,0}).y,m.E*Iy*k,"rectangle M_y");
        near(couple(m,{0,0,k}).z,m.E*Iz*k,"rectangle M_z");
        near(couple(m,{k,0,0}).x,m.shear()*J*k,"rectangle torsion");
    }
    set_rectangular_composite(m);
    near(couple(m,{0,1,0}).y,m.sigy*A*m.h/4,"fully plastic M_y");
    near(couple(m,{0,0,1}).z,m.sigy*A*m.b/4,"fully plastic M_z");

    BeamMaterial<double> section;
    section.elform=2; section.A=A; section.Iss=Iy; section.Itt=Iz; section.J=J;
    near(couple(section,{0,k,0}).y,section.E*Iy*k,"resultant M_y");
    near(couple(section,{0,0,k}).z,section.E*Iz*k,"resultant M_z");
    near(couple(section,{k,0,0}).x,section.shear()*J*k,"resultant torsion");

    BeamMaterial<double> pipe;
    pipe.D=.05; pipe.inner=.04;
    const double pi=std::acos(-1.);
    const double I=pi*(std::pow(pipe.D,4)-std::pow(pipe.inner,4))/64;
    near(pipe.area(),pi*(.05*.05-.04*.04)/4,"annulus area");
    near(couple(pipe,{0,k,0}).y,pipe.E*I*k,"annulus I");
    near(couple(pipe,{k,0,0}).x,pipe.shear()*2*I*k,"annulus J");
}

inline void axial() {
    BeamElement<double> b{0,1};
    auto& m=b.mat;
    m.elform=3; m.A=1.4e-4; m.E=200.e9; m.fs_fail=.002;
    const TimeCurve points={{0,400.e6},{.01,420.e6}};
    m.dynamic={.005,1.,{0,2},{}};
    auto s=make_beam_state(b,{1,0,0});
    BeamForces<double> f{};
    unsigned char alive=1;
    advance_beam(b,{1.005,0,0},{9,3,1},{-1,4,7},1.,s,alive,f,points.data());
    const double dp=(1e9-2*400e6)/(200e9+2*2e9);
    near(s.fiber[0].epsp,dp,"rate-dependent MAT_024 truss");
    near(f.force[1].x,2*(400e6+2e9*dp)*m.A,"truss table force");
    check(beam_gyration2(m)==0 && dot(f.moment[0],f.moment[0])==0,"truss moments");
    advance_beam(b,{1.01,0,0},{},{},1.,s,alive,f,points.data());
    check(!alive && f.force[0].x==0 && f.force[1].x==0,"truss failure");

    m.elform=6; m.f0=1e5; m.volume=.0007; m.dynamic={}; m.cable={0,2};
    const TimeCurve curve={{-.01,-1e9},{.01,1e9}};
    s=make_beam_state(b,{2,0,0});
    alive=1;
    near(beam_mass(b,2.),m.volume*m.rho,"cable VOL");
    advance_beam(b,{2,0,0},{},{},0,s,alive,f,curve.data());
    near(f.force[1].x,m.f0,"immediate prestress");
    m.tramp=.02;
    advance_beam(b,{2.01,0,0},{},{},.01,s,alive,f,curve.data(),.01);
    near(f.force[1].x,.5*m.f0+m.A*.5e9,"tabulated cable prestress ramp");
    advance_beam(b,{1.98,0,0},{},{},.01,s,alive,f,curve.data(),.02);
    check(alive && f.force[1].x==0,"slack tabulated cable");
    const double step=advance_beam(b,{},{},{},.01,s,alive,f,curve.data(),.03);
    check(step>0 && alive && f.force[1].x==0,"coincident slack cable");
    advance_beam(b,{0,2,0},{},{},.01,s,alive,f,curve.data(),.04);
    near(f.force[1].y,m.f0,"cable retension after slack");
}

inline void discrete() {
    DiscreteElement<double> e{0,1};
    e.dro=2; e.kind=4; e.scale=2; e.pf=3; e.curve={0,3}; e.rate_scale={3,5};
    const TimeCurve table={{-.01,-100.},{0,0},{.01,150.},{0,1},{1,2}};
    auto s=make_discrete_state(e,{});
    BeamForces<double> f{};
    advance_discrete(e,{},V{.1,.005,0},V{.8,.5,0},.01,s,f,table.data());
    near(f.force[1].y,3+2*75*1.5,"coincident S04 rate multiplier");
    check(f.force[0].x==0 && f.force[1].z==0,"discrete fixed global axis");
    const auto bounds=discrete_bounds(e,table);
    near(bounds.x,60000,"S04 stiffness bound");
    near(bounds.y,300,"S04 damping bound");
    e.kind=5; e.rate_scale={}; e.pf=0; e.dro=0;
    s=make_discrete_state(e,{1,0,0});
    advance_discrete(e,V{1,0,0},V{-1,1,0},V{1,-.005,0},.01,s,f,table.data());
    near(f.force[1].y,-100,"S05 current chord damper");
    check(f.force[1].x==0,"S05 transverse velocity");

    e.kind=8; e.scale=1; e.dro=3; e.curve={1,3}; e.k=30000;
    const int signs[]={-1,1};
    for (int sign : signs) {
        e.ctf=-sign;
        s=make_discrete_state(e,{});
        auto update=[&](double x) {
            advance_discrete(e,{},V{0,0,x*sign},{},.01,s,f,table.data());
            return sign*f.force[1].z;
        };
        near(update(.01),150,"S08 envelope");
        near(update(.007),60,"S08 unloading");
        check(update(.004)==0 && update(-.005)==0,"S08 permanent set");
        near(update(.006),30,"S08 reloading");
    }
}

inline void run() {
    sections();
    axial();
    discrete();
}
} // namespace m7_line
