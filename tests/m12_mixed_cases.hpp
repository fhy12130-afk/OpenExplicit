#pragma once
#include "cpu/structural_cpu.hpp"
#include <cmath>
#include <stdexcept>
#include <string>

namespace fhy {

inline void test_m12_mixed_cases() {
    auto check=[](double actual,double theory,double tolerance,const char* label) {
        if (!(std::abs(actual/theory-1.)<tolerance))
            throw std::runtime_error(std::string(label)+" computed "+std::to_string(actual)+
                                     " expected "+std::to_string(theory));
    };
    // One translational DOF. For the two viscous laws Newmark starts
    // with a(0)=F/m, then equilibrates the dashpot at the new velocity.
    for (int kind=1;kind<=8;++kind) {
        StructuralModel<double> m;
        m.cfg.tend=.05;
        m.implicit.enabled=true;
        m.implicit.imflag=1;
        m.implicit.dt0=m.cfg.tend;
        m.implicit.nsolvr=2;
        m.beam_x={{0,0,0},{1,0,0}};
        m.beam_bc={7,6};
        m.beam_load={{},{2,0,0}};
        m.point_masses={{1,1.}};
        DiscreteElement<double> d{0,1};
        d.kind=kind; d.dro=1;
        d.k=1.e4;
        double expected=2./d.k;
        if (kind==2 || kind==5) {
            d.k=4.;
            m.implicit.imass=1;
            expected=.05*.05/(1.+.5*.05*d.k);
        }
        if (kind==3) {
            d.kt=1.e3; d.fy=1.;
            expected=d.fy/d.k+(2.-d.fy)/d.kt;
        }
        if (kind==4 || kind==5 || kind==6 || kind==8) {
            m.beam_tables={{-1,-d.k},{0,0},{1,d.k}};
            d.curve={0,3};
            if (kind==6) {
                d.beta=1.; d.tyi=1.; d.cyi=-1.;
                m.beam_tables.push_back({-1,-2.*d.k});
                m.beam_tables.push_back({1,2.*d.k});
                d.unloading={3,5};
            }
            if (kind==8) { d.ctf=-1; d.curve.begin=1; }
        }
        if (kind==7) {
            d.ki=5.e3; d.beta=10.;
            expected=2./(d.ki+(d.k-d.ki)*(1.-std::exp(-.5))/.5);
        }
        m.discrete.push_back(d);
        const auto run=solve_structural_cpu(m);
        check(run.state.beam_u.at(1).x,expected,1.e-9,"implicit discrete");
        auto state=run.state.discrete_state.at(0);
        BeamForces<double> result{};
        if (kind==3 || kind==6) {
            const double unload=kind==3 ? 1./d.k : .5/d.k;
            advance_discrete(d,{1,0,0},{expected-unload,0,0},{},.05,state,result,m.beam_tables.data());
            check(result.force[1].x,1.,1.e-9,"spring unloading");
        } else if (kind==7) {
            advance_discrete(d,{1,0,0},{expected,0,0},{},.05,state,result,m.beam_tables.data(),.1);
            check(result.force[1].x,d.ki*expected+(2.-d.ki*expected)*std::exp(-.5),1.e-9,
                  "Maxwell relaxation");
        }
    }

    // A slender clamped strip represented by a line of Timoshenko beams
    // or a 10x2 shell mesh. Test axial links on the tensile branch. The
    // reference is a continuum, so the errors include mesh dispersion.
    const double length=.2,width=.04,h=.004,E=2.e11,rho=7850.;
    const double area=width*h,EI=E*area*h*h/12.;
    const int nx=10;
    struct Fixture { int form; bool shell; };
    const Fixture cases[]={{1,false},{2,false},{3,false},{6,false},{2,true},{4,true}};
    for (const auto& problem:cases) {
        const int form=problem.form;
        const bool shell=problem.shell, axial=form==3 || form==6;
        StructuralModel<double> m;
        m.cfg.tend=1.;
        m.implicit.enabled=true;
        m.implicit.imflag=1;
        m.implicit.iform=1;
        m.implicit.nsolvr=1;
        m.implicit.dt0=1.;
        const int stride=shell ? 3 : 1;
        for (int i=0;i<=nx;++i) for (int j=0;j<stride;++j) {
            m.beam_x.push_back({i*length/nx,j*width/2.,0});
            m.beam_bc.push_back(static_cast<unsigned char>(i==0 ? 63 : axial ? 6 : 0));
            if (!i) continue;
            const int n=stride*(i-1)+j;
            if (!shell) {
                BeamElement<double> b{n,n+1};
                b.mat.elform=form;
                b.mat.cst=0; b.mat.b=width; b.mat.h=h;
                b.mat.E=E; b.mat.rho=rho; b.mat.A=area;
                if (form==2) {
                    b.mat.Iss=area*h*h/12.;
                    b.mat.Itt=area*width*width/12.;
                    b.mat.J=b.mat.torsion();
                }
                m.beams.push_back(b);
            } else if (j+1<stride) {
                ShellElement<double> e;
                e.node[0]=n; e.node[1]=n+stride;
                e.node[2]=n+stride+1; e.node[3]=n+1;
                e.h=h; e.mat.E=E; e.mat.rho=rho;
                if (form==4) {
                    e.count=3;
                    m.shells.push_back(e);
                    e.node[1]=n+stride+1; e.node[2]=n+1;
                }
                m.shells.push_back(e);
            }
        }
        m.beam_load.resize(m.beam_x.size());
        for (int j=0;j<stride;++j) {
            auto& p=m.beam_load[stride*nx+j];
            if (axial) p.x=1.;
            else p.z=1./stride;
        }
        const auto r=solve_structural_cpu(m);
        const auto tip=r.state.beam_u.at(nx*stride+stride/2);
        check(r.physical_mass,rho*area*length,1.e-10,"mixed mass");
        check(axial ? tip.x : tip.z,axial ? length/(E*area) : std::pow(length,3)/(3*EI),
              axial ? (form==6 ? 1.e-6 : 1.e-9) : form==4 ? .05 : .025,"cantilever static");
        m.beam_load.clear();
        m.implicit.neig=2;
        const auto eigen=solve_structural_cpu(m);
        const double expected=axial ? std::sqrt(E/rho)/(4*length) :
            std::pow(1.875104068711961,2)*std::sqrt(EI/(area*rho))/(2*std::acos(-1.)*length*length);
        check(eigen.modes.at(0).frequency,expected,axial ? .002 : .025,"cantilever modal");
    }
}

} // namespace fhy
