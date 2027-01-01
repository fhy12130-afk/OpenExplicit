#include "cpu/structural_cpu.hpp"
#include "implicit/nonlinear_implicit.hpp"
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include "m22_abaqus.hpp"
#include "m22_spectral.hpp"
#include "m22_cuda.hpp"

namespace m22_damping {
using namespace fhy;

void check(bool pass,const char* why) {
    if (!pass) throw std::runtime_error(why);
}

void decay(bool dynamic,bool overrides) {
    // Unit mass, k=100, alpha=.4, beta=.006 give zeta=.05. Start
    // at zero displacement with unit velocity, compare consecutive maxima.
    StructuralModel<double> m;
    m.beam_x={{0,0,0},{1,0,0}};
    m.beam_bc={7,6};
    m.beam_v={{},{1,0,0}};
    m.point_masses.push_back({1,1,7});
    m.beam_probe=1;
    DiscreteElement<double> spring{};
    spring.a=0; spring.b=1; spring.dro=1; spring.k=100;
    m.discrete.push_back(spring);
    m.discrete_part_id={12};
    m.cfg.rayleigh_alpha=overrides?.7:.4;
    m.cfg.rayleigh_beta=overrides?.003:.006;
    if (overrides) {
        m.part_rayleigh_alpha[7]=.4;
        m.part_rayleigh_beta[12]=.006;
    }
    m.cfg.dt=.0005;
    m.cfg.steps=3000;
    m.cfg.sample_every=1;
    if (dynamic) {
        auto& c=m.implicit;
        c.enabled=true; c.imflag=1; c.imass=1; c.iform=1;
        c.dt0=m.cfg.dt;
    }
    const auto result=solve_structural_cpu(m);
    const auto& a=result.samples;
    std::vector<double> peaks;
    for (std::size_t i=1;i+1<a.size();++i) {
        const double x=a[i].beam_u.x;
        if (x>a[i-1].beam_u.x && x>=a[i+1].beam_u.x) peaks.push_back(x);
    }
    check(peaks.size()==3,"Expected three positive displacement maxima");
    const double expected=2*std::acos(-1.)*.05/std::sqrt(1.-.05*.05);
    const double measured=.5*std::log(peaks[0]/peaks[2]);
    std::cout<<(dynamic?"Newmark":"Verlet")<<(overrides?" part":" global")
             <<" logarithmic decrement "<<std::setprecision(12)<<measured
             <<" (exact "<<expected<<")\n";
    check(std::abs(measured/expected-1)<.005,"Rayleigh SDOF logarithmic decrement");
}

void forces() {
    // Verify dissipation without a constitutive increment or plastic flow.
    SolverConfig c;
    c.material=MaterialModel::J2Plastic;
    c.young=100; c.etan=10; c.sigy=.001; c.poisson=0; c.rho=1;
    c.q1=c.q2=c.qm=0;
    Material<double> mat(c);
    Vec<double> x[8]={{0,0,0},{1,0,0},{1,1,0},{0,1,0},{0,0,1},{1,0,1},{1,1,1},{0,1,1}};
    Vec<double> v[8]{},f[8]{};
    for (int i=0;i<8;++i) v[i].x=x[i].x;
    State<double> s{};
    advance_element<true>(x,v,geometry(x),mat,0,s,f,{},.2);
    check(s.stress[0]==0 && s.epsp==0 && std::abs(f[1].x-5)<1.e-12,"Solid damping force or history");

    BeamElement<double> b{};
    b.a=0; b.b=1; b.mat.elform=3; b.mat.E=100; b.mat.etan=0; b.mat.A=1;
    auto bar=make_beam_state(b,x[1]);
    unsigned char alive=1;
    BeamForces<double> bf{};
    advance_beam(b,x[1],{},{},0,bar,alive,bf,nullptr,0,{},.2,v[1]);
    check(std::abs(bf.force[1].x-20)<1.e-12 && bar.fiber[0].stress.x==0,"Truss damping or history");

    ShellElement<double> h{};
    h.mat.E=100; h.mat.nu=0; h.h=.1; h.qh=0;
    auto shell=make_shell_state(h,x);
    Vec<double> w[4]{};
    ShellForces<double> sf{};
    advance_shell(h,x,v,w,0,shell,alive,sf,nullptr,nullptr,{},{},.2);
    check(std::abs(sf.force[1].x-1)<1.e-12 && shell.ip[0].stress[0]==0,"Shell damping or history");

    StructuralModel<double> m;
    m.cfg=c;
    m.cfg.material=MaterialModel::Elastic;
    m.cfg.rayleigh_beta=10;
    m.cfg.steps=100;
    m.cfg.dt=1;
    m.solid=make_bar<double>({1,1,1,0,1,1,1});
    m.solid_bc.assign(8,FixY|FixZ);
    m.solid_v.resize(8);
    for (int i=0;i<8;++i) m.solid_v[i].x=m.solid.X0[i]<0?-.01:.01;
    m.cfg.sample_every=1;
    const auto result=solve_structural_cpu(m);
    const double bound=.1/(std::sqrt(10001.)+100);
    std::cout<<"beta=10 s, CFL "<<bound<<" s, first dt "<<result.samples.front().dt<<" s\n";
    check(std::abs(result.samples.front().dt-.8*bound)<1.e-13,"Large beta CFL correction");
    for (const auto& u:result.state.solid_v)
        check(std::abs(u.x)<1.e-5,"Large beta unstable");
    check(rayleigh_dt(1.,1.e12)>0 && std::abs(rayleigh_dt(1.,1.e12)*2.e12-1)<1.e-12,
          "Cancellation in viscous limit");
}
} // namespace m22_damping

int main() {
    try {
        for (bool dynamic:{false,true}) for (bool part:{false,true}) m22_damping::decay(dynamic,part);
        m22_damping::forces();
        test_m22_abaqus();
        test_m22_spectral();
        test_m22_cuda();
        return 0;
    } catch (const std::exception& e) {
        std::cerr<<"M22: "<<e.what()<<'\n';
        return 1;
    }
}
