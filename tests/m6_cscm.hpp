#pragma once

#include "cpu/structural_cpu.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include "io/k_reader.hpp"
#include "structural_exact.hpp"
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace m6_cscm {
using namespace fhy;
using test_detail::require;

struct Cube {
    const std::filesystem::path path=std::filesystem::temp_directory_path()/
        ("openexplicit-cscm-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count())+".k");
    ~Cube() {
        std::error_code ec;
        std::filesystem::remove(path,ec);
    }

    template<class T>
    StructuralModel<T> load(const std::string& material, double dy, double duration) const {
        std::ofstream(path) << std::setprecision(17) << "*KEYWORD\n" << material <<
            "*SECTION_SOLID\n1,1\n*PART\nCube\n1,1,1\n"
            "*NODE\n1,0,0,0\n2,.01,0,0\n3,.01,.01,0\n4,0,.01,0\n"
            "5,0,0,.01\n6,.01,0,.01\n7,.01,.01,.01\n8,0,.01,.01\n"
            "*ELEMENT_SOLID\n1,1,1,2,3,4,5,6,7,8\n"
            "*BOUNDARY_SPC_NODE\n1,0,1,1,1\n2,0,0,1,1\n5,0,0,1\n6,0,0,1\n"
            "*SET_NODE_LIST\n1\n3,4,7,8\n*BOUNDARY_PRESCRIBED_MOTION_SET\n1,2,2,1,1\n"
            "*DEFINE_CURVE\n1\n0,0\n" << duration << ',' << dy <<
            "\n*CONTROL_TERMINATION\n" << duration << "\n*END\n";
        const auto report=check_k_deck(path.string());
        require(report.unsupported_blockers.empty() &&
                report.supported.count(material.substr(0,material.find('\n'))),"CSCM --check-deck");
        auto m=load_k_deck<T>(path.string());
        require(m.cfg.material==MaterialModel::CSCM && m.cfg.tend==duration,"CSCM keyword import");
        m.cfg.q1=m.cfg.q2=0;
        return m;
    }
};

inline void cards(const Cube& cube) {
    CSCMParams p;
    p.generate(4.043e7,0,4);
    // Regression values from the supplied R12 parameter fits, in SI.
    const double expected[][9]={
        {30,2.63571108974e10,14500004,.29649968,90539968,68.365751136,.0001002996,6.176008e-5,21449990},
        {40.43,2.91133355595e10,15590004.8321,.330799704948,96219966.6092,84.2454259393,
         .000137199484181,7.27401138516e-5,26969969.0095},
        {55,3.2258557914e10,16020006.5,.38349973,107299964.25,104.497907506,
         .00028639935,9.425018e-5,39459927.5}
    };
    for (const auto& row : expected) {
        CSCMParams q;
        q.generate(row[0]*1.e6,0,4);
        const double actual[]={q.young(),q.alpha,q.theta,q.X0,q.Gft,q.eta0c,q.eta0t,q.overc};
        for (int j=0; j<8; ++j)
            require(std::abs(actual[j]/row[j+1]-1.)<1.e-9,"CSCM auto-generated properties");
    }
    const double pa[]={1.e9,1.e6,1.e6,6894.757293168361,1.};
    const double length[]={.001,.001,.001,.0254,1.};
    for (int u=0; u<=4; ++u) {
        CSCMParams q;
        q.generate(4.043e7/pa[u],.019/length[u],u);
        q.validate();
        const double seconds=u<2 ? .001 : 1.;
        require(std::abs(q.G*pa[u]/p.G-1.)<1.e-12 && std::abs(q.D2/(p.D2*pa[u]*pa[u])-1.)<1.e-12 &&
                std::abs(q.eta0c*std::pow(seconds,1.-q.nc)/p.eta0c-1.)<1.e-12 &&
                std::abs(q.Gft*length[u]*pa[u]/p.Gft-1.)<1.e-12,"CSCM UNITS conversion");
    }
    const auto automatic=cube.load<double>("*MAT_159_CONCRETE\n1,2400\n4.043E7,0,4\n",1.e-6,.001);
    require(automatic.cfg.cscm.Gft==p.Gft,"CSCM default aggregate or blank PRED");
    for (int n=7; n<=9; ++n) {
        std::ostringstream s;
        s << std::setprecision(17) << (n==7 ? "*MAT_CSCM\n" : "*MAT_159\n")
          << "1,2400,0,0,1,1.01,0.3,1\n0.25\n" << (n==9 ? "0\n" : "")
          << p.G << ',' << p.K << ',' << p.alpha << ',' << p.theta << ',' << p.lambda
          << ',' << p.beta << ",1,0\n"
          << p.alpha1 << ',' << p.theta1 << ',' << p.lambda1 << ',' << p.beta1 << (n==7 ? ',' : '\n')
          << p.alpha2 << ',' << p.theta2 << ',' << p.lambda2 << ',' << p.beta2 << '\n'
          << p.R << ',' << p.X0 << ',' << p.W << ',' << p.D1 << ',' << p.D2 << '\n'
          << p.B << ',' << p.Gfc << ',' << p.D << ',' << p.Gft << ',' << p.Gfs << ",5,1,0\n"
          << p.eta0c << ',' << p.nc << ',' << p.eta0t << ',' << p.nt << ',' << p.overc
          << ',' << p.overt << ",1,1\n";
        auto m=cube.load<double>(s.str(),1.e-6,.001);
        const auto& q=m.cfg.cscm;
        require(q.G==p.G && q.K==p.K && q.beta2==p.beta2 && q.theta1==p.theta1 && q.X0==p.X0 &&
                q.Gft==p.Gft && q.eta0c==p.eta0c && q.irate==1 && q.erode==1.01 &&
                q.recov==.3 && q.itract==1,"explicit CSCM card order");
        m.cfg.steps=1;
        const auto r=solve_structural_cpu(m);
        const auto& h=r.state.solid_state[0].cscm;
        require(h.damage==.25 && h.kappa>0 && h.vp[1]>0 &&
                r.state.solid_state[0].stress[1]==.75*h.vp[1],"CSCM PRED initialization");
    }

    // Hydrostatic compression moves the cap, with no tensile/ductile damage.
    CSCMState<double> h{};
    double stress[6]{}, epsp=0;
    for (int i=0; i<100; ++i)
        advance_cscm(p,h,stress,epsp,1.e-6,1.e-4,{-1,0,0},{0,-1,0},{0,0,-1});
    const double X=-3*stress[0], dX=X-p.X0;
    require(dX>0 && h.damage==0 && h.evp>0 &&
            std::abs((h.kappa+p.R*cscm_detail::shear(p,h.kappa))/X-1.)<1.e-7 &&
            std::abs(h.evp-p.W*(1.-std::exp(-dX*(p.D1+p.D2*dX))))<1.e-7,
            "CSCM compaction law");
}

inline void deviatoric_plane() {
    using namespace cscm_detail;
    CSCMParams p;
    p.generate(4.043e7,0,4);
    const double I=3.e7;
    const auto section=rubin(p,I);
    const double tor=p.alpha1-p.lambda1*std::exp(-p.beta1*I)+p.theta1*I;
    const double txe=p.alpha2-p.lambda2*std::exp(-p.beta2*I)+p.theta2*I;
    require(std::abs(section.factor({.5,sqrt3/2})-1.)<1.e-12 &&
            std::abs(section.factor({0,1})-tor)<1.e-12 &&
            std::abs(section.factor({-.5,sqrt3/2})-txe)<1.e-12,"CSCM Rubin meridians");
    const Cap c=cap(p,0);
    Lode l{0,1};
    const auto r=project(p,{I,4.e7},l,c,0.);
    require(l.sn>0 && l.sn<.5 && r.I>I && std::abs(r.q-radius(p,c,l,r.I))<.1,
            "CSCM oblique return must change Lode angle and dilate");
    double dev[]={0.,0.,0.,1.,0.,0.};
    turn(dev,sqrt3,0,l.sn,l.cs);
    require(std::abs(kc_detail::norm2(dev)-2.)<1.e-12 &&
            std::abs(-13.5*kc_detail::determinant(dev)/(3*sqrt3)-std::sin(3*std::asin(l.sn)))<1.e-12,
            "CSCM deviatoric rotation");
}

inline void fracture() {
    CSCMParams p;
    p.generate(4.043e7,0,4);
    const double ft=3.e6;
    const double stress[]={ft,0.,0.,0.,0.,0.};
    double damage=0;
    for (int k=1; k<=2; ++k) {
        const double length=.01*k;
        CSCMState<double> h{};
        h.V0=length*length*length;
        h.kappa=cscm_detail::intersection(p,p.X0);
        // Equal opening after crack initiation in 10 and 20 mm cells.
        for (int i=0; i<=100; ++i) {
            const double strain[]={ft/p.young()+i*2.e-7/length,0.,0.,0.,0.,0.};
            cscm_detail::soften(p,h,strain,stress,{-ft,ft},0.);
        }
        if (k==1) damage=h.dt;
        require(damage>.4 && std::abs(damage-h.dt)<1.e-12,"CSCM mesh regularization");
        p.recov=.25;
        double s[6]{}, epsp=0;
        advance_cscm(p,h,s,epsp,h.V0,.001,{-.001,0,0},{0,0,0},{0,0,0});
        require(h.damage==.25*h.dt && h.dc==0.,"CSCM crack closure");
    }
}

template<class T>
void shear_damage() {
    CSCMParams p;
    p.generate(4.043e7,0,4);
    CSCMState<T> h{};
    h.V0=T(1.e-6);
    const auto c=cscm_detail::cap(p,0.);
    const double q=cscm_detail::radius(p,c,{0,1},0.);
    const double shear=q/cscm_detail::sqrt3;
    const double stress[]={0.,0.,0.,shear,0.,0.};
    double strain[]={0.,0.,0.,shear/(2*p.G),0.,0.};
    cscm_detail::soften(p,h,strain,stress,{0.,q},0.);
    const double fc=h.rc*std::sqrt(p.young());
    require(fc>38.5e6 && fc<42.e6 && std::abs(cscm_detail::meridian(p,c,fc)/fc-1.)<1.e-6,
            "CSCM shear yield incorrectly set the ductile threshold");
    strain[3]=.25*h.rc*h.rc/shear;
    cscm_detail::soften(p,h,strain,stress,{0.,q},0.);
    require(h.dc==0,"CSCM ductile damage below unconfined peak energy");
    strain[3]=h.rc*h.rc/shear;
    cscm_detail::soften(p,h,strain,stress,{0.,q},0.);
    require(h.dc>0,"CSCM shear failed to activate ductile damage");
}

template<class T>
void erosion(const Cube& cube) {
    // Two active failure paths on one card. At 0.6 ms MXEPS is satisfied
    // but FAILTM is not, so only a heavily damaged specimen can erode.
    const std::string card="*MAT_CSCM_CONCRETE\n1,2400,0,0,0,1.001,0,0\n.995\n4.043E7,0,4\n"
        "*MAT_ADD_EROSION\n1,0,0,0,0,0,1,2\n0,0,0,.0004,0,0,0,.0009\n";
    auto m=cube.load<T>(card,2.e-5,.001);
    m.cfg.dt=1.e-6;
    m.cfg.steps=400;
    const auto start=solve_structural_cpu(m).state;
    require(start.solid_alive[0] && start.solid_state[0].cscm.damage>=.99,
            "CSCM ERODE must wait for principal strain");
    m.cfg.steps=600;
    const auto failed=solve_structural_cpu(m,&start).state;
    require(!failed.solid_alive[0] && failed.solid_state[0].stress[1]==0,
            "CSCM PRED + ERODE");
    m.cfg.cscm.pred=0;
    const auto sound=solve_structural_cpu(m).state;
    require(sound.solid_alive[0] && sound.solid_state[0].cscm.damage<.99,
            "CSCM ERODE must wait for damage");
    m.cfg.steps=950;
    require(!solve_structural_cpu(m,&sound).state.solid_alive[0],
            "CSCM simultaneous MAT_ADD_EROSION criteria");
}

template<class T>
double uniaxial(const Cube& cube, double dy, bool dynamic) {
    const int steps=dynamic ? 48 : 10000;
    const double duration=dynamic ? 2.4e-5 : .01;
    const auto material=std::string("*MAT_CSCM_CONCRETE\n1,2400,0,0,")+
                        (dynamic ? "1" : "0")+",0,0,0\n0\n4.043E7,0,4\n";
    auto m=cube.load<T>(material,dy,duration);
    m.cfg.dt=duration/steps;
    const double sign=dy<0 ? -1. : 1.;
    // Inspect the actual Cauchy stress after every step. Nominal force divided
    // by the reference area would also count the specimen's lateral dilation.
    StructuralState<T> s;
    double peak=0;
    int at=0;
    for (int i=1; i<=steps; ++i) {
        m.cfg.steps=i;
        s=solve_structural_cpu(m,i==1 ? nullptr : &s).state;
        const double stress=sign*s.solid_state[0].stress[1]*1.e-6;
        if (stress>peak) { peak=stress; at=i; }
    }
    m.cfg.threads=4;
    test_detail::exact_state(s,solve_structural_cpu(m).state);
    const auto& point=s.solid_state[0];
    const double end=sign*point.stress[1]*1.e-6;
    std::cout << "CSCM FP" << sizeof(T)*8 << (dynamic ? " 250/s" : dy<0 ? " compression" : " tension")
              << " peak/end MPa " << sign*peak << '/' << sign*end << " damage " << point.cscm.damage << '\n';
    require(at>0 && s.solid_alive[0],"CSCM specimen unloaded or deleted");
    if (dynamic)
        require(peak>=56. && peak<=72.,"CSCM R12 rate strength");
    else if (dy<0)
        require(peak>=38.5 && peak<=42. && std::abs(end/37.66-1.)<.10 && end<peak && point.cscm.dc>0,
                "CSCM R12 compression");
    else
        require(peak>=2.6 && peak<=3.4 && end<.65*peak && std::abs(end/1.29-1.)<.10 && point.cscm.dt>.4,
                "CSCM R12 tension");
#ifdef FHY_HAS_CUDA
    m.cfg.steps=at;
    const auto cut=solve_structural_gpu(m).state;
    m.cfg.steps=steps;
    const auto finish=at==steps ? cut : solve_structural_gpu(m,&cut).state;
    require(std::abs(sign*cut.solid_state[0].stress[1]*1.e-6/peak-1.)<.005 &&
            std::abs(sign*finish.solid_state[0].stress[1]*1.e-6/end-1.)<.005 &&
            std::abs(finish.solid_state[0].cscm.damage-point.cscm.damage)<.005,
            "CSCM CUDA peak, residual strength or damage");
#endif
    return peak;
}

template<class T>
void check_precision(const Cube& cube) {
    shear_damage<T>();
    erosion<T>(cube);
    const double stat=uniaxial<T>(cube,-6.e-5,false);
    uniaxial<T>(cube,2.5e-5,false);
    require(uniaxial<T>(cube,-6.e-5,true)>1.4*stat,"CSCM dynamic increase");
}

inline void run() {
    Cube cube;
    cards(cube);
    deviatoric_plane();
    fracture();
    check_precision<double>(cube);
    check_precision<float>(cube);
}

} // namespace m6_cscm
