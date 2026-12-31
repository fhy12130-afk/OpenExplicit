#pragma once

#include "cpu/structural_cpu.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>

namespace m14_shell {

using namespace fhy;

inline void close(double actual,double expected,double tol,const char* message) {
    if (!(std::abs(actual-expected)<=tol*std::max(1.e-12,std::abs(expected))))
        throw std::runtime_error(std::string(message)+" expected "+std::to_string(expected)+
                                 " obtained "+std::to_string(actual));
}

inline PlyConfig carbon(bool tsai_wu=false) {
    PlyConfig p{};
    p.tsai_wu=tsai_wu;
    p.rho=1550.; p.ea=135.e9; p.eb=10.e9; p.prba=.3*p.eb/p.ea;
    p.gab=5.e9; p.gbc=3.e9; p.gca=4.e9;
    p.xt=1500.e6; p.xc=1000.e6; p.yt=50.e6; p.yc=200.e6; p.sc=70.e6;
    return p;
}

// Cylindrical bending. Leave the transverse deflections free, prescribe
// only the rotations needed to suppress anticlastic bending and twist.
// The resultant end moment per unit width per unit curvature is D11.
template<class T>
double plate(const Laminate& l,bool triangle,bool force_control=false) {
    StructuralModel<T> m;
    m.cfg.tend=1.;
    auto& cfg=m.implicit;
    cfg.enabled=true; cfg.imflag=1; cfg.iform=1; cfg.nsolvr=1; cfg.dt0=1.;
    constexpr int nx=4;
    constexpr double width=.01, dx=.01, curvature=.1;
    for (int i=0;i<=nx;++i) {
        for (int j=0;j<2;++j) {
            m.beam_x.push_back({T(i*dx),T(j*width),0});
            m.beam_bc.push_back(static_cast<unsigned char>(i ? 63-FixZ-FixRY : 63));
            if (i && !force_control) m.beam_motion.push_back({2*i+j,4,{{0.,0.},{1.,i*dx*curvature}}});
        }
        if (!i) continue;
        const int n=2*(i-1);
        ShellElement<T> e{};
        e.node[0]=n; e.node[1]=n+2; e.node[2]=n+3; e.node[3]=n+1;
        if (triangle) e.count=3;
        set_laminate(e,l);
        m.laminates.emplace(int(m.shells.size()),l);
        m.shells.push_back(e);
        if (triangle) {
            // Keep the first edge parallel to x on both triangles.
            e.node[0]=n+3; e.node[1]=n+1; e.node[2]=n;
            m.laminates.emplace(int(m.shells.size()),l);
            m.shells.push_back(e);
        }
    }
    if (force_control) {
        m.beam_torque.resize(m.beam_x.size());
        for (int j=0;j<2;++j) m.beam_torque[2*nx+j].y=T(.5*width);
    }
    const auto r=solve_structural_cpu(m);
    const auto& s=r.state;
    if (s.ext_history.size()!=std::size_t(Laminate::slots*l.count)*m.shells.size() ||
        s.unified.implicit_steps!=1 || r.implicit_solver.empty())
        throw std::runtime_error("M14 implicit plate did not assemble the laminate");
    close(r.physical_mass,1550.*l.thickness*nx*dx*width,1.e-6,"M14 laminate mass");
    if (force_control) {
        // With D16 != 0 a free strip twists under a pure end couple.
        // Find the reaction Mxy from a second unit-load solution, without
        // using CLT stiffnesses. Superpose to enforce zero twist.
        m.beam_torque.assign(m.beam_x.size(),Vec<T>{});
        for (int i=1;i<=nx;++i) {
            const T line=T(dx*(i==nx ? .5 : 1.));
            m.beam_torque[2*i].y=-line;
            m.beam_torque[2*i+1].y=line;
        }
        const auto twist=solve_structural_cpu(m);
        auto difference=[&](const StructuralState<T>& state,int i) {
            return double(state.beam_rotation[2*i+1].y)-state.beam_rotation[2*i].y;
        };
        const double mxy=-difference(s,nx)/difference(twist.state,nx);
        for (int i=1;i<=nx;++i)
            if (std::abs(difference(s,i)+mxy*difference(twist.state,i))>1.e-8)
                throw std::runtime_error("M14 cylindrical bending constraint");
        return nx*dx/(s.beam_rotation[2*nx].y+mxy*twist.state.beam_rotation[2*nx].y);
    }
    close(s.beam_u.at(2*nx).z,-.5*curvature*(nx*dx)*(nx*dx),1.e-4,"M14 transverse deflection");
    const double moment=double(s.beam_moment.at(2*nx).y)+s.beam_moment.at(2*nx+1).y;
#ifdef FHY_HAS_CUDA
    if (structural_gpu_available()) {
        const auto gpu=solve_structural_gpu(m);
        const auto& a=gpu.state.beam_moment;
        close(double(a.at(2*nx).y)+a.at(2*nx+1).y,moment,1.e-4,"M14 GPU laminate bending");
    }
#endif
    return moment/(curvature*width);
}

template<class T>
void bending() {
    const auto p=carbon();
    const double q11=p.ea/(1.-.3*p.prba), q22=p.eb/(1.-.3*p.prba), q12=.3*q22;
    const double q45=(q11+q22+2.*q12+4.*p.gab)/4.;
    const double thickness=.004, inertia=thickness*thickness*thickness/12.;
    // The central pair accounts for one eighth of the thickness moment.
    const double clt[]={q11*inertia,(7.*q11+q22)*inertia/8.,q45*inertia};
    const double layups[][4]={{0,0,0,0},{0,90,90,0},{45,-45,-45,45}};
    for (bool triangle:{false,true}) {
        double stiffness[3]{};
        for (int i=0;i<3;++i) {
            Laminate l{};
            for (double angle:layups[i]) l.add(1,.001,angle,p);
            stiffness[i]=plate<T>(l,triangle);
            close(stiffness[i],clt[i],.03,"M14 cylindrical plate D11");
            close(stiffness[i]/stiffness[0],clt[i]/clt[0],.03,"M14 CLT D11 ratio");
            close(plate<T>(l,triangle,true),clt[i],.03,"M14 load-controlled bending");
        }
        if (!(stiffness[0]>stiffness[1] && stiffness[1]>stiffness[2]))
            throw std::runtime_error("M14 laminate stiffness order");
    }
    for (int n:{1,16}) {
        Laminate l{};
        for (int k=0;k<n;++k) l.add(1,thickness/n,0.,p);
        close(plate<T>(l,false),clt[0],.03,"M14 exact through-ply integration");
    }
}

template<class T>
void failure() {
    for (bool tsai:{false,true}) {
        const auto p=carbon(tsai);
        Laminate l{};
        l.add(1,.001,0.,p);
        l.add(2,.003,90.,p);
        close(l.zeta(0),-.75,1.e-12,"M14 lower ply location");
        close(l.zeta(1),.25,1.e-12,"M14 upper ply location");
        close(l.weight(0),.5,1.e-12,"M14 lower ply weight");
        T data[Laminate::slots]{};
        HistoryPoint<T> h{data,1};
        // Combined transverse compression & shear: Tsai-Wu and Chang-Chang
        // have different failure surfaces, even with identical strengths.
        const double y=-160.e6, tau=60.e6;
        ply_detail::update(l.layers[0],h,{T(-p.prba*y/p.eb),T(y/p.eb),T(tau/p.gab)},
                           {},{},1.,false);
        close(h[ply_detail::em_c],tsai ? 0. : 1.,0.,"M14 matrix interaction");
        ply_detail::update(l.layers[0],h,{0,T(.03),0},{},{},1.,false);
        if (!ply_detail::degraded(h) || h[ply_detail::dead] || h[ply_detail::syy]!=0)
            throw std::runtime_error("M14 progressive matrix degradation");
        ply_detail::update(l.layers[0],h,{T(-.02),0,0},{},{},1.,false);
        if (!h[ply_detail::ef_c] || !h[ply_detail::dead] || h[ply_detail::sxx]!=0)
            throw std::runtime_error("M14 fiber failure");
    }
}

template<class T>
void deletion() {
    // Isolate each optional threshold below the strength surface. A
    // DFAILS of 0.001 is a tensor strain, i.e. gamma_ab = 0.002.
    for (int mode=0;mode<5;++mode) {
        auto p=carbon();
        Vec<T> e{};
        switch (mode) {
            case 0: p.dfailt=.001; e.x=T(.0011); break;
            case 1: p.dfailc=-.001; e.x=T(-.0011); break;
            case 2: p.dfailm=.001; e.y=T(.0011); break;
            case 3: p.dfails=.001; e.z=T(.0021); break;
            case 4: p.tfail=.001; break;
        }
        T data[Laminate::slots]{};
        const Ply layer{p,1,.001};
        HistoryPoint<T> h{data,1};
        ply_detail::update(layer,h,e*T(.75),{},{},.0011,false);
        if (h[ply_detail::dead]) throw std::runtime_error("M14 premature ply deletion");
        ply_detail::update(layer,h,e*T(.25),{},{},.0009,false);
        if (!h[ply_detail::dead]) throw std::runtime_error("M14 optional ply deletion criterion");
    }
}

template<class T>
void rubber() {
    for (bool ogden:{false,true}) for (bool triangle:{false,true}) {
        RubberConfig law{};
        law.a=.5e6; law.b=.1e6; law.bulk=60.e6;
        if (ogden) {
            law.n=2; law.mu[0]=1.e6; law.alpha[0]=2.; law.mu[1]=-.2e6; law.alpha[1]=-2.;
        }
        StructuralModel<T> m;
        m.beam_x={{0,0,0},{1,0,0},{1,1,0}};
        if (!triangle) m.beam_x.push_back({0,1,0});
        m.beam_bc.assign(m.beam_x.size(),63);
        ShellElement<T> e{};
        e.count=int(m.beam_x.size()); e.h=T(.01); e.nip=3;
        e.mat.rho=1100; e.mat.nu=T(.49); e.mat.E=T(2.98*law.shear());
        for (int j=0;j<e.count;++j) e.node[j]=j;
        m.shells.push_back(e);
        m.shell_rubber.emplace(0,law);
        m.cfg.dt=1.e-5; m.cfg.tend=4.e-5;
        for (int j:{1,2}) m.beam_motion.push_back({j,0,{{0.,0.},{m.cfg.tend,.5}}});
        const double tol=sizeof(T)==4 ? 5.e-5 : 2.e-10;
        for (bool implicit:{false,true}) {
            m.implicit.enabled=implicit; m.implicit.imflag=1; m.implicit.dt0=m.cfg.dt;
            const auto r=solve_structural_cpu(m);
            const auto& s=r.state;
            double F[9]{},stress[6]{};
            for (int j=0;j<9;++j) F[j]=s.ext_value(0,1,j);
            close(F[0],1.5,tol,"M14 rubber shell membrane stretch");
            close(F[4],1.,tol,"M14 rubber shell transverse stretch");
            if (!rubber_stress(law,F,stress) || std::abs(stress[2])>tol*law.shear())
                throw std::runtime_error("M14 rubber shell plane stress constraint");
            close(s.shell_state[0].ip[1].stress[0],stress[0],tol,"M14 rubber shell Cauchy stress");
#ifdef FHY_HAS_CUDA
            if (structural_gpu_available()) {
                const auto gpu=solve_structural_gpu(m);
                close(gpu.state.shell_state[0].ip[1].stress[0],stress[0],tol,"M14 GPU rubber shell");
            }
#endif
        }
        if (triangle) continue;
        // Now release the two loaded edge translations. Recover the
        // same 50% stretch from the nominal force, using the plane-stress
        // Schur complement in a nonlinear Newton equilibrium solve.
        const auto target=solve_structural_cpu(m).state;
        const double load=.5*e.h*target.ext_value(0,1,8)*target.shell_state[0].ip[1].stress[0];
        m.beam_motion.clear();
        m.beam_bc[1]=m.beam_bc[2]=62;
        m.beam_load.resize(4);
        m.beam_load[1].x=m.beam_load[2].x=T(load);
        m.implicit.nsolvr=2; m.implicit.dt0=m.cfg.tend;
        const auto free=solve_structural_cpu(m);
        close(free.state.beam_u[1].x,.5,1.e-4,"M14 nonlinear rubber shell tangent");
#ifdef FHY_HAS_CUDA
        if (structural_gpu_available())
            close(solve_structural_gpu(m).state.beam_u[1].x,.5,1.e-4,"M14 GPU rubber shell tangent");
#endif
    }
}

} // namespace m14_shell

inline void m14_shell_cases() {
    m14_shell::bending<double>();
    m14_shell::bending<float>();
    m14_shell::failure<double>();
    m14_shell::failure<float>();
    m14_shell::deletion<double>();
    m14_shell::deletion<float>();
    m14_shell::rubber<double>();
    m14_shell::rubber<float>();
}
