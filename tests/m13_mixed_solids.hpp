#pragma once

#include "cpu/structural_cpu.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>

namespace m13_mixed_solids {
using namespace fhy;

constexpr std::array<SolidForm,5> forms{SolidForm::Hex8_1Pt,SolidForm::Hex8_8Pt,
    SolidForm::Tet4_1Pt,SolidForm::Tet4_NodalPressure,SolidForm::Wedge6_2Pt};

template<class T>
StructuralModel<T> affine_patch() {
    StructuralModel<T> m;
    m.cfg.steps=4;
    m.cfg.dt=1.e-5;
    const double end=m.cfg.steps*m.cfg.dt;
    SolverConfig law;
    law.rho=1800;
    law.young=9.*1.e8*4.e7/(3.e8+4.e7);
    law.poisson=(3.e8-8.e7)/(6.e8+8.e7);
    law.sigy=1.e5; law.etan=1.e6;
    const SolverConfig elastic=law;
    auto& ext=law.extended();
    ext.jc.a=1.e5; ext.jc.b=2.e5; ext.jc.n=.31; ext.jc.c=.025;
    ext.jc.m=1.09; ext.jc.cp=383; ext.jc.d1=.4;
    auto& g=ext.geo;
    g.kun=1.e8; g.a0=1.e8; g.a1=5000; g.a2=.01; g.pc=-1000;
    g.count=3; g.eps[1]=-.01; g.eps[2]=-.03; g.p[1]=2.e5; g.p[2]=9.e5;
    g.cval=2.e4; g.phi=.523598775598; g.psi=.17;
    g.alpha=1.e5; g.theta=.1; g.gamma=1.e4; g.beta=1.e-6;
    g.r=2.; g.d=1.e-6; g.w=.08; g.x0=5.e5;
    auto add=[&](MaterialModel kind,EosModel eos=EosModel::None) {
        law.material=kind;
        ext.eos.model=eos;
        m.solid_materials.push_back(law);
    };
    add(MaterialModel::SoilFoam);
    add(MaterialModel::MohrCoulomb);
    m.solid_materials.push_back(elastic); // No slots between two extended materials.
    add(MaterialModel::DruckerPrager);
    add(MaterialModel::GeologicCap);
    add(MaterialModel::JohnsonCook);
    ext.eos.c[1]=1.e8; ext.eos.c[2]=3.e7;
    add(MaterialModel::JohnsonCook,EosModel::LinearPolynomial);
    add(MaterialModel::Elastic,EosModel::LinearPolynomial);
    ext.eos.count=3;
    for (int i=0;i<3;++i) {
        ext.eos.ev[i]=g.eps[i]; ext.eos.p[i]=g.p[i]; ext.eos.k[i]=g.kun;
    }
    add(MaterialModel::J2Plastic,EosModel::TabulatedCompaction);
    add(MaterialModel::SoilFoam,EosModel::LinearPolynomial);
    add(MaterialModel::MohrCoulomb,EosModel::TabulatedCompaction);
    add(MaterialModel::DruckerPrager,EosModel::LinearPolynomial);
    add(MaterialModel::GeologicCap,EosModel::TabulatedCompaction);

    // Independent unit cells, all subject to the same shear and compression.
    // F = I + .08 ex (x) ey - .015 ez (x) ez, so J = .985 in every cell.
    const Vec<T> hex[]={{0,0,0},{1,0,0},{1,1,0},{0,1,0},{0,0,1},{1,0,1},{1,1,1},{0,1,1}};
    const int simplex[]={0,1,3,4,5,7};
    auto& mesh=m.solid;
    const int ne=int(forms.size()*m.solid_materials.size());
    mesh.nodes.resize(8*ne,-1);
    for (int e=0;e<ne;++e) {
        const auto form=forms[e%int(forms.size())];
        mesh.forms.push_back(form);
        m.solid_material_id.push_back(e/int(forms.size()));
        const int count=solid_corners(form);
        for (int k=0;k<count;++k) {
            const int node=mesh.node_count();
            const auto p=hex[count==8 ? k : simplex[k]];
            mesh.nodes[k*ne+e]=node;
            mesh.X0.push_back(T(2*e)+p.x); mesh.Y0.push_back(p.y); mesh.Z0.push_back(p.z);
            mesh.bc.push_back(0);
            m.solid_bc.push_back(7);
            if (p.y==1) m.solid_motion.push_back({node,0,{{0,0},{end,.08}}});
            if (p.z==1) m.solid_motion.push_back({node,2,{{0,0},{end,-.015}}});
        }
    }
    mesh.build_adjacency();
    return m;
}

template<class T>
void verify(const StructuralModel<T>& m,const StructuralState<T>& single,const StructuralState<T>& s) {
    const double tol=sizeof(T)==4 ? 3.e-4 : 1.e-9;
    std::size_t words=0, ip=0;
    for (int e=0;e<m.solid.element_count();++e) {
        const auto& c=m.material(e);
        const int width=c.history_size(), n=solid_extra_ips(m.solid.form(e));
        const int ref=e-e%int(forms.size());
        const auto& one=single.solid_state[ref];
        const auto check=[&](bool passes,const char* what) {
            if (!passes) throw std::runtime_error("Mixed solid "+std::to_string(e)+" "+what);
        };
        const auto close=[&](double a,double b,double scale) {
            return std::abs(a-b)<=tol*std::max(scale,std::abs(b));
        };
        check(s.solid_alive[e] && (width>0)==(s.ext_history_offset.at(e)>=0),"history allocation");
        check(c.material==MaterialModel::Elastic || one.epsp>0,"plasticity");
        if (c.material==MaterialModel::GeologicCap)
            check(s.ext_value(e,0,0)>c.extended().geo.initial_kappa(),"cap hardening");
        const auto check_state=[&](const State<T>& point) {
            for (int k=0;k<6;++k) check(close(point.stress[k],one.stress[k],1.e5),"stress");
            check(close(point.epsp,one.epsp,.01),"effective plastic strain");
        };
        check_state(s.solid_state[e]);
        for (int p=0;p<std::max(n,1);++p) {
            if (n) check_state(s.solid_ip_state.at(ip++));
            for (int k=0;k<width;++k)
                check(close(s.ext_value(e,p,k),single.ext_value(ref,0,k),.01),"history field");
            words+=width;
        }
        if (c.eos_model()!=EosModel::None) {
            const auto& a=s.solid_state[e].stress;
            const double pressure=-(double(a[0])+a[1]+a[2])/3.;
            const double mu=1./.985-1.;
            const double exact=c.eos_model()==EosModel::LinearPolynomial ?
                mu*(1.e8+mu*3.e7) : 2.e5+(-std::log(.985)-.01)*3.5e7;
            check(close(s.ext_value(e,0,width-1),.985,1.),"relative volume");
            check(close(pressure,exact,1.),"EOS pressure");
        }
    }
    if (words!=s.ext_history.size() || ip!=s.solid_ip_state.size())
        throw std::runtime_error("Mixed solid integration point count");
}

template<class T>
void run() {
    auto m=affine_patch<T>();
    const auto single=solve_structural_cpu(m);
    verify(m,single.state,single.state);
    m.cfg.threads=3;
    const auto threaded=solve_structural_cpu(m);
    verify(m,single.state,threaded.state);
    if (single.state.ext_history!=threaded.state.ext_history)
        throw std::runtime_error("Threaded mixed solid history differs from serial");
#ifdef FHY_HAS_CUDA
    if (structural_gpu_available()) verify(m,single.state,solve_structural_gpu(m).state);
#endif
}
} // namespace m13_mixed_solids

inline void test_m13_mixed_solids() {
    m13_mixed_solids::run<double>();
    m13_mixed_solids::run<float>();
}
