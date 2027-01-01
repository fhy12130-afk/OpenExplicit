#pragma once

#include "m5_solids.hpp"

namespace m21 {
namespace mixed_tests {
using namespace fhy;

// Reuse the M5 cantilever with its J2 hardening, mesh and 10 mm stroke.
// A fixed 2 ms ramp allows batched pressure/force dispatches on the GPU.
inline double bend(bool live,SolidForm form) {
    const auto d=m5_solids::cantilever(form);
    StructuralModel<float> m;
    auto& mesh=m.solid;
    mesh.X0.assign(d.solid.X0.begin(),d.solid.X0.end());
    mesh.Y0.assign(d.solid.Y0.begin(),d.solid.Y0.end());
    mesh.Z0.assign(d.solid.Z0.begin(),d.solid.Z0.end());
    mesh.nodes=d.solid.nodes;
    mesh.forms=d.solid.forms;
    mesh.bc=d.solid.bc;
    mesh.build_adjacency();
    m.cfg=d.cfg;
    m.cfg.dt=8.e-7;
    m.cfg.steps=2500;
    m.solid_bc=d.solid_bc;
    m.solid_motion=d.solid_motion;
    for (auto& a:m.solid_motion)
        for (auto& t:a.displacement) t.time*=m.cfg.dt*m.cfg.steps/d.cfg.tend;
    const auto ref=solve_structural_cpu(m);
    const auto got=solve(live,m);
    const std::string label="ELFORM="+std::to_string(int(form));
    auto shear=[&](const auto& r) {
        double sum=0;
        for (int i=0;i<mesh.node_count();++i)
            if (mesh.bc[i]&Bottom) sum-=r.state.solid_force[i].x;
        return sum;
    };
    auto energy=[](const auto& r) {
        double sum=0.;
        for (const auto& h:r.state.solid_state) sum+=h.ie;
        return sum;
    };
    std::cout<<label<<" FP32 base shear CPU "<<shear(ref)<<", "<<(live ? "Metal " : "ShaderHost ")
             <<shear(got)<<" N, IE "<<energy(got)<<" J\n";
    relative(shear(ref),shear(got),.001,label+" base shear");
    relative(energy(ref),energy(got),.0003,label+" internal energy");
    relative(ref.state.step.stable_dt,got.state.step.stable_dt,.0001,label+" CFL");
    const auto& ips=got.state.solid_ip_state;
    check(int(ips.size())==solid_extra_ips(form)*mesh.element_count(),label+" IP count");
    if (!ips.empty()) {
        check(std::abs(ips[0].epsp-ips[1].epsp)>1.e-6,label+" independent IP plasticity");
        for (int i=0;i<2;++i)
            relative(ref.state.solid_ip_state[i].epsp,ips[i].epsp,.001,label+" plastic strain",1.e-7);
    }
    return shear(got);
}

// Three shared vertices have equal and opposite volume increments. A
// material interface must keep those two pressure fields independent.
inline void interface_pressure(bool live,AssemblyMode mode) {
    StructuralModel<float> m;
    m.cfg.assembly=mode;
    m.cfg.dt=1.e-6;
    m.cfg.steps=8;
    auto& a=m.solid;
    a.X0={0,1,0,0,0};
    a.Y0={0,0,1,0,0};
    a.Z0={0,0,0,1,-1};
    a.bc.resize(5);
    a.forms.assign(2,SolidForm::Tet4_NodalPressure);
    a.nodes={0,0,1,2,2,1,3,4};
    a.nodes.resize(16,-1);
    a.build_adjacency();
    m.solid_bc.assign(5,FixX|FixY|FixZ);
    for (int n:{3,4}) m.solid_motion.push_back({n,2,{{0,0},{8.e-6,8.e-5}}});
    for (auto law:{MaterialModel::Elastic,MaterialModel::KCConcrete}) {
        m.cfg.material=law;
        m.solid_materials.assign(2,m.cfg);
        for (int split:{0,1}) {
            m.solid_material_id={0,split};
            const auto ref=solve_structural_cpu(m);
            const auto got=solve(live,m);
            for (int i=0;i<2;++i) {
                const auto* r=ref.state.solid_state[i].stress;
                const auto* g=got.state.solid_state[i].stress;
                relative(r[0]+r[1]+r[2],g[0]+g[1]+g[2],law==MaterialModel::Elastic ? 1.e-5 : .005,
                         "Tet13 pressure by node and material");
                relative(r[2]-r[0],g[2]-g[0],.0001,"Tet13 local deviator");
            }
        }
    }
}

// Stretch the upper edge of the wedge past MXEPS. Only its upper Gauss
// point should fail. NUMFIP=-50 then removes the entire two-point cell.
inline void wedge_erosion(bool live) {
    StructuralModel<float> m;
    auto& a=m.solid;
    a.X0={0,1,0,0,1,0};
    a.Y0={0,0,1,0,0,1};
    a.Z0={0,0,0,1,1,1};
    a.bc.resize(6);
    a.forms={SolidForm::Wedge6_2Pt};
    a.nodes={0,1,2,3,4,5,-1,-1};
    a.build_adjacency();
    m.solid_bc.assign(6,FixX|FixY|FixZ);
    m.solid_motion.push_back({4,0,{{0,0},{1.e-4,.01}}});
    m.cfg.erosion.mxeps=.005;
    m.cfg.dt=1.e-5;
    m.cfg.steps=10;
    for (int threshold:{2,-50}) {
        m.cfg.erosion.numfip=threshold;
        const auto ref=solve_structural_cpu(m);
        const auto got=solve(live,m);
        const auto& ips=got.state.solid_ip_state;
        check(ips.size()==2 && !ips[0].failed && ips[1].failed,"Wedge6 point erosion");
        check(got.state.solid_alive==ref.state.solid_alive &&
              bool(got.state.solid_alive[0])==(threshold==2),"Wedge6 NUMFIP");
        relative(ref.state.solid_state[0].ie,got.state.solid_state[0].ie,.0001,"Wedge6 erosion work");
    }
}

inline StructuralModel<float> column() {
    StructuralModel<float> m;
    auto& a=m.solid;
    a=make_bar<float>({1,5,1,0,.02,.1,.02});
    const SolidForm layers[]={SolidForm::Hex8_1Pt,SolidForm::Hex8_8Pt,SolidForm::Tet4_1Pt,
                              SolidForm::Wedge6_2Pt,SolidForm::Tet4_NodalPressure};
    std::vector<std::array<int,8>> cells;
    for (int e=0;e<5;++e) {
        const int n=solid_corners(layers[e]);
        const int count=n==8 ? 1 : n==6 ? 2 : 6;
        for (int k=0;k<count;++k) {
            std::array<int,8> cell{};
            for (int i=0;i<n;++i) {
                const int b=n==8 ? i : n==6 ? m5_solids::wedge[k][i] : m5_solids::tet[k][i];
                cell[i]=a.nodes[5*b+e];
            }
            cells.push_back(cell);
            a.forms.push_back(layers[e]);
        }
    }
    a.nodes.resize(8*cells.size());
    for (std::size_t e=0;e<cells.size();++e)
        for (int i=0;i<8;++i) a.nodes[i*cells.size()+e]=cells[e][i];
    a.build_adjacency();
    return m;
}

inline void scaled_column(bool live,AssemblyMode mode) {
    auto m=column();
    m.cfg.steps=40;
    m.cfg.tssfac=.4;
    m.cfg.assembly=mode;
    m.dt2ms=-6.e-6;
    m.solid_bc.resize(m.solid.node_count());
    for (int i=0;i<m.solid.node_count();++i) {
        if (m.solid.bc[i]&Bottom) m.solid_bc[i]=FixX|FixY|FixZ;
        if (m.solid.bc[i]&Top) m.solid_motion.push_back({i,1,{{0,0},{1.e-4,-1.e-4}}});
    }
    const auto ref=solve_structural_cpu(m);
    const auto got=solve(live,m);
    check(got.state.solid_ip_state.size()==12,"Hex8 and Wedge6 compact integration point storage");
    relative(ref.state.step.time,got.state.step.time,1.e-5,"mixed adaptive time");
    for (int i=0;i<m.solid.node_count();++i) {
        relative(ref.solid_mass[i],got.solid_mass[i],1.e-5,"mixed scaled mass");
        relative(ref.state.solid_u[i].y,got.state.solid_u[i].y,1.e-4,"mixed displacement",1.e-10);
        relative(ref.state.solid_v[i].y,got.state.solid_v[i].y,1.e-4,"mixed velocity",1.e-5);
    }
    for (int e=0;e<m.solid.element_count();++e) {
        check(got.state.solid_scale[e]>1.,"mass scaling active on each form");
        relative(ref.state.solid_scale[e],got.state.solid_scale[e],1.e-5,"mixed scale");
        relative(ref.state.solid_state[e].ie,got.state.solid_state[e].ie,.0001,"mixed element work");
    }
}

inline void concrete_column(bool live) {
    auto m=column();
    m.cfg.material=MaterialModel::CSCM;
    m.cfg.cscm.generate(30.e6,.019,4);
    m.cfg.dt=5.e-7;
    m.cfg.steps=80;
    m.solid_bc.assign(m.solid.node_count(),FixX|FixY|FixZ);
    for (int i=0;i<m.solid.node_count();++i)
        m.solid_motion.push_back({i,1,{{0,0},{m.cfg.steps*m.cfg.dt,-.003*m.solid.Y0[i]}}});
    const auto ref=solve_structural_cpu(m);
    auto compare=[&](const auto& r,const auto& g) {
        check(r.size()==g.size(),"mixed CSCM history count");
        for (std::size_t e=0;e<r.size();++e) {
            relative(r[e].stress[1],g[e].stress[1],.001,"mixed CSCM stress");
            relative(r[e].cscm.V0,g[e].cscm.V0,1.e-5,"mixed CSCM reference volume");
            relative(r[e].cscm.kappa,g[e].cscm.kappa,.001,"mixed CSCM cap");
            relative(r[e].cscm.strain[1],g[e].cscm.strain[1],.0001,"mixed CSCM history");
            relative(r[e].ie,g[e].ie,.001,"mixed CSCM work");
        }
    };
    auto verify=[&](const StructuralResult<float>& got) {
        compare(ref.state.solid_state,got.state.solid_state);
        compare(ref.state.solid_ip_state,got.state.solid_ip_state);
    };
    verify(solve(live,m));
    auto first=m;
    first.cfg.steps=40;
    const auto cpu=solve_structural_cpu(first);
    const auto gpu=solve(live,first);
    verify(solve(live,m,&cpu.state));
    verify(solve_structural_cpu(m,&gpu.state));
}
} // namespace mixed_tests

inline void mixed(bool live) {
    using namespace mixed_tests;
    const double hex=bend(live,fhy::SolidForm::Hex8_8Pt);
    const double locked=bend(live,fhy::SolidForm::Tet4_1Pt);
    const double projected=bend(live,fhy::SolidForm::Tet4_NodalPressure);
    bend(live,fhy::SolidForm::Wedge6_2Pt);
    check(locked>hex && projected<.5*locked && std::abs(projected-hex)<.5*(locked-hex),
          "ELFORM=13 must reduce artificial stiffness relative to ELFORM=10");
    for (auto mode:{fhy::AssemblyMode::Gather,fhy::AssemblyMode::Atomic}) {
        interface_pressure(live,mode);
        scaled_column(live,mode);
    }
    wedge_erosion(live);
    concrete_column(live);
}
} // namespace m21
