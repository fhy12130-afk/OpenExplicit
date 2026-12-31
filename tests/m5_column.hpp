#pragma once
#include "cpu/structural_cpu.hpp"
#include "common/structural_checkpoint.hpp"
#include "io/k_reader.hpp"
#include "io/vtk_writer.hpp"
#include "structural_exact.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace m5_column {
using namespace fhy;
using test_detail::require;

struct File {
    const char* path;
    ~File() { std::remove(path); }
};

// Reconstructed from the supplied three-layer R12 comparison. SI units.
// A 2 x 2 cap has nine nodes. A separate steel base is fully integrated.
inline StructuralModel<double> column() {
    constexpr double width=.08, height=.24;
    constexpr int ny=11, steel=1;
    const auto mesh=make_bar<double>({2,ny,2,0,width,height,width});
    File file{"m5_composite.k"};
    std::ofstream out(file.path);
    out << std::setprecision(17) << R"(*KEYWORD
*PARAMETER
R FC2,-4.043e7,R FC3,-5.5e7,R STROKE,.0012
*MAT_PLASTIC_KINEMATIC
1,7800,2e11,.3,3e8,1e9,.5
*MAT_072R3
2,2400,.2
       0.0      &FC2       0.0
*MAT_CONCRETE_DAMAGE_REL3
3,2400,.2
0,&FC3
*SECTION_SOLID
1,2
*SECTION_SOLID
2,1
*HOURGLASS
1,1,.025,1,1.5,.06
*PART
Steel
1,1,1
*PART
Concrete
2,2,2
*PART
High strength concrete
3,2,3
*NODE
)";
    for (int i=0; i<mesh.node_count(); ++i)
        out << i+1 << ',' << mesh.X0[i] << ',' << mesh.Y0[i] << ',' << mesh.Z0[i] << '\n';
    out << "*ELEMENT_SOLID\n";
    for (int e=0; e<mesh.element_count(); ++e) {
        out << 1000+e << ',' << (e/4<steel ? 1 : e/4<(ny+steel)/2 ? 2 : 3);
        for (int a=0; a<8; ++a) out << ',' << mesh.nodes[a*mesh.element_count()+e]+1;
        out << '\n';
    }
    for (int layer=0; layer<=ny; layer+=ny) {
        out << "*SET_NODE_LIST\n" << (layer ? 20 : 10) << '\n';
        for (int n=1; n<=9; ++n) out << 9*layer+n << (n==8 || n==9 ? '\n' : ',');
    }
    out << "*DATABASE_CROSS_SECTION_PLANE\n0,0," << height/2 << ",0,0,1,0\n";
    out << R"(*BOUNDARY_SPC_SET
10,0,1,1,1,0,0,0
*CONSTRAINED_NODAL_RIGID_BODY_SPC
200,0,20
1,6,7
*BOUNDARY_PRESCRIBED_MOTION_RIGID
200,2,2,30,&-STROKE
*CONTROL_TERMINATION
.015
*DAMPING_GLOBAL
0,200
*DEFINE_CURVE
30
)";
    for (int i=0; i<=100; ++i) out << .015*(i/100.) << ',' << smooth_step(i/100.) << '\n';
    out << "*END\n";
    out.close();
    require(bool(out),"Writing composite deck");
    auto m=load_k_deck<double>(file.path);
    m.cfg.sample_every=1;
    return m;
}

struct Forces {
    double peak=0, section=0, final=0, final_section=0;
};
inline Forces forces(const StructuralResult<double>& r) {
    Forces f;
    for (const auto& s : r.samples) {
        f.final=s.rigid_bodies.at(0).force.y*.001;
        f.final_section=s.sections.at(0).concrete_axial_force*.001;
        f.peak=std::max(f.peak,f.final);
        f.section=std::max(f.section,f.final_section);
    }
    return f;
}


inline void verify(const StructuralModel<double>& m, const StructuralResult<double>& r, Forces ref) {
    const auto f=forces(r);
    for (int i : m.rigid_bodies.at(0).solid_nodes)
        require(std::abs(r.state.solid_u[i].y+.0012)<1.e-15,"CNRB cap displacement");
    require(std::abs(f.peak-ref.peak)<.02 && std::abs(f.section-ref.section)<.02 &&
            std::abs(f.final-ref.final)<.02 && std::abs(f.final_section-ref.final_section)<.02,
            "Composite reaction or mid-section parity");
}

inline void composite() {
    auto m=column();
    require(m.solid_materials.size()==3 && m.solid_materials[0].material==MaterialModel::J2Plastic &&
            m.solid_materials[1].kc.fc==40430000 && m.solid_materials[2].kc.fc==55000000 &&
            m.rigid_bodies.size()==1 && m.rigid_bodies[0].solid_nodes.size()==9,
            "Composite material table or rigid cap");
    const auto r=solve_structural_cpu(m);
    const auto ref=forces(r);
    std::cout << "Composite reaction and section (kN), peak " << ref.peak << ", " << ref.section
              << ", final " << ref.final << ", " << ref.final_section << '\n';
    require(std::abs(ref.peak/274.7-1)<.05 && std::abs(ref.section/274.7-1)<.05 &&
            std::abs(ref.final/206-1)<.05 && std::abs(ref.final_section/206-1)<.05,
            "Reconstructed column comparison");
    verify(m,r,ref);
    require(r.state.solid_ip_state.size()==32,"Steel base integration points");
    m.cfg.threads=4;
    const auto multi=solve_structural_cpu(m);
    test_detail::exact_state(r.state,multi.state);
    require(multi.samples.size()==r.samples.size(),"Column sample count");
    for (std::size_t i=0; i<r.samples.size(); ++i) {
        test_detail::exact(multi.samples[i].rigid_bodies,r.samples[i].rigid_bodies,"Rigid samples");
        test_detail::exact(multi.samples[i].sections,r.samples[i].sections,"Section samples");
    }
    auto partial=m;
    partial.cfg.steps=std::floor(.7*r.state.step.step);
    partial.cfg.threads=1;
    File file{"m5_column.bin"};
    save_structural_checkpoint(file.path,solve_structural_cpu(partial).state);
    const auto checkpoint=load_structural_checkpoint(file.path,m);
    test_detail::exact_state(r.state,solve_structural_cpu(m,&checkpoint).state);
    auto changed=m;
    changed.solid_materials[2].kc.fc+=1;
    bool rejected=false;
    try { (void)load_structural_checkpoint(file.path,changed); }
    catch (const std::runtime_error&) { rejected=true; }
    require(rejected,"Material change accepted on restart");
#ifdef FHY_HAS_CUDA
    const auto gpu=solve_structural_gpu(m);
    verify(m,gpu,ref);
    save_structural_checkpoint(file.path,solve_structural_gpu(partial).state);
    const auto gpu_checkpoint=load_structural_checkpoint(file.path,m);
    test_detail::exact_state(gpu.state,solve_structural_gpu(m,&gpu_checkpoint).state);
    m.cfg.assembly=AssemblyMode::Atomic;
    verify(m,solve_structural_gpu(m),ref);
#endif
    m.cfg.assembly=AssemblyMode::Atomic;
    verify(m,solve_structural_cpu(m),ref);
}

// Topology and history routing fixture. Distinct EIDs are deliberately out
// of formulation order. Two styles of prism collapse share the same brick.
inline void mixed_vtk() {
    File deck{"m5_mixed.k"}, vtk{"m5_mixed.vtk"};
    std::ofstream(deck.path) << R"(*KEYWORD
*NODE
1,0,0,0
2,1,0,0
3,1,1,0
4,0,1,0
5,0,0,1
6,1,0,1
7,1,1,1
8,0,1,1
*PART
Regular
1,1,1
*PART
Nodal
2,2,2
*PART
Full
3,3,1
*SECTION_SOLID
1,1
*SECTION_SOLID
2,13
*SECTION_SOLID
3,2
*MAT_001
1,1000,1e7,.2
*MAT_001
2,2000,2e7,.2
*ELEMENT_SOLID
60,1,1,5,6,2,3,3,7,7
70,1,1,3,4,4,5,7,8,8
20,3,1,2,3,4,5,6,7,8
10,1,1,2,4,5,5,5,5,5
*ELEMENT_SOLID_TET4
30,2,1,2,4,5
*INITIAL_STRESS_SOLID
60,1,8,1,1
-11,0,0,0,0
0,0,0,0,0
0,0,0,0,0
20,1,8,1,1
-22,0,0,0,0
0,0,0,0,0
0,0,0,0,0
*SET_PART_LIST
101
3
*DATABASE_CROSS_SECTION_PLANE
101,0.5,0,0,1.5,0,0
*DATABASE_CROSS_SECTION_PLANE
101,0,0,0,1,1,0
*CONTROL_TIMESTEP
1e-5
*CONTROL_TERMINATION
1e-5
*END
)";
    auto m=load_k_deck<double>(deck.path);
    m.solid_bc.assign(8,FixX|FixY|FixZ); // keep the prestress stationary
    require(m.solid_ids==std::vector<int>({20,10,30,60,70}) &&
            m.initial_solid_data.at(0).stress[0]==-22 && m.initial_solid_data.at(3).stress[0]==-11,
            "Sorted EID history mapping");
    require(m.solid.node_corner_idx.size()==28 && m.solid.forms.at(2)==SolidForm::Tet4_NodalPressure,
            "Mixed solid connectivity");
    auto r=solve_structural_cpu(m);
    require(std::abs(r.physical_mass-2500)<1e-9,"Mixed physical mass");
    const auto& cuts=r.samples.back().sections;
    require(cuts.size()==2 && std::abs(cuts[0].concrete_axial_force-22)<1e-3 &&
            std::abs(cuts[1].concrete_axial_force-11/std::sqrt(2.))<1e-3,
            "PSID selection or oblique section projection");
    r.state.solid_u[0]={.25,.375,-.5};
    write_vtk_unstructured(vtk.path,m,r.state);
    std::ifstream in(vtk.path);
    std::string token;
    while (in>>token && token!="POINTS") {}
    int count=0, size=0;
    Vec<double> p{};
    in>>count>>token>>p.x>>p.y>>p.z;
    require(count==8 && p.x==.25 && p.y==.375 && p.z==-.5,"Physical VTK scale");
    while (in>>token && token!="CELLS") {}
    in>>count>>size;
    require(count==5 && size==33,"Mixed VTK size");
    const int corners[]={8,4,4,6,6}, types[]={12,10,10,13,13};
    for (int n : corners) {
        in>>count;
        require(count==n,"VTK active corners");
        for (int i=0; i<n; ++i) {
            int id=-1;
            in>>id;
            require(id>=0 && id<8,"Invalid VTK point ID");
        }
    }
    in>>token>>count;
    require(token=="CELL_TYPES" && count==5,"VTK type header");
    for (int code : types) {
        int id=-1;
        in>>id;
        require(id==code,"VTK cell type");
    }
}
// A free brick and a separately meshed loading plate have no supports.
// Both directions of the contact search must exchange equal impulses.
inline void coupled_contact() {
    File deck{"m5_loaded_plate.k"};
    std::ofstream(deck.path) << R"(*KEYWORD
*PART
Block
1,1,1
*PART
Plate
2,1,2
*SECTION_SOLID
1,1
*MAT_ELASTIC
1,1000,1e7,.25
*MAT_RIGID
2,1000,1e7,.25
0,0,0
*NODE
1,0,0,0
2,1,0,0
3,1,1,0
4,0,1,0
5,0,0,1
6,1,0,1
7,1,1,1
8,0,1,1
9,0,1,0
10,1,1,0
11,1,1.1,0
12,0,1.1,0
13,0,1,1
14,1,1,1
15,1,1.1,1
16,0,1.1,1
*ELEMENT_SOLID
1,1,1,2,3,4,5,6,7,8
2,2,9,10,11,12,13,14,15,16
*CONTACT_AUTOMATIC_SURFACE_TO_SURFACE
1,2,3,3
.3,0,0,0,20
*LOAD_RIGID_BODY
2,2,1,-1000
2,5,1,50
*DEFINE_CURVE
1
0,1
1,1
*CONTROL_TIMESTEP
1e-5
*CONTROL_TERMINATION
.0002
*END
)";
    auto m=load_k_deck<double>(deck.path);
    require(m.contact_body==0 && m.rigid_bodies.size()==1,"Loaded plate routed as prescribed-only");
    const auto ref=solve_structural_cpu(m);
    auto check=[](const StructuralResult<double>& r) {
        const auto& b=r.state.rigid_bodies[0];
        double p=100*b.v_cm.y;
        for (std::size_t i=0; i<r.solid_mass.size(); ++i)
            p+=r.solid_mass[i]*r.state.solid_v[i].y;
        require(std::abs(p+.2)<1.e-11 && r.peak_normal_force>0 &&
                std::abs(b.contact_moment.x)>1.e-4,"Coupled plate impulse or moment");
    };
    check(ref);
    const auto fp32=solve_structural_cpu(load_k_deck<float>(deck.path));
    require(std::abs(fp32.peak_normal_force/ref.peak_normal_force-1.)<1.e-4 &&
            std::abs(fp32.state.rigid_bodies[0].v_cm.y-ref.state.rigid_bodies[0].v_cm.y)<1.e-8,
            "Initial plate overlap or rotating footprint lost in FP32");
    m.cfg.steps=7;
    const auto state=solve_structural_cpu(m).state;
    m.cfg.steps=0;
    test_detail::exact_state(ref.state,solve_structural_cpu(m,&state).state);
#ifdef FHY_HAS_CUDA
    check(solve_structural_gpu(m));
#endif
}
} // namespace m5_column

inline void test_m5_column() {
    m5_column::mixed_vtk();
    m5_column::coupled_contact();
    m5_column::composite();
}
