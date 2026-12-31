#pragma once

#include "cpu/structural_cpu.hpp"
#include "io/k_reader.hpp"
#include "structural_exact.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

namespace m5_rigid {
using namespace fhy;
using test_detail::require;

inline void near(double x, double expected, double tol, const char* what) {
    if (!(std::abs(x-expected)<tol))
        throw std::runtime_error(std::string(what)+" = "+std::to_string(x)+
                                 ", expected "+std::to_string(expected));
}

struct Fixture {
    const char* file;
    ~Fixture() { std::remove(file); }
};

// Two blocks sharing the x=0 face. With 1/8 corner lumping the center
// plane carries half the mass and Izz = 31.2*(.005+.01).
inline StructuralModel<double> blocks(bool merge) {
    Fixture k{"m5_rigid_6dof.k"};
    std::ofstream out(k.file);
    out << R"(*KEYWORD
*SECTION_SOLID
1,1
*PART
left
10,1,1
*PART
right
20,1,2
*NODE
1,-.1,-.1,-.05
2,0,-.1,-.05
3,0,.1,-.05
4,-.1,.1,-.05
5,-.1,-.1,.05
6,0,-.1,.05
7,0,.1,.05
8,-.1,.1,.05
9,.1,-.1,-.05
10,.1,.1,-.05
11,.1,-.1,.05
12,.1,.1,.05
*ELEMENT_SOLID
1,10,1,2,3,4,5,6,7,8
2,20,2,9,10,3,6,11,12,7
*DEFINE_CURVE
1
0,1
1,1
)";
    if (merge) out << R"(*MAT_RIGID
1,7800,2e11,.3
0,0,0
*MAT_020
2,7800,2e11,.3
0,0,0
*CONSTRAINED_RIGID_BODIES
10,20
*LOAD_RIGID_BODY
10,1,1,1000
10,7,1,500
*CONTROL_TERMINATION
.010
)";
    else out << R"(*MAT_RIGID
1,7800,2e11,.3
1,2,7
*MAT_ELASTIC
2,7800,2e9,.3
*PART
free cluster
30,1,2
*NODE
13,.3,-.1,-.05
14,.4,-.1,-.05
15,.4,.1,-.05
16,.3,.1,-.05
17,.3,-.1,.05
18,.4,-.1,.05
19,.4,.1,.05
20,.3,.1,.05
*ELEMENT_SOLID
3,30,13,14,15,16,17,18,19,20
*SET_NODE_LIST
42
10,11,12
*CONSTRAINED_EXTRA_NODES_NODE
10,9
*CONSTRAINED_EXTRA_NODES_SET
10,42
*SET_NODE_LIST
43
13,14,15,16,17,18,19,20
*CONSTRAINED_NODAL_RIGID_BODY_SPC
200,0,43
1,1,7
*SET_PART_LIST
88
20,30
*LOAD_BODY_PARTS
88
*LOAD_BODY_X
1,2
*LOAD_BODY_Y
1,3
*LOAD_BODY_Z
1,-8
*DEFINE_CURVE
2
0,0
.0012,.0001
*BOUNDARY_PRESCRIBED_MOTION_RIGID
10,2,1,1,5,0,.000819,.000325
10,7,2,2,1
*CONTROL_TIMESTEP
.00002
*CONTROL_TERMINATION
.0012
)";
    out << "*END\n";
    out.close();
    require(bool(out),"M5 rigid deck write");
    DeckInfo info;
    auto m=load_k_deck<double>(k.file,&info);
    require(info.rigid_solid_count==std::size_t(merge ? 2 : 1),"Rigid solid count");
    return m;
}

inline void merged_result(const StructuralResult<double>& r) {
    require(r.state.rigid_bodies.size()==1,"Two rigid parts did not merge");
    const auto& s=r.state.rigid_bodies.front();
    near(r.physical_mass,31.2,1e-11,"Merged mass");
    near(s.v_cm.x,10./31.2,1e-11,"R12 rigid velocity");
    near(s.u_cm.x,.05/31.2,1e-13,"R12 rigid displacement");
    near(s.omega.z,5./.468,1e-10,"R12 rigid spin");
    near(2*std::atan2(s.q[3],s.q[0]),.025/.468,1e-12,"R12 rigid angle");
}

inline void merged() {
    auto m=blocks(true);
    m.cfg.dt=1.e-5;
    const auto ref=solve_structural_cpu(m);
    merged_result(ref);
    auto partial=m;
    partial.cfg.steps=417;
    Fixture checkpoint{"m5_merged.bin"};
    save_structural_checkpoint(checkpoint.file,solve_structural_cpu(partial).state);
    const auto restored=load_structural_checkpoint(checkpoint.file,m);
    test_detail::exact_state(ref.state,solve_structural_cpu(m,&restored).state);
    partial.rigid_bodies.front().loads.front().curve[0].value+=1;
    bool rejected=false;
    try { (void)load_structural_checkpoint(checkpoint.file,partial); }
    catch (const std::runtime_error&) { rejected=true; }
    require(rejected,"Rigid restart accepted different loading");
#ifdef FHY_HAS_CUDA
    merged_result(solve_structural_gpu(m));
#endif
    const auto& s=ref.state.rigid_bodies.front();
    std::cout << "M5 merged rigid vx " << s.v_cm.x << " ux " << s.u_cm.x
              << " omega_z " << s.omega.z << " angle " << s.angle.z << '\n';
}

inline void check_nodes(const StructuralModel<double>& m, const StructuralResult<double>& r) {
    const auto& s=r.state;
    near(r.physical_mass,46.8,1.e-11,"Rigid and deformable mass");
    require(s.rigid_bodies.size()==2,"Independent CNRB missing");
    const int a=m.rigid_bodies[0].pid==10 ? 0 : 1;
    const auto& left=s.rigid_bodies[a];
    const auto& other=s.rigid_bodies[1-a];
    const double t=.0012, duration=.000819-.000325;
    near(left.v_cm.x,-t,1.e-12,"Selective gravity X");
    near(left.v_cm.z,4*t,1.e-12,"Selective gravity Z");
    near(left.v_cm.y,0,1.e-14,"Restored Y lock after DEATH");
    near(left.u_cm.y,2.5*duration*duration,1.e-14,"Off-grid acceleration window");
    near(other.v_cm.x,0,1.e-14,"CNRB global X lock");
    near(other.v_cm.y,-3*t,1.e-12,"CNRB base acceleration sign");
    near(other.v_cm.z,8*t,1.e-12,"CNRB gravity");
    near(left.angle.z,.0001,1.e-14,"Rigid rotational displacement");
    require(m.rigid_bodies[a].solid_nodes.size()==8,"Extra node and set attachment");
    for (int n : m.rigid_bodies[a].solid_nodes) {
        const double x=m.solid.X0[n], y=m.solid.Y0[n];
        const double cs=std::cos(.0001), sn=std::sin(.0001);
        near(s.solid_u[n].x,left.u_cm.x+(cs-1)*x-sn*y,1.e-13,"Rotated rigid X");
        near(s.solid_u[n].y,left.u_cm.y+sn*x+(cs-1)*y,1.e-13,"Rotated rigid Y");
        near(s.solid_v[n].y,left.v_cm.y+left.omega.z*(cs*x-sn*y),1.e-13,"Rigid nodal spin");
    }
    bool birth=false, death=false;
    for (const auto& frame : r.samples) {
        if (frame.time==.000325) birth=true;
        if (frame.time==.000819) {
            death=true;
            near(frame.rigid_bodies[a].v_cm.y,5*duration,1.e-13,"Integrated VAD=1");
        }
    }
    require(birth && death,"Motion window was not resolved");
}

inline void attachments() {
    auto m=blocks(false);
    m.cfg.sample_every=1;
    check_nodes(m,solve_structural_cpu(m));
    m.cfg.assembly=AssemblyMode::Atomic;
    check_nodes(m,solve_structural_cpu(m));
#ifdef FHY_HAS_CUDA
    check_nodes(m,solve_structural_gpu(m));
#endif
}

// Compute invariants independently from the point motions in global space,
// including products of inertia. Check throughout the spin, not only at t=0.
inline void invariants(const RigidBodySpec& b, const StructuralResult<double>& r) {
    Vec<double> cm{};
    double mass=0;
    for (const auto& p : b.points) { cm=cm+p.x*p.mass; mass+=p.mass; }
    cm=cm*(1./mass);
    auto angular=[&](const RigidBodyState& s) {
        Vec<double> h{};
        const Vec<double> v{s.q[1],s.q[2],s.q[3]};
        for (const auto& p : b.points) {
            const auto x=p.x-cm;
            const auto arm=x+cross(v,x)*(2*s.q[0])+cross(v,cross(v,x))*2.;
            h=h+cross(arm,cross(s.omega,arm))*p.mass;
        }
        return h;
    };
    RigidBodyState init{};
    init.omega=b.omega;
    const auto h0=angular(init);
    const double ke=.5*dot(h0,b.omega);
    require(!r.samples.empty(),"Empty rigid spin history");
    for (const auto& frame : r.samples) {
        const auto& s=frame.rigid_bodies.front();
        const auto h=angular(s);
        near(.5*dot(h,s.omega)/ke,1,1.e-10,"Gyroscopic energy");
        near(std::sqrt(dot(h,h)/dot(h0,h0)),1,1.e-10,"Angular momentum norm");
        near(std::sqrt(dot(h-h0,h-h0)/dot(h0,h0)),0,1.e-10,"Angular momentum vector");
    }
    const auto dw=r.state.rigid_bodies.front().omega-b.omega;
    require(dot(dw,dw)>.01,"Missing gyroscopic precession");
}

inline void gyroscope() {
    StructuralModel<double> m;
    m.cfg.dt=.0005; m.cfg.steps=4000; m.cfg.sample_every=11;
    m.rigid_bodies.resize(1);
    auto& b=m.rigid_bodies.front();
    b.omega={1.4,3.1,5.7};
    b.points={{{0,0,0},1.7},{{.1,-.04,.07},3},{{0,.2,.03},2},{{.04,.2,-.12},5}};
    invariants(b,solve_structural_cpu(m));
#ifdef FHY_HAS_CUDA
    invariants(b,solve_structural_gpu(m));
#endif
}

inline void beam_cluster() {
    StructuralModel<double> m;
    m.cfg.dt=1.e-7; m.cfg.steps=1;
    m.beam_x={{-.1,0,0},{.1,0,0}};
    m.beams={{0,1,{}, {0,1,0}}};
    m.beam_torque={{1,0,0},{1,0,0}};
    m.beam_load={{0,-1,0},{0,1,0}};
    m.rigid_bodies.resize(1);
    auto& body=m.rigid_bodies.front();
    body.beam_nodes={0,1};
    body.motions.push_back({2,0,{{0,.5},{1,.5}}});
    const auto r=solve_structural_cpu(m);
    const auto& s=r.state;
    const double r2=beam_gyration2(m.beams[0].mat);
    near(s.beam_u.front().z,.5*m.cfg.dt,1.e-14,"Rigid VAD=0");
    near(s.beam_omega[1].x,2*m.cfg.dt/(r.physical_mass*r2),1.e-12,"Beam rotary inertia");
    near(s.beam_omega[0].z,.2*m.cfg.dt/(r.physical_mass*(.01+r2)),1.e-12,"Force couple");
}

inline void rigid_beam_elements() {
    Fixture deck{"m5_rigid_beams.k"};
    std::ofstream out(deck.file);
    out << R"(*KEYWORD
*SECTION_BEAM
1,1,1,2,1
.04,.04
*MAT_RIGID
1,7800,2e11,.3
1,0,5
*PART
rigid shaft
10,1,1
*NODE
1,-.1,0,0
2,0,0,0
3,.1,0,0
*ELEMENT_BEAM
101,10,1,2
102,10,2,3
*LOAD_RIGID_BODY
10,5,1,.5
*DEFINE_CURVE
1
0,1
1,1
*CONTROL_TIMESTEP
1e-5
*CONTROL_TERMINATION
.001
*END
)";
    out.close();
    DeckInfo info;
    const auto m=load_k_deck<double>(deck.file,&info);
    require(info.rigid_beam_count==2 && m.beams.empty() && m.beam_x.empty() &&
            m.rigid_bodies.size()==1 && m.rigid_bodies.front().points.size()==3,
            "Rigid beam partition and shared end");
    const double mass=7800*.2*.02*.02*std::acos(-1.);
    auto check=[&](const StructuralResult<double>& r) {
        near(r.physical_mass,mass,1.e-13,"Shaft mass");
        near(r.state.rigid_bodies.front().omega.x,.0005/(mass*.04*.04/16),
             2.e-10,"Shaft rotary inertia");
    };
    check(solve_structural_cpu(m));
#ifdef FHY_HAS_CUDA
    check(solve_structural_gpu(m));
#endif
}

// A single drift isolates the tributary load before any strain develops.
// The shared solid layer and beam joint carry just 1/4 of full acceleration.
inline void tributary_gravity() {
    StructuralModel<double> m;
    m.solid=make_bar<double>({1,2,1,0,.1,.2,.1});
    m.solid_bc.resize(m.solid.node_count());
    m.solid_materials.resize(2);
    m.solid_materials[1].rho=3*m.solid_materials[0].rho;
    m.solid_material_id={0,1}; m.solid_part_id={11,12};
    m.beam_x={{0,0,0},{0,.1,0},{0,.2,0}};
    m.beams={{0,1,{}, {1,0,0}},{1,2,{}, {1,0,0}}};
    m.beams[1].mat.rho*=3;
    m.beam_part_id={21,22};
    m.part_sets[7]={11,21}; m.load_body_psid=7;
    m.load_body_x={{0,2}}; m.load_body_y={{0,-3}}; m.load_body_z={{0,8}};
    m.cfg.dt=1.e-7; m.cfg.steps=1;
    auto check=[&](const StructuralResult<double>& result) {
        auto displacement=[&](Vec<double> u, int layer) {
            const double factor=.5*m.cfg.dt*m.cfg.dt*(layer==0 ? 1. : layer==1 ? .25 : 0.);
            near(u.x,2*factor,1.e-24,"Tributary X");
            near(u.y,-3*factor,1.e-24,"Tributary Y");
            near(u.z,8*factor,1.e-24,"Tributary Z");
        };
        for (int n=0;n<12;++n) displacement(result.state.solid_u[n],n/4);
        for (int n=0;n<3;++n) displacement(result.state.beam_u[n],n);
    };
    check(solve_structural_cpu(m));
#ifdef FHY_HAS_CUDA
    check(solve_structural_gpu(m));
#endif
}

} // namespace m5_rigid

inline void test_m5_rigid() {
    m5_rigid::merged();
    m5_rigid::attachments();
    m5_rigid::gyroscope();
    m5_rigid::beam_cluster();
    m5_rigid::rigid_beam_elements();
    m5_rigid::tributary_gravity();
}
