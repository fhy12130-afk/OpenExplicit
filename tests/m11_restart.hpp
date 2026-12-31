#pragma once

#include "common/dynain_io.hpp"
#include "cpu/structural_cpu.hpp"
#include "io/k_reader.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace m11_restart {
using namespace fhy;
using Path=std::filesystem::path;
using Model=StructuralModel<double>;
using Snapshot=StructuralState<double>;
using V=Vec<double>;

inline void check(bool condition,const char* message) {
    if (!condition) throw std::runtime_error(message);
}
inline double norm(V x) { return std::sqrt(dot(x,x)); }

// A supported mixed target with two tetrahedral extensions. The first
// yields and erodes, the second develops active CSCM damage. An oblique
// rigid striker remains in frictional contact at the transfer instant.
inline void fixture(const Path& dir) {
    std::filesystem::create_directories(dir/"mesh");
    std::ofstream(dir/"impact.k") <<
        "*KEYWORD\n*TITLE\nMixed dynamic transfer\n*PARAMETER\nI weak,1\n"
        "*INCLUDE_PATH\nmesh\n*INCLUDE\ntarget.k\n*END\n";
    std::ofstream(dir/"mesh"/"target.k") << R"(*KEYWORD
*PARAMETER_LOCAL
I weak,3
*CONTROL_TIMESTEP
1.e-7
*CONTROL_TERMINATION
6.e-5
*SECTION_SOLID
1,2
*MAT_PLASTIC_KINEMATIC
1,7850,2.e11,.30,3e6,1e9,.5
0,0,0
*MAT_PLASTIC_KINEMATIC
3,7850,2.e11,.30,1e5,1e8,.5
0,0,0.00001
*MAT_CSCM_CONCRETE
9,2400
0
4.043e7,0,4
*MAT_RIGID
2,7850,2.e11,.30
0,0,0
0,0,0,0,0,0
*PART
Block
1,1,1
*PART
Hammer
2,1,2
*NODE
1,0,0,0
2,.04,0,0
3,0,.04,0
4,.04,.04,0
5,0,0,.02
6,.04,0,.02
7,0,.04,.02
8,.04,.04,.02
9,.026,.010,.02004
10,.036,.010,.02004
11,.046,.010,.02004
12,.026,.030,.02004
13,.036,.030,.02004
14,.046,.030,.02004
15,.026,.010,.04004
16,.036,.010,.04004
17,.046,.010,.04004
18,.026,.030,.04004
19,.036,.030,.04004
20,.046,.030,.04004
*ELEMENT_SOLID
1,1,1,2,4,3,5,6,8,7
2,2,9,10,13,12,15,16,19,18
3,2,10,11,14,13,16,17,20,19
*INITIAL_VELOCITY_GENERATION
2,2,0,1,0,-40
0,0,0,0,0,0,0
*CONTACT_AUTOMATIC_SURFACE_TO_SURFACE_ID
        19Oblique drop
2,1,3,3
.2,.1,3,0,5
1,1
$ Tetrahedral extension, shell skin and line elements share the block corners.
*NODE
101,.06,.02,.01
*SECTION_SOLID
4,10
*SECTION_SHELL
5,2,0,3
.001
*SECTION_BEAM
6,1,1,2,1
.001,.001
*SECTION_BEAM
7,6
1.e-6,0,0,4.e-8
*SECTION_DISCRETE
8,0
*MAT_CABLE_DISCRETE_BEAM
7,7850,1.95e11,0,0,0
*MAT_SPRING_ELASTIC
8,1e5
*PART
Weak steel
4,4,&weak
*PART
Skin
5,5,1
*PART
Beam
6,6,1
*PART
Cable
7,7,7
*PART
Spring
8,8,8
*ELEMENT_SOLID_TET4
40,4,2,4,6,101
*ELEMENT_SHELL
50,5,1,2,6,5
*ELEMENT_BEAM
60,6,3,7,4
70,7,5,6
*ELEMENT_DISCRETE
80,8,4,8
*BOUNDARY_SPC_SET
21,0,1,1,1,1,1,1
*SET_NODE_LIST
21
1,2,3,4
*SET_SOLID_TITLE
Reserved
1
1
*SET_BEAM
2
60
*SET_SHELL
&weak
50
*PART
CSCM
9,4,9
*NODE
111,.020,.060,.010
*ELEMENT_SOLID_TET4
41,9,4,3,8,111
*INTERFACE_SPRINGBACK_LSDYNA
0
*END
)";
}

struct Capture final : StructuralOutput<double> {
    Snapshot first;
    Capture() {
        schedule.enabled=OutputSchedule::plot;
        schedule.every[8]=100;
    }
    void append(const Snapshot& s,const std::vector<SectionForce>&,unsigned) override {
        if (s.step.step==0) first=s;
    }
};

struct Totals {
    double ke=0;
    V p{}, l{};
    void add(double mass,V x,V v,double inertia=0,V w={}) {
        ke+=.5*(mass*dot(v,v)+inertia*dot(w,w));
        p=p+v*mass;
        l=l+cross(x,v)*mass+w*inertia;
    }
};

// Use the solver's actual lumped masses. Shared translational DOFs are
// counted once. The fixture has a separate, solid-only rigid striker.
inline Totals totals(const Model& m,const Snapshot& s,const StructuralResult<double>& r) {
    Totals sum;
    const auto& a=m.solid;
    std::vector<bool> shared(a.X0.size());
    for (const auto pair : m.shared_nodes) shared.at(pair.solid)=true;
    for (std::size_t i=0; i<a.X0.size(); ++i) if (!shared[i])
        sum.add(r.solid_mass.at(i),V{a.X0[i],a.Y0[i],a.Z0[i]}+s.solid_u[i],s.solid_v[i]);
    for (std::size_t i=0; i<m.beam_x.size(); ++i)
        sum.add(r.beam_mass.at(i),m.beam_x[i]+s.beam_u[i],s.beam_v[i]);
    for (std::size_t e=0; e<m.beams.size(); ++e) {
        const auto& b=m.beams[e];
        const double j=.5*reference_beam_mass(m,e)*s.beam_scale[e]*beam_gyration2(b.mat);
        sum.add(0,{},{},j,s.beam_omega[b.a]);
        sum.add(0,{},{},j,s.beam_omega[b.b]);
    }
    for (std::size_t e=0; e<m.shells.size(); ++e) {
        const auto& h=m.shells[e];
        const auto& history=s.shell_state[e];
        const double j=h.mat.rho*h.h*history.area*s.shell_scale[e]*shell_gyration2(h,history)/h.count;
        for (int i=0; i<h.count; ++i) sum.add(0,{},{},j,s.beam_omega[h.node[i]]);
    }
    const auto& b=s.rigid_bodies.at(0);
    const auto center=s.rigid_centers.at(0);
    for (const auto& pt : m.rigid_bodies.at(0).points) {
        const auto arm=structural_detail::rigid_detail::rotate(b.q,pt.x-center);
        sum.add(pt.mass,center+b.u_cm+arm,b.v_cm+cross(b.omega,arm));
    }
    return sum;
}

// Decode the bare I10 + 6F10 values independently. R12 does not see the
// higher precision residuals, contact memory or reference mass comments.
inline void check_cards(const Path& dir,const Model& m,const Snapshot& s) {
    std::ifstream input(dir/"velocities.k");
    std::string line;
    std::ifstream dynain(dir/"dynain");
    int sid=0;
    bool checked=false, shell=false;
    while (std::getline(dynain,line)) {
        if (line=="*SET_SOLID") {
            std::getline(dynain,line);
            sid=std::stoi(line);
            std::getline(dynain,line);
            check(sid>3 && sid!=40 && std::stoi(line)==40,"Incorrect ESID or deletion set membership");
        } else if (line=="*DELETE_ELEMENT_SOLID") {
            std::getline(dynain,line);
            checked=sid && std::stoi(line)==sid;
        } else if (line=="*INITIAL_STRESS_SHELL") {
            do { std::getline(dynain,line); } while (dynain && line.front()=='$');
            const std::size_t widths[]={80,48,80};
            for (auto width : widths)
                check(std::getline(dynain,line) && line.size()==width,"Invalid shell LARGE=1 stress card");
            shell=true;
        }
    }
    check(checked && shell,"Missing deletion set or shell stress");
    std::map<int,std::pair<V,V>> rows;
    while (std::getline(input,line)) {
        if (line.empty() || line.front()=='$' || line.front()=='*') continue;
        check(line.size()==70,"Wrong velocity card width");
        const int id=std::stoi(line.substr(0,10));
        double a[6]{};
        for (int j=0; j<6; ++j) a[j]=std::stod(line.substr(10+10*j,10));
        check(rows.emplace(id,std::make_pair(V{a[0],a[1],a[2]},V{a[3],a[4],a[5]})).second,
              "Duplicate velocity NID");
    }
    check(rows.size()==22,"Missing velocity cards");
    const auto compare=[&](V a,V b) {
        check(norm(a-b)<=5.e-4*norm(b),"Inaccurate R12 velocity card");
    };
    for (std::size_t i=0; i<m.solid_node_ids.size(); ++i)
        compare(rows.at(m.solid_node_ids[i]).first,s.solid_v[i]);
    for (std::size_t i=0; i<m.beam_node_ids.size(); ++i) {
        const auto& row=rows.at(m.beam_node_ids[i]);
        compare(row.first,s.beam_v[i]);
        compare(row.second,s.beam_omega[i]);
    }
    const auto& b=s.rigid_bodies.at(0);
    const auto& points=m.rigid_bodies.at(0).points;
    for (std::size_t i=0; i<points.size(); ++i) {
        const auto& row=rows.at(m.rigid_meshes[0].node_ids[i]);
        const auto arm=structural_detail::rigid_detail::rotate(b.q,points[i].x-s.rigid_centers[0]);
        compare(row.first,b.v_cm+cross(b.omega,arm));
        compare(row.second,b.omega);
    }
}

inline double jump(const std::vector<V>& a,const std::vector<V>& b) {
    double delta=0,scale=0;
    check(a.size()==b.size(),"Force count changed");
    for (std::size_t i=0; i<a.size(); ++i) {
        const auto d=a[i]-b[i];
        delta+=dot(d,d);
        scale+=dot(a[i],a[i]);
    }
    check(scale>0 && delta<4.e-6*scale,"Dynamic restart force or moment discontinuity");
    return std::sqrt(delta/scale);
}

template<class Solve>
void handoff(const Path& dir,Solve solve) {
    const auto source=dir/"source";
    const auto package=dir/"stage";
    fixture(source);
    const auto input=(source/"impact.k").string();
    auto m=load_k_deck<double>(input);
    m.cfg.steps=150;
    const auto r=solve(m,nullptr,nullptr);
    const auto& s=r.state;
    check(s.step.time>0 && s.step.time<m.cfg.tend && norm(s.contact_resultants.at(0))>1.e5 &&
          norm(s.rigid_bodies.at(0).omega)>100 && norm(s.solid_u.at(5))>0 &&
          s.solid_alive==std::vector<unsigned char>{1,0,1} && s.solid_state[0].epsp>.001 &&
          s.solid_state[2].cscm.damage>.001,"Dynamic fixture did not reach the expected impact state");
    write_structural_restart_package(package,input,m,s);
    check_cards(package,m,s);
    std::filesystem::rename(source,dir/"archive");
    const auto deck=(package/"continue_in_lsdyna.k").string();
    const auto report=check_k_deck(deck);
    check(report.unsupported_blockers.empty() && !report.supported.count("*INITIAL_VELOCITY_GENERATION") &&
          report.supported.at("*INITIAL_VELOCITY_NODE")==1 && report.supported.at("*NODE")==1 &&
          report.supported.at("*DELETE_ELEMENT_SOLID")==1,"Stale start conditions in restart package");
    DeckInfo info;
    auto next=load_k_deck<double>(deck,&info);
    check(info.imported_solid_stress_count==2 && info.imported_beam_stress_count==2 &&
          info.imported_shell_stress_count==1 && m.solid_ids==next.solid_ids &&
          m.solid_node_ids==next.solid_node_ids && m.beam_node_ids==next.beam_node_ids &&
          !next.springback,"Missing restart history or stale springback request");
    next.cfg.steps=5;
    Capture record;
    const auto continued=solve(next,nullptr,&record);
    const auto& t=record.first;
    check(continued.state.step.step==5 && t.step.time==0 && t.solid_alive==s.solid_alive &&
          continued.state.solid_alive==s.solid_alive &&
          std::abs(t.solid_state[0].epsp-s.solid_state[0].epsp)<1.e-11 &&
          std::abs(t.solid_state[2].cscm.damage-s.solid_state[2].cscm.damage)<1.e-11,
          "Failed to continue plasticity, damage or erosion");
    for (std::size_t i=0; i<s.solid_u.size(); ++i) {
        const V x{m.solid.X0[i],m.solid.Y0[i],m.solid.Z0[i]};
        const V y{next.solid.X0[i],next.solid.Y0[i],next.solid.Z0[i]};
        check(norm(y-(x+s.solid_u[i]))<1.e-14,"Restart geometry mismatch");
    }
    const auto a=totals(m,s,r), b=totals(next,t,continued);
    check(a.ke>0 && std::abs(b.ke-a.ke)<1.e-10*a.ke && norm(b.p-a.p)<1.e-10*norm(a.p) &&
          norm(b.l-a.l)<1.e-10*norm(a.l),"Dynamic restart lost kinetic energy or momentum");
    const auto worst=std::max({jump(s.solid_force,t.solid_force),jump(s.beam_force,t.beam_force),
                               jump(s.beam_moment,t.beam_moment),jump(s.contact_resultants,t.contact_resultants)});
    std::cout << "M11 dynamic handoff relative jumps, KE " << std::abs(b.ke/a.ke-1)
              << ", P " << norm(b.p-a.p)/norm(a.p) << ", L " << norm(b.l-a.l)/norm(a.l)
              << ", worst force or moment " << worst << '\n';
    // Exporting again must replace previous stress and deletion blocks.
    auto erased=continued.state;
    erased.beam_alive[0]=erased.shell_alive[0]=0;
    write_structural_restart_package(dir/"third",deck,next,erased);
    const auto stage3=(dir/"third"/"continue_in_lsdyna.k").string();
    const auto third=load_k_deck<double>(stage3);
    check(third.initial_solid_alive==s.solid_alive && third.initial_beam_alive==erased.beam_alive &&
          third.initial_shell_alive==erased.shell_alive,"Eroded element resurrected on second transfer");
    const auto cards=check_k_deck(stage3);
    check(cards.supported.at("*SET_SOLID")==2 && cards.supported.at("*SET_BEAM")==2 &&
          cards.supported.at("*SET_SHELL")==2,"Stale or missing deletion set");
}

inline void run(const Path& dir) {
    handoff(dir/"restart-cpu",solve_structural_cpu_stream<double>);
#ifdef FHY_HAS_CUDA
    if (structural_gpu_available()) handoff(dir/"restart-gpu",solve_structural_gpu_stream<double>);
#endif
}

} // namespace m11_restart
