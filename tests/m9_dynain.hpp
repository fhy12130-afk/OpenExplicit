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
#include <stdexcept>
#include <string>
#include <vector>

namespace m9_dynain {
using namespace fhy;
using Path=std::filesystem::path;
using Model=StructuralModel<double>;
using Snapshot=StructuralState<double>;

inline void check(bool condition,const char* what) {
    if (!condition) throw std::runtime_error(what);
}

// Separate displacement-controlled specimens let us measure reactions
// independently for every domain, including the shell's bending moments.
// All coupons stop and remain held during the last 20 preload cycles.
inline void deck(const Path& path,const char* include) {
    std::ofstream out(path);
    out.exceptions(std::ios::failbit|std::ios::badbit);
    out << "*KEYWORD\n";
    if (include) out << "*INCLUDE\n" << include << '\n';
    else out << R"(*NODE
101,0,0,0
102,.01,0,0
103,.01,.01,0
104,0,.01,0
105,0,0,.01
106,.01,0,.01
107,.01,.01,.01
108,0,.01,.01
201,0,.02,0
202,.01,.02,0
203,0,.03,0
204,0,.02,.01
205,.01,.02,.01
206,0,.03,.01
301,0,.04,0
302,.01,.04,0
303,.01,.05,0
304,0,.05,0
305,0,.04,.01
306,.01,.04,.01
307,.01,.05,.01
308,0,.05,.01
401,0,.06,0
402,.01,.06,0
403,.01,.07,0
404,0,.07,0
405,0,.06,.01
406,.01,.06,.01
407,.01,.07,.01
408,0,.07,.01
411,0,.08,0
412,.01,.08,0
413,0,.09,0
414,0,.08,.01
501,0,.10,0
502,.01,.10,0
503,0,.11,0
504,.01,.11,0
505,0,.12,0
506,.01,.12,0
601,0,.13,0
602,.01,.13,0
603,.01,.13,.01
604,0,.13,.01
)";
    out << R"(*MAT_003
1,7850,2e11,.3,2e8,3e10,.6
0,0,0
*MAT_024
2,7850,2e11,.3
0,0,22
*DEFINE_CURVE
22
0,2e8
.002,2.6e8
.01,3e8
*MAT_072R3
3,2400,.2
0,-4.043e7
*MAT_159_CONCRETE
4,2400
4.043e7,0,4
*MAT_071
5,7850,1.95e11,0,5,0
*SECTION_SOLID
1,2
*SECTION_SOLID
2,15
*SECTION_SOLID
3,1
*SECTION_SOLID
4,10
*SECTION_BEAM
5,1,1,2,1
.001,.001,0,0
*SECTION_BEAM
6,3
1e-6
*SECTION_BEAM
7,6
1e-8,0,0,1e-6
*SECTION_SHELL
8,2,0,5
.001
*PART
1,1,1
*PART
2,2,2
*PART
3,3,3
*PART
4,3,4
*PART
5,4,1
*PART
6,5,1
*PART
7,6,1
*PART
8,7,5
*PART
9,8,1
*ELEMENT_SOLID
801,1,101,102,103,104,105,106,107,108
802,2,201,202,203,203,204,205,206,206
803,3,301,302,303,304,305,306,307,308
804,4,401,402,403,404,405,406,407,408
*ELEMENT_SOLID_TET4
805,5,411,412,413,414
*ELEMENT_BEAM
911,6,501,502,503
912,7,503,504
913,8,505,506
*ELEMENT_SHELL
955,9,601,602,603,604
*SET_NODE_LIST
1
101,104,105,108,201,203,204,206
301,304,305,308,401,404,405,408
411,413,414,501,503,505,601,604
*SET_NODE_LIST
2
102,103,106,202,412,504,506
*SET_NODE_LIST
3
107,205
*SET_NODE_LIST
4
302,303,306,307
*SET_NODE_LIST
5
402,403,406,407
*SET_NODE_LIST
6
502,602,603
*BOUNDARY_SPC_SET
1,0,1,1,1,1,1,1
2,0,0,1,1,1,1,1
3,0,0,1,1
4,0,0,1,1
5,0,0,1,1
6,0,0,1,1,1,1,0
*BOUNDARY_PRESCRIBED_MOTION_SET
2,1,2,1,1
3,1,2,1,1.2
4,1,2,1,-1
5,1,2,1,.1
6,1,2,1,1
6,7,2,1,100
*CONTROL_TIMESTEP
1e-7
*CONTROL_BULK_VISCOSITY
0,0
*DEFINE_CURVE
1
0,0
)";
    if (include) out << "1e-6,0\n5e-6,8e-6\n*CONTROL_TERMINATION\n5e-6\n";
    else out << "8e-6,4e-5\n1e-5,3.5e-5\n*CONTROL_TERMINATION\n1.2e-5\n";
    out << "*END\n";
}

struct Capture final : StructuralOutput<double> {
    Snapshot first, elastic;
    Capture() {
        schedule.enabled=OutputSchedule::plot;
        schedule.every[8]=30;
    }
    void append(const Snapshot& s,const std::vector<SectionForce>&,unsigned) override {
        if (s.step.step==0) first=s;
        if (s.step.step==30) elastic=s;
    }
};

inline std::size_t index_of(const std::vector<int>& ids,int id) {
    const auto found=std::find(ids.begin(),ids.end(),id);
    check(found!=ids.end(),"Missing external dynain ID");
    return std::size_t(found-ids.begin());
}

inline double continuous(const Model& m,const Snapshot& before,const Snapshot& after,double tolerance) {
    // Relative L2 jump over each coupon's own DOFs, with no pooling of
    // small concrete/shell signals into the larger steel solid reactions.
    double worst=0;
    const auto compare=[&](const auto& a,const auto& b,const int* indices,int n) {
        double diff=0,scale=0;
        for (int j=0; j<n; ++j) {
            const auto i=indices[j];
            const auto dx=a.at(i)-b.at(i);
            diff+=dot(dx,dx);
            scale+=dot(a[i],a[i]);
        }
        check(scale>0 && diff<tolerance*tolerance*scale,"dynain reaction discontinuity");
        worst=std::max(worst,std::sqrt(diff/scale));
    };
    for (int e=0; e<m.solid.element_count(); ++e) {
        int idx[8]{};
        for (int j=0; j<m.solid.corners(e); ++j) idx[j]=m.solid.nodes[j*m.solid.element_count()+e];
        compare(before.solid_force,after.solid_force,idx,m.solid.corners(e));
    }
    for (const auto& b : m.beams) {
        const int idx[]={b.a,b.b};
        compare(before.beam_force,after.beam_force,idx,2);
        if (!b.mat.axial()) compare(before.beam_moment,after.beam_moment,idx,2);
    }
    const auto& shell=m.shells.at(0);
    compare(before.beam_force,after.beam_force,shell.node,4);
    compare(before.beam_moment,after.beam_moment,shell.node,4);
    return worst;
}

inline void history(const Snapshot& a,const Snapshot& b,double tolerance) {
    const auto near=[&](double x,double y) {
        check(std::abs(x-y)<tolerance*std::max(std::abs(x),1.e-12),"dynain constitutive history");
    };
    check(a.solid_ip_state.size()==10 && b.solid_ip_state.size()==10,"Hex8/Wedge6 NINT");
    for (std::size_t i=0; i<a.solid_ip_state.size(); ++i) {
        const auto& x=a.solid_ip_state[i];
        const auto& y=b.solid_ip_state[i];
        near(x.epsp,y.epsp);
        near(x.stress[0],y.stress[0]);
        near(x.back[0],y.back[0]);
    }
    for (std::size_t i=0; i<a.solid_state.size(); ++i) {
        const auto& x=a.solid_state[i];
        const auto& y=b.solid_state.at(i);
        near(x.kc.lam,y.kc.lam);
        near(x.kc.ev_min,y.kc.ev_min);
        near(x.cscm.damage,y.cscm.damage);
        near(x.cscm.kappa,y.cscm.kappa);
        near(x.cscm.vp[0],y.cscm.vp[0]);
        near(x.epsp,y.epsp);
    }
    for (int j=0; j<4; ++j) {
        const auto& x=a.beam_state[0].point(j);
        const auto& y=b.beam_state[0].point(j);
        near(x.epsp,y.epsp);
        near(x.back.x,y.back.x);
    }
    near(a.beam_state[1].point(0).epsp,b.beam_state[1].point(0).epsp);
    near(a.beam_state[2].reference,b.beam_state[2].reference);
    for (int j=0; j<5; ++j) {
        const auto& x=a.shell_state[0].ip[j];
        const auto& y=b.shell_state[0].ip[j];
        near(x.epsp,y.epsp);
        near(x.stress[0],y.stress[0]);
        near(x.back[0],y.back[0]);
    }
}

// The short reload is above virgin yield but below the retained surface.
// The long reload crosses that surface. Probe a uniform J2 tetrahedron,
// the MAT_024 wedge, a truss, a Hughes-Liu fiber and a membrane layer.
inline void threshold(const Model& m,const Capture& stages,const Snapshot& last) {
    const auto& a=stages.first;
    const auto& b=stages.elastic;
    check(a.step.time==0 && b.step.step==30 && last.step.step==50,"dynain reload timing");
    const auto yielding=[](double initial,double below,double above) {
        check(initial>.001 && std::abs(initial-below)<1.e-8 && above>initial+.0001,
              "Lost plastic hardening or incorrect yield onset on reload");
    };
    const auto tet=index_of(m.solid_ids,805), wedge=index_of(m.solid_ids,802);
    const std::size_t steel[]={tet,wedge};
    for (auto i : steel) {
        const auto& x=b.solid_state[i];
        check(x.stress[0]-x.stress[1]>2.1e8,"Solid reload below virgin yield");
        yielding(a.solid_state[i].epsp,x.epsp,last.solid_state[i].epsp);
    }
    for (int j=0; j<2; ++j) {
        const auto& x=b.beam_state[j].point(0);
        check(x.stress.x>2.1e8,"Beam reload below virgin yield");
        yielding(a.beam_state[j].point(0).epsp,x.epsp,last.beam_state[j].point(0).epsp);
    }
    const auto& p=b.shell_state[0].ip[2];
    check(p.stress[0]>2.1e8,"Shell reload below virgin yield");
    yielding(a.shell_state[0].ip[2].epsp,p.epsp,last.shell_state[0].ip[2].epsp);
    const auto kc=index_of(m.solid_ids,803), cap=index_of(m.solid_ids,804);
    check(a.solid_state[kc].kc.lam>0 && a.solid_state[cap].cscm.damage>.01 &&
          last.solid_state[kc].kc.lam>a.solid_state[kc].kc.lam &&
          last.solid_state[cap].cscm.damage>a.solid_state[cap].cscm.damage,
          "Concrete damage missing or frozen on reload");
}

inline Model transfer(const Path& dir,const Model& m,const Snapshot& s) {
    const auto file=(dir/"stage1.dynain").string(),reload=(dir/"stage2.k").string();
    write_structural_dynain(file,m,s);
    std::ifstream in(file);
    std::string line;
    bool nodes=false;
    std::size_t count=0;
    while (std::getline(in,line)) {
        if (line.empty() || line.front()=='$') continue;
        if (line.front()=='*') { nodes=line=="*NODE"; continue; }
        if (nodes) {
            check(line.size()==56,"dynain requires I8 + 3E16.8");
            ++count;
        }
    }
    check(count==m.solid.X0.size()+m.beam_x.size(),"Missing deformed dynain nodes");
    deck(reload,"stage1.dynain");
    DeckInfo d;
    auto next=load_k_deck<double>(reload,&d);
    check(d.imported_solid_stress_count==5 && d.imported_beam_stress_count==3 &&
          d.imported_shell_stress_count==1 && m.solid_ids==next.solid_ids &&
          m.beam_ids==next.beam_ids && m.shell_ids==next.shell_ids &&
          m.solid_node_ids==next.solid_node_ids && m.beam_node_ids==next.beam_node_ids,
          "dynain counts or external IDs");
    for (std::size_t i=0; i<m.solid.X0.size(); ++i)
        check(std::abs(next.solid.X0[i]-(m.solid.X0[i]+s.solid_u[i].x))<1.e-14,
              "dynain solid geometry");
    for (std::size_t i=0; i<m.beam_x.size(); ++i) {
        const auto delta=next.beam_x[i]-(m.beam_x[i]+s.beam_u[i]);
        check(dot(delta,delta)<1.e-28,"dynain beam/shell geometry");
    }
    return next;
}

// Independent, free-field shell input without an OpenExplicit preamble.
// Global YY is local xx for this rotated quad. Two endpoint histories
// should interpolate to the center of the three-layer receiving section.
inline void shell_card(const Path& dir) {
    const auto file=(dir/"layers.k").string();
    const auto write=[&](int z) {
        std::ofstream(file) << "*KEYWORD\n*INITIAL_STRESS_SHELL\n955,1,2,0,1\n"
            << "-1,0,1e6,0,0,0,0,.001\n" << z << ",0,3e6,0,0,0,0,.003\n"
            << "*NODE\n601,0,0,0\n602,0,1,0\n603,-1,1,0\n604,-1,0,0\n"
            << "*SECTION_SHELL\n8,2,0,3\n.01\n*MAT_003\n1,7850,2e11,.3,2e8,3e10,.6\n0,0,0\n"
            << "*PART\n9,8,1\n*ELEMENT_SHELL\n955,9,601,602,603,604\n*END\n";
    };
    write(1);
    const auto m=load_k_deck<double>(file);
    const auto& layer=m.initial_shell_data.at(0).ip[1];
    check(layer.stress[0]==2.e6 && layer.stress[1]==0 && layer.epsp==.002,
          "Initial shell stress interpolation and local frame");
    write(-1);
    bool rejected=false;
    try { load_k_deck<double>(file); }
    catch (const std::runtime_error&) { rejected=true; }
    check(rejected,"Duplicate shell zeta accepted");
}

inline void run(const Path& dir) {
    shell_card(dir);
    const auto input=(dir/"stage1.k").string();
    deck(input,nullptr);
    const auto m=load_k_deck<double>(input);
    auto s=solve_structural_cpu(m).state;
    const auto stopped=[](const auto& speeds) {
        for (const auto v : speeds) check(dot(v,v)==0,"Preload must end at rest");
    };
    stopped(s.solid_v); stopped(s.beam_v); stopped(s.beam_omega);
    check(std::abs(s.shell_state[0].ip[0].epsp-s.shell_state[0].ip[4].epsp)>.0001,
          "Fixture missing through-thickness gradient");
    const auto next=transfer(dir,m,s);
    Capture record;
    const auto r=solve_structural_cpu_stream<double>(next,nullptr,&record).state;
    const auto jump=continuous(m,s,record.first,.002);
    std::cout << "M9 maximum coupon force/moment relative jump " << jump << '\n';
    history(s,record.first,1.e-7);
    threshold(next,record,r);
#ifdef FHY_HAS_CUDA
    const auto gs=solve_structural_gpu(m).state;
    const auto gpu_model=transfer(dir,m,gs);
    Capture device;
    const auto gr=solve_structural_gpu_stream<double>(gpu_model,nullptr,&device).state;
    continuous(m,gs,device.first,.002);
    history(gs,device.first,1.e-7);
    threshold(gpu_model,device,gr);
    continuous(m,s,gs,1.e-5);
    continuous(m,r,gr,1.e-5);
    history(s,gs,1.e-5);
    history(record.elastic,device.elastic,1.e-5);
    history(r,gr,1.e-5);
#endif
    // Verify that omissions are explicit deletions, never fresh material
    // when a receiving deck supplies the original full topology.
    const auto solid=index_of(m.solid_ids,801);
    s.solid_alive[solid]=s.beam_alive[1]=s.shell_alive[0]=0;
    write_structural_dynain((dir/"eroded.dynain").string(),m,s);
    const auto erased=(dir/"eroded.k").string();
    deck(erased,"eroded.dynain");
    DeckInfo counts;
    const auto filtered=load_k_deck<double>(erased,&counts);
    const auto f=solve_structural_cpu(filtered).state;
    check(counts.imported_solid_stress_count==4 && counts.imported_beam_stress_count==2 &&
          counts.imported_shell_stress_count==0 && !f.solid_alive[solid] &&
          !f.beam_alive[1] && !f.shell_alive[0],"dynain resurrected deleted elements");
}

} // namespace m9_dynain
