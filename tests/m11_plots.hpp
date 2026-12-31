#pragma once

#include "cpu/structural_cpu.hpp"
#include "io/d3plot_reader.hpp"
#include "io/d3plot_writer.hpp"
#include "io/k_reader.hpp"
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <vector>

#ifndef M11_REF_DIR
#define M11_REF_DIR "/tmp/oe_m11_r12_ref"
#endif
#ifndef M11_IMPACT_DECK
#define M11_IMPACT_DECK "examples/m9_impact.k"
#endif

namespace m11_plot_test {

using namespace fhy;
using Ids=std::vector<std::int64_t>;
using Flags=std::vector<std::uint8_t>;
using Path=std::filesystem::path;

inline void check(bool ok,const char* msg) {
    if (!ok) throw std::runtime_error(msg);
}

inline void authentic() {
    const auto base=Path(M11_REF_DIR)/"d3plot";
    if (!std::filesystem::exists(base)) return;
    const D3plotReader r(base.string());
    check(r.word_size==4 && r.title.find("M11 Reference:")==0 && r.control[39]==43 &&
          r.control[27]==13 && r.control[33]==45 && r.control[36]==-10003,"R12 control block");
    check(r.node_ids.size()==17 && r.node_ids[8]==11 && r.node_ids.back()==99 &&
          r.solid_ids==Ids{1,2} && r.beam_ids==Ids{20} && r.shell_ids==Ids{10} &&
          r.part_ids==Ids{1,2,3,4},"R12 sequential NARBS");
    check(r.ix8.at(1)[8]==4 && r.ix2.at(0)[2]==17 && r.ix4.at(0)[4]==2 &&
          r.reference.at(16)[1]==10,"R12 mixed connectivity");
    check(r.n_states()==4 && r.times[0]==0 && std::abs(r.times[1]-3.6410006e-6)<1.e-12 &&
          std::abs(r.times[2]-8.4871726e-6)<1.e-12 &&
          std::abs(r.times[3]-1.04358905e-5)<1.e-12,"R12 volume boundaries");
    const auto first=r.read(0), contact=r.read(2), end=r.read(3);
    check(first.global.at(0)==157 && first.velocity.at(8)[2]==-25 &&
          contact.coordinates.at(8)[2]==double(.039889831f) && contact.acceleration.at(8)[2]==629249.625 &&
          contact.solids.at(0)==-9783558 && std::abs(contact.beams.at(0)+1289.504)<1.e-3 &&
          contact.shells.at(0)==-5558810.5 && contact.shells.at(29)==double(.002f) &&
          std::abs(end.global.at(0)-147.679565)<1.e-5,"R12 mixed history offsets");
    check(end.solid_alive==Flags{1,1} && end.shell_alive==Flags{1} && end.beam_alive==Flags{1},
          "R12 live material IDs");
}

template<class T>
void mixed(const Path& dir,bool dp) {
    auto m=load_k_deck<T>(M11_IMPACT_DECK);
    m.cfg.threads=1;
    m.database.enabled=true;
    auto s=solve_structural_cpu(m).state;
    const auto base=(dir/(dp ? "dp" : "sp")/"d3plot").string();
    const std::uint64_t sector=512*(dp ? 8u : 4u);
    D3plotWriter<T> w(base,m,dp,sector);
    w.write(s);
    const auto t=s.step.time;
    s.step.time+=1.e-6;
    s.solid_alive[1]=0;
    s.beam_alive[1]=0;
    s.solid_state[0].stress[2]=T(-999999.); // not an EOF inside a record
    s.solid_state[0].epsp=T(.125);
    w.write(s);
    s.step.time+=1.e-6;
    s.shell_alive[0]=0;
    w.write(s);
    w.close();
    check(std::filesystem::file_size(base)%sector==0 &&
          std::filesystem::file_size(base+"01")==sector &&
          std::filesystem::file_size(base+"02")==sector &&
          std::filesystem::file_size(base+"03")==sector &&
          !std::filesystem::exists(base+"04"),"d3plot rollover and sector alignment");
    const D3plotReader r(base);
    check(r.title==m.title.substr(0,40) && r.word_size==(dp ? 8u : 4u) &&
          r.n_states()==3 && r.times.front()==(dp ? t : double(float(t))) &&
          r.control[27]==7 && r.control[30]==6 && r.control[33]==33 && r.control[36]==-10003 &&
          r.control[18]==55 && r.control[57]==0,"OpenExplicit d3plot control words");
    check(r.node_ids.size()==21 && r.node_ids.back()==101 &&
          r.solid_ids==Ids{1,2,3,40} && r.beam_ids==Ids{60,70,80} && r.shell_ids==Ids{50} &&
          r.part_ids==Ids{1,2,4,5,6,7,8},"d3plot external IDs and shared nodes");
    check(r.ix8.at(3)==std::array<std::int64_t,9>{2,4,6,21,21,21,21,21,3} &&
          r.ix2.at(0)==std::array<std::int64_t,6>{3,7,4,0,0,5} &&
          r.ix4.at(0)==std::array<std::int64_t,5>{1,2,6,5,4},"d3plot mixed topology");
    const auto a=r.read(0), b=r.read(1), c=r.read(2);
    check(a.solid_alive==Flags{1,1,1,1} && b.solid_alive==Flags{1,1,1,0} &&
          b.shell_alive==Flags{1} && b.beam_alive==Flags{1,0,1} && c.shell_alive==Flags{0} &&
          b.solids.at(2)==-999999. && b.solids.at(6)==.125,"d3plot mixed deletion and stress order");
    const auto& x=m.rigid_bodies.at(0).points.at(0).x;
    const auto motion=rigid_point_motion(m,s,0,x);
    const auto nid=m.rigid_meshes.at(0).node_ids.at(0);
    const auto idx=std::size_t(nid-1);
    const auto round=[&](double v) { return dp ? v : double(float(v)); };
    check(a.coordinates.at(idx)[2]==round(x.z+motion.u.z) &&
          a.velocity.at(idx)[2]==round(motion.v.z) &&
          a.acceleration.at(idx)[2]==round(s.dynamics.previous[0].acceleration(
              x-s.rigid_centers.at(0),motion.v).z) &&
          a.coordinates.at(idx)[2]!=r.reference.at(idx)[2],"d3plot rigid 1x coordinates and kinematics");
    check(a.global.at(0)>0 && a.global.at(41)>0 && a.global.at(42)>0 &&
          std::abs(a.shells.at(29)-.001)<1.e-9,"d3plot part masses and shell thickness");
    bool moving=false;
    for (const auto pair : m.shared_nodes) {
        const auto dof=m.solid.X0.size()+std::size_t(pair.beam);
        const auto acc=s.dynamics.nodes.at(dof).acceleration;
        const auto j=std::size_t(m.beam_node_ids.at(pair.beam)-1);
        check(c.acceleration.at(j)==std::array<double,3>{round(acc.x),round(acc.y),round(acc.z)},
              "d3plot shared DOF acceleration");
        moving=moving || dot(acc,acc)>0;
    }
    check(moving,"d3plot shared acceleration check is vacuous");
    D3plotWriter<T> shorter(base,m,dp);
    shorter.write(s);
    shorter.close();
    check(D3plotReader(base).n_states()==1 && !std::filesystem::exists(base+"02") &&
          std::filesystem::exists(base+"02.previous"),"d3plot stale suffix after shorter rerun");
}

inline void nodal_mass(const Path& dir) {
    // A spring/damper pair, unassigned mass and a cell-free rigid body.
    // Neither inertial contribution owns a geometry material slot.
    StructuralModel<double> m;
    m.beam_x={{0,0,0},{.1,0,0}};
    m.discrete.resize(2);
    for (auto& e : m.discrete) e.b=1;
    m.discrete_part_id={11,37};
    m.point_masses.push_back({1,10,0});
    m.rigid_bodies.resize(1);
    m.rigid_bodies[0].pid=5;
    m.rigid_bodies[0].points.push_back({{0,1,0},3});
    StructuralState<double> s;
    s.beam_u.resize(2); s.beam_v.resize(2); s.beam_omega.resize(2);
    s.beam_v[1].x=1;
    s.discrete_state.resize(2);
    s.rigid_bodies.resize(1);
    s.rigid_bodies[0].v_cm.y=2;
    const auto base=(dir/"mass"/"d3plot").string();
    D3plotWriter<double> w(base,m);
    w.write(s);
    w.close();
    const D3plotReader r(base);
    check(r.part_ids==Ids{11,37} && r.control[51]==2 && r.control[29]==2 &&
          r.ix2.at(0)[5]==1 && r.ix2.at(1)[5]==2 && r.read(0).global.at(0)==11,
          "d3plot material slots or missing point/rigid energy");
}

inline void geometry(const Path& dir) {
    StructuralModel<double> m;
    m.solid.origin_y=1200;
    m.solid.X0={0,1,0,0,1,0};
    m.solid.Y0={0,0,1,0,0,1};
    m.solid.Z0={0,0,0,1,1,1};
    m.solid.nodes={0,1,2,3,4,5,-1,-1};
    m.solid.forms={SolidForm::Wedge6_2Pt};
    m.solid.bc.resize(6);
    m.solid.build_adjacency();
    m.beam_x={{0,0,0},{1,0,0},{0,1,0}};
    m.shared_nodes={{0,0},{1,1},{2,2}};
    m.shells.resize(1);
    auto& shell=m.shells[0];
    shell.count=3; shell.h=.01;
    for (int i=0; i<3; ++i) shell.node[i]=i;
    StructuralState<double> s;
    s.solid_alive={1}; s.shell_alive={1};
    s.solid_u.resize(6); s.solid_v.resize(6); s.solid_state.resize(1);
    s.beam_u.resize(3); s.beam_v.resize(3); s.beam_omega.resize(3);
    s.shell_state.push_back(make_shell_state(shell,m.beam_x.data()));
    s.solid_u[3].y=.125;
    const auto base=(dir/"wedge"/"d3plot").string();
    D3plotWriter<double> w(base,m,true);
    w.write(s);
    s.step.time=.125; s.solid_v[3].y=-1;
    w.write(s);
    w.close();
    const D3plotReader r(base);
    check(r.ix8.at(0)==std::array<std::int64_t,9>{1,2,3,3,4,5,6,6,1} &&
          r.ix4.at(0)==std::array<std::int64_t,5>{1,2,3,3,2} &&
          r.reference.at(3)[1]==1200 && r.read(0).coordinates.at(3)[1]==1200.125 &&
          r.read(1).acceleration.at(3)[1]==-8 && r.n_states()==2,
          "d3plot wedge, triangle, translation and same-volume alignment");
    std::filesystem::resize_file(base+"01",16);
    bool rejected=false;
    try { D3plotReader invalid(base); }
    catch (const std::runtime_error&) { rejected=true; }
    check(rejected,"d3plot reader accepted a truncated state");
}

} // namespace m11_plot_test

inline void m11_plots(const std::filesystem::path& dir) {
    m11_plot_test::authentic();
    m11_plot_test::mixed<float>(dir,false);
    m11_plot_test::mixed<double>(dir,true);
    m11_plot_test::nodal_mass(dir);
    m11_plot_test::geometry(dir);
}
