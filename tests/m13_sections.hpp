#pragma once

#include "common/dynain_io.hpp"
#include "cpu/structural_cpu.hpp"
#include "io/k_reader.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

namespace m13_sections {

using namespace fhy;
using Path=std::filesystem::path;

inline void check(bool ok,const char* message) {
    if (!ok) throw std::runtime_error(message);
}

inline void close(double actual,double expected,double rel,const char* message) {
    if (!(std::abs(actual-expected)<=rel*std::max(1.e-10,std::abs(expected))))
        throw std::runtime_error(std::string(message)+" expected "+std::to_string(expected)+
                                 " obtained "+std::to_string(actual));
}

struct Files {
    Path dir=std::filesystem::temp_directory_path()/("oe_m13_sections_"+
        std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    Files() { check(std::filesystem::create_directory(dir),"M13 section test directory"); }
    ~Files() { std::error_code ec; std::filesystem::remove_all(dir,ec); }

    std::string deck(bool reload) const {
        const auto path=(dir/(reload ? "reload.k" : "load.k")).string();
        std::ofstream out(path);
        out.exceptions(std::ios::badbit|std::ios::failbit);
        out<<"*KEYWORD\n";
        if (reload) out<<"*INCLUDE\nsections.dynain\n";
        else out<<R"(*NODE
1,0,0,0
2,.01,0,0
3,0,.01,0
4,.01,.01,0
5,0,.02,0
6,.01,.02,0
7,0,.03,0
8,.01,.03,0
9,.01,.04,0
10,0,.04,0
11,0,.05,0
12,.01,.05,0
13,0,.06,0
)";
        out<<R"(*MAT_015
1,7850,0,2.e11,.3
2.5e8,3.5e8,.5,.03,1.1,1800,293,1
480,0,0,0,.05,.35,-2,.002
.61
*SECTION_BEAM
1,1,1,2,1
.001,.001,0,0
*SECTION_BEAM
2,2
1.e-6,8.e-14,8.e-14,1.6e-13
*SECTION_BEAM
3,3
1.e-6
*SECTION_SHELL
4,2,0,5
.001
*SECTION_SHELL
5,4,0,3
.001
*PART
1,1,1
*PART
2,2,1
*PART
3,3,1
*PART
4,4,1
*PART
5,5,1
*ELEMENT_BEAM
101,1,1,2,3
102,2,3,4,5
103,3,5,6
*ELEMENT_SHELL
104,4,7,8,9,10
105,5,11,12,13,13
*SET_NODE_LIST
1
1,3,5,7,10,11,13
*SET_NODE_LIST
2
2,4,6,8,9,12
*BOUNDARY_SPC_SET
1,0,1,1,1,1,1,1
2,0,0,1,1,1,1,1
*BOUNDARY_PRESCRIBED_MOTION_SET
2,1,2,1,1
*DEFINE_CURVE
1
0,0
1.e-7,.00012
*CONTROL_TIMESTEP
1.e-7
*CONTROL_TERMINATION
1.e-7
*END
)";
        return path;
    }
};

// For a single plastic step the entire flow, temperature and fracture
// increments are known independently from the returned stress and epsp.
template<class T>
inline void check_coupons(const StructuralModel<T>& m,const StructuralState<T>& s) {
    const double tol=sizeof(T)==4 ? 2.e-5 : 2.e-11;
    check(s.step.step==1 && s.ext_history.size()==5*(4+4+1+5+3),"M13 section history allocation");
    const auto point=[&](int e,int ip,double ep,double q,double tri) {
        const double rate=ep/1.e-7, log_rate=std::log(rate);
        const double temp=293.+.9*q*ep/(7850.*480.);
        const double ef=(.05+.35*std::exp(-2.*tri))*(1.+.002*log_rate)*
                        (1.+.61*(temp-293.)/(1800.-293.));
        check(ep>0 && ep<ef,"M13 expected section plasticity below fracture");
        close(q,(2.5e8+3.5e8*std::sqrt(ep))*(1.+.03*log_rate),tol,"M13 section consistency");
        close(s.ext_value(e,ip,0),ep,tol,"M13 section equivalent strain");
        close(s.ext_value(e,ip,1),ep/ef,tol,"M13 section fracture integral");
        close(s.ext_value(e,ip,2),temp,tol,"M13 section heat");
        close(s.ext_value(e,ip,3),rate,tol,"M13 section rate");
        close(s.ext_value(e,ip,4),tri,tol,"M13 section triaxiality");
    };
    for (int e=0; e<3; ++e) {
        check(s.beam_alive[e] && m.beams[e].mat.elform==e+1,"M13 beam form");
        const double strain=e==2 ? .012 : .012/1.006;
        for (int p=0; p<m.beams[e].mat.fiber_count(); ++p) {
            const auto& f=s.beam_state[e].point(p);
            close(f.epsp+f.stress.x/2.e11,strain,tol,"M13 axial strain decomposition");
            point(e,p,f.epsp,f.stress.x,1./3.);
        }
    }
    for (int e=0; e<2; ++e) {
        check(s.shell_alive[e] && m.shells[e].count==4-e,"M13 shell form");
        for (int p=0; p<m.shells[e].nip; ++p) {
            const auto& ip=s.shell_state[e].ip[p];
            const double x=ip.stress[0],y=ip.stress[1];
            const double q=std::sqrt(x*x-x*y+y*y);
            check(ip.stress[2]==0 && x>y && y>0,"M13 plane stress membrane");
            const double ex=(x-.3*y)/2.e11+ip.epsp*(x-.5*y)/q;
            const double ey=(y-.3*x)/2.e11+ip.epsp*(y-.5*x)/q;
            close(ex,.012/1.012,tol,"M13 shell axial strain decomposition");
            check(std::abs(ey)<tol*.012,"M13 shell transverse compatibility");
            point(3+e,p,ip.epsp,q,(x+y)/(3.*q));
        }
    }
}

template<class T>
inline void compare(const StructuralState<T>& a,const StructuralState<T>& b,double tolerance) {
    check(a.beam_alive==b.beam_alive && a.shell_alive==b.shell_alive &&
          a.ext_history.size()==b.ext_history.size(),"M13 section deletion/layout");
    for (std::size_t i=0; i<a.ext_history.size(); ++i)
        close(b.ext_history[i],a.ext_history[i],tolerance,"M13 section history transfer");
    for (int e=0; e<3; ++e) for (int i=0; i<(e==2 ? 1 : 4); ++i) {
        const auto& x=a.beam_state[e].point(i);
        const auto& y=b.beam_state[e].point(i);
        close(y.stress.x,x.stress.x,tolerance,"M13 section fiber stress");
        close(y.epsp,x.epsp,tolerance,"M13 section fiber plastic strain");
    }
    for (int e=0; e<2; ++e) for (int i=0; i<(e ? 3 : 5); ++i) {
        const auto& x=a.shell_state[e].ip[i];
        const auto& y=b.shell_state[e].ip[i];
        for (int n=0; n<6; ++n) close(y.stress[n],x.stress[n],tolerance,"M13 layer stress");
        close(y.epsp,x.epsp,tolerance,"M13 layer plastic strain");
    }
}

struct Capture final : StructuralOutput<double> {
    StructuralState<double> initial;
    Capture() { schedule.enabled=OutputSchedule::plot; schedule.every[8]=1; }
    void append(const StructuralState<double>& s,const std::vector<SectionForce>&,unsigned) override {
        if (!s.step.step) initial=s;
    }
};

inline void transfer(const Files& files,StructuralModel<double> m) {
    // Add curvature to distinguish the different layer and fiber records.
    for (int i:{2,4,8,9,12}) {
        const auto node=std::find(m.beam_node_ids.begin(),m.beam_node_ids.end(),i);
        check(node!=m.beam_node_ids.end(),"M13 section bending node");
        m.beam_motion.push_back({int(node-m.beam_node_ids.begin()),4,{{0.,0.},{1.e-7,.01}}});
    }
    const auto loaded=solve_structural_cpu(m).state;
    check(std::abs(loaded.ext_value(3,0,0)-loaded.ext_value(3,4,0))>1.e-4,
          "M13 through-thickness plastic strain gradient");
    write_structural_dynain((files.dir/"sections.dynain").string(),m,loaded);
    DeckInfo info{};
    const auto stage=load_k_deck<double>(files.deck(true),&info);
    check(info.imported_beam_stress_count==3 && info.imported_shell_stress_count==2 &&
          stage.initial_beam_ext.size()==3 && stage.initial_shell_ext.size()==2,
          "M13 dynain missing beam or shell history");
    Capture capture;
    const auto next=solve_structural_cpu_stream<double>(stage,nullptr,&capture);
    compare(loaded,capture.initial,1.e-7);
    check(next.state.ext_value(2,0,1)>loaded.ext_value(2,0,1),"M13 fracture after dynain reload");
}

template<class T>
inline void run(const Files& files) {
    auto m=load_k_deck<T>(files.deck(false));
    check(m.beam_jc.size()==3 && m.shell_jc.size()==2,"M13 JC section material binding");
    m.cfg.threads=1;
    const auto serial=solve_structural_cpu(m).state;
    check_coupons(m,serial);
    m.cfg.threads=3;
    compare(serial,solve_structural_cpu(m).state,0.);
#ifdef FHY_HAS_CUDA
    if (structural_gpu_available()) compare(serial,solve_structural_gpu(m).state,1.e-5);
#endif
    if constexpr (sizeof(T)==8) transfer(files,m);
    for (auto* table:{&m.beam_jc,&m.shell_jc}) for (auto& pair:*table) {
        auto& j=pair.second;
        j.d1=.001; j.d2=j.d3=j.d4=j.d5=0.;
    }
    const auto broken=solve_structural_cpu(m).state;
    for (auto alive:broken.beam_alive) check(!alive,"M13 JC beam erosion");
    for (auto alive:broken.shell_alive) check(!alive,"M13 JC shell erosion");
    for (int i=0; i<5; ++i) check(broken.ext_value(i,0,1)>=1,"M13 JC erosion before D=1");
#ifdef FHY_HAS_CUDA
    if (structural_gpu_available()) compare(broken,solve_structural_gpu(m).state,1.e-5);
#endif
    // Repeat without a damage law. Tensile pressure must only remove the
    // sections once the SPALL switch is active.
    for (auto* table:{&m.beam_jc,&m.shell_jc}) for (auto& pair:*table) {
        pair.second.d1=0.;
        pair.second.pc=-1.e8;
    }
    const auto intact=solve_structural_cpu(m).state;
    check(intact.beam_alive==serial.beam_alive && intact.shell_alive==serial.shell_alive,
          "M13 SPALL=0 removed a section");
    for (auto* table:{&m.beam_jc,&m.shell_jc}) for (auto& pair:*table) pair.second.spall=1.;
    const auto spalled=solve_structural_cpu(m).state;
    for (auto* table:{&m.beam_jc,&m.shell_jc}) for (auto& pair:*table) {
        pair.second.spall=0.;
        pair.second.erosion.mxeps=.009;
        pair.second.erosion.effeps=.002;
        pair.second.erosion.ncs=2;
    }
    const auto eroded=solve_structural_cpu(m).state;
    check(eroded.beam_alive==broken.beam_alive && eroded.shell_alive==broken.shell_alive,
          "M13 section independent multi-criterion erosion");
    check(spalled.beam_alive==broken.beam_alive && spalled.shell_alive==broken.shell_alive,
          "M13 tensile spall did not remove a section");
}

} // namespace m13_sections

inline void test_m13_sections() {
    const m13_sections::Files files;
    m13_sections::run<double>(files);
    m13_sections::run<float>(files);
}
