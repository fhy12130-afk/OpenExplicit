#pragma once

#include "cpu/structural_cpu.hpp"
#include "io/k_reader.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

namespace m14_deck {

inline void require(bool ok,const char* why) {
    if (!ok) throw std::runtime_error(why);
}

struct Files {
    std::filesystem::path dir=std::filesystem::temp_directory_path()/
        ("oe_m14_cards_"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    Files() { require(std::filesystem::create_directory(dir),"Cannot create M14 test directory"); }
    ~Files() { std::error_code ec; std::filesystem::remove_all(dir,ec); }

    std::string write(const std::string& cards) const {
        const auto path=(dir/"case.k").string();
        std::ofstream out(path);
        out.exceptions(std::ios::badbit|std::ios::failbit);
        out<<"*KEYWORD\n"<<cards<<"*END\n";
        return path;
    }

    void reject(const std::string& cards,const char* reason) const {
        const auto file=write(cards);
        try {
            fhy::check_k_deck(file);
        } catch (const std::runtime_error& e) {
            if (std::string(e.what()).find(reason)==std::string::npos) throw;
            return;
        }
        throw std::runtime_error(std::string("Expected M14 rejection for ")+reason);
    }
};

template<class T>
struct Capture final : fhy::StructuralOutput<T> {
    fhy::StructuralState<T> state;
    Capture() { this->schedule.enabled=fhy::OutputSchedule::plot; this->schedule.every[8]=1; }
    void append(const fhy::StructuralState<T>& s,const std::vector<fhy::SectionForce>&,unsigned) override {
        if (!s.step.step) state=s;
    }
};

// Coincident, fully prescribed coupons exercise mixed-width addressing,
// material sorting, eight Gauss points and the high-numbered plies.
template<class T>
void round_trip(const Files& files) {
    using namespace fhy;
    const std::string nodes=R"(*NODE
1,0,0,0
2,1,0,0
3,1,1,0
4,0,1,0
5,0,0,1
6,1,0,1
7,1,1,1
8,0,1,1
)";
    std::string cards="*PART_COMPOSITE\nSixteen plies\n6,2,.8\n";
    for (int i=0;i<8;++i) cards+="6,.001,0,,7,.002,90\n";
    cards+=R"(*MAT_054
6,1600,135e9,10e9,0,.022
5e9,3.8e9,5e9
0
0,0,0,0,0,0,.05,.02
0,0,0,0,0,.03,-.02
1.1e9,1.5e9,2e8,45e6,8e7,0,.4
*MAT_055
7,1750,90e9,8e9,0,.02
5e9,3.8e9,5e9
1.2e9,1.5e9,2e8,40e6,8e7
*MAT_MOONEY-RIVLIN_RUBBER_TITLE
Rubber
1,1100,.495,3e5,2e5
*MAT_OGDEN_RUBBER
2,1100,.495,0
7e5,-3e5
2,-2
*MAT_LOW_DENSITY_FOAM
3,100,2e6,1,1e5,.3,0,.01
1.5
*MAT_CRUSHABLE_FOAM
4,100,2e6,0,1,1e5,.02
2
*MAT_BRITTLE_DAMAGE
5,2300,2e10,.2,1e6,3e5,100,.25
0,0,0,0,0,0,25e6
*DEFINE_CURVE
1
0,0
.1,10000
.8,30000
*DEFINE_CURVE
2
0,1
1000,1.5
*SECTION_SOLID
1,2
*SECTION_SHELL
2,4,0,3
.01
*PART
1,1,1
*PART
2,1,2
*PART
3,1,3
*PART
4,1,4
*PART
5,1,5
*PART
8,2,2
*ELEMENT_SOLID
1,1,1,2,3,4,5,6,7,8
2,2,1,2,3,4,5,6,7,8
3,3,1,2,3,4,5,6,7,8
4,4,1,2,3,4,5,6,7,8
5,5,1,2,3,4,5,6,7,8
*ELEMENT_SHELL
6,6,1,2,3,4
8,8,5,6,7,7
*SET_NODE_LIST
1
1,4,5,8
*SET_NODE_LIST
2
2,3,6,7
*BOUNDARY_SPC_SET
1,0,1,1,1,1,1,1
2,0,0,1,1,1,1,1
*BOUNDARY_PRESCRIBED_MOTION_SET
2,1,2,3,1
*DEFINE_CURVE
3
0,0
1.e-7,.001
*CONTROL_TIMESTEP
1.e-7
*CONTROL_TERMINATION
1.e-7
)";
    const auto path=files.write(nodes+cards);
    const auto report=check_k_deck(path);
    require(report.unsupported_blockers.empty() && report.compat_ignored.empty() &&
            report.supported.at("*PART_COMPOSITE")==1,"M14 deck support");
    const auto m=load_k_deck<T>(path);
    const auto& l=m.laminates.at(0);
    require(l.count==16 && m.shells[0].nip==16 && l.layers[15].mat.tsai_wu &&
            l.layers[0].mat.dfailm==.05 && l.layers[0].mat.dfails==.02 &&
            l.layers[0].mat.dfailt==.03 && l.layers[0].mat.dfailc==.02 &&
            std::abs(m.shells[0].mat.rho-1700)<1.e-6 &&
            std::abs(m.shells[0].h-.024)<1.e-8 && m.shell_rubber.at(1).n==2,
            "M14 shell material binding");
    require(std::abs(m.material(0).extended().rubber.bulk/1.e6-1.495/.03)<1.e-10 &&
            m.material(1).extended().rubber.shear()==1.e6 &&
            m.material(2).extended().foam.hu==.3 && m.material(2).extended().foam.shape==1.5 &&
            m.material(3).rate.back().value==1.5 && m.material(4).extended().brittle.gf==100 &&
            m.material(4).extended().brittle.fc==25.e6,"M14 solid material binding");
    const auto loaded=solve_structural_cpu(m).state;
    require(loaded.ext_value(0,7,0)>1 && loaded.ext_value(4,7,18)>0 &&
            loaded.ext_value(5,15,ply_detail::eps_b)>0 && loaded.ext_value(6,2,0)>1,
            "M14 finite strain and ply histories not populated");
    write_structural_dynain((files.dir/"dynain").string(),m,loaded,sizeof(T)==4 ? 99 : 0);
    const auto next=load_k_deck<T>(files.write("*INCLUDE\ndynain\n"+cards));
    require(next.initial_solid_ext.size()==5 && next.initial_shell_ext.size()==2 &&
            next.initial_solid_data.at(0).kc.V0==loaded.solid_state.at(0).kc.V0,
            "M14 missing dynain reference or point histories");
    Capture<T> initial;
    const auto continued=solve_structural_cpu_stream<T>(next,nullptr,&initial);
    require(std::abs(continued.state.ext_value(0,7,0)-1.002)<2.e-6 &&
            std::abs(continued.state.ext_value(6,2,0)-1.002)<2.e-6,
            "M14 dynain continued stretch lost the original reference");
    require(initial.state.ext_history.size()==loaded.ext_history.size(),"M14 dynain layout");
    for (std::size_t i=0;i<loaded.ext_history.size();++i) {
        const double a=loaded.ext_history[i], b=initial.state.ext_history[i];
        require(std::abs(a-b)<=1.e-8*std::max(1.e-12,std::abs(a)),"M14 dynain field mismatch");
    }
}

} // namespace m14_deck

inline void m14_deck_cases() {
    const m14_deck::Files files;
    m14_deck::round_trip<double>(files);
    m14_deck::round_trip<float>(files);
    const auto path=files.write("*MAT_027\n1,1000,.49,1e6,2e5\n"
        "*MAT_077_O\n2,1000,.49,8\n1,2,3,4,5,6,7,8\n2,2,2,2,2,2,2,2\n"
        "*MAT_057\n3,50,1e5,1,1e4,.3\n*MAT_063\n4,50,1e5,0,1,1e4\n"
        "*MAT_096\n5,1000,1e7,.2,2e4,0,5,.5\n"
        "*MAT_ENHANCED_COMPOSITE_DAMAGE\n6,1600,135e9,10e9,0,.02\n5e9,4e9,5e9\n"
        "1e9,1e9,2e8,40e6,8e7,55\n*DEFINE_CURVE\n1\n0,0\n.5,1e4\n");
    const auto report=fhy::check_k_deck(path);
    m14_deck::require(report.unsupported_blockers.empty() && report.compat_ignored.empty(),"M14 aliases");
    files.reject("*MAT_077_O\n1,1200,.495,9\n1\n2\n","1..8");
    files.reject("*MAT_077_O\n1,1200,.495,0\n1,2,3,4,5,6,7,8,9\n2\n","1..8");
    files.reject("*MAT_063\n1,80,1e5,0,12\n","Unknown curve");
    files.reject("*MAT_096\n1,80,1e5,.2,1,0,-1,.5\n","brittle");
    files.reject("*PART_COMPOSITE\n1,4\n1,.01,90\n","ply");
    std::string over="*PART_COMPOSITE\n1,2\n";
    for (int i=0;i<17;++i) over+="3,.01,45\n";
    files.reject(over,"1..16");
}
