#pragma once

#include "common/conwep_blast.hpp"
#include "common/structural_checkpoint.hpp"
#include "cpu/structural_cpu.hpp"
#include "io/k_reader.hpp"
#include "structural_exact.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>

namespace m6_blast {

using namespace fhy;
using test_detail::require;

struct Target {
    int mode;
    const char* xy;
    double arrival_ms, peak_mpa, impulse;
    bool single;
};

// R12 values supplied in the M6 brief. The oblique case also exercises the
// single-segment card. The other two expand an oriented segment set.
inline constexpr Target cases[] = {
    {2,"0,2.02",.998,6.192,1335.0,false},
    {2,"1.41421356,1.43421356",.998,3.872,947.65,true},
    {1,"0,2.02",.882,9.868,2109.78,false}
};

struct Deck {
    std::string path = (std::filesystem::temp_directory_path()/("m6-blast-"+std::to_string(
        std::chrono::steady_clock::now().time_since_epoch().count())+".k")).string();
    std::string checkpoint=path+".bin";
    ~Deck() {
        std::remove(path.c_str());
        std::remove(checkpoint.c_str());
    }

    void write(int mode, const char* xy, bool single, bool eroding=false) const {
        std::ofstream stream(path);
        stream << "*KEYWORD\n*CONTROL_TIMESTEP\n1e-6\n*CONTROL_TERMINATION\n.008\n"
            "*NODE\n1,-.05,0,-.05\n2,.05,0,-.05\n3,.05,.02,-.05\n4,-.05,.02,-.05\n"
            "5,-.05,0,.05\n6,.05,0,.05\n7,.05,.02,.05\n8,-.05,.02,.05\n"
            "*ELEMENT_SOLID\n1,1,1,2,3,4,5,6,7,8\n"
            "*SECTION_SOLID\n1,1\n*PART\nTarget\n1,1,1\n*MAT_ELASTIC\n1,7850,200e9,.3\n"
            "*SET_NODE_LIST\n2\n1,2,3,4,5,6,7,8\n*BOUNDARY_SPC_SET\n2,0,1,1,1,0,0,0\n"
            "*LOAD_BLAST_ENHANCED\n31,10," << xy << ",0,0,2," << mode << "\n0,0,0,0,0,0,0\n";
        if (eroding)
            stream << "*LOAD_BLAST_SEGMENT\n31,4,8,7,7,0,2\n"
                "*NODE\n9,-.05,.04,-.05\n10,.05,.04,-.05\n11,.05,.04,.05\n12,-.05,.04,.05\n"
                "*ELEMENT_SOLID\n2,2,4,3,10,9,8,7,11,12\n"
                "*PART\n2,1,2\n*MAT_ELASTIC\n2,7850,200e9,.3\n"
                "*SET_NODE_LIST\n3\n9,10,11,12\n*BOUNDARY_SPC_SET\n3,0,1,1,1\n"
                "*MAT_ADD_EROSION\n1,0,0,0,0,0,0,0\n0,0,0,0,0,0,0,.00125\n"
                "*MAT_ADD_EROSION\n2,0,0,0,0,0,0,0\n0,0,0,0,0,0,0,.00155\n";
        else if (single)
            stream << "*LOAD_BLAST_SEGMENT\n31,4,8,7,3,0,1\n";
        else
            stream << "*SET_SEGMENT\n12\n4,8,7,3\n*LOAD_BLAST_SEGMENT_SET\n31,12,0,0\n";
        stream << "*END\n";
        stream.close();
        require(bool(stream),"Blast deck fixture");
    }
};

template<class T>
void measure(const StructuralResult<T>& r, const Target& expected) {
    require(r.samples.size()==8000,"Blast sampling at 1 us");
    double peak=0, first=0, impulse=0;
    for (const auto& frame : r.samples) {
        const auto& f = frame.applied_force;
        const double p = -f.y/.01;
        require(p>=0 && f.x==0 && f.z==0,"Blast nodal force direction");
        if (p>0 && first==0) first=frame.time;
        if (p>peak) peak=p;
        impulse += p*frame.dt;
    }
    std::cout << "BLAST=" << expected.mode << " FP" << 8*sizeof(T)
              << " arrival " << 1.e3*first << " ms, peak " << 1.e-6*peak
              << " MPa, impulse " << impulse << " Pa s\n";
    require(std::abs(first*1.e3-expected.arrival_ms)<.02,"ConWep R12 arrival");
    require(std::abs(peak*1.e-6/expected.peak_mpa-1)<.02,"ConWep R12 peak pressure");
    require(std::abs(impulse/expected.impulse-1)<.02,"ConWep R12 impulse");
}

template<class T>
void simulate(const Deck& deck, const Target& expected) {
    auto m = load_k_deck<T>(deck.path);
    m.cfg.sample_every=1;
    const auto cpu = solve_structural_cpu(m);
    measure(cpu,expected);
    m.cfg.threads=4;
    const auto threaded = solve_structural_cpu(m);
    test_detail::exact_state(cpu.state,threaded.state);
    require(threaded.samples.size()==cpu.samples.size(),"ConWep threaded sample count");
    for (std::size_t j=0; j<cpu.samples.size(); ++j)
        require(cpu.samples[j].applied_force.y==threaded.samples[j].applied_force.y,
                "ConWep threaded force history");
    // Resume partway down the positive phase. The final static reaction is
    // zero, so compare every remaining load sample in addition to the state.
    auto first = m;
    first.cfg.steps=1200;
    const auto split = solve_structural_cpu(first);
    save_structural_checkpoint(deck.checkpoint,split.state);
    const auto saved = load_structural_checkpoint(deck.checkpoint,m);
    const auto resumed = solve_structural_cpu(m,&saved);
    test_detail::exact_state(cpu.state,resumed.state);
    require(split.samples.size()+resumed.samples.size()==cpu.samples.size(),
            "Blast restart sample count");
    for (std::size_t j=0; j<resumed.samples.size(); ++j)
        require(resumed.samples[j].applied_force.y==cpu.samples[j+split.samples.size()].applied_force.y,
                "ConWep restart force history");
#ifdef FHY_HAS_CUDA
    const auto gpu = solve_structural_gpu(m);
    measure(gpu,expected);
    for (std::size_t j=0; j<cpu.samples.size(); ++j)
        require(std::abs(cpu.samples[j].applied_force.y-gpu.samples[j].applied_force.y)<.02,
                "ConWep CPU/CUDA force history");
#endif
}

// Half of an internal face is loaded with SFAC=2. The first deletion must
// leave the full load in place until the second owner also erodes.
template<class T>
void eroding_triangle(const Deck& deck) {
    auto m = load_k_deck<T>(deck.path);
    m.cfg.sample_every=100;
    m.cfg.steps=1700;
    m.cfg.assembly=AssemblyMode::Atomic;
    Blast b{};
    b.mass=10; b.mode=2; b.origin={0,2.02,0};
    const auto pulse=make_blast_pulse(b,{-.05/3,.02,.05/3},{0,1,0});
    const auto check=[&](const StructuralResult<T>& result) {
        for (int i=10; i<17; ++i) {
            const auto& sample=result.samples.at(i);
            const double force=sample.time<.00155 ? -.01*pulse.pressure(sample.time) : 0;
            require(std::abs(sample.applied_force.y-force)<.02,"Eroded blast triangle load");
        }
        require(!result.state.solid_alive.at(0) && !result.state.solid_alive.at(1),
                "FAILTM on blast segment owners");
    };
    check(solve_structural_cpu(m));
#ifdef FHY_HAS_CUDA
    check(solve_structural_gpu(m));
#endif
}

inline void pulse_properties() {
    Blast b{};
    b.mass=10; b.origin={0,2,0}; b.mode=2;
    const Vec<double> n{0,1,0};
    const auto ref = make_blast_pulse(b,{},n);
    const auto back = make_blast_pulse(b,{},{0,-1,0});
    require(back.pressure(back.arrival)==ref.ps && ref.pr>ref.ps,"Leeward blast");
    require(ref.pressure(ref.arrival-1.e-9)==0 &&
            ref.pressure(ref.arrival+ref.duration+1.e-9)==0,"Blast positive phase");
    b.tbo=.001;
    b.death=.0025;
    const auto shifted = make_blast_pulse(b,{},n);
    require(shifted.arrival==ref.arrival+.001 && shifted.pressure(b.death)>0 &&
            shifted.pressure(b.death+1.e-9)==0,"Blast detonation and death");
    struct Conversion { int unit; double mass, length, time, pressure; };
    const Conversion systems[] = {
        {1,10/.45359237,2/.3048,1,6894.757293168361},
        {3,.01,2000,1,1.e6}, {4,10000,200,1.e-6,1.e11},
        {5,10000,2000,.001,1.e6}, {6,10,2000,.001,1.e9},
        {7,.01,2000,1,1.e6}, {8,10000,2000,.001,1.e6}
    };
    for (auto u : systems) {
        Blast p{};
        p.mass=u.mass; p.unit=u.unit; p.origin={0,u.length,0}; p.mode=2;
        if (u.unit==5) {
            p.cfm=.001/.45359237; p.cfl=.001/.3048; p.cft=1; p.cfp=1.e6/6894.757293168361;
        }
        const auto pulse = make_blast_pulse(p,{},n);
        require(std::abs(pulse.arrival*u.time-ref.arrival)<1.e-14 &&
                std::abs(pulse.pressure(.0012/u.time)*u.pressure-ref.pressure(.0012))<1.e-6,
                "Blast units");
    }
    // Hopkinson scaling at equal scaled distance applies to arrival and duration.
    b.mass*=8; b.origin=b.origin*2.; b.tbo=0; b.death=0;
    const auto larger = make_blast_pulse(b,{},n);
    require(std::abs(larger.arrival/ref.arrival-2)<1.e-10 &&
            std::abs(larger.duration/ref.duration-2)<1.e-10 &&
            std::abs(larger.pr/ref.pr-1)<1.e-10,"Hopkinson scaling");

    // Independent incident-pressure readings from UFC Fig. 2-7, kPa.
    // https://archi-civil.com/articles/en/theory-kingery-bulmash-curves
    const double readings[][2]={{.5,3878.1},{1,934.7},{2,194.6},{10,11.1}};
    b.mass=1;
    for (const auto& row : readings) {
        b.origin={0,row[0],0};
        const auto pulse=make_blast_pulse(b,{},n);
        require(std::abs(pulse.ps/(1000*row[1])-1)<.005,"UFC free-air incident pressure");
    }
}

inline void run() {
    pulse_properties();
    const Deck deck;
    for (const auto& c : cases) {
        deck.write(c.mode,c.xy,c.single);
        const auto report = check_k_deck(deck.path);
        require(report.unsupported_blockers.empty() &&
                report.supported.count("*LOAD_BLAST_ENHANCED"),"ConWep check-deck");
        simulate<double>(deck,c);
        simulate<float>(deck,c);
    }
    deck.write(2,"0,2.02",true,true);
    eroding_triangle<double>(deck);
    eroding_triangle<float>(deck);
    for (int mode=3; mode<=4; ++mode) {
        deck.write(mode,"0,2.02",false);
        require(!check_k_deck(deck.path).unsupported_blockers.empty(),"Unsupported BLAST mode");
    }
}

} // namespace m6_blast
