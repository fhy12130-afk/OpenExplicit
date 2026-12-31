#include "cpu/structural_cpu.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include "io/k_reader.hpp"
#include "common/structural_checkpoint.hpp"
#include "structural_exact.hpp"
#include <iostream>
#include "m6_metals.hpp"
#include "m6_cscm.hpp"
#include "m6_blast.hpp"

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>

#ifndef M6_PANEL_DECK
#define M6_PANEL_DECK "examples/m6_rc_panel.k"
#endif

namespace m6 {
using namespace fhy;
using test_detail::require;
using test_detail::exact_state;

struct Files {
    std::filesystem::path dir=std::filesystem::temp_directory_path()/
        ("openexplicit-m6-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    Files() {
        if (!std::filesystem::create_directory(dir)) throw std::runtime_error("M6 temp directory");
    }
    ~Files() { std::error_code ec; std::filesystem::remove_all(dir,ec); }
    std::string write(const std::string& s) const {
        const auto path=(dir/"test.k").string();
        std::ofstream(path) << "*KEYWORD\n" << s << "*END\n";
        return path;
    }
    template<class T>
    StructuralModel<T> deck(const std::string& s) const { return load_k_deck<T>(write(s)); }
};

template<class F>
void rejects(F fn) {
    try { fn(); } catch (const std::exception&) { return; }
    throw std::runtime_error("Expected an incompatible deck or checkpoint");
}

constexpr char cube[]=
    "*NODE\n1,0,0,0\n2,1,0,0\n3,1,1,0\n4,0,1,0\n5,0,0,1\n6,1,0,1\n7,1,1,1\n8,0,1,1\n"
    "*ELEMENT_SOLID\n1,1,1,2,3,4,5,6,7,8\n*PART\nBlock\n1,1,1\n"
    "*SET_NODE_LIST\n8\n1,2,3,4,5,6,7,8\n*SET_PART_LIST\n7\n1\n";

std::string wave_bar(bool absorb) {
    std::ostringstream out;
    out << std::setprecision(16)
        << "*CONTROL_TERMINATION\n.0005\n*CONTROL_TIMESTEP\n1e-6\n*CONTROL_BULK_VISCOSITY\n0,0\n"
        << "*SECTION_SOLID\n1,1\n*PART\nBar\n1,1,1\n*MAT_ELASTIC\n1,7850,2e11,0\n*NODE\n";
    for (int i=0; i<=20; ++i)
        for (int j=0; j<4; ++j)
            out << 4*i+j+1 << ',' << .05*i << ',' << .05*(j%2) << ',' << .05*(j/2) << '\n';
    out << "*ELEMENT_SOLID\n";
    const int offsets[]={1,5,6,2,3,7,8,4};
    for (int i=0; i<20; ++i) {
        out << i+1 << ",1";
        for (int j : offsets) out << ',' << 4*i+j;
        out << '\n';
    }
    out << "*SET_SEGMENT\n1\n1,3,4,2\n*SET_SEGMENT\n2\n81,82,84,83\n"
        << "*LOAD_SEGMENT_SET\n1,5,1e7,0\n*DEFINE_CURVE\n5\n0,0\n";
    for (int i=1; i<80; ++i) out << i*1.e-6 << ',' << std::sin(3.141592653589793*i/80.) << '\n';
    out << "8.e-5,0\n";
    if (absorb) out << "*BOUNDARY_NON_REFLECTING\n2,0,0\n";
    return out.str();
}

template<class T>
double mechanical(const StructuralResult<T>& r) {
    double energy=0;
    for (std::size_t i=0; i<r.solid_mass.size(); ++i) {
        const auto v=r.state.solid_v[i];
        energy+=.5*r.solid_mass[i]*dot(v,v);
    }
    // For nu=0 the stored elastic energy density is sigma:sigma / (2E).
    for (const auto& h : r.state.solid_state)
        for (int i=0; i<6; ++i)
            energy+=(i<3 ? 1 : 2)*double(h.stress[i])*h.stress[i]*(.05*.05*.05/4.e11);
    return energy;
}

template<class T>
void wave(const Files& files, bool absorb) {
    auto m=files.deck<T>(wave_bar(absorb));
    StructuralResult<T> last;
    double peak=0;
    int at=0;
    for (int i=1; i<=500; ++i) {
        m.cfg.steps=i;
        last=solve_structural_cpu(m,i==1 ? nullptr : &last.state);
        const double energy=mechanical(last);
        if (peak<energy) { peak=energy; at=i; }
    }
    const double ratio=mechanical(last)/peak;
    std::cout << "Bar FP" << sizeof(T)*8 << (absorb ? " NRB" : " free") << " peak J " << peak
              << " at " << at << " us, end/peak " << ratio << '\n';
    require(peak>.23 && peak<.29 && (absorb ? ratio<.12 : ratio>.95),"Wave energy balance");
    m.cfg.threads=4;
    exact_state(last.state,solve_structural_cpu(m).state);
    m.cfg.assembly=AssemblyMode::Atomic;
    require(std::abs(mechanical(solve_structural_cpu(m))/peak-ratio)<.002,"Wave Atomic");
#ifdef FHY_HAS_CUDA
    const AssemblyMode modes[]={AssemblyMode::Gather,AssemblyMode::Atomic};
    for (auto mode : modes) {
        m.cfg.assembly=mode;
        m.cfg.steps=at;
        const auto cut=solve_structural_gpu(m);
        m.cfg.steps=500;
        const auto end=at==500 ? cut : solve_structural_gpu(m,&cut.state);
        require(std::abs(mechanical(cut)/peak-1)<.002 &&
                std::abs(mechanical(end)/peak-ratio)<.002,"Wave CUDA energy");
    }
#endif
}

template<class T>
void initial_velocity(const Files& files) {
    const std::string base=std::string(cube)+"*SECTION_SOLID\n1,1\n";
    const std::string elastic="*MAT_ELASTIC\n1,8,2000,.2\n";
    const std::string rigid="*MAT_RIGID\n1,8,2000,.2\n0,0,0\n";
    const std::string ids[]={"0,0","7,1","1,2","8,3"};
    for (const auto& id : ids) {
        const auto generation="*INITIAL_VELOCITY_GENERATION\n"+id+",2,3,4,0,0,0\n.5,.5,.5,0,0,4,0\n";
        auto m=files.deck<T>(base+elastic+generation);
        m.cfg.dt=1.e-8; m.cfg.steps=1;
        const auto r=solve_structural_cpu(m);
        // Eight unit corner masses, each half a square unit from the axis.
        double ke=0;
        for (int i=0; i<8; ++i) {
            const auto v=m.solid_v.at(i);
            require(v.x==4-2*m.solid.Y0[i] && v.y==3+2*m.solid.X0[i] && v.z==0,"Velocity field");
            ke+=.5*r.solid_mass[i]*dot(v,v);
        }
        require(std::abs(ke/(.5*8*25+.5*4*4)-1.)<1.e-6,"Initial rotational KE");
        auto rb=files.deck<T>(base+rigid+generation);
        rb.cfg.steps=1; rb.cfg.dt=1.e-6;
        const auto check=[](const StructuralResult<T>& result) {
            const auto& b=result.state.rigid_bodies.at(0);
            require(std::abs(b.v_cm.x-3)<1.e-10 && std::abs(b.v_cm.y-4)<1.e-10 &&
                    std::abs(b.omega.z-2)<1.e-10,"Rigid initial momentum projection");
        };
        check(solve_structural_cpu(rb));
#ifdef FHY_HAS_CUDA
        check(solve_structural_gpu(rb));
        exact_state(r.state,solve_structural_gpu(m).state);
#endif
    }
    auto spin=files.deck<T>(base+rigid+"*INITIAL_VELOCITY\n8\n1,2,3,0,0,2\n");
    spin.cfg.steps=1; spin.cfg.dt=1.e-6;
    const auto b=solve_structural_cpu(spin).state.rigid_bodies.at(0);
    require(std::abs(b.omega.z-2)<1.e-10 && b.v_cm.z==3,"Rigid nodal spin");
    auto m=files.deck<T>(base+elastic+"*DEFINE_BOX\n4,0,.1,0,1,0,1\n*SET_NODE_LIST\n9\n2\n"
                         "*INITIAL_VELOCITY\n8,9,4\n5,6,7\n8,9,10\n*INITIAL_VELOCITY_NODE\n1,3,2,1\n");
    require(m.solid_v[0].x==3 && m.solid_v[1].x==8 && m.solid_v[2].x==0 &&
            m.solid_v[3].x==5,"Velocity set, box and exempt set");
}

template<class T>
void loads(const Files& files) {
    const std::string fixed=std::string(cube)+"*MAT_ELASTIC\n1,8,2000,0\n"
        "*BOUNDARY_SPC_SET\n8,0,1,1,1\n*DEFINE_CURVE\n1\n0,0\n1,1\n"
        "*LOAD_NODE_POINT\n1,1,1,2\n*LOAD_NODE_SET\n8,3,1,-1\n"
        "*LOAD_SEGMENT\n1,4,.25,4,8,7,3\n";
    auto m=files.deck<T>(fixed);
    m.cfg.dt=.01; m.cfg.steps=50;
    const auto check=[](const StructuralResult<T>& r) {
        const auto f=r.samples.back().applied_force;
        require(f.x==1 && f.y==-1 && f.z==-4,"Node forces and delayed segment pressure");
    };
    check(solve_structural_cpu(m));
    auto body=files.deck<T>(std::string(cube)+"*MAT_RIGID\n1,8,2000,.2\n1,7,7\n"
        "*DEFINE_CURVE\n2\n0,0\n1,4\n*LOAD_NODE_POINT\n2,2,2,2\n2,7,2,1\n");
    body.cfg.dt=1.; body.cfg.steps=1;
    const auto moment=[](const StructuralResult<T>& r) {
        const auto& b=r.state.rigid_bodies[0];
        require(std::abs(b.force.y-6)<1.e-12 && std::abs(b.moment.z-6)<1.e-12 &&
                std::abs(b.moment.x-3)<1.e-12,"Rigid nodal force lever arm and moment");
    };
    moment(solve_structural_cpu(body));
    auto target=files.deck<T>(std::string(cube)+"*MAT_RIGID\n1,8,2000,.2\n1,7,7\n"
        "*LOAD_BLAST_ENHANCED\n1,10,0,0,0,0,2,2\n0,0,0,0,11,.0011,1\n"
        "*LOAD_BLAST_SEGMENT\n1,4,8,7,3,0,1\n*NODE\n11,.5,3,.5\n");
    target.cfg.dt=1.e-6; target.cfg.steps=1000;
    const auto pressure=[](const StructuralResult<T>& r) {
        const auto& b=r.state.rigid_bodies.at(0);
        require(b.force.y< -6.e6 && b.force.y==r.samples.back().applied_force.y &&
                dot(b.moment,b.moment)<1.e-10,"Rigid blast from a reference node");
    };
    pressure(solve_structural_cpu(target));
    target.cfg.steps=1101;
    require(solve_structural_cpu(target).state.rigid_bodies.at(0).force.y==0,"R12 DEATH field");
    auto beam=files.deck<T>("*NODE\n1,0,0,0\n2,1,0,0\n*ELEMENT_BEAM\n1,1,1,2\n"
        "*SECTION_BEAM\n1,1\n.1\n*PART\n1,1,1\n*MAT_ELASTIC\n1,8,2000,.2\n"
        "*DEFINE_CURVE\n1\n0,1\n.1,1\n*LOAD_NODE_POINT\n2,7,1,.01\n");
    beam.cfg.steps=1; beam.cfg.dt=1.e-6;
    require(solve_structural_cpu(beam).state.beam_omega[1].z>0,"Beam nodal moment");
#ifdef FHY_HAS_CUDA
    check(solve_structural_gpu(m));
    moment(solve_structural_gpu(body));
    target.cfg.steps=1000;
    pressure(solve_structural_gpu(target));
    require(solve_structural_gpu(beam).state.beam_omega[1].z>0,"CUDA beam nodal moment");
#endif
}

template<class T>
void impedance(const Files& files) {
    const char* flags[]={"0,0","1,0","0,1","1,1"};
    for (int i=0; i<4; ++i) {
        auto m=files.deck<T>(std::string(cube)+"*MAT_ELASTIC\n1,8,2000,0\n"
                 "*INITIAL_VELOCITY\n8\n3,4,0\n*SET_SEGMENT\n1\n4,8,7,3\n"
                 "*BOUNDARY_NON_REFLECTING\n1,"+flags[i]+"\n");
        m.cfg.dt=1.e-9; m.cfg.steps=1;
        const auto f=solve_structural_cpu(m).samples[0].applied_force;
        require(std::abs(f.x+((i&2) ? 0. : 3*std::sqrt(8000.)))<.001 &&
                std::abs(f.y+((i&1) ? 0. : 4*std::sqrt(16000.)))<.001,"AD and AS impedance flags");
    }
}

template<class T>
void erosion(const Files& files) {
    const std::string start=std::string(cube)+"*SECTION_SOLID\n1,2\n*MAT_ELASTIC\n1,8,1000,0\n"
        "*BOUNDARY_SPC_SET\n8,0,1,1,1\n*SET_NODE_LIST\n9\n3,4,7,8\n"
        "*BOUNDARY_PRESCRIBED_MOTION_SET\n9,2,2,1,1\n*DEFINE_CURVE\n1\n0,0\n.01,.01\n"
        "*CONTROL_TIMESTEP\n.001\n*MAT_ADD_EROSION\n";
    auto m=files.deck<T>(start+"1,999,999,0,0,0,-50,3\n0,2,4,.0065,0,0,0,0\n");
    const char* tension[]={
        "1,0,0,0,.003,0\n", "1,0,0,0,0,.005\n", "1\n-1\n", "1\n0,0,0,0,.006\n"
    };
    for (const auto& card : tension) {
        auto test=files.deck<T>(start+card);
        test.cfg.steps=8;
        require(!solve_structural_cpu(test).state.solid_alive[0],"EFFEPS, VOLEPS, MNPRES or EPSSH");
    }
    auto compression=start;
    compression.replace(compression.find(".01,.01"),7,".01,-.01");
    const char* compressed[]={"1,0,1\n","1,0,0,-.005\n"};
    for (const auto& card : compressed) {
        auto test=files.deck<T>(compression+card);
        test.cfg.steps=8;
        require(!solve_structural_cpu(test).state.solid_alive[0],"MXPRES or MNEPS");
    }
    auto excluded=files.deck<T>(start+"1,.001,0,0,.001,0\n0,.001,.001,.001,.001\n");
    excluded.cfg.steps=8;
    require(solve_structural_cpu(excluded).state.solid_alive[0],"EXCL failed to mask criteria");
    m.cfg.steps=6;
    const auto live=solve_structural_cpu(m);
    require(live.state.solid_alive[0] && live.state.solid_state[0].stress[1]>4,"NCS before MXEPS");
    m.cfg.steps=7;
    const auto dead=solve_structural_cpu(m,&live.state);
    require(!dead.state.solid_alive[0] && dead.state.solid_state[0].stress[1]==0 &&
            dead.state.solid_ip_state[0].failed,"NCS combined SIGP1 SIGVM MXEPS");
    exact_state(dead.state,solve_structural_cpu(m).state);
    // Asymmetric displacement fails only the two points nearest node 3.
    auto asymmetric=start;
    asymmetric.replace(asymmetric.find("3,4,7,8"),7,"3");
    auto partial=files.deck<T>(asymmetric+"1,0,0,0,0,0,4,1\n0,0,0,.005\n");
    partial.cfg.steps=10;
    const auto ips=solve_structural_cpu(partial);
    int n=0;
    for (const auto& point : ips.state.solid_ip_state) n+=point.failed!=0;
    require(n>0 && n<4 && ips.state.solid_alive[0],"Partial eight-point deletion");
    partial.cfg.erosion.numfip=-50;
    require(solve_structural_cpu(partial).state.solid_alive[0],"NUMFIP percentage");
    partial.cfg.erosion.numfip=1;
    require(!solve_structural_cpu(partial).state.solid_alive[0],"NUMFIP threshold");
#ifdef FHY_HAS_CUDA
    require(solve_structural_gpu(m).state.solid_alive==dead.state.solid_alive &&
            !solve_structural_gpu(partial).state.solid_alive[0],"CUDA integration point deletion");
#endif
}

template<class T>
void panel(const Files& files) {
    const auto report=check_k_deck(M6_PANEL_DECK);
    require(report.unsupported_blockers.empty() && report.supported.count("*MAT_CSCM_CONCRETE") &&
            report.supported.count("*MAT_PIECEWISE_LINEAR_PLASTICITY") &&
            report.supported.count("*LOAD_BLAST_ENHANCED") && report.supported.count("*BOUNDARY_NON_REFLECTING"),
            "M6 deck compatibility");
    auto m=load_k_deck<T>(M6_PANEL_DECK);
    m.cfg.steps=1400;
    const auto full=solve_structural_cpu(m);
    require(full.state.solid_ip_state.size()==16 && full.state.blast_pulses.size()==2 &&
            std::abs(full.state.solid_u[0].y)>1.e-6 && full.state.solid_ip_state[0].cscm.kappa>0 &&
            std::abs(full.state.beam_v[1].y)>1.e-5,"Coupled blast panel response");
    m.cfg.threads=4;
    exact_state(full.state,solve_structural_cpu(m).state);
    const auto file=(files.dir/"panel.bin").string();
    auto restart=[&](auto solve,const StructuralState<T>& all) {
        m.cfg.steps=1100;
        const auto cut=solve(m,nullptr);
        save_structural_checkpoint(file,cut.state);
        m.cfg.steps=1400;
        const auto loaded=load_structural_checkpoint(file,m);
        exact_state(cut.state,loaded);
        exact_state(all,solve(m,&loaded).state);
    };
    restart(solve_structural_cpu<T>,full.state);
    auto modified=m;
    modified.applied.blasts[0].mass*=2;
    rejects([&]{ load_structural_checkpoint(file,modified); });
    modified=m;
    modified.applied.faces[0].shear=false;
    rejects([&]{ load_structural_checkpoint(file,modified); });
    modified=m;
    modified.beam_tables.back().value*=1.01;
    rejects([&]{ load_structural_checkpoint(file,modified); });
#ifdef FHY_HAS_CUDA
    const auto gpu=solve_structural_gpu(m);
    restart(solve_structural_gpu<T>,gpu.state);
    for (std::size_t i=0; i<full.state.solid_u.size(); ++i)
        require(std::abs(gpu.state.solid_u[i].y-full.state.solid_u[i].y)<2.e-6,
                "Panel CPU vs CUDA displacement");
    require(std::abs(gpu.state.beam_v[1].y-full.state.beam_v[1].y)<.005,"Panel CPU vs CUDA rebar");
#endif
    std::cout << "Coupled panel FP" << 8*sizeof(T) << " 1T/4T and restart exact\n";
}

template<class T>
void run(const Files& files) {
    wave<T>(files,false);
    wave<T>(files,true);
    initial_velocity<T>(files);
    loads<T>(files);
    impedance<T>(files);
    erosion<T>(files);
    panel<T>(files);
}

void check_blockers(const Files& files) {
    const char* modes[]={"0","3","4"};
    for (auto mode : modes) {
        const auto path=files.write(std::string("*LOAD_BLAST_ENHANCED\n1,10,0,2,0,0,2,")+mode+
            "\n0,0,0,0,0,0\n*MAT_NULL\n2\n*ALE_REFERENCE_SYSTEM\n1\n*CONTROL_IMPLICIT_GENERAL\n1\n");
        const auto report=check_k_deck(path);
        require(report.unsupported_blockers.size()==4 && !report.supported.count("*LOAD_BLAST_ENHANCED") &&
                report.unsupported_blockers.front().line==2,"Unsupported M6 physics");
        rejects([&] { load_k_deck<double>(path); });
    }
}
} // namespace m6

int main() {
    try {
        const m6::Files files;
        m6::check_blockers(files);
        m6::run<double>(files);
        m6::run<float>(files);
        m6_cscm::run();
        m6_metals::run();
        m6_blast::run();
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "M6: " << e.what() << '\n';
        return 1;
    }
}
