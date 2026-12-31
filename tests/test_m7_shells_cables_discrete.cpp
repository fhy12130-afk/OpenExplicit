#include "cpu/structural_cpu.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include "io/k_reader.hpp"
#include "io/vtk_writer.hpp"
#include "structural_exact.hpp"
#include "m7_line.hpp"
#ifndef M7_MIXED_DECK
#define M7_MIXED_DECK "examples/m7_mixed.k"
#endif
#ifndef M7_SDOF_DECK
#define M7_SDOF_DECK "examples/m7_sdof.k"
#endif
#include "m7_mixed.hpp"
#include "m7_shell.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace m7 {
using namespace fhy;
using test_detail::require;
using test_detail::exact_state;

struct Files {
    std::filesystem::path dir=std::filesystem::temp_directory_path()/
        ("openexplicit-m7-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    Files() { require(std::filesystem::create_directory(dir),"M7 temp directory"); }
    ~Files() { std::error_code ec; std::filesystem::remove_all(dir,ec); }
    std::string checkpoint() const { return (dir/"restart.bin").string(); }
    template<class T>
    StructuralModel<T> deck(const std::string& cards) const {
        const auto path=(dir/"test.k").string();
        std::ofstream(path) << "*KEYWORD\n" << cards << "*END\n";
        const auto report=check_k_deck(path);
        require(report.unsupported_blockers.empty() && report.compat_ignored.empty(),"M7 preflight");
        return load_k_deck<T>(path);
    }
};

void near(double value,double expected,double tolerance,const char* label) {
    if (!(std::abs(value-expected)<=tolerance)) {
        std::cerr << label << " got " << value << ", expected " << expected << " +/- " << tolerance << '\n';
        throw std::runtime_error(label);
    }
}

template<class T>
void parity(const StructuralState<T>& a,const StructuralState<T>& b) {
    const double tol=sizeof(T)==4 ? .01 : 1e-6;
    const auto vectors=[&](const auto& actual,const auto& expected,double floor,const char* name) {
        double peak=0;
        for (auto x : expected) peak=std::max(peak,std::sqrt(double(dot(x,x))));
        require(expected.size()==actual.size(),"field length");
        for (std::size_t i=0; i<actual.size(); ++i) {
            const auto d=actual[i]-expected[i];
            near(std::sqrt(double(dot(d,d))),0,floor+tol*peak,name);
        }
    };
    vectors(a.beam_u,b.beam_u,1e-10,"displacement parity");
    vectors(a.beam_force,b.beam_force,1e-6,"resisting force parity");
    vectors(a.beam_moment,b.beam_moment,1e-8,"moment parity");
    require(a.shell_alive==b.shell_alive && a.beam_alive==b.beam_alive,"deletion parity");
}

// Compare complete histories, including the staged forces needed by the
// first kick after restart. Split by step to retain the original time grid.
template<class T,class Measure>
double exercise(const Files& files,StructuralModel<T> m,Measure measure) {
    m.cfg.threads=1;
    const auto ref=solve_structural_cpu(m);
    const double value=measure(ref);
    m.cfg.threads=4;
    const auto parallel=solve_structural_cpu(m);
    exact_state(parallel.state,ref.state);
    const auto restart=[&](auto solve,const auto& full) {
        auto half=m;
        half.cfg.steps=std::floor(full.state.step.step/2);
        const auto cut=solve(half,nullptr);
        save_structural_checkpoint(files.checkpoint(),cut.state);
        const auto saved=load_structural_checkpoint(files.checkpoint(),m);
        exact_state(saved,cut.state);
        const auto resumed=solve(m,&saved);
        exact_state(full.state,resumed.state);
    };
    restart(solve_structural_cpu<T>,ref);
#ifdef FHY_HAS_CUDA
    const auto gpu=solve_structural_gpu(m);
    parity(gpu.state,ref.state);
    measure(gpu);
    restart(solve_structural_gpu<T>,gpu);
#endif
    m.cfg.assembly=AssemblyMode::Atomic;
    const auto scatter=solve_structural_cpu(m);
    parity(scatter.state,ref.state);
    measure(scatter);
#ifdef FHY_HAS_CUDA
    const auto cuda_scatter=solve_structural_gpu(m);
    parity(cuda_scatter.state,ref.state);
    measure(cuda_scatter);
#endif
    return value;
}

// The R12 brief specifies a half cosine without supplying the LCID table.
// Use a common 10 kHz piecewise-linear motion and 1 us step for all three
// cantilevers. Report the 10x finer load curve separately below.
std::string cantilever(int form,int refinement=1) {
    const bool beam=form==1, tri=form==4;
    const int count=beam ? 11 : 33;
    std::ostringstream d;
    d << std::setprecision(17) << "*CONTROL_TIMESTEP\n1e-6\n*CONTROL_TERMINATION\n"
      << (beam ? ".020" : ".015") << "\n*NODE\n";
    for (int i=0; i<count; ++i)
        d << i+1 << ',' << (beam ? .05*i : .02*(i/3)) << ',' << (beam ? 0 : .02*(i%3)) << ",0\n";
    if (beam) {
        d << "100,0,1,0\n*SECTION_BEAM\n1,1,.8333333333333333,2,0\n.04,.04,.06,.06\n*ELEMENT_BEAM\n";
        for (int i=1; i<=10; ++i) d << i << ",1," << i << ',' << i+1 << ",100\n";
    } else {
        d << "*SECTION_SHELL\n1," << form << ",0,5\n.004,.004,.004,.004\n*ELEMENT_SHELL\n";
        int eid=1;
        for (int i=1; i<=30; ++i) if (i%3) {
            d << eid++ << ",1," << i << ',' << i+3 << ',' << i+4 << ',' << (tri ? i+4 : i+1) << '\n';
            if (tri) d << eid++ << ",1," << i+4 << ',' << i+1 << ',' << i << ',' << i << '\n';
        }
    }
    d << "*PART\n1,1,1\n*MAT_PLASTIC_KINEMATIC\n1,7850,2e11,.3,350e6,1e9,1\n0,0,0\n"
         "*SET_NODE_LIST\n10\n" << (beam ? "1" : "1,2,3") << "\n*SET_NODE_LIST\n11\n"
      << (beam ? "11" : "31,32,33") << "\n*BOUNDARY_SPC_SET\n10,0,1,1,1,1,1,1\n"
         "*BOUNDARY_PRESCRIBED_MOTION_SET\n11,3,2,10,1\n*DEFINE_CURVE\n10\n";
    const int n=refinement*(beam ? 200 : 150);
    for (int i=0; i<=n; ++i)
        d << (beam ? .02 : .015)*i/n << ',' << (beam ? .0075 : .005)*(1-std::cos(std::acos(-1.)*i/n)) << '\n';
    return d.str();
}

template<class T>
double tip(const StructuralResult<T>& r,bool beam) {
    double force=0;
    for (int i=beam ? 10 : 30; i<(beam ? 11 : 33); ++i) force-=r.state.beam_force.at(i).z;
    return force;
}

template<class T>
double bending(const Files& files,int form) {
    const bool beam=form==1;
    const auto m=files.deck<T>(cantilever(form));
    require(m.solid.element_count()==0 && m.shells.size()==(beam ? 0u : form==2 ? 20u : 40u) &&
            m.beams.size()==(beam ? 10u : 0u),"pure plate or beam connectivity");
    const double expected=beam ? -34293.3 : form==2 ? -174.81 : -138.46;
    const double tolerance=beam ? .05 : form==2 ? .06 : .12;
    const double result=exercise(files,m,[&](const StructuralResult<T>& r) {
        near(r.physical_mass,7850*(beam ? .5*.04*.06 : .2*.04*.004),1e-5,"cantilever mass");
        if (beam) require(r.state.beam_state.front().fiber[0].epsp>0,"missing beam hinge");
        const double f=tip(r,beam);
        near(f,expected,-tolerance*expected,"R12 cantilever tip Fz");
        return f;
    });
    std::cout << "ELFORM=" << form << " FP" << 8*sizeof(T) << " tip Fz " << result << " N";
    if constexpr (sizeof(T)==8) {
        const auto fine=solve_structural_cpu(files.deck<T>(cantilever(form,10)));
        const double refined=tip(fine,beam);
        std::cout << ", 100 kHz curve " << refined << " N";
        if (!beam) {
            const double I=.04*std::pow(.004,3)/12;
            near(refined,-3*2e11*I*.01/std::pow(.2,3),12,"refined plate elastic force");
        }
    }
    std::cout << '\n';
    return result;
}

template<class T>
double axial(const Files& files,bool cable,int sign) {
    std::ostringstream d;
    d << "*NODE\n1,0,0,0\n2,1,0,0\n*PART\n1,1,2\n*SECTION_BEAM\n"
      << (cable ? "1,6\n.00021,0,0,.00014\n*MAT_071\n2,7850,195e9,0,100000,0,0,0\n" :
                  "1,3\n.00014\n*MAT_003\n2,7850,200e9,.3,400e6,2e9,1\n")
      << "*ELEMENT_BEAM\n       1       1       1       2       0\n"
         "*BOUNDARY_SPC_NODE\n1,0,1,1,1,1,1,1\n2,0,0,1,1\n"
         "*BOUNDARY_PRESCRIBED_MOTION_NODE\n2,1,2,1,1\n*DEFINE_CURVE\n1\n0,0\n.01,"
      << (cable && sign>0 ? .002 : sign*.005)
      << "\n*CONTROL_TERMINATION\n.01\n*CONTROL_TIMESTEP\n1e-5\n";
    const auto m=files.deck<T>(d.str());
    const double result=exercise(files,m,[&](const StructuralResult<T>& r) {
        near(r.physical_mass,7850*(cable ? .00021 : .00014),1e-6,"VOL and CA");
        const auto& s=r.state;
        near(dot(s.beam_omega[1],s.beam_omega[1]),0,0,"mass without rotational inertia");
        const double f=-s.beam_force.at(1).x;
        const double target=cable ? (sign>0 ? -153620 : 0) : -56822.7*sign;
        near(f,target,target==0 ? 1e-6 : std::abs(target)*(cable ? .015 : .005),"R12 axial Fx");
        return f;
    });
    std::cout << (cable ? "cable" : "truss") << " FP" << 8*sizeof(T) << " Fx " << result << " N\n";
    return result;
}

template<class T>
double oscillator(const Files& files) {
    auto m=load_k_deck<T>(M7_SDOF_DECK);
    m.cfg.sample_every=1;
    require(m.beam_x.size()==2 && m.beam_v[0].x==1 && m.beam_x[0].x==T(.1),
            "SDOF initial velocity or point position");
    const double w=std::sqrt(1.e6/10.-20.*20.);
    const auto exact=[&](double t){ return 1000.*std::exp(-20*t)*std::sin(w*t)/w; };
    const double first=std::atan(w/20.)/w;
    double maximum=0, minimum=0;
    const double result=exercise(files,m,[&](const StructuralResult<T>& r) {
        require(r.samples.size()==5000 && r.beam_mass[0]==10 && r.beam_mass[1]==0,
                "SDOF time grid or fixed massless anchor");
        double peak=0, trough=0;
        for (const auto& f : r.samples) {
            const double mm=1000*f.beam_u.x;
            near(mm,exact(f.time),.001,"SDOF exact displacement, mm");
            peak=std::max(peak,mm);
            trough=std::min(trough,mm);
        }
        near(peak,2.8742,.001*2.8742,"R12 SDOF maximum (LCTM 5 us, 5001 cycles)");
        near(trough,-2.3551,.001*2.3551,"R12 SDOF minimum (LCTM 5 us, 5001 cycles)");
        near(r.samples.back().beam_u.x*1000.,1.9209,.001*1.9209,"R12 SDOF end (LCTM 5 us, 5001 cycles)");
        near(peak,exact(first),.001,"SDOF maximum");
        near(trough,exact(first+std::acos(-1.)/w),.001,"SDOF minimum");
        if (!maximum) { maximum=peak; minimum=trough; }
        return r.samples.back().beam_u.x*1000.;
    });
    std::cout << "SDOF FP" << 8*sizeof(T) << " max " << maximum << ", min " << minimum
              << ", end " << result << " mm, exact " << exact(.025)
              << " mm, R12 (5 us) 1.9209 mm, relative error " << 100*std::abs(result/1.9209-1) << "%\n";
    return result;
}

// The same load cards are used for a Quad4 and a pair of C0 triangles.
// Pull the constrained panel apart after blast arrival. The retained
// nodal mass must survive deletion and both follower loads must vanish.
template<class T>
void face_loads(const Files& files,bool tri) {
    std::ostringstream d;
    d << "*NODE\n1,-.05,.02,-.05\n2,-.05,.02,.05\n3,.05,.02,.05\n4,.05,.02,-.05\n"
         "*PART\n1,1,1\n*MAT_024\n1,7850,2e11,.3,350e6,1e9,.002\n"
         "*SECTION_SHELL\n1\n.004\n*ELEMENT_SHELL\n"
      << (tri ? "1,1,1,2,3,3\n2,1,1,3,4,4\n" : "1,1,1,2,3,4\n")
      << "*SET_NODE_LIST\n1\n1,2,3,4\n*BOUNDARY_SPC_SET\n1,0,1,1,1,1,1,1\n"
         "*BOUNDARY_PRESCRIBED_MOTION_NODE\n3,1,2,11\n4,1,2,11\n"
         "*DEFINE_CURVE\n11\n0,0\n.0011,0\n.0012,.003\n"
         "*DEFINE_CURVE\n12\n0,1e5\n.01,1e5\n"
         "*LOAD_BLAST_ENHANCED\n31,10,0,2.02,0,0,2,2\n0,0,0,0,0,0,0\n"
      << (tri ? "*SET_SEGMENT\n21\n1,2,3,3\n1,3,4,4\n*LOAD_SEGMENT_SET\n21,12,1,0\n"
                "*LOAD_BLAST_SEGMENT_SET\n31,21,0,0\n"
              : "*LOAD_SEGMENT\n12,1,0,1,2,3,4\n*LOAD_BLAST_SEGMENT\n31,1,2,3,4,0,1\n")
      << "*CONTROL_TIMESTEP\n1e-6\n*CONTROL_TERMINATION\n.0013\n";
    auto m=files.deck<T>(d.str());
    m.cfg.sample_every=1;
    require(m.solid.node_count()==0 && m.shells.size()==(tri ? 2u : 1u),"pure-shell load topology");
    exercise(files,m,[&](const StructuralResult<T>& r) {
        const auto& s=r.state;
        near(r.samples.front().applied_force.y,-1000,.001,"shell pressure");
        require(r.samples.at(1049).applied_force.y < -20000,"shell blast arrival");
        require(s.blast_pulses.size()==m.shells.size() &&
                std::count(s.shell_alive.begin(),s.shell_alive.end(),1)==0,"MAT_024 shell deletion");
        near(r.samples.back().applied_force.y,0,0,"deleted shell face still loaded");
        near(r.physical_mass,.314,1e-6,"shell mass after failure");
        return r.samples.at(1049).applied_force.y;
    });
    const auto path=(files.dir/"shell.vtk").string();
    const auto result=solve_structural_cpu(m);
    write_vtk_unstructured(path,m,result.state);
    std::ifstream input(path);
    const std::string text((std::istreambuf_iterator<char>(input)),{});
    require(text.find(tri ? "CELL_TYPES 2\n5\n5\n" : "CELL_TYPES 1\n9\n")!=std::string::npos,
            "pure shell VTK cell types");
}

void attachments(const Files& files) {
    const std::string skin="*NODE\n1,0,0,0\n2,1,0,0\n3,1,.1,0\n4,0,.1,0\n"
        "*PART\n1,1,1\n*SECTION_SHELL\n1,2\n.004\n*ELEMENT_SHELL\n1,1,1,2,3,4\n";
    auto m=files.deck<double>(skin+
        "*MAT_ELASTIC\n1,7850,2e11,.3\n*SECTION_BEAM\n2,6\n.00014\n"
        "*MAT_CABLE_DISCRETE_BEAM\n2,7850,195e9,0,1e5\n*PART\n2,2,2\n"
        "*ELEMENT_BEAM\n2,2,1,2\n*SET_NODE_LIST\n1\n2,3\n*CONSTRAINED_NODAL_RIGID_BODY\n3,0,1\n"
        "*BOUNDARY_SPC_NODE\n1,0,1,1,1,1,1,1\n4,0,1,1,1,1,1,1\n");
    m.cfg.sample_every=1; m.cfg.steps=12;
    require(!m.cfg.dt && m.beams.front().mat.area()==.00014,"compact cable or automatic dt");
    const auto r=solve_structural_cpu(m);
    const auto& first=r.samples.front();
    require(first.dt>0 && first.dt<.1/5000,"shell CFL");
    const double mass=7850*(.1*.004+.00014)/2;
    near(first.rigid_bodies.at(0).u_cm.x,-.5*first.dt*first.dt*1e5/mass,1e-14,"cable F0 at t=0");
    require(std::abs(r.state.beam_omega[1].z)>0 && r.state.beam_omega[1].z==r.state.beam_omega[2].z,
            "shell shares CNRB rotation");
    m.beams[0].mat.tramp=.01;
    near(solve_structural_cpu(m).samples.front().rigid_bodies.at(0).u_cm.x,0,0,"ramp starts at zero");
    m.dt2ms=-4*first.dt;
    const auto scaled=solve_structural_cpu(m);
    require(scaled.added_mass>0 && scaled.state.shell_scale.front()>1,"shell mass scaling");

    const auto rigid=files.deck<double>(skin+"*MAT_RIGID\n1,7850,2e11,.3\n1,0,0\n"
        "*BOUNDARY_PRESCRIBED_MOTION_RIGID\n1,1,0,1,1\n*DEFINE_CURVE\n1\n0,1\n1,1\n"
        "*CONTROL_TIMESTEP\n1e-5\n*CONTROL_TERMINATION\n.001\n");
    require(rigid.shells.empty() && rigid.beam_x.empty() && rigid.solid.node_count()==0,"rigid shell only");
    const auto body=solve_structural_cpu(rigid);
    near(body.physical_mass,3.14,1e-12,"rigid shell mass");
    const auto path=(files.dir/"rigid.vtk").string();
    write_vtk_unstructured(path,rigid,body.state);
    std::ifstream in(path);
    std::string word;
    while (in>>word && word!="POINTS") {}
    int n=0;
    double x=0;
    in>>n>>word>>x;
    require(n==4,"rigid VTK point count");
    near(x,.001,1e-12,"rigid VTK displacement");
#ifdef FHY_HAS_CUDA
    near(solve_structural_gpu(rigid).state.rigid_bodies.at(0).u_cm.x,x,1e-12,"GPU rigid only");
#endif
}

// A portal with a diagonal, a coincident isolation anchor and a point mass.
// Neither the anchor nor the orientation node may acquire a fictitious mass.
void portal(const Files& files) {
    auto m=files.deck<double>(
        "*NODE\n1,0,0,0\n2,0,0,1\n3,1,0,1\n4,1,0,0\n101,1,0,0\n100,0,1,0\n"
        "*MAT_001\n1,7850,2e11,.3\n*MAT_S01\n2,1e6\n*MAT_S02\n3,400\n"
        "*SECTION_BEAM\n1,1,0,0,0\n.04,.04,.06,.06\n*SECTION_BEAM\n2,3\n.00014\n"
        "*SECTION_DISCRETE\n3,1\n0,0\n*PART\n1,1,1\n*PART\n2,2,1\n*PART\n3,3,2\n*PART\n4,3,3\n"
        "*ELEMENT_BEAM\n1,1,1,2,100\n2,1,2,3,100\n3,1,3,4,100\n4,2,1,3\n"
        "*ELEMENT_DISCRETE\n5,3,101,4\n6,4,101,4\n*ELEMENT_MASS\n7,3,10,0\n"
        "*BOUNDARY_SPC_NODE\n1,0,1,1,1,1,1,1\n4,0,0,1,1,1,1,1\n101,0,1,1,1\n"
        "*INITIAL_VELOCITY_NODE\n4,1,0,0\n*CONTROL_TERMINATION\n.001\n");
    require(m.beam_x.size()==5 && m.beams.front().mat.nfiber==16,"portal frame node or section");
    exercise(files,m,[&](const StructuralResult<double>& r) {
        const auto& s=r.state;
        near(r.physical_mass,7850*(3*.04*.06+std::sqrt(2.)*.00014)+10,1e-10,"frame mass");
        near(s.discrete_state[0].force,1e6*s.beam_u[3].x,1e-10,"directional spring stroke");
        require(r.beam_mass[4]==0 && s.beam_u[4].x==0 && s.beam_u[3].x!=0 &&
                s.beam_moment[2].y!=0 && s.beam_state[3].fiber[0].stress.x!=0,"portal load transfer");
        return s.beam_u[3].x;
    });
}

void compare(double a,double b) {
    near(a,b,1e-6+.01*std::abs(a),"FP64/FP32");
}

void benchmarks(const Files& files) {
    const int forms[]={2,4,1};
    for (int form : forms) compare(bending<double>(files,form),bending<float>(files,form));
    const int signs[]={1,-1};
    for (int sign : signs) {
        compare(axial<double>(files,true,sign),axial<float>(files,true,sign));
        compare(axial<double>(files,false,sign),axial<float>(files,false,sign));
    }
    compare(oscillator<double>(files),oscillator<float>(files));
}

// Keep the external endpoint criterion independent of the 5000-sample IVP
// test. It runs as a separate CTest so a bad reference cannot hide regressions.
void r12_endpoint(const Files& files) {
    const double end=oscillator<double>(files), end32=oscillator<float>(files);
    near(end,1.9681,.015*1.9681,"R12 SDOF end displacement");
    near(end32,1.9681,.015*1.9681,"R12 SDOF end displacement FP32");
}
} // namespace m7

int main(int argc,char** argv) {
    try {
        const m7::Files files;
        if (argc==2 && std::string(argv[1])=="--r12-sdof") {
            m7::r12_endpoint(files);
            return 0;
        }
        m7_line::run();
        m7_shell::run();
        m7_mixed::run();
        m7::attachments(files);
        m7::face_loads<double>(files,false);
        m7::face_loads<float>(files,true);
        m7::portal(files);
        m7::benchmarks(files);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
