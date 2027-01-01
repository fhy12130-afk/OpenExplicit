#pragma once

#include "m6_blast.hpp"
#include "io/binout_writer.hpp"
#include "io/d3plot_reader.hpp"

namespace m21 {
namespace load_tests {

inline constexpr char panel_path[]=M21_EXAMPLES "/m21_cscm_conwep.k";

inline void compare(const StructuralModel<float>& m,const StructuralResult<float>& cpu,
                    const StructuralResult<float>& run) {
    const auto& a=cpu.state;
    const auto& b=run.state;
    check(a.step.time==b.step.time && a.solid_alive==b.solid_alive,"surface load clock and erosion");
    const database_detail::Samples<float> db(m);
    const auto ca=db.energy(a), cb=db.energy(b);
    relative(ca.all.ie,cb.all.ie,.001,"surface IE",1.e-9);
    relative(ca.all.ke,cb.all.ke,.001,"surface KE",1.e-9);
    relative(ca.work,cb.work,.001,"external work",1.e-8);
    auto field=[&](auto get,const char* label) {
        double norm=0,err=0;
        for (int n=0;n<m.solid.node_count();++n) {
            const auto x=get(a,n), diff=get(b,n)-x;
            norm+=dot(x,x);
            err+=dot(diff,diff);
        }
        check(std::sqrt(err)<=.001*std::sqrt(norm)+1.e-10,label);
    };
    field([](const auto& s,int n){return s.solid_u[n];},"surface displacement");
    field([](const auto& s,int n){return s.solid_v[n];},"surface velocity");
    field([](const auto& s,int n){return s.dynamics.nodes[n].reaction;},"support reaction");
    check(!cpu.samples.empty() && cpu.samples.size()==run.samples.size(),"applied force samples");
    for (std::size_t i=0;i<cpu.samples.size();++i) {
        const auto x=cpu.samples[i].applied_force, d=run.samples[i].applied_force-x;
        check(std::sqrt(dot(d,d))<=.001*std::sqrt(dot(x,x))+.001,"applied force history");
    }
}

inline void panel(bool live) {
    auto m=load_k_deck<float>(panel_path);
    m.database.enabled=true;
    m.cfg.sample_every=40;
    const auto cpu=solve_structural_cpu(m);
    const auto run=solve(live,m);
    compare(m,cpu,run);
    check(run.state.blast_pulses.size()==2 && run.samples.front().applied_force.y==0 &&
          run.samples.back().applied_force.y<0 && run.state.solid_u.at(3).y<0,"ConWep panel response");
    const auto energy=database_detail::Samples<float>(m).energy(run.state);
    std::cout<<"CSCM + ConWep Fy "<<run.samples.back().applied_force.y<<" N, IE "<<energy.all.ie
             <<" J, work "<<energy.work<<" J, loop "<<run.loop_seconds<<" s\n";
    // Restart during the positive phase. The stored pulses are referenced
    // to the undeformed faces even when the next kick starts mid-pulse.
    auto half=m;
    half.cfg.steps=1080;
    const auto cut=solve_structural_cpu(half);
    const auto resumed=solve(live,m,&cut.state);
    relative(cpu.state.solid_u[3].y,resumed.state.solid_u[3].y,.001,"blast restart");
    relative(cpu.samples.back().applied_force.y,resumed.samples.back().applied_force.y,1.e-5,
             "blast restart clock");
}

inline void follower(bool live) {
    const m13_deck::Fixture file;
    file.write("*PART\nBlock\n1,1,1\n*MAT_ELASTIC\n1,8,1000,.2\n"
               "*DEFINE_CURVE\n1\n0,0\n.08,1\n*DEFINE_CURVE\n2\n0,1\n"
               "*LOAD_SEGMENT\n1,100,.02,5,6,7,8\n*LOAD_NODE_POINT\n6,3,2,-3\n");
    auto m=load_k_deck<float>(file.path.string());
    m.solid_bc.assign(8,FixX|FixY|FixZ);
    for (int i:{5,6}) m.solid_motion.push_back({i,2,{{0,0},{.1,.1}}});
    m.cfg.dt=.001;
    m.cfg.steps=100;
    m.cfg.sample_every=10;
    m.database.enabled=true;
    const auto run=solve(live,m);
    compare(m,solve_structural_cpu(m),run);
    // Two corners rise by 0.1, so the final oriented area is (-0.1,0,1).
    relative(10.,run.samples.back().applied_force.x,1.e-5,"follower tilt");
    relative(-103.,run.samples.back().applied_force.z,1.e-5,"point and surface superposition");
    relative(-3.,run.samples.front().applied_force.z,1.e-6,"delayed segment start");
}

inline void wave(bool live) {
    StructuralModel<float> m;
    m.solid=make_bar<float>({1,20,1,0.,.05,1.,.05});
    m.solid_bc.assign(m.solid.node_count(),0);
    m.cfg.young=2.e11;
    m.cfg.rho=7850.;
    m.cfg.poisson=m.cfg.q1=m.cfg.q2=0;
    m.cfg.dt=1.e-6;
    m.cfg.steps=500;
    m.cfg.assembly=AssemblyMode::Atomic;
    m.database.enabled=true;
    TimeCurve pulse;
    for (int k=0;k<80;++k) pulse.push_back({k*1.e-6,1.e7*std::sin(3.141592653589793*k/80.)});
    pulse.push_back({8.e-5,0.});
    m.applied.curves.push_back(pulse);
    m.applied.faces.push_back({SurfaceLoad::Kind::Pressure,{0,1,3,2},0});
    auto energy=[&](const auto& r) {
        const auto e=database_detail::Samples<float>(m).energy(r.state);
        return e.all.ke+e.all.ie+e.all.hg;
    };
    const auto free_cpu=solve_structural_cpu(m);
    const auto free_end=solve(live,m);
    compare(m,free_cpu,free_end);
    check(energy(free_end)>.23 && energy(free_end)<.29,"incident wave energy");
    m.applied.faces.push_back({SurfaceLoad::Kind::Impedance,{80,82,83,81}});
    const auto cpu=solve_structural_cpu(m);
    const auto run=solve(live,m);
    compare(m,cpu,run);
    const double absorbed=1-energy(run)/energy(free_end);
    relative(1-energy(cpu)/energy(free_cpu),absorbed,.001,"NRBC absorption");
    check(absorbed>.88 && absorbed<=1,"NRBC transmission");
    std::cout<<"NRBC absorbed "<<100*absorbed<<"% of free-end wave energy\n";
}

// All the sample times, pulse onset and DEATH round to 1 in FP32.
// A fixed leeward face isolates the incident wave and the split clock.
inline void blast_clock(bool live) {
    StructuralModel<float> m;
    m.solid=make_bar<float>({1,1,1,0,1,1,1});
    m.solid_bc.assign(8,FixX|FixY|FixZ);
    m.cfg.steps=1;
    Blast b;
    b.mass=1;
    b.mode=1;
    b.origin={0,2,0};
    b.tbo=1.+1.e-8-make_blast_pulse(b,{},{0,-1,0}).arrival;
    b.death=1.+2.e-8;
    m.applied.blasts.push_back(b);
    m.applied.faces.push_back({SurfaceLoad::Kind::BlastWave,{0,1,3,2},0});
    for (int k:{0,1,2}) {
        m.cfg.dt=1.+k*1.5e-8;
        const auto expected=solve_structural_cpu(m).samples.back().applied_force.y;
        check(k==1 ? expected>0 : expected==0,"hemispherical pulse window");
        relative(expected,solve(live,m).samples.back().applied_force.y,1.e-5,"split ConWep clock");
    }
}

inline void owners(bool live) {
    m6_blast::Deck deck;
    deck.write(2,"0,2.02",true,true);
    auto m=load_k_deck<float>(deck.path);
    m.cfg.sample_every=100;
    m.cfg.steps=1700;
    m.cfg.assembly=AssemblyMode::Atomic;
    const auto ref=solve_structural_cpu(m), got=solve(live,m);
    check(got.state.solid_alive==ref.state.solid_alive && got.samples.at(13).applied_force.y<0 &&
          got.samples.back().applied_force.y==0,"triangle survives until both owners erode");
    for (std::size_t i=0;i<ref.samples.size();++i)
        relative(ref.samples[i].applied_force.y,got.samples.at(i).applied_force.y,1.e-5,"live owners");
}

// Check actual output records, including the last frame, in an isolated directory.
inline void cli(bool live) {
    namespace fs=std::filesystem;
    struct Scratch {
        fs::path dir=fs::temp_directory_path()/("openexplicit-m21-"+std::to_string(
            std::chrono::steady_clock::now().time_since_epoch().count()));
        Scratch() { check(fs::create_directory(dir),"M21 output directory"); }
        ~Scratch() { std::error_code ec; fs::remove_all(dir,ec); }
    } scratch;
    const auto prefix=scratch.dir.string()+"/";
    const std::string backend=live ? "metal" : "cpu";
    const std::string cmd="cd \""+scratch.dir.string()+"\" && \"" M21_CLI "\" --backend "+backend+
        " --prec fp32 --deck \""+panel_path+"\" --d3plot d3plot --binout binout0000"
        " --vtu panel.vtu --json result.json";
    check(std::system(cmd.c_str())==0,"CSCM + ConWep CLI");
    const auto text=[&](const char* path) {
        std::ifstream file(prefix+path,std::ios::binary);
        return std::string(std::istreambuf_iterator<char>(file),{});
    };
    check(text("result.json").find("\"backend\": \""+backend+"\"")!=std::string::npos,"CLI backend");
    const D3plotReader plot(prefix+"d3plot");
    check(plot.n_states()==7 && plot.ix8.size()==2,"CSCM d3plot frames");
    const auto frame=plot.read(6);
    relative(.0012,frame.time,1.e-6,"CSCM d3plot time");
    check(frame.coordinates.at(3)[1]<plot.reference.at(3)[1],"CSCM d3plot displacement");
    const BinoutReader bin(prefix+"binout0000");
    relative(.0012,bin.scalar("/glstat/d000007/time"),1.e-6,"CSCM binout time");
    check(bin.scalar("/glstat/d000007/internal_energy")>0,"CSCM binout energy");
    const auto vtu=text("panel.vtu");
    check(vtu.find("NumberOfPoints=\"12\" NumberOfCells=\"2\"")!=std::string::npos &&
          vtu.find("</VTKFile>")!=std::string::npos,"CSCM panel VTU");
}

} // namespace load_tests
} // namespace m21
