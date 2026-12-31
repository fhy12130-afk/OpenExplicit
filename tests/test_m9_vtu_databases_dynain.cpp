#include "cpu/explicit_hex8_cpu.hpp"
#include "cpu/structural_cpu.hpp"
#include "io/k_reader.hpp"
#include "io/output_writer.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/explicit_hex8_gpu.hpp"
#include "gpu/structural_gpu.hpp"
#endif
#include "structural_exact.hpp"
#include "m9_vtu.hpp"
#include "m9_database.hpp"
#include "m9_dynain.hpp"
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifndef M9_IMPACT_DECK
#define M9_IMPACT_DECK "examples/m9_impact.k"
#endif

namespace {
using namespace fhy;
using test_detail::require;
namespace fs=std::filesystem;

struct Files {
    fs::path dir;
    Files() {
        const auto tick=std::chrono::steady_clock::now().time_since_epoch().count();
        dir=fs::temp_directory_path()/("openexplicit-m9-"+std::to_string(tick));
        require(fs::create_directory(dir),"M9 temporary directory");
    }
    ~Files() {
        std::error_code ec;
        fs::remove_all(dir,ec);
    }
};

void deck_cards(const fs::path& dir) {
    const auto report=check_k_deck(M9_IMPACT_DECK);
    const char* const keys[]={"GLSTAT","MATSUM","SPCFORC","RCFORC","RBDOUT","NODOUT","SECFORC",
        "ELOUT","BINARY_D3PLOT","HISTORY_NODE","HISTORY_NODE_SET","HISTORY_SOLID","HISTORY_SHELL",
        "HISTORY_BEAM"};
    for (const auto* key : keys)
        require(report.supported.count(std::string("*DATABASE_")+key)==1,"M9 keyword classification");
    require(report.unsupported_blockers.empty() && report.compat_ignored.empty(),"M9 preflight");

    const auto path=dir/"forward.k";
    std::ofstream(path) << "*KEYWORD\n*DATABASE_HISTORY_SOLID_SET\n66\n*SET_SOLID_LIST\n66\n40\n"
                        << "*INTERFACE_SPRINGBACK_LSDYNA\n0\n*INCLUDE\n" << M9_IMPACT_DECK << "\n*END\n";
    const auto m=load_k_deck<double>(path.string());
    require(m.springback && m.plot_dt==2.5e-6 && m.database.nodes==std::vector<int>{1,5,9} &&
            m.database.solids==std::vector<int>{1,40} && m.database.section_ids==std::vector<int>{31},
            "M9 external history IDs, set union and springback trigger");
    for (auto dt : m.database.dt) require(dt==2.e-6,"M9 database card DT");
}

template<class T,class Solve>
StructuralResult<T> impact(const fs::path& dir,Solve solve) {
    auto m=load_k_deck<T>(M9_IMPACT_DECK);
    m.cfg.threads=3;
    m.cfg.sample_every=37; // independent of frame and database schedules
    OutputOptions options;
    options.pvd=(dir/"impact.pvd").string();
    options.db_dir=(dir/"db").string();
    StructuralWriter<T> writer(m,options);
    const auto result=solve(m,nullptr,&writer);
    writer.close();
    const auto& s=result.state;
    require(s.step.step==200 && result.samples.size()==6 && result.samples.front().step==37 &&
            result.samples.back().step==200,"Output changed the legacy sample grid");
    const auto times=m9_vtu::check_series(options.pvd,m,s);
    require(times.size()==9,"D3PLOT cadence");
    for (std::size_t i=0; i<times.size(); ++i)
        require(std::abs(times[i]-double(i)*2.5e-6)<1.e-18,"PVD time mismatch");
    const auto last=dir/"last.vtu";
    write_vtu(last.string(),m,s);
    const auto data=m9_vtu::check_frame(last,m,s);
    using m9_vtu::Array;
    require(data.at("types")==Array{12,10,3,3,3,9,12,12} &&
            data.at("element_id")==Array{1,40,60,70,80,50,2,3} &&
            data.at("element_kind")==Array{1,1,3,4,5,2,6,6} &&
            data.at("part_id")==Array{1,4,6,7,8,5,2,2},"Mixed-domain topology and IDs");
    require(m9_vtu::read(last)==m9_vtu::read(dir/"impact_frames"/"frame_00008.vtu"),
            "Final VTU differs from final plot frame");
    m9_database::check(dir/"db",m,result);
    return result;
}

template<class T>
void exercise(const fs::path& root) {
    const auto dir=root/(sizeof(T)==8 ? "fp64" : "fp32");
    const auto cpu=impact<T>(dir/"cpu",solve_structural_cpu_stream<T>);
    auto plain=load_k_deck<T>(M9_IMPACT_DECK);
    test_detail::exact_state(cpu.state,solve_structural_cpu(plain).state);
#ifdef FHY_HAS_CUDA
    const auto gpu=impact<T>(dir/"gpu",solve_structural_gpu_stream<T>);
    const auto delta=gpu.state.rigid_bodies.at(0).v_cm-cpu.state.rigid_bodies.at(0).v_cm;
    require(std::sqrt(dot(delta,delta))<(sizeof(T)==8 ? 1.e-5 : .01),"CPU/GPU impact velocity");
#endif
}

std::vector<double> csv_times(const fs::path& file) {
    std::ifstream in(file);
    std::string row;
    std::getline(in,row);
    std::vector<double> times;
    while (std::getline(in,row)) {
        const auto t=std::stod(row.substr(row.find(',')+1));
        if (times.empty() || times.back()!=t) times.push_back(t);
    }
    return times;
}

void intervals(const fs::path& dir) {
    // A repeated CFL increment rounds just below a multiple of the plot
    // interval. Each crossing must appear once, even near that boundary.
    OutputSchedule clock;
    clock.enabled=OutputSchedule::plot;
    clock.interval[8]=1.e-6;
    Step current{};
    int emitted=0;
    for (int i=0; i<1001; ++i) {
        const double start=current.time;
        current.time+=1.e-7;
        if (clock.due(start,current,false)) ++emitted;
    }
    require(emitted==100,"CFL clock skipped a plot interval");

    auto m=load_k_deck<double>(M9_IMPACT_DECK);
    m.cfg.tend=1.1e-6;
    m.database.dt[0]=2.1e-7;
    m.database.dt[1]=3.6e-7;
    OutputOptions o;
    o.plot_dt=2.75e-7;
    o.pvd=(dir/"interval.pvd").string();
    o.db_dir=(dir/"interval").string();
    StructuralWriter<double> writer(m,o);
    const auto r=solve_structural_cpu_stream<double>(m,nullptr,&writer);
    writer.close();
    const auto times=m9_vtu::check_series(o.pvd,m,r.state);
    require(times.size()==5 && times[1]==o.plot_dt,"Explicit plot interval");
    const auto gl=csv_times(dir/"interval"/"glstat.csv");
    const auto mat=csv_times(dir/"interval"/"matsum.csv");
    require(gl.size()==7 && gl[1]==2.1e-7 && mat.size()==5 && mat[1]==3.6e-7 &&
            mat.back()==times.back() && gl.back()==times.back(),"Independent database DT");
    o.plot_dt=0;
    o.plot_every=7;
    o.sample_every=4;
    o.pvd=(dir/"cycles.pvd").string();
    o.db_dir=(dir/"cycles").string();
    m.cfg.steps=23;
    StructuralWriter<double> by_step(m,o);
    const auto fixed=solve_structural_cpu_stream<double>(m,nullptr,&by_step);
    by_step.close();
    const auto frames=m9_vtu::check_series(o.pvd,m,fixed.state);
    const auto db=csv_times(dir/"cycles"/"glstat.csv");
    require(frames.size()==5 && frames[1]==7*m.cfg.dt && frames.back()==23*m.cfg.dt &&
            db.size()==7 && db[1]==4*m.cfg.dt,"Cycle override or off-cadence final sample");
    o.db_dt=3.e-7;
    const auto global=o.schedule(m.plot_dt,m.database,100);
    for (int i=0; i<8; ++i)
        require(global.interval[i]==o.db_dt && !global.every[i],"Global database interval precedence");
}

template<class Solve>
void bar(const fs::path& dir,Solve solve) {
    StructuralModel<double> m;
    Grid grid;
    grid.nx=grid.nz=2;
    grid.ny=4;
    m.solid=make_bar<double>(grid);
    m.cfg.material=MaterialModel::J2Plastic;
    m.cfg.steps=19;
    m.cfg.dt=1.e-6;
    m.cfg.sample_every=5;
    OutputOptions o;
    o.pvd=(dir/"bar.pvd").string();
    o.plot_every=4;
    o.db_dir=(dir/"db").string();
    o.sample_every=3;
    BarWriter<double> sink(m,o);
    Checkpoint<double> final;
    const auto r=solve(m.solid,m.cfg,nullptr,&final,&sink);
    sink.close();
    require(final.step.step==19 && r.samples.size()==4 && r.samples.front().step==5,
            "Bar output changed legacy sampling");
    const auto d=m9_vtu::parse(dir/"bar_frames"/"frame_00005.vtu");
    const auto nn=m.solid.X0.size();
    for (std::size_t i=0; i<nn; ++i)
        require(d.at("Points")[3*i+1]==m.solid.Y0[i]+final.u[nn+i],"Bar VTU scale");
    const auto times=csv_times(dir/"db"/"glstat.csv");
    std::ifstream energy(dir/"db"/"glstat.csv");
    std::string line;
    std::getline(energy,line);
    while (std::getline(energy,line)) {
        std::istringstream row(line);
        std::string value;
        for (int i=0; i<=10; ++i) std::getline(row,value,',');
        require(std::abs(std::stod(value)-1)<.02,"Prescribed bar actuator work must include inertia");
    }
    require(times.size()==8 && times.front()==0 && times.back()==final.step.time,"Bar history cadence");
}

} // namespace

int main() {
    try {
        const Files files;
        deck_cards(files.dir);
        exercise<double>(files.dir);
        exercise<float>(files.dir);
        intervals(files.dir);
        m9_database::plate_sides(files.dir);
        bar(files.dir/"cpu-bar",solve_cpu_stream<double>);
#ifdef FHY_HAS_CUDA
        bar(files.dir/"gpu-bar",solve_gpu_stream<double>);
#endif
        m9_vtu::extra_cases(files.dir);
        m9_dynain::run(files.dir);
        std::cout << "M9 physical VTU/PVD, eight databases and staged dynain passed\n";
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
