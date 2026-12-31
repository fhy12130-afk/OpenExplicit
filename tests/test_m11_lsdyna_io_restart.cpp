#ifndef M11_REF_DIR
#define M11_REF_DIR "/tmp/oe_m11_r12_ref"
#endif
#ifndef M11_IMPACT_DECK
#define M11_IMPACT_DECK "examples/m9_impact.k"
#endif

#include "cpu/structural_cpu.hpp"
#include "cpu/explicit_hex8_cpu.hpp"
#include "io/k_reader.hpp"
#include "io/output_writer.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <vector>
#include "m11_plots.hpp"
#include "m11_database.hpp"
#include "m11_restart.hpp"

namespace m11_control {
using namespace fhy;
namespace fs=std::filesystem;

void check(bool valid,const std::string& message) {
    if (!valid) throw std::runtime_error(message);
}

struct Scratch {
    fs::path root;
    Scratch() {
        const auto tick=std::chrono::steady_clock::now().time_since_epoch().count();
        root=fs::temp_directory_path()/("openexplicit-m11-"+std::to_string(tick));
        check(fs::create_directory(root),"M11 scratch directory");
    }
    ~Scratch() {
        std::error_code ec;
        fs::remove_all(root,ec);
    }
};

std::string contents(const fs::path& path) {
    std::ifstream in(path);
    check(bool(in),"Missing "+path.string());
    return {std::istreambuf_iterator<char>(in),std::istreambuf_iterator<char>()};
}

// Publish at deterministic completed steps. A new command can be posted
// while an earlier one is being handled, including during a pause.
class Driver final : public StructuralOutput<double> {
    StructuralWriter<double> files;
    fs::path inbox;
    void publish(const char* token) const {
        const fs::path temp=inbox.string()+".new";
        std::ofstream(temp)<<token<<'\n';
        fs::rename(temp,inbox);
    }
public:
    Driver(StructuralModel<double>& m,const OutputOptions& options)
        : files(m,options),inbox(options.control_file) {
        schedule=files.schedule;
        control=files.control;
        plot_energy=files.plot_energy;
    }
    bool needs_full_state() const override { return false; }
    void append(const StructuralState<double>& s,const std::vector<SectionForce>& cuts,unsigned mask) override {
        files.append(s,cuts,mask);
        if (mask&OutputSchedule::sense) {
            if (control->current()=="pause") publish("sw1");
            if (control->current()=="sw1") publish("resume");
        } else if (s.step.step==3) publish("pause");
        else if (s.step.step==4) publish("sw2");
        else if (s.step.step==5) publish("sw3");
        else if (s.step.step==6) publish("stop");
    }
    void close() { files.close(); }
};

template<class Solve>
void exercise(const fs::path& dir,Solve solve) {
    auto m=load_k_deck<double>(M11_IMPACT_DECK);
    m.cfg.threads=2;
    m.cfg.sample_every=17;
    OutputOptions o;
    o.deck_path=M11_IMPACT_DECK;
    o.checkpoint=(dir/"pause.bin").string();
    o.restart_dir=(dir/"sw3").string();
    o.control_file=(dir/"control").string();
    o.ipc_jsonl=(dir/"status.jsonl").string();
    o.d3plot=(dir/"d3plot").string();
    o.binout=(dir/"binout0000").string();
    o.lsdyna_ascii_dir=(dir/"ascii").string();
    o.db_dir=(dir/"db").string();
    o.pvd=(dir/"impact.pvd").string();
    o.vtu=(dir/"sw2.vtu").string();
    o.plot_every=13;
    o.sample_every=1;
    o.db_dt=1.e-6;
    Driver observer(m,o);
    const auto r=solve(m,nullptr,&observer);
    observer.close();
    check(!fs::exists(o.control_file) && r.state.step.step==6 && r.samples.size()==1 &&
          r.samples.back().step==6 && r.samples.back().sections.size()==1,"stop sample");
    check(load_structural_checkpoint(o.checkpoint,m).step.step==3,"paused checkpoint");
    check(fs::file_size(o.vtu)>0 && fs::exists(dir/"impact_frames/frame_00002.vtu"),"sw2 frames");
    const D3plotReader plots(o.d3plot);
    check(plots.n_states()==3 && std::abs(plots.times.at(1)-4.e-7)<1.e-13 &&
          std::abs(plots.times.at(2)-r.state.step.time)<1.e-13,"stop d3plot clock");
    check(std::abs(BinoutReader(o.binout).scalar("/glstat/d000002/time")-r.state.step.time)<1.e-13,
          "stop LSDA clock");
    check(contents(dir/"ascii/d3hsp").find("N o r m a l    t e r m i n a t i o n")!=std::string::npos,
          "stop d3hsp banner");
    check(contents(dir/"db/glstat.csv").find("\n6,")!=std::string::npos,"stop CSV");
    auto stage=load_k_deck<double>((dir/"sw3/continue_in_lsdyna.k").string());
    stage.cfg.steps=1;
    const auto restarted=solve(stage,nullptr,nullptr);
    check(restarted.state.rigid_bodies.at(0).v_cm.z<0,"sw3 velocity");
    const auto log=contents(o.ipc_jsonl);
    const char* const events[]={"init","progress","pause","sw1","resume","sw2","sw3","stop","done"};
    std::size_t pos=0;
    for (const auto* event : events) {
        pos=log.find(std::string("\"")+event+"\"",pos);
        check(pos!=std::string::npos,std::string("Missing IPC record ")+event);
    }
    check(log.find("\"stopped\":true",pos)!=std::string::npos,"stop flag");
}

// Re-run the actual input when available. Compare physical fields that are
// defined before integration, without imposing R12's step selection on OE.
void reference_profile(const fs::path& dir,const fs::path& ref) {
    if (!fs::is_regular_file(ref/"m11_ref.k") || !fs::is_regular_file(ref/"binout0000") ||
        !fs::is_regular_file(ref/"d3plot")) return;
    auto m=load_k_deck<double>((ref/"m11_ref.k").string());
    m.cfg.steps=1;
    OutputOptions opts;
    opts.d3plot=(dir/"d3plot").string();
    opts.binout=(dir/"binout0000").string();
    opts.lsdyna_ascii_dir=dir.string();
    StructuralWriter<double> files(m,opts);
    solve_structural_cpu_stream<double>(m,nullptr,&files);
    files.close();
    const D3plotReader source((ref/"d3plot").string()), generated(opts.d3plot);
    const auto a=source.read(0), b=generated.read(0);
    check(source.node_ids==generated.node_ids && source.solid_ids==generated.solid_ids &&
          source.beam_ids==generated.beam_ids && source.shell_ids==generated.shell_ids &&
          source.part_ids==generated.part_ids && source.reference==generated.reference &&
          source.ix8==generated.ix8 && source.ix4==generated.ix4 &&
          a.coordinates==b.coordinates && a.velocity.size()==b.velocity.size(),"R12 initial mesh and motion");
    for (std::size_t i=0; i<a.velocity.size(); ++i)
        for (int j=0; j<3; ++j)
            check(std::abs(a.velocity[i][j]-b.velocity[i][j])<1.e-12,"R12 initial point velocity");
    const int beam_slots[]={0,1,2,5}; // R12's two optional beam words are unused here
    for (int j : beam_slots) check(source.ix2.at(0)[j]==generated.ix2.at(0)[j],"R12 beam mapping");
    check(a.global.size()==b.global.size(),"R12 global count");
    for (std::size_t i=0; i<a.global.size(); ++i)
        check(std::abs(a.global[i]-b.global[i])<1.e-7,"R12 initial global vector");

    BinoutReader original(ref/"binout0000"), written(opts.binout);
    std::size_t common=0;
    for (const auto& entry : original.symbols()) {
        const auto& name=entry.first;
        if (name.find("/metadata/")==std::string::npos && name.find("/d000001/")==std::string::npos) continue;
        if (!written.contains(name)) continue;
        const auto sym=written.symbols().at(name);
        check(sym.count==entry.second.count && sym.type==entry.second.type,"R12 LSDA field "+name);
        ++common;
    }
    check(common>=257 && original.scalar("glstat/d000001/kinetic_energy")==
          written.scalar("glstat/d000001/kinetic_energy"),"R12 initial LSDA schema and KE");
    if (fs::is_regular_file(ref/"glstat")) {
        const std::string label=" kinetic energy.................";
        const auto value=[&](const fs::path& file) {
            const auto body=contents(file);
            const auto at=body.find(label);
            check(at!=std::string::npos,"R12 GLSTAT label");
            return std::stod(body.substr(at+label.size(),14));
        };
        check(value(ref/"glstat")==value(dir/"glstat"),"R12 ASCII GLSTAT initial KE");
    }
    std::cout<<"R12 fixture, "<<source.n_states()<<" plot states, "<<original.symbols().size()
             <<" LSDA symbols, "<<common<<" common initial symbols\n";
}

void prestart_checkpoint(const fs::path& dir) {
    // A controller may pause before the first kick, save, and launch
    // a second process from exactly that state.
    OutputOptions o;
    o.control_file=(dir/"start.control").string();
    o.checkpoint=(dir/"start.bin").string();
    StructuralModel<double> bar;
    bar.cfg.steps=3;
    bar.solid=make_bar<double>({2,4,2});
    std::ofstream(o.control_file)<<"sw1\n";
    BarWriter<double> files(bar,o);
    Checkpoint<double> a,b;
    solve_cpu_stream<double>(bar.solid,bar.cfg,nullptr,&a,&files);
    files.close();
    const auto loaded=load_checkpoint(o.checkpoint,bar.solid,bar.cfg);
    solve_cpu_stream<double>(bar.solid,bar.cfg,&loaded,&b,nullptr);
    check(loaded.step.step==0 && a.u==b.u && a.v==b.v,"Prestart bar checkpoint");
    auto deck=load_k_deck<double>(M11_IMPACT_DECK);
    deck.cfg.steps=3;
    std::ofstream(o.control_file)<<"sw1\n";
    StructuralWriter<double> stream(deck,o);
    const auto first=solve_structural_cpu_stream<double>(deck,nullptr,&stream);
    stream.close();
    const auto initial=load_structural_checkpoint(o.checkpoint,deck);
    const auto second=solve_structural_cpu_stream<double>(deck,&initial,nullptr);
    check(initial.step.step==0 && first.state.rigid_bodies.at(0).u_cm.z==second.state.rigid_bodies.at(0).u_cm.z,
          "Prestart structural checkpoint");
}

void damage_increment() {
    CSCMParams p;
    p.generate(35.e6,.019,4);
    CSCMState<double> h{};
    double stress[6]{},epsp=0;
    // A single large step requires many plastic return subincrements.
    advance_cscm(p,h,stress,epsp,8.e-6,1.e-4,{100.,0.,0.},{0.,0.,0.},{0.,0.,0.});
    check(std::abs(h.dt-.1)<1.e-12,"CSCM per-step tensile increment");
    advance_cscm(p,h,stress,epsp,8.e-6,1.e-4,{100.,0.,0.},{0.,0.,0.},{0.,0.,0.});
    check(std::abs(h.dt-.2)<1.e-12,"CSCM second tensile increment");
}

void run() {
    Scratch tmp;
    const fs::path reference=M11_REF_DIR;
    damage_increment();
    prestart_checkpoint(tmp.root);
    if (fs::is_directory(reference)) reference_profile(tmp.root/"r12",reference);
    m11_plots(tmp.root);
    m11_database(tmp.root,fs::is_directory(reference) ? reference : fs::path{});
    m11_restart::run(tmp.root);
    exercise(tmp.root/"control-cpu",solve_structural_cpu_stream<double>);
#ifdef FHY_HAS_CUDA
    if (structural_gpu_available()) exercise(tmp.root/"control-gpu",solve_structural_gpu_stream<double>);
#endif
}
} // namespace m11_control

int main() {
    try {
        m11_control::run();
        std::cout<<"M11 LS-DYNA I/O, restart and runtime control passed\n";
    } catch (const std::exception& error) {
        std::cerr<<error.what()<<'\n';
        return 1;
    }
}
