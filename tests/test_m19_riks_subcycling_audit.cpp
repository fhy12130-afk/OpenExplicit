#include "io/deck_reader.hpp"
#include "implicit/arc_length.hpp"
#include "m19_audit.hpp"
#include "m19_gpu.hpp"
#include "m19_subcycling.hpp"
#include <filesystem>
#include <iomanip>
#include <iostream>

namespace {
using namespace fhy;
using Model=StructuralModel<double>;
using State19=StructuralState<double>;
using test_detail::require;

Model example(const std::string& file) {
    auto m=load_deck<double>((std::filesystem::path(M19_EXAMPLES)/file).string());
    m.database.enabled=true;
    return m;
}

struct Path final : StructuralOutput<double> {
    std::vector<double> loads, deflections;
    double previous_time=0, max_constraint_error=0;
    Path() {
        schedule.enabled=OutputSchedule::plot;
        schedule.every[8]=1;
    }
    void append(const State19& s,const std::vector<SectionForce>&,unsigned) override {
        if (!s.step.step) return;
        require(s.step.time>previous_time,"M19 pseudo-time must increase");
        previous_time=s.step.time;
        const double w=-s.beam_u.at(1).y, lambda=s.unified.load_factor;
        if (s.unified.arc) {
            const double reaction=s.dynamics.nodes[0].reaction.y+s.dynamics.nodes[2].reaction.y;
            require(std::abs(reaction-.006*lambda)<1.e-10,"M19 reaction from proportional net force");
            const double dw=w-(deflections.empty()?0:deflections.back());
            const double dp=.006*(lambda-(loads.empty()?0:loads.back()));
            max_constraint_error=std::max(max_constraint_error,std::abs(std::hypot(dw,dp)-s.step.dt));
        }
        deflections.push_back(w);
        loads.push_back(lambda);
    }
};

void equilibrium_path(const Path& path) {
    // Direct equilibrium of two engineering-strain members, each of area S.
    // For the shallow Green-strain expression written with 2EA, 2A=S.
    constexpr double h=.03, E=500., S=1., A=S/2;
    const double L0=std::hypot(1.,h);
    const double critical=h*(1-1/std::sqrt(3.));
    const double pmax=4*E*A*std::pow(h/L0,3)/(3*std::sqrt(3.));
    double err=0, same_area=0, engineering=0, peak=0, peak_w=0, zero=0;
    double last_w=0,last_p=0,minimum=0;
    for (std::size_t i=0;i<path.loads.size();++i) {
        const double w=path.deflections[i], p=-.006*path.loads[i];
        require(w>last_w,"M19 truss doubled back");
        const double shallow=2*E*A*(h-w)*(w*w-2*h*w)/(L0*L0*L0);
        const double exact=2*E*S*(h-w)*(1/L0-1/std::hypot(1.,h-w));
        err=std::max(err,std::abs(p-shallow)/pmax);
        same_area=std::max(same_area,std::abs(p-2*shallow)/(2*pmax));
        engineering=std::max(engineering,std::abs(p-exact)/pmax);
        if (-p>peak) { peak=-p; peak_w=w; }
        minimum=std::min(minimum,-p);
        if (last_p>0 && p<=0) zero=last_w+(w-last_w)*last_p/(last_p-p);
        last_w=w;
        last_p=p;
    }
    std::cout<<std::setprecision(11)<<"M19 Mises truss, steps "<<path.loads.size()
             <<", peak (N) "<<peak<<" vs "<<pmax<<", w_peak (m) "<<peak_w<<" vs "<<critical
             <<", w_zero "<<zero<<", w_final "<<last_w<<", max errors (% peak): shallow "
             <<100*err<<", engineering "<<100*engineering
             <<", literal 2EA with A=S "<<100*same_area<<"\n";
    require(err<.005 && engineering<1.e-7 && std::abs(peak/pmax-1)<.005 &&
            std::abs(peak_w/critical-1)<.005 && minimum<-.995*pmax &&
            std::abs(zero/(2*h)-1)<.005 && last_w>2*h && last_p<0,
            "M19 analytical curve, both folds, zero crossing and secondary branch");
    require(path.max_constraint_error<1.e-13,"M19 spherical constraint");
}

void restart(const Model& m,const StructuralResult<double>& full,int split) {
    auto partial=m;
    partial.cfg.steps=split;
    const auto before=solve_structural_cpu(partial);
    require(before.state.unified.load_factor<before.state.unified.peak_load_factor,"M19 restart on descending branch");
    const std::string file="m19_arc_restart.bin";
    save_structural_checkpoint(file,before.state);
    const auto snap=load_structural_checkpoint(file,m);
    std::remove(file.c_str());
    require(snap.unified.load_factor==before.state.unified.load_factor,"M19 restart LPF");
    const auto after=solve_structural_cpu(m,&snap);
    test_detail::exact_state(full.state,after.state);
    test_detail::exact(full.state.dynamics.lines,after.state.dynamics.lines,"M19 line energy restart");
    test_detail::exact(full.state.dynamics.nodes,after.state.dynamics.nodes,"M19 reaction and work restart");
    require(after.state.unified.post_peak_steps==full.state.unified.post_peak_steps &&
            after.state.unified.peak_load_factor==full.state.unified.peak_load_factor &&
            after.load_factors.size()+before.load_factors.size()==full.load_factors.size() &&
            std::equal(after.load_factors.begin(),after.load_factors.end(),full.load_factors.begin()+split),
            "M19 restart tangent and load history");
}

void optional_cards() {
    // Omitted Card 3, an explicitly zero weight and a blank weight are distinct.
    std::ifstream file(std::filesystem::path(M19_EXAMPLES)/"m19_mises_truss_riks.k");
    std::string deck((std::istreambuf_iterator<char>(file)),{});
    const auto pos=deck.find("0.00008,1,0,1");
    deck.erase(pos,deck.find("*NODE",pos)-pos);
    const auto read=[&](const std::string& row) {
        const std::string path="m19_card.k";
        auto copy=deck;
        std::ofstream(path)<<copy.insert(pos,row);
        const auto c=load_k_deck<double>(path).implicit;
        std::remove(path.c_str());
        return c;
    };
    require(read("").arcpsi==1 && read("0,1,0,,2,0,50\n").arcpsi==1 &&
            read("0,1,0,0\n").arcpsi==0 && read("0,3\n").arcpsi==0,"M19 optional arc card");
}

void cutback(Model m) {
    m.cfg.steps=1;
    auto& c=m.implicit;
    c.ilimit=2;
    c.arclen=.005;
    c.dtmax=.01;
    const auto retried=solve_structural_cpu(m);
    require(retried.state.step.dt<c.arclen,"M19 expected an arc cutback");
    c.arclen=retried.state.step.dt;
    const auto direct=solve_structural_cpu(m);
    test_detail::exact_state(retried.state,direct.state);
    require(retried.load_factors==direct.load_factors,"M19 cutback leaked a rejected trial");
}

void truss() {
    auto m=example("m19_mises_truss_riks.k");
    auto inp=example("m19_mises_truss_riks.inp");
    require(m.implicit.nsolvr==9 && inp.implicit.nsolvr==9 && m.implicit.lsmtp==1024 &&
            inp.implicit.lsmtp==1024 && inp.implicit.arclen==m.implicit.arclen,"M19 implicit input");
    optional_cards();
    cutback(m);
    Path kpath,ipath;
    const auto full=solve_structural_cpu_stream<double>(m,nullptr,&kpath);
    const auto equivalent=solve_structural_cpu_stream<double>(inp,nullptr,&ipath);
    require(full.load_factors==kpath.loads && kpath.loads==ipath.loads &&
            kpath.deflections==ipath.deflections && equivalent.load_factors==ipath.loads,
            "M19 K and INP Riks history parity");
    equilibrium_path(kpath);
    restart(m,full,260);
    m.implicit.nsolvr=6;
    Path modified;
    solve_structural_cpu_stream<double>(m,nullptr,&modified);
    equilibrium_path(modified);
    auto& c=m.implicit;
    c.arcmth=3;
    c.arclen=0;
    c.arcdmp=.00009;
    const auto cylinder=solve_structural_cpu(m);
    require(std::abs(cylinder.state.beam_u[1].y+m.cfg.tend)<1.e-13 &&
            cylinder.state.unified.implicit_dt<=c.arcdmp,"M19 cylindrical mode, auto length and cap");
    c.arcmth=1;
    c.arcalf=.5;
    const auto limited=solve_structural_cpu(m);
    require(std::abs(limited.state.unified.load_factor-c.arcalf)<1.e-9 &&
            limited.max_arc_residual<1.e-6,"M19 LPF stop");
    c.arcalf=0;
    c.arctim=.001;
    c.lsmtp=30;
    const auto delayed=solve_structural_cpu(m);
    require(delayed.state.step.step==30 && delayed.state.step.time>c.arctim &&
            !delayed.load_factors.empty(),"M19 delayed start and increment limit");

    c.nsolvr=2;
    c.ilimit=c.maxref=10;
    c.iauto=0;
    c.dt0=m.cfg.tend/20;
    c.dtmin=c.dtmax=0;
    Path load_control;
    bool failed=false;
    try { solve_structural_cpu_stream<double>(m,nullptr,&load_control); }
    catch (const std::runtime_error& e) {
        failed=std::string(e.what()).find("Implicit equilibrium failed")!=std::string::npos;
    }
    require(failed && load_control.loads.size()==17 &&
            std::abs(load_control.loads.back()-.85)<1.e-12,"M19 Newton must stop crossing first fold");
    std::cout<<"M19 load-control Newton last converged LPF "<<load_control.loads.back()<<", failed at 0.90\n";
    // This plane does not intersect the sphere. No partial correction is applied.
    implicit_detail::Vector x{1,0};
    double dl=0;
    require(!implicit_detail::ArcMetric{1}.correct(x,dl,{1,0},{0,1},1) &&
            x[0]==1 && dl==0,"M19 negative discriminant rollback");
}

void column() {
    auto m=example("m19_softening_column.inp");
    const auto full=solve_structural_cpu(m);
    const auto& u=full.state.unified;
    std::cout<<"M19 Hex8 J2 column peak "<<u.peak_load_factor<<", final "<<u.load_factor
             <<", post-peak steps "<<u.post_peak_steps<<", max relative residual "<<full.max_arc_residual<<"\n";
    require(u.peak_load_factor>.99 && u.load_factor<.8 && u.post_peak_steps>50 &&
            full.max_arc_residual<1.e-6 && full.state.solid_state[0].epsp>0,"M19 J2 post-peak path");
    const auto peak=std::max_element(full.load_factors.begin(),full.load_factors.end());
    require(std::is_sorted(peak,full.load_factors.end(),std::greater<double>()),"M19 column unloading reversal");
    restart(m,full,50);
}
} // namespace

int main() {
    try {
        truss();
        column();
        m19_subcycling();
        test_m19_gpu();
        m19_audit::run();
        return 0;
    } catch (const std::exception& e) {
        std::cerr<<"M19 failure: "<<e.what()<<'\n';
        return 1;
    }
}
