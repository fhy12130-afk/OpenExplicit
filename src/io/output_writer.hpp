#pragma once

#include "database_writer.hpp"
#include "binout_writer.hpp"
#include "d3plot_writer.hpp"
#include "lsdyna_ascii_writer.hpp"
#include "runtime_control.hpp"
#include "common/dynain_io.hpp"
#include "common/structural_checkpoint.hpp"
#include "vtu_writer.hpp"
#include <cstdint>
#include <optional>
#include <type_traits>

namespace fhy {

struct OutputOptions {
    std::string pvd, db_dir;
    double plot_dt=0, db_dt=0;
    int plot_every=0, sample_every=-1; // -1 leaves deck intervals in control

    std::string d3plot, binout, lsdyna_ascii_dir, ipc_jsonl, control_file;
    std::string restart_dir, deck_path, checkpoint, dynain, vtu;
    bool d3plot_dp=false;
    std::uint64_t d3plot_max_bytes=1024ULL*1024*1024;

    bool databases() const {
        return !db_dir.empty() || !binout.empty() || !lsdyna_ascii_dir.empty();
    }

    OutputSchedule schedule(double deck_dt, const DatabaseConfig& db, int fallback) const {
        OutputSchedule result;
        if (!pvd.empty() || !d3plot.empty()) {
            result.enabled|=OutputSchedule::plot;
            const double dt=plot_dt>0 ? plot_dt : plot_every ? 0 : deck_dt;
            result.interval[8]=dt;
            if (!dt) result.every[8]=plot_every ? plot_every : fallback;
        }
        if (databases()) {
            result.enabled|=OutputSchedule::databases;
            for (int i=0; i<8; ++i) {
                const double dt=db_dt>0 ? db_dt : sample_every>=0 ? 0 : db.dt[i];
                result.interval[i]=dt;
                if (!dt) result.every[i]=sample_every>=0 ? sample_every : fallback;
            }
        }
        if (!ipc_jsonl.empty()) {
            result.enabled|=OutputSchedule::progress;
            result.progress_every=sample_every>0 ? sample_every : fallback;
        }
        return result;
    }
};

// Shared by the structural and component-major (bar) front ends. An
// on-demand plot at an existing time must not duplicate the scheduled frame.
template<class T>
class OutputFiles {
    using S=OutputSchedule;
    const StructuralModel<T>& m;
    OutputOptions options;
    std::optional<DatabaseWriter<T>> csv;
    std::optional<BinoutWriter<T>> binary;
    std::optional<LsdynaAsciiWriter<T>> ascii;
    std::optional<D3plotWriter<T>> plot;
    std::optional<PvdWriter> series;
    std::optional<database_detail::Samples<T>> metrics;
    RuntimeControl runtime;
    double last_plot=-1;

public:
    template<class Sink>
    OutputFiles(const StructuralModel<T>& model,const OutputOptions& o,Sink& sink)
        : m(model), options(o), runtime(o.ipc_jsonl,o.control_file,m.cfg,
          std::size_t(m.solid.element_count())+m.beams.size()+m.shells.size()+m.discrete.size()) {
        sink.schedule=o.schedule(m.plot_dt,m.database,m.cfg.sample_every ? m.cfg.sample_every : 100);
        if (!o.control_file.empty()) sink.control=&runtime;
        if (!o.ipc_jsonl.empty()) metrics.emplace(m);
        if (!o.db_dir.empty()) csv.emplace(o.db_dir,m);
        if (!o.binout.empty()) binary.emplace(o.binout,m);
        if (!o.lsdyna_ascii_dir.empty()) ascii.emplace(o.lsdyna_ascii_dir,m);
        if (!o.pvd.empty()) series.emplace(o.pvd);
        if (!o.d3plot.empty()) {
            sink.plot_energy=true;
            plot.emplace(o.d3plot,m,o.d3plot_dp,o.d3plot_max_bytes);
        }
    }

    bool wants_snapshot(unsigned mask) const {
        return (mask & (S::databases|S::progress|S::sense)) || ((mask&S::plot) && plot);
    }

    template<class Snapshot,class Save>
    void append(const Snapshot& raw,const StructuralState<T>* state,const std::vector<SectionForce>& sections,
                unsigned mask,Save save) {
        const auto& cmd=runtime.current();
        const bool frame=(mask&S::plot) || cmd=="sw2";
        if (frame && last_plot!=raw.step.step) {
            if (series) {
                if constexpr (std::is_same_v<Snapshot,Checkpoint<T>>) series->append(m.solid,m.cfg,raw);
                else series->append(m,raw);
            }
            if (plot) plot->write(*state);
            last_plot=raw.step.step;
        }
        if (mask&S::databases) {
            const auto tables=mask&S::databases;
            if (csv) csv->append(*state,sections,tables);
            if (binary) binary->append(*state,sections,tables);
            if (ascii) ascii->append(*state,sections,tables);
        }
        if (cmd=="sw1") save(options.checkpoint.empty() ? "openexplicit_sw1.bin" : options.checkpoint);
        if (cmd=="sw2" && (!options.vtu.empty() || (!plot && !series))) {
            const auto path=options.vtu.empty() ? "openexplicit_sw2.vtu" : options.vtu;
            if constexpr (std::is_same_v<Snapshot,Checkpoint<T>>) write_vtu(path,m.solid,m.cfg,raw);
            else write_vtu(path,m,raw);
        }
        if (cmd=="sw3") {
            if (!options.deck_path.empty())
                write_structural_restart_package(options.restart_dir.empty() ? "openexplicit_sw3" : options.restart_dir,
                                                 options.deck_path,m,*state);
            if (options.deck_path.empty() || !options.dynain.empty())
                write_structural_dynain(options.dynain.empty() ? "openexplicit_sw3.dynain" : options.dynain,m,*state);
        }
        if (metrics && (mask&(S::progress|S::sense))) {
            const auto en=metrics->energy(*state);
            const auto& live=state->solid_alive;
            runtime.status(raw.step,en.all.ke,en.all.ie,en.total,
                           std::size_t(std::count(live.begin(),live.end(),0)));
        }
    }

    void close() {
        if (plot) plot->close();
        if (binary) binary->close();
        if (csv) csv->close();
        if (ascii) ascii->close();
        runtime.close();
    }
};

template<class T>
class StructuralWriter final : public StructuralOutput<T> {
    OutputFiles<T> files;
public:
    StructuralWriter(StructuralModel<T>& model,const OutputOptions& options) : files(model,options,*this) {
        model.database.enabled=options.databases() || !options.d3plot.empty() || !options.ipc_jsonl.empty();
    }
    bool needs_full_state() const override { return false; }
    void append(const StructuralState<T>& s,const std::vector<SectionForce>& sections,unsigned mask) override {
        files.append(s,&s,sections,mask,[&](const std::string& path){ save_structural_checkpoint(path,s); });
    }
    void close() { files.close(); }
};

// Adapt the benchmark solver's component-major arrays only when a database
// or a final dynain is requested. Plot frames use the SoA fields directly.
template<class T>
StructuralState<T> bar_snapshot(const Mesh<T>& mesh,const Checkpoint<T>& c,double work) {
    StructuralState<T> s;
    s.step=c.step;
    const auto nn=mesh.X0.size(), ne=c.ie.size();
    s.solid_u.resize(nn);
    s.solid_v.resize(nn);
    s.dynamics.nodes.resize(nn);
    const auto gathered=c.f.empty() ? c.convert_resistance(mesh) : std::vector<T>{};
    const auto& f=c.f.empty() ? gathered : c.f;
    for (std::size_t n=0; n<nn; ++n) {
        s.solid_u[n]={c.u[n],c.u[n+nn],c.u[n+2*nn]};
        s.solid_v[n]={c.v[n],c.v[n+nn],c.v[n+2*nn]};
        s.dynamics.nodes[n].reaction={f[n],f[n+nn],f[n+2*nn]};
    }
    s.dynamics.nodes.front().work=work;
    s.solid_alive=c.alive;
    if (s.solid_alive.empty()) s.solid_alive.assign(ne,1);
    s.solid_scale.assign(ne,1);
    s.solid_state.resize(ne);
    for (std::size_t e=0; e<ne; ++e) {
        auto& h=s.solid_state[e];
        h.ie=c.ie[e];
        h.hg=c.hg[e];
        for (int j=0; j<6; ++j) {
            h.stress[j]=c.stress[j*ne+e];
            if (!c.back.empty()) h.back[j]=c.back[j*ne+e];
        }
        for (int j=0; j<4; ++j) {
            const auto i=3*j*ne+e;
            h.Q[j]={c.Q[i],c.Q[i+ne],c.Q[i+2*ne]};
        }
        if (!c.epsp.empty()) h.epsp=c.epsp[e];
        if (!c.cscm.empty()) h.cscm=c.cscm[e];
        if (!c.kc_lam.empty())
            h.kc={c.kc_lam[e],c.kc_ev_min[e],c.kc_ev_p[e],c.kc_V0[e],
                  c.kc_visc_p[e],c.kc_V_prev[e],c.kc_eta_slope[e]};
    }
    return s;
}

template<class T>
class BarWriter final : public BarOutput<T> {
    const StructuralModel<T>& m;
    OutputFiles<T> files;
public:
    BarWriter(const StructuralModel<T>& model,const OutputOptions& options) : m(model), files(m,options,*this) {}
    bool needs_full_state() const override { return false; }
    void append(const Checkpoint<T>& s,unsigned mask,double work) override {
        std::optional<StructuralState<T>> state;
        if (files.wants_snapshot(mask)) state=bar_snapshot(m.solid,s,work);
        files.append(s,state ? &*state : nullptr,{},mask,[&](const std::string& path){ save_checkpoint(path,s); });
    }
    void close() { files.close(); }
};

} // namespace fhy
