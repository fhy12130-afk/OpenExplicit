#pragma once

#include "database_writer.hpp"
#include "vtu_writer.hpp"
#include <cstdint>
#include <optional>

namespace fhy {

struct OutputOptions {
    std::string pvd, db_dir;
    double plot_dt=0, db_dt=0;
    int plot_every=0, sample_every=-1; // -1 leaves deck intervals in control

    OutputSchedule schedule(double d3plot, const DatabaseConfig& db, int fallback) const {
        OutputSchedule result;
        if (!pvd.empty()) {
            result.enabled|=OutputSchedule::plot;
            const double dt=plot_dt>0 ? plot_dt : plot_every ? 0 : d3plot;
            result.interval[8]=dt;
            if (!dt) result.every[8]=plot_every ? plot_every : fallback;
        }
        if (!db_dir.empty()) {
            result.enabled|=OutputSchedule::databases;
            for (int i=0; i<8; ++i) {
                const double dt=db_dt>0 ? db_dt : sample_every>=0 ? 0 : db.dt[i];
                result.interval[i]=dt;
                if (!dt) result.every[i]=sample_every>=0 ? sample_every : fallback;
            }
        }
        return result;
    }
};

template<class T>
class StructuralWriter final : public StructuralOutput<T> {
    const StructuralModel<T>& m;
    std::optional<DatabaseWriter<T>> database;
    std::optional<PvdWriter> series;

public:
    StructuralWriter(StructuralModel<T>& model,const OutputOptions& options) : m(model) {
        this->schedule=options.schedule(m.plot_dt,m.database,m.cfg.sample_every ? m.cfg.sample_every : 100);
        model.database.enabled=!options.db_dir.empty();
        if (m.database.enabled) database.emplace(options.db_dir,m);
        if (!options.pvd.empty()) series.emplace(options.pvd);
    }

    bool needs_full_state() const override { return false; }
    void append(const StructuralState<T>& s,const std::vector<SectionForce>& sections,
                unsigned mask) override {
        if (mask&OutputSchedule::plot) series->append(m,s);
        if (mask&OutputSchedule::databases) database->append(s,sections,mask&OutputSchedule::databases);
    }
    void close() { if (database) database->close(); }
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
    std::optional<DatabaseWriter<T>> database;
    std::optional<PvdWriter> series;

public:
    BarWriter(const StructuralModel<T>& model,const OutputOptions& options) : m(model) {
        this->schedule=options.schedule(0,m.database,m.cfg.sample_every ? m.cfg.sample_every : 100);
        if (!options.db_dir.empty()) database.emplace(options.db_dir,m);
        if (!options.pvd.empty()) series.emplace(options.pvd);
    }

    bool needs_full_state() const override { return false; }
    void append(const Checkpoint<T>& s,unsigned mask,double work) override {
        if (mask&OutputSchedule::plot) series->append(m.solid,m.cfg,s);
        if (mask&OutputSchedule::databases)
            database->append(bar_snapshot(m.solid,s,work),{},mask&OutputSchedule::databases);
    }
    void close() { if (database) database->close(); }
};

} // namespace fhy
