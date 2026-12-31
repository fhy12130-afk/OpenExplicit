#pragma once

#include "common/contact_setup.hpp"
#include "cpu/structural_cpu.hpp"
#include "io/k_reader.hpp"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace m19_audit {
#ifdef FHY_V1_MATRIX_DIR
using namespace fhy;
namespace fs = std::filesystem;

inline void check(bool ok, const char* why) {
    if (!ok) throw std::runtime_error(std::string("M19 Case 09: ")+why);
}

struct Reading {
    double time=0, force=0, gap=0, k=0, damage=0, velocity=0;
    int pairs=0, capped=0;
};

struct History final : StructuralOutput<double> {
    const StructuralModel<double>& model;
    contact3d::Workspace<double> contact;
    std::vector<double> mass;
    std::vector<int> top;
    int mid=-1;
    double hammer_mass=0, hammer_base=1, impulse=0, momentum=0, worst_error=0;
    double db_impulse=0, db_peak=0, db_min_u=0, min_u=0, v0=0;
    int db_count=0;
    Reading last, db_last, peak, deepest;
    std::ofstream csv;

    History(const StructuralModel<double>& m, const fs::path& dir, const std::string& label)
        : model(m), mass(m.solid.X0.size()) {
        // Keep every original 20 us database boundary. The additional progress
        // callback observes all accepted cycles without changing the CFL grid.
        schedule.enabled=OutputSchedule::databases|OutputSchedule::progress;
        schedule.progress_every=1;
        for (int i=0; i<8; ++i) schedule.interval[i]=m.database.dt[i];
        check(m.rigid_bodies.size()==1 && m.contacts.size()==1 && m.cbis &&
              m.beams.size()==96 && m.dt2ms==0 && m.cfg.damping==0 &&
              m.rigid_bodies.front().locks==(FixX|FixY|FixRX|FixRY|FixRZ),
              "expected one hammer free only in Z with no mass scaling or drag");
        for (const auto& p:m.rigid_bodies.front().points) {
            hammer_mass+=p.mass;
            hammer_base=std::min(hammer_base,p.x.z);
        }
        check(std::abs(hammer_mass-50)<1.e-5, "hammer mass");
        const auto& mesh=m.solid;
        for (int i=0; i<mesh.node_count(); ++i) {
            if (std::abs(mesh.X0[i]-.6)<1.e-9 && std::abs(mesh.Y0[i]+mesh.origin_y+.02)<1.e-9 &&
                std::abs(mesh.Z0[i])<1.e-9) mid=i;
            if (std::abs(mesh.Z0[i]-.18)<1.e-9 && std::abs(mesh.X0[i]-.6)<.050001)
                top.push_back(i);
        }
        check(top.size()==12 && mid>=0 &&
              m.solid_node_ids.at(mid)==(mesh.element_count()==288 ? 246 : 442),
              "midspan probe or contact footprint");
        for (int e=0; e<mesh.element_count(); ++e) {
            const double corner=reference_solid_mass(m,e)/8;
            for (int j=0; j<8; ++j) mass.at(mesh.nodes[j*mesh.element_count()+e])+=corner;
        }
        contact.build(m);
        if (!dir.empty()) {
            csv.open(dir/(label+".csv"));
            check(bool(csv),"cannot create audit history");
            csv << std::setprecision(17)
                << "cycle,time_s,db_sample,mid_uz_m,hammer_vz_ms,hammer_bottom_m,beam_top_m,"
                   "gap_m,hammer_Fz_N,impulse_Ns,delta_p_Ns,spring_pairs,capped_pairs,"
                   "sum_penalty_N_m,max_tensile_damage\n";
        }
    }

    // Independently reconstruct the normal spring coefficients from the
    // accepted contact pairs. Include both directional passes, with their
    // half weights. This is not the dynamic force divided by the Z gap.
    void stiffness(const StructuralState<double>& s, Reading& r) const {
        const auto& c=model.contacts.front();
        const double dt=model.cfg.tssfac*s.step.stable_dt;
        auto x=[&](int i) {
            const auto& n=contact.nodes[i];
            return n.ref+(n.body>=0 ? s.rigid_bodies.front().u_cm : s.solid_u[n.point.node]);
        };
        auto inv=[&](int i) {
            const auto& n=contact.nodes[i];
            return 1./(n.body>=0 ? n.tributary : mass[n.point.node]);
        };
        for (std::size_t j=0; j<s.contact_springs.size(); ++j) {
            const auto& spring=s.contact_springs[j];
            if (spring.face<0) continue;
            const auto& q=contact.queries.at(j);
            const auto& f=contact.faces.at(spring.face);
            Vec<double> p[4]{};
            for (int i=0; i<4; ++i) p[i]=x(f.node[i]);
            const auto proj=contact3d::project(p,4,x(q.node));
            check(proj.valid && f.count==4 && spring.side==1, "unexpected contact geometry");
            double inverse_mass=inv(q.node);
            for (int i=0; i<4; ++i) inverse_mass+=proj.w[i]*proj.w[i]*inv(f.node[i]);
            const double stable=1./(inverse_mass*dt*dt);
            double raw=c.soft==1 ? c.sofscl*stable : .1*f.stiffness/f.count;
            if (c.soft<0) raw*=2*std::sqrt(q.bulk*f.bulk)/(q.bulk+f.bulk);
            r.k+=std::min(q.scale*raw,.45*stable);
            ++r.pairs;
            if (q.scale*raw>.45*stable) ++r.capped;
        }
    }

    void append(const StructuralState<double>& s, const std::vector<SectionForce>&, unsigned mask) override {
        const auto& h=s.rigid_bodies.front();
        Reading r;
        r.time=s.step.time;
        r.velocity=h.v_cm.z;
        r.force=-s.contact_resultants.at(0).z; // rcforc on concrete, opposite on hammer
        const double u=s.solid_u[mid].z, bottom=hammer_base+h.u_cm.z;
        double surface=-1;
        for (int i:top) surface=std::max(surface,model.solid.Z0[i]+s.solid_u[i].z);
        r.gap=bottom-surface;
        if (s.step.step==0) {
            v0=r.velocity;
            check(std::abs(v0+6)<1.e-12 && std::abs(r.gap-.0005)<1.e-12,"incident state");
        } else check(r.time>last.time, "duplicate cycle");
        for (const auto& cell:s.solid_state) r.damage=std::max(r.damage,cell.cscm.dt);
        stiffness(s,r);
        const bool db=(mask&OutputSchedule::rcforc)!=0;
        if (db) {
            ++db_count;
            db_peak=std::max(db_peak,std::abs(r.force));
            db_impulse+=.5*(r.force+db_last.force)*(r.time-db_last.time);
            db_last=r;
        }
        if (mask&OutputSchedule::nodout) db_min_u=std::min(db_min_u,u);
        impulse+=.5*(r.force+last.force)*(r.time-last.time);
        momentum=hammer_mass*(r.velocity-v0);
        check(std::isfinite(r.force) && std::isfinite(momentum) && std::isfinite(u) &&
              std::isfinite(r.k) && std::abs(h.force.z-r.force)<1.e-7, "invalid hammer force");
        worst_error=std::max(worst_error,std::abs(impulse-momentum));
        if (r.gap<deepest.gap) deepest=r;
        if (std::abs(r.force)>std::abs(peak.force)) peak=r;
        min_u=std::min(min_u,u);
        last=r;
        if (csv.is_open())
            csv << s.step.step << ',' << r.time << ',' << db << ',' << u << ',' << r.velocity
                << ',' << bottom << ',' << surface << ',' << r.gap << ',' << r.force << ','
                << impulse << ',' << momentum << ',' << r.pairs << ',' << r.capped << ','
                << r.k << ',' << r.damage << '\n';
    }
};

struct Variant {
    const char* label;
    int soft=-1, rate=1;
    double gft=1, penalty=1;
};

inline Reading simulate(StructuralModel<double> m,const fs::path& dir,Variant v) {
    check(m.cfg.material==MaterialModel::CSCM && m.solid_materials.empty() &&
          m.cfg.cscm.irate==1 && m.contacts.at(0).soft==-1, "baseline SOFT or IRATE changed");
    m.cfg.threads=4;
    m.cfg.assembly=AssemblyMode::Gather;
    auto& c=m.contacts.front();
    c.soft=v.soft;
    c.sfs*=v.penalty;
    c.sfm*=v.penalty;
    m.cfg.cscm.irate=v.rate;
    m.cfg.cscm.Gft*=v.gft;
    History h(m,dir,v.label);
    const auto result=solve_structural_cpu_stream<double>(m,nullptr,&h);
    if (h.csv.is_open()) {
        h.csv.close();
        check(bool(h.csv),"truncated audit history");
    }
    const auto& p=h.peak;
    const auto precision=std::cout.precision();
    std::cout << std::setprecision(12) << "Case09 " << v.label << " steps=" << result.state.step.step
              << " mass=" << h.hammer_mass << " Gft=" << m.cfg.cscm.Gft
              << " db_mm=" << h.db_min_u*1000 << " db_kN=" << h.db_peak/1000
              << " cycle_mm=" << h.min_u*1000 << " cycle_kN=" << p.force/1000
              << " peak_us=" << p.time*1.e6 << " peak_gap_mm=" << p.gap*1000
              << " min_gap_mm=" << h.deepest.gap*1000 << " min_gap_us=" << h.deepest.time*1.e6
              << " peak_k_GNm=" << p.k/1.e9 << " pairs=" << p.pairs << " capped=" << p.capped
              << " Dt_peak=" << p.damage << " vz_end=" << h.last.velocity
              << " J_db_Ns=" << h.db_impulse << " J_Ns=" << h.impulse << " dp_Ns=" << h.momentum
              << " max_abs_J_minus_dp_Ns=" << h.worst_error << " seconds=" << result.loop_seconds
              << '\n' << std::flush;
    std::cout.precision(precision);
    check(h.db_count==301 && std::abs(h.last.time-.006)<1.e-12 && h.last.velocity>0 && p.k>0 &&
          p.force>=h.db_peak && h.deepest.gap<0 && h.worst_error<1.e-7,
          "incomplete impact or contact impulse does not balance hammer momentum");
    if (std::string(v.label)=="baseline") {
        // Keep the M10 external tolerances. The extra test exercises the
        // cycle-level observable independently of the reference's extrema.
        check(std::abs(h.db_min_u*1000/(-9.02945)-1)<.35 &&
              std::abs(h.db_peak/653959-1)<.35 && p.time<.0005 && p.damage<.99 &&
              p.gap<0 && h.db_peak>0 && std::abs(h.impulse-h.db_impulse)<.02*h.impulse,
              "baseline trajectory");
        std::cout << "R12 momentum-inferred impulse only, nominal 50 kg: "
                  << 50*(6+1.1886) << " N s\n";
    }
    return p;
}

inline void run() {
    fs::path dir;
#ifdef _MSC_VER
    char* path=nullptr;
    std::size_t size=0;
    if (!_dupenv_s(&path,&size,"OE_M19_AUDIT_DIR") && path) dir=path;
    std::free(path);
#else
    if (const auto* path=std::getenv("OE_M19_AUDIT_DIR")) dir=path;
#endif
    if (!dir.empty()) fs::create_directories(dir);
    const fs::path decks=FHY_V1_MATRIX_DIR;
    const auto model=load_k_deck<double>((decks/"case09_rc_beam_drop_hammer.k").string());
    check(model.solid.element_count()==288,"original deck");
    const auto base=simulate(model,dir,{"baseline"});
    const auto bulk=simulate(model,dir,{"soft0",0});
    const auto mass=simulate(model,dir,{"soft1",1});
    check(base.k<bulk.k && bulk.k<mass.k && base.force<bulk.force && bulk.force<mass.force &&
          base.gap<bulk.gap && bulk.gap<mass.gap, "penalty selection did not affect the impact");
    const auto rate0=simulate(model,dir,{"rate0",-1,0});
    const auto low=simulate(model,dir,{"gft_half",-1,1,.5});
    const auto high=simulate(model,dir,{"gft_double",-1,1,2});
    check(rate0.damage>base.damage && low.damage>base.damage && high.damage<base.damage,
          "tensile damage sensitivity at force peak");
    const auto weak=simulate(model,dir,{"penalty_half",-1,1,1,.5});
    const auto strong=simulate(model,dir,{"penalty_double",-1,1,1,2});
    check(weak.gap<base.gap && base.gap<strong.gap && weak.force<base.force &&
          base.force<strong.force, "SFS and SFM sensitivity");
    const auto refined=load_k_deck<double>((decks/"case09_z8.k").string());
    check(refined.solid.element_count()==576,"refined deck");
    simulate(refined,dir,{"z8"});
}
#else
inline void run() {
    std::cout << "M19 Case 09 skipped, Python-generated M10 decks unavailable\n";
}
#endif
} // namespace m19_audit
