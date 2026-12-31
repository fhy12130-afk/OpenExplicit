#pragma once

#include "common/structural_model.hpp"
#include "multiphysics_history.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace fhy {
namespace database_detail {

using V=Vec<double>;
using structural_detail::rigid_detail::fp64;

inline double norm(V a) { return std::sqrt(dot(a,a)); }

struct Part {
    double ke=0, ie=0, hg=0, mass=0;
    double eroded_ie=0, eroded_hg=0;
    V momentum{};
    int eroded=0;

    V velocity() const { return mass>0 ? momentum*(1./mass) : V{}; }

    void lump(double amount,V v,double inertia=0,V omega={}) {
        mass+=amount;
        ke+=.5*(amount*dot(v,v)+inertia*dot(omega,omega));
        momentum=momentum+v*amount;
    }
};

inline void fields(std::ostream& out,V v) {
    out << ',' << v.x << ',' << v.y << ',' << v.z;
}

struct Csv {
    std::ofstream out;
    bool arc=false;
    void open(const std::filesystem::path& path,const char* columns,bool with_load=false) {
        arc=with_load;
        out.exceptions(std::ios::badbit|std::ios::failbit);
        out.imbue(std::locale::classic());
        out.open(path);
        out << std::setprecision(std::numeric_limits<double>::max_digits10)
            << "step,time_s," << (arc?"load_factor,":"") << columns << '\n';
    }
    std::ostream& row(const Step& s,double factor=0) {
        out << s.step << ',' << s.time << ',';
        if (arc) out << factor << ',';
        return out;
    }
};

struct Probe {
    int nid, domain; // -1 solid, -2 six-DOF, -3 plate, >=0 rigid body
    std::size_t index;
};

inline int id(const std::vector<int>& ids,std::size_t i,int base=1) {
    return ids.empty() ? base+int(i) : ids.at(i);
}

struct Energy {
    std::map<int,Part> parts;
    Part all;
    double added=0, spring=0, slide=0, work=0, total=0, arc_initial=0;
};

// IDs, selections and energy accounting are common to CSV, LSDA, ASCII
// and d3plot. Keep them independent of file format and output cadence.
template<class T>
class Samples {
protected:
    using StateType=StructuralState<T>;
    const StructuralModel<T>& m;
    std::vector<double> solid_mass, beam_mass;
    std::vector<Probe> probes;
    std::vector<std::size_t> solids, beams, shells;
    // Set 0 is the union of constrained DOFs (including single-node SPCs).
    std::map<int,std::map<int,unsigned>> locks;
    double e0=0;
    bool started=false;

    void prepare() {
        using namespace database_detail;
        const auto& a=m.solid;
        const int ns=a.node_count(), es=a.element_count();
        solid_mass.reserve(es);
        for (int e=0; e<es; ++e) solid_mass.push_back(reference_solid_mass(m,e));
        beam_mass.reserve(m.beams.size());
        for (std::size_t e=0; e<m.beams.size(); ++e) beam_mass.push_back(reference_beam_mass(m,e));

        std::unordered_map<int,Probe> nodes;
        std::vector<int> indices(ns);
        for (int i=0; i<ns; ++i) indices[i]=i;
        for (auto pair : m.shared_nodes) indices[pair.solid]=ns+pair.beam;
        auto& total=locks[0];
        for (int i=0; i<ns; ++i) {
            const int nid=id(m.solid_node_ids,i);
            nodes.emplace(nid,Probe{nid,-1,std::size_t(i)});
            const unsigned mask=m.solid_bc.empty() ? unsigned(bool(a.bc[i]&LockX))+
                2u*bool(a.bc[i]&Bottom)+4u*bool(a.bc[i]&LockZ) : m.solid_bc[i];
            if (mask) total[indices[i]]|=mask;
        }
        for (std::size_t i=0; i<m.beam_x.size(); ++i) {
            const int nid=id(m.beam_node_ids,i,ns+1);
            nodes[nid]={nid,-2,i};
            if (!m.beam_bc.empty() && m.beam_bc[i]) total[ns+int(i)]|=m.beam_bc[i];
        }
        int next_id=ns+int(m.beam_x.size());
        std::vector<int> fallback;
        const int sample[]={a.probes.bottom,a.probes.middle,a.probes.top,a.probes.left,a.probes.right};
        for (int i : sample) if (i>=0 && i<ns) fallback.push_back(id(m.solid_node_ids,i));
        if (!m.beam_x.empty()) fallback.push_back(id(m.beam_node_ids,m.beam_probe,ns+1));
        for (std::size_t i=0; i<m.rigid_bodies.size(); ++i) {
            const auto& body=m.rigid_bodies[i];
            for (std::size_t j=0; j<body.points.size(); ++j) {
                const int nid=i<m.rigid_meshes.size() && !m.rigid_meshes[i].node_ids.empty() ?
                    m.rigid_meshes[i].node_ids.at(j) : ++next_id;
                if (nid<=0) continue;
                nodes.emplace(nid,Probe{nid,int(i),j});
                if (j==0) fallback.push_back(nid);
            }
        }
        for (std::size_t i=0; i<m.plate_mesh.node_ids.size(); ++i) {
            const int nid=m.plate_mesh.node_ids[i];
            nodes.emplace(nid,Probe{nid,-3,i});
            if (i==0) fallback.push_back(nid);
        }
        const auto& db=m.database;
        if (m.implicit.arc_length() && db.nodes.empty()) {
            for (const auto& load:m.applied.nodes)
                fallback.push_back(load.node<ns?id(m.solid_node_ids,load.node):
                    id(m.beam_node_ids,load.node-ns,ns+1));
        }
        std::set<int> used;
        for (int nid : db.nodes.empty() ? fallback : db.nodes) {
            if (!nodes.count(nid))
                throw std::invalid_argument("Unknown NODOUT node "+std::to_string(nid));
            if (used.insert(nid).second) probes.push_back(nodes.at(nid));
        }
        for (const auto& group : db.spc_sets) {
            auto& entries=locks[group.first];
            const auto masks=db.spc_masks.find(group.first);
            for (std::size_t j=0; j<group.second.size(); ++j) {
                const auto it=nodes.find(group.second[j]);
                if (it==nodes.end()) continue;
                const auto p=it->second;
                if (p.domain!=-1 && p.domain!=-2) continue;
                const int n=p.domain==-1 ? indices[p.index] : ns+int(p.index);
                entries[n]|=masks==db.spc_masks.end() ? total[n] : masks->second.at(j);
            }
        }
        const auto select=[&](const std::vector<int>& requests,const std::vector<int>& ids,
                              std::size_t count,std::vector<std::size_t>& selected) {
            if (requests.empty()) return;
            std::set<int> pending(requests.begin(),requests.end());
            for (std::size_t i=0; i<count; ++i) if (pending.erase(id(ids,i))) selected.push_back(i);
            if (!pending.empty()) throw std::invalid_argument("Unknown ELOUT element "+
                                                              std::to_string(*pending.begin()));
        };
        select(db.solids,m.solid_ids,solid_mass.size(),solids);
        select(db.beams,m.beam_ids,m.beams.size(),beams);
        select(db.shells,m.shell_ids,m.shells.size(),shells);
    }

    double energy_ratio(const Energy& en) {
        if (!started) {
            e0=m.implicit.arc_length()?en.arc_initial:en.total-en.work;
            started=true;
        }
        return e0+en.work!=0 ? en.total/(e0+en.work) : (en.total==0 ? 1. : 0.);
    }

public:
    explicit Samples(const StructuralModel<T>& model) : m(model) { prepare(); }

    // Section forces on the positive end, expressed in the local frame.
    // The half-chord force couple cancels from the end moment difference.
    std::array<double,6> beam_resultants(const StateType& s,std::size_t i) const {
        auto alive=s.beam_alive.at(i);
        if (!alive) return {};
        const auto& b=m.beams.at(i);
        const auto& h=s.beam_state.at(i);
        if (b.mat.axial()) return {double(h.point(0).stress.x*b.mat.area()),0,0,0,0,0};
        BeamForces<T> out{};
        auto copy=h;
        advance_beam(b,h.frame.x*h.length,{},{},0,copy,alive,out);
        const auto f=h.frame.local(out.force[1]);
        const auto r=h.frame.local((out.moment[1]-out.moment[0])*T(.5));
        return {f.x,f.y,f.z,r.x,r.y,r.z};
    }

    Energy energy(const StateType& s) const {
        Energy en;
        en.arc_initial=s.unified.arc_initial_energy;
        auto& parts=en.parts;
        const auto& db=s.dynamics;
        auto& added=en.added;
        const auto value=[&](const auto& v,std::size_t i,double fallback=0.) {
            return v.empty() ? fallback : double(v.at(i));
        };
        const int es=m.solid.element_count();
        // Allocate inertia to contributing elements before summation. This
        // automatically apportions shared nodes and retains eroded mass.
        for (int e=0; e<es; ++e) {
            auto& p=parts[m.solid_part_id.empty() ? 1 : m.solid_part_id[e]];
            const auto& h=s.solid_state[e];
            p.ie+=h.ie; p.hg+=h.hg;
            if (!s.solid_alive[e]) { ++p.eroded; p.eroded_ie+=h.ie; p.eroded_hg+=h.hg; }
            const int count=m.solid.corners(e);
            const double scale=value(s.solid_scale,e,1.);
            added+=solid_mass[e]*(scale-1);
            const double lump=T(solid_mass[e]/count*scale);
            for (int j=0; j<count; ++j) p.lump(lump,fp64(s.solid_v[m.solid.nodes[j*es+e]]));
        }
        for (std::size_t e=0; e<m.beams.size(); ++e) {
            const auto& b=m.beams[e];
            auto& p=parts[m.beam_part_id.empty() ? 2 : m.beam_part_id[e]];
            const T lump=T(.5*beam_mass[e]*value(s.beam_scale,e,1.));
            const T spin=lump*beam_gyration2(b.mat);
            added+=beam_mass[e]*(value(s.beam_scale,e,1.)-1);
            p.lump(lump,fp64(s.beam_v[b.a]),spin,fp64(s.beam_omega[b.a]));
            p.lump(lump,fp64(s.beam_v[b.b]),spin,fp64(s.beam_omega[b.b]));
            const double ie=value(db.lines,e);
            p.ie+=ie;
            if (!s.beam_alive[e]) { ++p.eroded; p.eroded_ie+=ie; }
        }
        for (std::size_t e=0; e<m.shells.size(); ++e) {
            const auto& h=m.shells[e];
            auto& p=parts[m.shell_part_id.empty() ? 3 : m.shell_part_id[e]];
            const double mass=reference_shell_mass(m,s,e);
            const T lump=T(mass*value(s.shell_scale,e,1.)/h.count);
            const T spin=lump*shell_gyration2(h,s.shell_state[e]);
            added+=mass*(value(s.shell_scale,e,1.)-1);
            for (int j=0; j<h.count; ++j) {
                const auto n=h.node[j];
                p.lump(lump,fp64(s.beam_v[n]),spin,fp64(s.beam_omega[n]));
            }
            const double hg=value(db.hg,e), ie=value(db.shells,e)-hg;
            p.ie+=ie; p.hg+=hg;
            if (!s.shell_alive[e]) { ++p.eroded; p.eroded_ie+=ie; p.eroded_hg+=hg; }
        }
        for (const auto& point : m.point_masses)
            parts[point.pid].lump(point.mass,fp64(s.beam_v[point.node]));
        for (std::size_t i=0; i<m.rigid_bodies.size(); ++i) {
            const auto& body=m.rigid_bodies[i];
            auto& p=parts[body.pid];
            for (const auto& pt : body.points) p.lump(pt.mass,rigid_point_motion(m,s,i,pt.x).v);
            p.lump(0,{},body.rotary_inertia,s.rigid_bodies[i].omega);
        }
        if (m.contact && m.contact_body<0) {
            const auto& a=s.contact.plate;
            parts[m.plate_mesh.pid].lump(m.plate.mass,{0,a.vy,0},m.plate.Izz,{0,0,a.omega_z});
        }
        for (std::size_t e=0; e<m.discrete.size(); ++e) {
            parts.try_emplace(m.discrete_part_id.empty() ? 4 : m.discrete_part_id[e]);
            en.spring+=value(db.lines,m.beams.size()+e);
        }
        auto& all=en.all;
        for (const auto& item : parts) {
            const auto& p=item.second;
            all.ke+=p.ke; all.ie+=p.ie; all.hg+=p.hg;
            all.momentum=all.momentum+p.momentum; all.mass+=p.mass;
            all.eroded_ie+=p.eroded_ie; all.eroded_hg+=p.eroded_hg; all.eroded+=p.eroded;
        }
        en.slide=std::accumulate(db.contact.begin(),db.contact.end(),0.);
        en.work=std::accumulate(db.rigid.begin(),db.rigid.end(),0.);
        for (const auto& n : db.nodes) en.work+=n.work;
        if (!db.plate.empty()) {
            const auto end=db.plate.begin()+m.solid.node_count()+1;
            en.slide=std::accumulate(db.plate.begin(),end,en.slide);
            en.work+=*end;
        }
        en.total=all.ke+all.ie+all.hg+en.spring+en.slide;
        return en;
    }
};

} // namespace database_detail

// CSV selection uses external IDs. Every frame refers to one assembled
// solver state. The mask independently schedules the eight databases in
// DatabaseConfig::dt order. No integration takes place in this writer.
template<class T>
class DatabaseWriter : private database_detail::Samples<T> {
    using Base=database_detail::Samples<T>;
    using Base::m;
    using Base::locks;
    using Base::probes;
    using Base::solids;
    using Base::beams;
    using Base::shells;
    using V=database_detail::V;
    using Probe=database_detail::Probe;
    using StateType=StructuralState<T>;
    std::array<database_detail::Csv,8> csv;
    std::unique_ptr<database_detail::Csv> thout, poreout;

    void energy(const StateType& s,unsigned mask) {
        const auto en=Base::energy(s);
        if (mask&OutputSchedule::matsum) {
            for (const auto& item : en.parts) {
                const auto& p=item.second;
                auto& out=csv[1].row(s.step);
                out << item.first << ',' << p.ke << ',' << p.ie << ',' << p.hg;
                database_detail::fields(out,p.momentum);
                out << ',' << p.eroded << '\n';
            }
        }
        if (!(mask&OutputSchedule::glstat)) return;
        csv[0].row(s.step,s.unified.load_factor) << s.step.dt << ',' << en.all.ke << ',' << en.all.ie << ',' << en.all.hg << ','
            << en.spring << ',' << en.slide << ',' << en.work << ',' << en.total << ','
            << this->energy_ratio(en) << ',' << en.added << '\n';
        if (thout) {
            const database_detail::ThermalHistory h(m,s);
            const auto& t=h.temperature;
            thout->row(s.step) << t.low << ',' << t.high << ',' << t.mean() << ','
                               << h.energy << ',' << h.plastic_heat << '\n';
        }
        if (poreout) {
            const database_detail::PoreHistory h(m,s);
            const auto& p=h.pressure;
            auto& out=poreout->row(s.step);
            out << p.low << ',' << p.high << ',' << p.mean() << ',';
            if (h.ru.count)
                out << h.effective_ratio.low << ',' << h.ru.high << ',' << int(h.ru.high>=1.);
            else out << ",,"; // ratios require a positive initial effective stress
            out << '\n';
        }
    }

    void reactions(const StateType& s) {
        using namespace database_detail;
        const int ns=m.solid.node_count();
        for (const auto& group : locks) {
            V force{}, moment{};
            for (const auto& entry : group.second) {
                const int n=entry.first;
                const auto& db=s.dynamics.nodes.at(n);
                const int j=n<ns ? n : n-ns;
                V x=n<ns ? V{m.solid.X0[j],m.solid.Y0[j],m.solid.Z0[j]} : fp64(m.beam_x[j]);
                x=x+fp64(n<ns ? s.solid_u[j] : s.beam_u[j]);
                x.y+=m.solid.origin_y;
                const auto mask=entry.second;
                const auto f=db.reaction, r=db.moment;
                const V df{mask&1 ? f.x : 0.,mask&2 ? f.y : 0.,mask&4 ? f.z : 0.};
                const V dm{mask&8 ? r.x : 0.,mask&16 ? r.y : 0.,mask&32 ? r.z : 0.};
                force=force+df;
                moment=moment+dm+cross(x,df);
            }
            auto& out=csv[2].row(s.step,s.unified.load_factor);
            out << group.first;
            fields(out,force); fields(out,moment); out << '\n';
        }
    }

    void contacts(const StateType& s) {
        using namespace database_detail;
        const auto pair=[&](int cid,V f,double fn,double ft) {
            for (int side=0; side<2; ++side) {
                auto& out=csv[3].row(s.step);
                out << cid << (side ? ",master" : ",slave");
                fields(out,side ? f*(-1.) : f);
                out << ',' << fn << ',' << ft << '\n';
            }
        };
        for (std::size_t i=0; i<m.contacts.size(); ++i) {
            const auto f=s.contact_resultants.at(i), n=s.dynamics.normal.at(i);
            pair(m.contacts[i].id ? m.contacts[i].id : int(i)+1,f,norm(n),norm(f-n));
        }
        if (m.contact) {
            const auto& a=s.contact.plate;
            pair(m.plate_contact_id ? m.plate_contact_id : int(m.contacts.size())+1,
                 fp64(a.force)*(m.plate_is_slave ? 1. : -1.),a.normal_force,norm(fp64(a.friction_force)));
        }
    }

    void rigid(const StateType& s) {
        using namespace database_detail;
        const auto emit=[&](int pid,V u,V v,V angle,V omega,V force,V moment) {
            auto& out=csv[4].row(s.step);
            out << pid;
            fields(out,u); fields(out,v); fields(out,angle);
            fields(out,omega); fields(out,force); fields(out,moment);
            out << '\n';
        };
        for (std::size_t i=0; i<m.rigid_bodies.size(); ++i) {
            const auto& b=s.rigid_bodies[i];
            emit(m.rigid_bodies[i].pid,b.u_cm,b.v_cm,b.angle,b.omega,b.force,b.moment);
        }
        if (m.contact && m.contact_body<0) {
            const auto& a=s.contact.plate;
            emit(m.plate_mesh.pid,{0,a.uy,0},{0,a.vy,0},{0,0,a.theta_z},{0,0,a.omega_z},
                 fp64(a.force),{0,0,a.moment_z});
        }
    }

    void nodal(const StateType& s) {
        using namespace database_detail;
        for (const auto p : probes) {
            const auto j=p.index;
            PointMotion motion{};
            if (p.domain==-1) motion={fp64(s.solid_u[j]),fp64(s.solid_v[j])};
            else if (p.domain==-2) motion={fp64(s.beam_u[j]),fp64(s.beam_v[j])};
            else if (p.domain==-3) motion=plate_point_motion(m,s,m.plate_mesh.points[j]);
            else motion=rigid_point_motion(m,s,p.domain,m.rigid_bodies[p.domain].points[j].x);
            auto& out=csv[5].row(s.step,s.unified.load_factor);
            out << p.nid;
            fields(out,motion.u); fields(out,motion.v); out << '\n';
        }
    }

    void cuts(const StateType& s,const std::vector<SectionForce>& sections) {
        if (sections.size()!=m.section_y.size()+m.section_planes.size())
            throw std::invalid_argument("Missing SECFORC sample");
        for (std::size_t i=0; i<sections.size(); ++i) {
            const auto& c=sections[i];
            const int secid=database_detail::id(m.database.section_ids,i);
            auto& out=csv[6].row(s.step);
            out << (secid ? secid : int(i)+1);
            database_detail::fields(out,c.force);
            out << ',' << c.concrete_axial_force+c.rebar_axial_force
                << ',' << c.concrete_axial_force << ',' << c.rebar_axial_force << '\n';
        }
    }

    void elements(const StateType& s) {
        using namespace database_detail;
        const auto emit=[&](int eid,const char* domain,const auto& stress,double damage,double axial) {
            auto& out=csv[7].row(s.step);
            out << eid << ',' << domain;
            for (int j=0; j<6; ++j) out << ',' << stress[j];
            out << ',' << damage << ',' << axial << '\n';
        };
        for (auto i : solids) {
            const auto& h=s.solid_state[i];
            const auto& c=m.material(int(i));
            const double damage=c.material==MaterialModel::KCConcrete ? kc_delta(c.kc,h.kc.lam) :
                c.material==MaterialModel::CSCM ? h.cscm.damage : solid_scalar(m,s,int(i));
            emit(id(m.solid_ids,i),"solid",h.stress,damage,0);
        }
        for (auto i : beams) {
            const auto& mat=m.beams[i].mat;
            const auto& h=s.beam_state[i];
            double stress[6]{}, peak=0, force=0;
            for (int j=0; j<mat.fiber_count(); ++j) {
                const auto& p=h.point(j);
                peak=std::max(peak,double(p.epsp));
                if (!s.beam_alive[i]) continue;
                const double area=mat.nfiber ? mat.fibers[j].x : double(mat.area())/mat.fiber_count();
                const double w=area/mat.area();
                force+=area*p.stress.x;
                stress[0]+=w*p.stress.x;
                stress[3]+=w*p.stress.y;
                stress[5]+=w*p.stress.z;
            }
            emit(id(m.beam_ids,i),"beam",stress,peak,force);
        }
        for (auto i : shells) {
            const auto& h=m.shells[i];
            double stress[6]{}, peak=0;
            for (int j=0; j<h.nip; ++j) {
                const auto p=shell_point(m,s,int(i),j);
                peak=std::max(peak,double(p.epsp));
                if (!s.shell_alive[i]) continue;
                const double w=.5*shell_rule(m,int(i),j).w;
                for (int k=0; k<6; ++k) stress[k]+=w*p.stress[k];
            }
            emit(id(m.shell_ids,i),"shell",stress,peak,0);
        }
    }

public:
    DatabaseWriter(const std::filesystem::path& dir,const StructuralModel<T>& model) : Base(model) {
        std::filesystem::create_directories(dir);
        csv[0].open(dir/"glstat.csv","dt_s,kinetic_energy_j,internal_energy_j,hourglass_energy_j,"
            "spring_damper_energy_j,contact_sliding_energy_j,external_work_j,total_energy_j,energy_ratio,added_mass_kg",model.implicit.arc_length());
        csv[1].open(dir/"matsum.csv","part_id,kinetic_energy_j,internal_energy_j,hourglass_energy_j,"
            "px_ns,py_ns,pz_ns,eroded_count");
        csv[2].open(dir/"spcforc.csv","set_id,fx_n,fy_n,fz_n,mx_nm,my_nm,mz_nm",model.implicit.arc_length());
        csv[3].open(dir/"rcforc.csv","contact_id,side,fx_n,fy_n,fz_n,fn_n,ft_n");
        csv[4].open(dir/"rbdout.csv","rigid_pid,ux_m,uy_m,uz_m,vx_ms,vy_ms,vz_ms,rx_rad,ry_rad,rz_rad,"
            "wx_rads,wy_rads,wz_rads,fx_n,fy_n,fz_n,mx_nm,my_nm,mz_nm");
        csv[5].open(dir/"nodout.csv","nid,ux_m,uy_m,uz_m,vx_ms,vy_ms,vz_ms",model.implicit.arc_length());
        csv[6].open(dir/"secforc.csv","secid,fx_n,fy_n,fz_n,normal_force_n,concrete_axial_n,rebar_axial_n");
        csv[7].open(dir/"elout.csv","eid,domain,sxx_pa,syy_pa,szz_pa,sxy_pa,syz_pa,szx_pa,epsp_or_dmg,axial_force_n");
        if (model.multiphysics.thermal()) {
            thout=std::make_unique<database_detail::Csv>();
            thout->open(dir/"thout.csv","min_temperature_k,max_temperature_k,mean_temperature_k,"
                                          "thermal_energy_j,plastic_heat_j");
        }
        if (model.multiphysics.pore) {
            poreout=std::make_unique<database_detail::Csv>();
            poreout->open(dir/"poreout.csv","min_pore_pressure_pa,max_pore_pressure_pa,mean_pore_pressure_pa,"
                                              "min_effective_stress_ratio,max_ru,liquefaction");
        }
    }

    void append(const StateType& s,const std::vector<SectionForce>& sections,unsigned mask=OutputSchedule::databases) {
        using Schedule=OutputSchedule;
        if (mask&(Schedule::glstat|Schedule::matsum)) energy(s,mask);
        if (mask&Schedule::spcforc) reactions(s);
        if (mask&Schedule::rcforc) contacts(s);
        if (mask&Schedule::rbdout) rigid(s);
        if (mask&Schedule::nodout) nodal(s);
        if (mask&Schedule::secforc) cuts(s,sections);
        if (mask&Schedule::elout) elements(s);
    }

    void close() {
        for (auto& table : csv) if (table.out.is_open()) table.out.close();
        if (thout && thout->out.is_open()) thout->out.close();
        if (poreout && poreout->out.is_open()) poreout->out.close();
    }
};

} // namespace fhy
