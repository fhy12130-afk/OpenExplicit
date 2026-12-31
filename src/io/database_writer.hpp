#pragma once

#include "common/structural_model.hpp"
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
    double ke=0, ie=0, hg=0;
    V momentum{};
    int eroded=0;

    void lump(double mass,V v,double inertia=0,V omega={}) {
        ke+=.5*(mass*dot(v,v)+inertia*dot(omega,omega));
        momentum=momentum+v*mass;
    }
};

inline void fields(std::ostream& out,V v) {
    out << ',' << v.x << ',' << v.y << ',' << v.z;
}

struct Csv {
    std::ofstream out;
    void open(const std::filesystem::path& path,const char* columns) {
        out.exceptions(std::ios::badbit|std::ios::failbit);
        out.imbue(std::locale::classic());
        out.open(path);
        out << std::setprecision(std::numeric_limits<double>::max_digits10)
            << "step,time_s," << columns << '\n';
    }
    std::ostream& row(const Step& s) { return out << s.step << ',' << s.time << ','; }
};

struct Probe {
    int nid, domain; // -1 solid, -2 six-DOF, -3 plate, >=0 rigid body
    std::size_t index;
};

inline int id(const std::vector<int>& ids,std::size_t i,int base=1) {
    return ids.empty() ? base+int(i) : ids.at(i);
}

} // namespace database_detail

// CSV selection uses external IDs. Every frame refers to one assembled
// solver state. The mask independently schedules the eight databases in
// DatabaseConfig::dt order. No integration takes place in this writer.
template<class T>
class DatabaseWriter {
    using V=database_detail::V;
    using Probe=database_detail::Probe;
    using StateType=StructuralState<T>;
    const StructuralModel<T>& m;
    std::array<database_detail::Csv,8> csv;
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
        const auto reference=[&](int i) { return Vec<T>{a.X0[i],a.Y0[i],a.Z0[i]}; };
        solid_mass.reserve(es);
        for (int e=0; e<es; ++e) {
            Vec<T> x[8]{};
            const auto origin=reference(a.nodes[e]);
            for (int j=0; j<a.corners(e); ++j) x[j]=reference(a.nodes[j*es+e])-origin;
            const auto& cfg=m.material(e);
            const T rho=T(cfg.material==MaterialModel::KCConcrete ? cfg.kc.rho : cfg.rho);
            solid_mass.push_back(solid_geometry(a.form(e),x).volume*rho);
        }
        for (const auto& b : m.beams) {
            const auto dx=m.beam_x[b.b]-m.beam_x[b.a];
            beam_mass.push_back(fhy::beam_mass(b,root(dot(dx,dx))));
        }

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

    void energy(const StateType& s,unsigned mask) {
        using namespace database_detail;
        std::map<int,Part> parts;
        const auto& db=s.dynamics;
        double added=0;
        const int es=m.solid.element_count();
        // Allocate inertia to contributing elements before summation. This
        // automatically apportions shared nodes and retains eroded mass.
        for (int e=0; e<es; ++e) {
            auto& p=parts[m.solid_part_id.empty() ? 1 : m.solid_part_id[e]];
            const auto& h=s.solid_state[e];
            p.ie+=h.ie; p.hg+=h.hg; p.eroded+=!s.solid_alive[e];
            const int count=m.solid.corners(e);
            const double scale=s.solid_scale[e];
            added+=solid_mass[e]*(scale-1);
            const double lump=T(solid_mass[e]/count*scale);
            for (int j=0; j<count; ++j) p.lump(lump,fp64(s.solid_v[m.solid.nodes[j*es+e]]));
        }
        for (std::size_t e=0; e<m.beams.size(); ++e) {
            const auto& b=m.beams[e];
            auto& p=parts[m.beam_part_id.empty() ? 2 : m.beam_part_id[e]];
            const T lump=T(.5*beam_mass[e]*s.beam_scale[e]);
            const T spin=lump*beam_gyration2(b.mat);
            added+=beam_mass[e]*(s.beam_scale[e]-1);
            p.lump(lump,fp64(s.beam_v[b.a]),spin,fp64(s.beam_omega[b.a]));
            p.lump(lump,fp64(s.beam_v[b.b]),spin,fp64(s.beam_omega[b.b]));
            p.ie+=db.lines.at(e); p.eroded+=!s.beam_alive[e];
        }
        for (std::size_t e=0; e<m.shells.size(); ++e) {
            const auto& h=m.shells[e];
            auto& p=parts[m.shell_part_id.empty() ? 3 : m.shell_part_id[e]];
            const double mass=h.mat.rho*h.h*s.shell_state[e].area;
            const T lump=T(mass*s.shell_scale[e]/h.count);
            const T spin=lump*shell_gyration2(h,s.shell_state[e]);
            added+=mass*(s.shell_scale[e]-1);
            for (int j=0; j<h.count; ++j) {
                const auto n=h.node[j];
                p.lump(lump,fp64(s.beam_v[n]),spin,fp64(s.beam_omega[n]));
            }
            p.ie+=db.shells.at(e)-db.hg.at(e); p.hg+=db.hg[e]; p.eroded+=!s.shell_alive[e];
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
        double spring=0;
        for (std::size_t e=0; e<m.discrete.size(); ++e) {
            parts.try_emplace(m.discrete_part_id.empty() ? 4 : m.discrete_part_id[e]);
            spring+=db.lines.at(m.beams.size()+e);
        }
        Part all;
        for (const auto& item : parts) {
            const auto& p=item.second;
            all.ke+=p.ke; all.ie+=p.ie; all.hg+=p.hg;
            if (mask&OutputSchedule::matsum) {
                auto& out=csv[1].row(s.step);
                out << item.first << ',' << p.ke << ',' << p.ie << ',' << p.hg;
                fields(out,p.momentum);
                out << ',' << p.eroded << '\n';
            }
        }
        if (!(mask&OutputSchedule::glstat)) return;
        double slide=std::accumulate(db.contact.begin(),db.contact.end(),0.);
        double work=std::accumulate(db.rigid.begin(),db.rigid.end(),0.);
        for (const auto& n : db.nodes) work+=n.work;
        if (!db.plate.empty()) {
            const auto end=db.plate.begin()+m.solid.node_count()+1;
            slide=std::accumulate(db.plate.begin(),end,slide);
            work+=*end;
        }
        const double total=all.ke+all.ie+all.hg+spring+slide;
        if (!started) { e0=total-work; started=true; }
        const double ratio=e0+work!=0 ? total/(e0+work) : (total==0 ? 1. : 0.);
        csv[0].row(s.step) << s.step.dt << ',' << all.ke << ',' << all.ie << ',' << all.hg << ','
            << spring << ',' << slide << ',' << work << ',' << total << ',' << ratio << ',' << added << '\n';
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
            auto& out=csv[2].row(s.step);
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
            auto& out=csv[5].row(s.step);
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
                c.material==MaterialModel::CSCM ? h.cscm.damage : h.epsp;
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
                const auto& p=s.shell_state[i].ip[j];
                peak=std::max(peak,double(p.epsp));
                if (!s.shell_alive[i]) continue;
                const double w=.5*shell_detail::layer(h.nip,j,h.lobatto).w;
                for (int k=0; k<6; ++k) stress[k]+=w*p.stress[k];
            }
            emit(id(m.shell_ids,i),"shell",stress,peak,0);
        }
    }

public:
    DatabaseWriter(const std::filesystem::path& dir,const StructuralModel<T>& model) : m(model) {
        prepare();
        std::filesystem::create_directories(dir);
        csv[0].open(dir/"glstat.csv","dt_s,kinetic_energy_j,internal_energy_j,hourglass_energy_j,"
            "spring_damper_energy_j,contact_sliding_energy_j,external_work_j,total_energy_j,energy_ratio,added_mass_kg");
        csv[1].open(dir/"matsum.csv","part_id,kinetic_energy_j,internal_energy_j,hourglass_energy_j,"
            "px_ns,py_ns,pz_ns,eroded_count");
        csv[2].open(dir/"spcforc.csv","set_id,fx_n,fy_n,fz_n,mx_nm,my_nm,mz_nm");
        csv[3].open(dir/"rcforc.csv","contact_id,side,fx_n,fy_n,fz_n,fn_n,ft_n");
        csv[4].open(dir/"rbdout.csv","rigid_pid,ux_m,uy_m,uz_m,vx_ms,vy_ms,vz_ms,rx_rad,ry_rad,rz_rad,"
            "wx_rads,wy_rads,wz_rads,fx_n,fy_n,fz_n,mx_nm,my_nm,mz_nm");
        csv[5].open(dir/"nodout.csv","nid,ux_m,uy_m,uz_m,vx_ms,vy_ms,vz_ms");
        csv[6].open(dir/"secforc.csv","secid,fx_n,fy_n,fz_n,normal_force_n,concrete_axial_n,rebar_axial_n");
        csv[7].open(dir/"elout.csv","eid,domain,sxx_pa,syy_pa,szz_pa,sxy_pa,syz_pa,szx_pa,epsp_or_dmg,axial_force_n");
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
    }
};

} // namespace fhy
