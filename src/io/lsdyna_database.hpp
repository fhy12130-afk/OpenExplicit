#pragma once

#include "database_writer.hpp"
#include <cstdint>
#include <utility>

namespace fhy {
namespace database_detail {

// R12 stores most history data as columns. Build a branch only on its
// scheduled steps and expose the very same quantities to both encoders.
struct History {
    std::string name;
    std::vector<int> ids;
    std::map<std::string,std::vector<int>> tags;
    std::map<std::string,std::vector<double>> values;
    explicit History(std::string branch) : name(std::move(branch)) {}

    void add(const std::string& key,double value) { values[key].push_back(value); }
    void xyz(const std::string& prefix,const std::string& suffix,V v) {
        add(prefix+"x"+suffix,v.x); add(prefix+"y"+suffix,v.y); add(prefix+"z"+suffix,v.z);
    }
    double get(const std::string& key,std::size_t i=0) const { return values.at(key).at(i); }
    int tag(const std::string& key,std::size_t i) const { return tags.at(key).at(i); }
};

inline constexpr const char* branches[]={"glstat","matsum","spcforc","rcforc","rbdout",
                                         "nodout","secforc","elout"};
inline constexpr const char* components[]={"sig_xx","sig_yy","sig_zz","sig_xy","sig_yz","sig_zx"};
inline constexpr const char* resultants[]={"axial","shear_s","shear_t","torsion","moment_s","moment_t"};

struct VelocityHistory {
    double time=0;
    V velocity{},omega{},angle{};
    bool initialized=false;
    // Rigid and rotational accelerations use successive output times.
    // At the initial observation there is no interval to differentiate.
    std::pair<V,V> update(double t,V v,V w) {
        const double dt=t-time;
        const double inv=initialized && dt>0 ? 1./dt : 0.;
        const auto result=std::make_pair((v-velocity)*inv,(w-omega)*inv);
        if (initialized) angle=angle+(omega+w)*(.5*dt);
        velocity=v; omega=w; time=t; initialized=true;
        return result;
    }
};

template<class T>
class Histories : protected Samples<T> {
protected:
    using Samples<T>::m;
private:
    using StateType=StructuralState<T>;
    std::vector<VelocityHistory> previous_node,previous_body;
    std::vector<std::pair<int,int>> constrained; // external NID, assembled node

    History global(const StateType& s,const Energy& e) {
        History h("glstat");
        const auto& p=e.all;
        h.add("time_step",s.step.dt);
        h.add("kinetic_energy",p.ke);
        h.add("internal_energy",p.ie);
        h.add("hourglass_energy",p.hg);
        h.add("spring_and_damper_energy",e.spring);
        h.add("sliding_interface_energy",e.slide);
        // Damping impulses are included in the solver's external work.
        h.add("system_damping_energy",0);
        h.add("external_work",e.work);
        // Eroded mass remains in the nodal equations of motion.
        h.add("eroded_kinetic_energy",0);
        h.add("eroded_internal_energy",p.eroded_ie);
        h.add("eroded_hourglass_energy",p.eroded_hg);
        h.add("total_energy",e.total);
        const double ratio=this->energy_ratio(e);
        h.add("energy_ratio",ratio);
        h.add("energy_ratio_wo_eroded",e.total ? ratio*(e.total-p.eroded_ie-p.eroded_hg)/e.total : ratio);
        h.add("added_mass",e.added);
        h.xyz("global_","_velocity",p.velocity());
        return h;
    }

    static History materials(const Energy& e) {
        History h("matsum");
        for (const auto& item : e.parts) {
            const auto& p=item.second;
            h.ids.push_back(item.first);
            h.add("internal_energy",p.ie); h.add("kinetic_energy",p.ke);
            h.add("total_kinetic_energy",p.ke); h.add("hourglass_energy",p.hg);
            h.xyz("","_momentum",p.momentum);
            h.xyz("","_rbvelocity",p.velocity());
            h.add("eroded_internal_energy",p.eroded_ie);
            h.add("eroded_hourglass_energy",p.eroded_hg);
            h.add("eroded_kinetic_energy",0);
        }
        return h;
    }

    History supports(const StateType& s) const {
        History h("spcforc");
        const int ns=m.solid.node_count();
        V total{},moment{};
        for (const auto& entry : constrained) {
            const int n=entry.second;
            const auto& db=s.dynamics.nodes.at(n);
            const auto mask=this->locks.at(0).at(n);
            const auto f=db.reaction, r=db.moment;
            const V df{mask&1 ? f.x : 0.,mask&2 ? f.y : 0.,mask&4 ? f.z : 0.};
            const V dm{mask&8 ? r.x : 0.,mask&16 ? r.y : 0.,mask&32 ? r.z : 0.};
            const bool solid=n<ns;
            const int i=solid ? n : n-ns;
            h.ids.push_back(entry.first);
            V x=solid ? V{m.solid.X0[i],m.solid.Y0[i],m.solid.Z0[i]} : fp64(m.beam_x[i]);
            x=x+fp64(solid ? s.solid_u[i] : s.beam_u[i]);
            x.y+=m.solid.origin_y;
            h.xyz("","_force",df); h.xyz("","_moment",dm);
            h.xyz("misc/","_moment0",x);
            total=total+df;
            moment=moment+dm+cross(x,df);
        }
        h.xyz("","_resultant",total);
        h.xyz("","_moment_resultant",moment);
        return h;
    }

    History contact(const StateType& s) const {
        History h("rcforc");
        const auto pair=[&](int cid,V force) {
            for (int side=0;side<2;++side) {
                h.ids.push_back(cid);
                h.tags["side"].push_back(side);
                h.xyz("","_force",side ? force*(-1.) : force);
            }
        };
        for (std::size_t i=0;i<m.contacts.size();++i)
            pair(m.contacts[i].id ? m.contacts[i].id : int(i)+1,s.contact_resultants.at(i));
        if (m.contact)
            pair(m.plate_contact_id ? m.plate_contact_id : int(m.contacts.size())+1,
                 fp64(s.contact.plate.force)*(m.plate_is_slave ? 1. : -1.));
        return h;
    }

    History rigid(const StateType& s) {
        using structural_detail::rigid_detail::rotate;
        History h("rbdout");
        const auto add=[&](int pid,V center,V u,V angle,V v,V omega,const double* q) {
            auto a=previous_body.at(h.ids.size()).update(s.step.time,v,omega);
            if (h.ids.size()<s.dynamics.previous.size()) {
                const auto& prev=s.dynamics.previous[h.ids.size()];
                a.first=prev.acceleration({},v);
                if (prev.dt>0) a.second=(omega-prev.omega)*(1./prev.dt);
            }
            h.ids.push_back(pid);
            center.y+=m.solid.origin_y;
            h.xyz("global_","",center+u);
            const auto both=[&](const std::string& label,V vec) {
                h.xyz("global_"+label,"",vec);
                h.xyz("local_"+label,"",rotate(q,vec,true));
            };
            both("d",u); both("rd",angle); both("v",v); both("rv",omega);
            both("a",a.first); both("ra",a.second);
            const V axes[]={{1,0,0},{0,1,0},{0,0,1}};
            for (int j=0;j<3;++j) {
                const auto dir=rotate(q,axes[j]);
                const auto prefix="dircos_"+std::to_string(j+1);
                h.add(prefix+"1",dir.x); h.add(prefix+"2",dir.y); h.add(prefix+"3",dir.z);
            }
        };
        for (std::size_t i=0;i<m.rigid_bodies.size();++i) {
            const auto& b=s.rigid_bodies.at(i);
            const auto& body=m.rigid_bodies[i];
            V center{};
            if (i<s.rigid_centers.size()) center=s.rigid_centers[i];
            else {
                double mass=0;
                for (const auto& pt : body.points) { center=center+pt.x*pt.mass; mass+=pt.mass; }
                if (mass>0) center=center*(1./mass);
            }
            add(body.pid,center,b.u_cm,b.angle,b.v_cm,b.omega,b.q);
        }
        if (m.contact && m.contact_body<0) {
            const auto& p=s.contact.plate;
            const double q[]={std::cos(.5*p.theta_z),0,0,std::sin(.5*p.theta_z)};
            add(m.plate_mesh.pid,fp64(m.plate.center),{0,p.uy,0},{0,0,p.theta_z},
                {0,p.vy,0},{0,0,p.omega_z},q);
        }
        return h;
    }

    History nodes(const StateType& s) {
        History h("nodout");
        for (const auto& p : this->probes) {
            const auto i=p.index;
            V x{},angle{},w{};
            PointMotion motion{};
            if (p.domain==-1) {
                x={m.solid.X0[i],m.solid.Y0[i],m.solid.Z0[i]};
                motion={fp64(s.solid_u[i]),fp64(s.solid_v[i])};
            } else if (p.domain==-2) {
                x=fp64(m.beam_x[i]);
                motion={fp64(s.beam_u[i]),fp64(s.beam_v[i])};
                w=fp64(s.beam_omega[i]);
            } else if (p.domain==-3) {
                x=m.plate_mesh.points[i];
                motion=plate_point_motion(m,s,x);
                w.z=s.contact.plate.omega_z; angle.z=s.contact.plate.theta_z;
            } else {
                x=m.rigid_bodies[p.domain].points[i].x;
                motion=rigid_point_motion(m,s,p.domain,x);
                const auto& b=s.rigid_bodies[p.domain];
                w=b.omega; angle=b.angle;
            }
            auto& prev=previous_node.at(h.ids.size());
            auto a=prev.update(s.step.time,motion.v,w);
            if (p.domain==-2) angle=prev.angle;
            if (p.domain==-1 || p.domain==-2) {
                const auto n=i+(p.domain==-2 ? m.solid.node_count() : 0);
                if (m.database.enabled && n<s.dynamics.nodes.size()) a.first=s.dynamics.nodes[n].acceleration;
            } else {
                const auto b=p.domain==-3 ? m.rigid_bodies.size() : std::size_t(p.domain);
                if (b<s.dynamics.previous.size() && (p.domain==-3 || b<s.rigid_centers.size())) {
                    const auto center=p.domain==-3 ? fp64(m.plate.center) : s.rigid_centers[b];
                    const auto& prior=s.dynamics.previous[b];
                    a.first=prior.acceleration(x-center,motion.v);
                    if (prior.dt>0) a.second=(w-prior.omega)*(1./prior.dt);
                }
            }
            x.y+=m.solid.origin_y;
            h.ids.push_back(p.nid);
            h.xyz("","_displacement",motion.u); h.xyz("","_velocity",motion.v);
            h.xyz("","_acceleration",a.first); h.xyz("","_coordinate",x+motion.u);
            h.xyz("r","_displacement",angle); h.xyz("r","_velocity",w); h.xyz("r","_acceleration",a.second);
        }
        return h;
    }

    History cuts(const std::vector<SectionForce>& sections) const {
        if (sections.size()!=m.section_y.size()+m.section_planes.size())
            throw std::invalid_argument("Missing SECFORC sample");
        History h("secforc");
        for (std::size_t i=0;i<sections.size();++i) {
            const auto& c=sections[i];
            const int secid=id(m.database.section_ids,i);
            h.ids.push_back(secid ? secid : int(i)+1);
            h.xyz("","_force",c.force); h.add("total_force",norm(c.force));
            h.xyz("","_moment",c.moment); h.add("total_moment",norm(c.moment));
            auto center=c.centroid;
            center.y+=m.solid.origin_y;
            h.xyz("","_centroid",center);
            // This material section has no geometric clipping/area calculation.
            h.add("area",0);
        }
        return h;
    }

    static void stress(History& h,const T* tensor,double eps,bool alive) {
        h.tags["state"].push_back(!alive ? 3 : eps>0 ? 2 : 1);
        for (int j=0;j<6;++j) h.add(components[j],tensor[j]);
    }

    History solid_elements(const StateType& s) const {
        History h("elout/solid");
        for (auto i : this->solids) {
            const auto& state=s.solid_state[i];
            const auto& c=m.material(int(i));
            const double eps=c.material==MaterialModel::KCConcrete ? kc_delta(c.kc,state.kc.lam) :
                c.material==MaterialModel::CSCM ? state.cscm.damage : solid_scalar(m,s,int(i));
            h.ids.push_back(id(m.solid_ids,i));
            h.tags["mtype"].push_back(m.solid_part_id.empty() ? 1 : m.solid_part_id[i]);
            stress(h,state.stress,eps,s.solid_alive[i]!=0);
            h.add("yield",eps);
            const auto* a=state.stress;
            const auto sq=[&](double x) { return x*x; };
            h.add("effsg",std::sqrt(.5*(sq(a[0]-a[1])+sq(a[1]-a[2])+sq(a[2]-a[0]))+
                                   3*(sq(a[3])+sq(a[4])+sq(a[5]))));
        }
        return h;
    }

    History beam_elements(const StateType& s) const {
        History h("elout/beam");
        for (auto i : this->beams) {
            const auto& mat=m.beams[i].mat;
            h.ids.push_back(id(m.beam_ids,i));
            const int pid=m.beam_part_id.empty() ? 2 : m.beam_part_id[i];
            h.tags["mat"].push_back(pid);
            h.tags["mtype"].push_back(pid);
            h.tags["nip"].push_back(mat.fiber_count());
            const auto values=this->beam_resultants(s,i);
            for (int j=0;j<6;++j) h.add(resultants[j],values[j]);
            for (int j=0;j<mat.fiber_count();++j) {
                const auto& p=s.beam_state[i].point(j);
                h.add("sigma_11",p.stress.x); h.add("sigma_12",p.stress.y);
                h.add("sigma_31",p.stress.z); h.add("plastic_eps",p.epsp);
            }
        }
        return h;
    }

    History shell_elements(const StateType& s) const {
        History h("elout/shell");
        for (auto i : this->shells) {
            const auto& el=m.shells[i];
            h.ids.push_back(id(m.shell_ids,i));
            h.tags["mat"].push_back(m.shell_part_id.empty() ? 3 : m.shell_part_id[i]);
            h.tags["nip"].push_back(el.nip);
            h.tags["iop"].push_back(2);
            for (int j=0;j<el.nip;++j) {
                const auto p=shell_point(m,s,int(i),j);
                stress(h,p.stress,p.epsp,s.shell_alive[i]!=0);
                h.add("plastic_strain",p.epsp);
            }
        }
        return h;
    }

protected:
    explicit Histories(const StructuralModel<T>& model) : Samples<T>(model) {
        const int ns=m.solid.node_count();
        for (const auto& entry : this->locks.at(0)) {
            const int n=entry.first;
            const int nid=n<ns ? id(m.solid_node_ids,n) : id(m.beam_node_ids,n-ns,ns+1);
            constrained.emplace_back(nid,n);
        }
        std::sort(constrained.begin(),constrained.end());
        previous_node.resize(this->probes.size());
        previous_body.resize(m.rigid_bodies.size()+1);
    }

    template<class Emit>
    void sample(const StateType& s,const std::vector<SectionForce>& sections,unsigned mask,Emit emit) {
        using D=OutputSchedule;
        if (mask&(D::glstat|D::matsum)) {
            const auto en=this->energy(s);
            if (mask&D::glstat) emit(0,global(s,en));
            if (mask&D::matsum) emit(1,materials(en));
        }
        if (mask&D::spcforc) emit(2,supports(s));
        if (mask&D::rcforc) emit(3,contact(s));
        if (mask&D::rbdout) emit(4,rigid(s));
        if (mask&D::nodout) emit(5,nodes(s));
        if (mask&D::secforc) emit(6,cuts(sections));
        if (mask&D::elout) {
            emit(7,solid_elements(s));
            emit(7,beam_elements(s));
            emit(7,shell_elements(s));
        }
    }
};

} // namespace database_detail
} // namespace fhy
