#pragma once

#include "structural_checkpoint.hpp"
#include "multiphysics/initial_fields.hpp"
#include "dynain_io.hpp"
#include "structural_steps.hpp"
#include "rigid_setup.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <unordered_set>

namespace fhy {
namespace structural_detail {

inline std::vector<Dofs> constraints(int count, int axes, const std::vector<unsigned char>& bc,
                                     const std::vector<PrescribedMotion>& motion,
                                     std::vector<TimePoint>& data) {
    std::vector<Dofs> out(count);
    if (!bc.empty()) {
        if (bc.size()!=out.size()) throw std::invalid_argument("Incorrect boundary mask count");
        for (int i=0; i<count; ++i) {
            if (bc[i] >= (1<<axes)) throw std::invalid_argument("Invalid boundary mask");
            out[i].mask = bc[i];
        }
    }
    for (const auto& d : motion) {
        if (d.node<0 || d.node>=count || d.axis<0 || d.axis>=axes || d.displacement.empty())
            throw std::invalid_argument("Invalid prescribed motion");
        auto& f = out[d.node].curve[d.axis];
        if (f.begin!=f.end) throw std::invalid_argument("Duplicate prescribed motion");
        f = append(data,d.displacement);
        const auto bit = static_cast<unsigned char>(1<<d.axis);
        if (d.velocity) out[d.node].velocity |= bit;
        out[d.node].mask |= bit;
    }
    return out;
}

template<class T>
void import_solid(StructuralState<T>& s, const StructuralModel<T>& m) {
    Checkpoint<T> c;
    dynain_detail::read_solid_history(c,m.solid,m.cfg,m.initial_stress_solid);
    const int ne = m.solid.element_count();
    s.solid_alive = c.alive;
    for (int e=0; e<ne; ++e) {
        auto& h = s.solid_state[e];
        for (int j=0; j<6; ++j) h.stress[j] = c.stress[j*ne+e];
        h.ie = c.ie[e];
        h.kc = {c.kc_lam[e],c.kc_ev_min[e],c.kc_ev_p[e],c.kc_V0[e],
                c.kc_visc_p[e],c.kc_V_prev[e],c.kc_eta_slope[e]};
    }
}

// Immutable input data and scratch are reconstructed from the same reference
// mesh on both backends, including original CBIS hosts even after deletion.
template<class T>
struct Workspace {
    const StructuralModel<T>& model;
    StructuralResult<T> result;
    Control clock;
    std::vector<Vec<T>> x, load, corner_force;
    std::vector<BeamForces<T>> end_force;
    std::vector<int> bptr, bidx, shell_ptr, shell_idx, to_solid, to_beam;
    std::vector<ShellForces<T>> shell_force;
    std::vector<T> shell_part, point_mass;
    std::vector<T> reference_temp;
    double discrete_dt=DBL_MAX;
    std::vector<T> solid_part, beam_part, solid_phys, beam_phys, inertia;
    std::vector<double> stable,viscosity,nodal_alpha;
    std::vector<TimePoint> curves;
    std::vector<Dofs> sbc, bbc;
    Curve damping, gravity_x, gravity_y, gravity_z, uy, vy;
    std::vector<T> solid_gravity, beam_gravity;
    std::vector<StrengthEos> extensions;
    std::vector<SectionLaw> section_laws;
    std::vector<Laminate> laminates;
    std::vector<RubberConfig> rubber;
    std::vector<int> section_ids;

    void setup_history(bool restart) {
        auto& s=result.state;
        if (s.ext_history.empty()) return;
        const auto& m=model;
        const int es=m.solid.element_count(), eb=int(m.beams.size());
        auto view=s.history_view();
        auto restore=[&](const auto& table,int e,int global,int n,int width) {
            const auto it=table.find(e);
            if (it==table.end()) return false;
            if (int(it->second.size())!=n*width)
                throw std::invalid_argument("Incorrect dynain extended history size");
            for (int p=0;p<n;++p) for (int j=0;j<width;++j)
                view.point(global,width).ip(p)[j]=it->second[p*width+j];
            return true;
        };
        if (!m.beam_jc.empty() || !m.shell_jc.empty() || !m.laminates.empty() || !m.shell_rubber.empty())
            section_ids.assign(eb+m.shells.size(),-1);
        auto init_section_laws=[&](const auto& table,bool shell) {
            for (const auto& pair:table) {
                const int e=pair.first, i=shell ? eb+e : e;
                const auto& law=pair.second;
                law.validate();
                if (e<0 || e>=(shell ? int(m.shells.size()) : eb))
                    throw std::invalid_argument("Invalid section material index");
                if (section_laws.empty() || std::memcmp(&section_laws.back(),&law,sizeof(law)))
                    section_laws.push_back(law);
                section_ids[i]=int(section_laws.size())-1;
                if (restart) continue;
                const int n=shell ? m.shells[e].nip : m.beams[e].mat.fiber_count();
                if (restore(shell ? m.initial_shell_ext : m.initial_beam_ext,e,es+i,n,5)) continue;
                for (int p=0;p<n;++p) {
                    auto h=view.point(es+i,5).ip(p);
                    h[0]=shell ? s.shell_state[e].ip[p].epsp : s.beam_state[e].point(p).epsp;
                    h[2]=T(law.tr);
                    h[4]=T(-1.5);
                }
            }
        };
        init_section_laws(m.beam_jc,false);
        init_section_laws(m.shell_jc,true);
        // Keep one index per section. Nonnegative IDs address Johnson-Cook,
        // -1 means no law, -2,-4,... designate laminates, -3,-5,... rubber.
        auto init_shell=[&](const auto& table,auto& packed,int width) {
            for (const auto& pair:table) {
                const int e=pair.first;
                if (e<0 || e>=int(m.shells.size()) || section_ids[eb+e]!=-1)
                    throw std::invalid_argument("Invalid shell law binding");
                const auto& law=pair.second;
                const int n=m.shells[e].nip;
                if (packed.empty() || std::memcmp(&packed.back(),&law,sizeof(law))) packed.push_back(law);
                section_ids[eb+e]=-2*int(packed.size())-(width==9 ? 1 : 0);
                if (restart || restore(m.initial_shell_ext,e,es+eb+e,n,width)) continue;
                if (width==9) for (int k=0;k<n;++k) {
                    auto h=view.point(es+eb+e,width).ip(k);
                    h[0]=h[4]=h[8]=1;
                }
            }
        };
        init_shell(m.laminates,laminates,Laminate::slots);
        init_shell(m.shell_rubber,rubber,9);
        if (restart) return;
        for (int e=0;e<es;++e) {
            const auto& law=m.material(e);
            const int width=law.history_size(), base=strength_slots(law.material);
            if (!width) continue;
            const int nip=solid_extra_ips(m.solid.form(e)), n=std::max(1,nip);
            const bool imported=restore(m.initial_solid_ext,e,e,n,width);
            auto& cell=s.solid_state[e];
            if (imported && law.eos_model()!=EosModel::None && law.material!=MaterialModel::KCConcrete) {
                const double ratio=view.point(e,width)[base+2]/law.extended().eos.v0;
                if (!(ratio>0)) throw std::invalid_argument("Invalid imported relative volume");
                cell.kc.V0=T(cell.kc.V0/ratio);
            }
            for (int p=0;p<n;++p) {
                auto h=view.point(e,width).ip(p);
                auto& ip=nip ? s.solid_ip_state[ip_offset[e]+p] : cell;
                ip.kc.V0=cell.kc.V0;
                if (imported) continue;
                if (law.material==MaterialModel::JohnsonCook) {
                    h[0]=ip.epsp;
                    h[2]=T(law.extended().jc.tr);
                    h[4]=T(-1.5);
                }
                if (law.material==MaterialModel::GeologicCap) h[0]=T(law.extended().geo.initial_kappa());
                if (finite_solid(law.material)) h[0]=h[4]=h[8]=1;
                if (law.material>=MaterialModel::SoilFoam && law.material<=MaterialModel::GeologicCap)
                    h[law.material==MaterialModel::SoilFoam || law.material==MaterialModel::GeologicCap ? 1 : 0]=ip.epsp;
                if (law.eos_model()!=EosModel::None) {
                    h[base]=T(law.extended().eos.e0);
                    h[base+1]=T(std::min(0.,std::log(law.extended().eos.v0)));
                    h[base+2]=T(law.extended().eos.v0);
                    if (m.initial_solid_data.empty() && m.initial_solid_ip_data.empty())
                        dispatch_detail::set_pressure(ip.stress,law.extended().eos.pressure(law.rho,law.extended().eos.v0,law.extended().eos.e0));
                }
            }
        }
    }

    std::vector<Material<T>> materials;
    std::vector<int> ip_offset;
    std::vector<Vec<double>> normals;
    PressureWorkspace pressure;
    LoadWorkspace applied;
    RigidWorkspace rigid;
    CBIS<T> cbis;
    ContactData<T> contact;
    contact3d::Workspace<T> interfaces;
    std::vector<int> cut_ptr;
    std::vector<Cut> cuts;
    std::vector<Frame<T>> frames;
    std::vector<SectionForce> sections;

    Workspace(const StructuralModel<T>& m, const StructuralState<T>* initial, int capacity)
        : model(m) {
        m.cfg.validate();
        curves=m.beam_tables;
        bool extended=m.cfg.history_size()!=0;
        for (const auto& c:m.solid_materials) extended=extended || c.history_size();
        auto material=[&](const SolverConfig& c) {
            if (extended) {
                if (c.history_size()) extensions.push_back(c.extended());
                else extensions.emplace_back();
                extensions.back().updated_reference=!m.initial_solid_ext.empty();
            }
            c.validate();
            materials.emplace_back(c);
            materials.back().append_tables(c,curves);
        };
        if (m.solid_materials.empty()) material(m.cfg);
        else for (const auto& c : m.solid_materials) material(c);
        const auto& mesh = m.solid;
        if (mesh.X0.size()+m.beam_x.size()>INT_MAX || mesh.nodes.size()>INT_MAX ||
            m.beams.size()+m.discrete.size()>INT_MAX/2 || m.shells.size()>INT_MAX/4 ||
             m.section_y.size()+m.section_planes.size()>INT_MAX)
            throw std::length_error("Structural model exceeds CSR capacity");
        const int ns = mesh.node_count(), es = mesh.element_count();
        const int nb = int(m.beam_x.size()), eb = int(m.beams.size());
        const int nh=int(m.shells.size()), nd=int(m.discrete.size());
        auto optional_size = [](const auto& v, int count) {
            return v.empty() || v.size()==std::size_t(count);
        };
        if (!optional_size(m.initial_solid_data,es) || !optional_size(m.initial_solid_alive,es) ||
            !optional_size(m.initial_beam_alive,eb) || !optional_size(m.initial_shell_alive,nh) ||
            !optional_size(m.initial_shell_data,nh) || !optional_size(m.initial_discrete_plastic,nd) ||
            (!m.initial_solid_ip_data.empty() && m.initial_solid_ip_data.size()!=ip_count(mesh)) ||
            !optional_size(m.initial_beam_data,eb) || !optional_size(m.solid_part_id,es) ||
            !optional_size(m.solid_material_id,es) || !optional_size(m.solid_ids,es) ||
            !optional_size(m.beam_part_id,eb) || !optional_size(m.shell_part_id,nh) ||
            !optional_size(m.discrete_part_id,nd))
            throw std::invalid_argument("Incorrect element history or part ID count");
        for (const auto* table:{&m.part_rayleigh_alpha,&m.part_rayleigh_beta})
            for (const auto& item:*table)
                if (item.first<=0 || !std::isfinite(item.second) || item.second<0)
                    throw std::invalid_argument("Invalid part Rayleigh coefficient");
        if (!m.part_rayleigh_alpha.empty() && !m.rigid_bodies.empty())
            throw std::invalid_argument("Part mass damping on merged rigid inertia is unsupported");
        if (m.cfg.rayleigh_beta || !m.part_rayleigh_beta.empty()) {
            const auto pack=[&](int count,const std::vector<int>& ids,int fallback) {
                for (int e=0;e<count;++e) viscosity.push_back(m.beta_for(ids.empty()?fallback:ids[e]));
            };
            pack(es,m.solid_part_id,1);
            pack(eb,m.beam_part_id,2);
            pack(nh,m.shell_part_id,3);
            pack(nd,m.discrete_part_id,4);
        }
        if (es && materials.size()>1 && m.solid_material_id.empty())
            throw std::invalid_argument("Missing solid material IDs");
        for (int id : m.solid_material_id)
            if (id<0 || std::size_t(id)>=materials.size())
                throw std::invalid_argument("Invalid solid material ID");
        if ((!m.initial_stress_solid.empty() &&
             (!m.initial_solid_data.empty() || !m.initial_solid_alive.empty() || !m.initial_solid_ip_data.empty())) ||
            (!m.initial_stress_beam.empty() && (!m.initial_beam_data.empty() || !m.initial_beam_alive.empty())))
            throw std::invalid_argument("Conflicting file and in-memory initial histories");
        if (!(es || eb || nh || nd || !m.point_masses.empty() || !m.rigid_bodies.empty()) ||
            !(m.dt2ms<=0 && std::isfinite(m.dt2ms)) ||
            (m.cfg.assembly!=AssemblyMode::Gather && m.cfg.assembly!=AssemblyMode::Atomic) ||
            (m.contact_body>=0 && (!m.contact || std::size_t(m.contact_body)>=m.rigid_bodies.size())) ||
            (m.cbis && (!es || !eb)) || (m.contact && !es) ||
            (nb && (m.beam_probe<0 || m.beam_probe>=nb)) ||
            (!eb && !m.initial_stress_beam.empty()) || (!es && !m.initial_stress_solid.empty()))
            throw std::invalid_argument("Invalid structural model, probe or DT2MS");
        if (ns || !mesh.nodes.empty()) {
            mesh.validate();
            if (mesh.node_corner_ptr[0]!=0 || mesh.node_corner_ptr[ns]!=int(mesh.node_corner_idx.size()))
                throw std::invalid_argument("Invalid solid adjacency");
            std::vector<unsigned char> seen(8*es);
            for (int n=0; n<ns; ++n) {
                const int end = mesh.node_corner_ptr[n+1];
                if (end<=mesh.node_corner_ptr[n] || end>mesh.node_corner_ptr[ns])
                    throw std::invalid_argument("Invalid solid node degree");
                for (int j=mesh.node_corner_ptr[n]; j<end; ++j) {
                    const int a = mesh.node_corner_idx[j];
                    if (a<0 || a>=8*es || a/es>=mesh.corners(a%es) || mesh.nodes[a]!=n || seen[a]++)
                        throw std::invalid_argument("Invalid solid connectivity or CSR");
                }
            }
        }
        auto& s = result.state;
        if (m.contact) {
            contact = make_contact(mesh,m.plate,m.has_concrete());
            contact.init(s.contact);
        }
        if (initial) {
            check_state(*initial,m,s.contact.friction.size());
            if (initial->step.finished(m.cfg) &&
                !(m.preload && m.implicit.neig && initial->step.time==m.preload->cfg.tend)) throw std::invalid_argument("Restart target already reached");
            s = *initial;
        } else {
            resize_state(s,m);
            s.setup_hash = fingerprint(m);
            // Rigid bodies, point masses and discrete-only models have no
            // wave CFL. Discrete stiffness and damping may restrict this grid.
            s.step.stable_dt = es || eb || nh ? DBL_MAX :
                (m.cfg.tend>0 ? m.cfg.tend : 1.)/(1000*m.cfg.tssfac);
            if (!m.initial_solid_data.empty()) s.solid_state = m.initial_solid_data;
            auto restore_flags=[](auto& target,const auto& flags) {
                if (flags.empty()) return;
                for (auto flag : flags)
                    if (flag>1) throw std::invalid_argument("Invalid initial deletion flag");
                target=flags;
            };
            restore_flags(s.solid_alive,m.initial_solid_alive);
            restore_flags(s.beam_alive,m.initial_beam_alive);
            restore_flags(s.shell_alive,m.initial_shell_alive);
            if (!m.initial_beam_data.empty()) s.beam_state = m.initial_beam_data;
        }
        auto restore_inertia=[&](const auto& mass,const auto& scale,auto& dest) {
            if (mass.empty() && scale.empty()) return;
            if (mass.size()!=dest.size() || scale.size()!=dest.size())
                throw std::invalid_argument("Invalid restart inertia count");
            for (std::size_t i=0; i<mass.size(); ++i)
                if (!(mass[i]>0 && scale[i]>=1 && std::isfinite(mass[i]*scale[i])))
                    throw std::invalid_argument("Invalid restart inertia");
            if (!initial) dest=scale;
        };
        restore_inertia(m.restart_solid_mass,m.restart_solid_scale,s.solid_scale);
        restore_inertia(m.restart_beam_mass,m.restart_beam_scale,s.beam_scale);
        restore_inertia(m.restart_shell_mass,m.restart_shell_scale,s.shell_scale);
        auto check = [](const std::vector<Vec<T>>& v, int size) {
            if (!v.empty() && int(v.size())!=size)
                throw std::invalid_argument("Inconsistent nodal field size");
            for (auto a : v)
                if (!(std::isfinite(a.x) && std::isfinite(a.y) && std::isfinite(a.z)))
                    throw std::invalid_argument("Nonfinite nodal field");
        };
        check(m.beam_x,nb);
        check(m.beam_load,nb); check(m.beam_torque,nb);
        check(m.solid_v,ns); check(m.beam_v,nb); check(m.beam_omega,nb);
        if (!initial) {
            if (!m.solid_v.empty()) s.solid_v = m.solid_v;
            if (!m.beam_v.empty()) s.beam_v = m.beam_v;
            if (!m.beam_omega.empty()) s.beam_omega = m.beam_omega;
        }
        damping = append(curves,m.damping_global,true);
        gravity_x = append(curves,m.load_body_x);
        gravity_y = append(curves,m.load_body_y);
        gravity_z = append(curves,m.load_body_z);
        uy = append(curves,m.plate_uy); vy = append(curves,m.plate_vy);
        if (!initial && m.contact) {
            s.contact.plate.uy = T(uy.value(curves.data(),0));
            s.contact.plate.vy = T(vy.value(curves.data(),0,uy.initial_rate(curves.data())));
        }
        sbc = constraints(ns,3,m.solid_bc,m.solid_motion,curves);
        bbc = constraints(nb,6,m.beam_bc,m.beam_motion,curves);
        x.resize(ns);
        if (!mesh.load_x.empty() || !mesh.load_y.empty() || !mesh.load_z.empty()) load.resize(ns);
        for (int i=0; i<ns; ++i) {
            x[i] = {mesh.X0[i],mesh.Y0[i],mesh.Z0[i]};
            if (!load.empty())
                load[i] = {mesh.load_x.empty()?T(0):mesh.load_x[i],
                           mesh.load_y.empty()?T(0):mesh.load_y[i],
                           mesh.load_z.empty()?T(0):mesh.load_z[i]};
            if (m.solid_bc.empty()) {
                if (mesh.bc[i]&LockX) sbc[i].mask |= FixX;
                if (mesh.bc[i]&LockZ) sbc[i].mask |= FixZ;
                if (mesh.bc[i]&Bottom) sbc[i].mask |= FixY;
            }
        }
        check(load,ns);
        if (!m.shared_nodes.empty()) {
            to_solid.assign(nb,-1); to_beam.assign(ns,-1);
            for (const auto pair : m.shared_nodes) {
                const int i=pair.solid, j=pair.beam;
                if (i<0 || i>=ns || j<0 || j>=nb || to_solid[j]>=0 || to_beam[i]>=0 ||
                    x[i].x!=m.beam_x[j].x || x[i].y!=m.beam_x[j].y || x[i].z!=m.beam_x[j].z)
                    throw std::invalid_argument("Invalid shared node");
                to_solid[j]=i; to_beam[i]=j;
                auto& a=sbc[i];
                auto& b=bbc[j];
                for (int k=0; k<3; ++k) {
                    const auto bit=static_cast<unsigned char>(1<<k);
                    if (a.curve[k].begin!=a.curve[k].end && b.curve[k].begin==b.curve[k].end) {
                        b.curve[k]=a.curve[k];
                        b.velocity|=a.velocity&bit;
                    }
                    a.curve[k]=b.curve[k];
                }
                b.mask|=a.mask;
                a.mask=b.mask&7;
                a.velocity=b.velocity&7;
                if (!initial && m.beam_v.empty()) s.beam_v[j]=s.solid_v[i];
            }
        }
        if (m.preload) {
            for (auto& bc:sbc) bc.incremental_velocity=true;
            for (auto& bc:bbc) bc.incremental_velocity=true;
        }
        // The initial viscosity and contact dashpot must see admissible
        // rates, including the zero rates of locked degrees of freedom.
        if (!initial) {
            auto enforce = [&](std::vector<Vec<T>>& v, const std::vector<Dofs>& bc, int offset) {
                for (std::size_t i=0; i<v.size(); ++i) {
                    for (int k=0; k<3; ++k) {
                        if (!(bc[i].mask & (1<<(offset+k)))) continue;
                        const auto f = bc[i].curve[offset+k];
                        (k==0 ? v[i].x : k==1 ? v[i].y : v[i].z) = T(
                            (bc[i].velocity & (1<<(offset+k))) ? f.value(curves.data(),0)
                                                              : f.initial_rate(curves.data()));
                    }
                }
            };
            enforce(s.solid_v,sbc,0);
            enforce(s.beam_v,bbc,0);
            enforce(s.beam_omega,bbc,3);
        }
        solid_part.resize(es); beam_part.resize(eb);
        solid_phys.resize(ns); beam_phys.resize(nb); inertia.resize(nb);
        result.solid_mass.resize(ns); result.beam_mass.resize(nb);
        if (s.subcycle_stable.empty()) stable.resize(es+eb+nh);
        if (m.cfg.assembly==AssemblyMode::Gather || !m.section_y.empty() || !m.section_planes.empty() ||
            m.database.enabled) {
            if (s.subcycle_force.empty()) corner_force.resize(8*es);
            end_force.resize(eb+nd); shell_force.resize(nh);
        }
        int next_ip=0;
        if (!s.solid_ip_state.empty()) ip_offset.resize(es);
        for (int e=0; e<es; ++e) {
            const auto& mat=materials[m.solid_material_id.empty() ? 0 : m.solid_material_id[e]];
            if (!ip_offset.empty()) ip_offset[e]=next_ip;
            next_ip+=solid_extra_ips(mesh.form(e));
            Vec<T> ref[8];
            for (int j=0; j<mesh.corners(e); ++j) ref[j] = x[mesh.nodes[j*es+e]]-x[mesh.nodes[e]];
            const auto g = solid_geometry(mesh.form(e),ref);
            solid_part[e] = m.restart_solid_mass.empty() ? g.volume*mat.rho : m.restart_solid_mass[e];
            // A previously eroded cell may be inverted. It retains inertia
            // but contributes neither a deformation gradient nor a CFL bound.
            const bool inactive=!m.restart_solid_mass.empty() && !s.solid_alive[e];
            if (!((inactive || g.length>0) && solid_part[e]>0 && std::isfinite(solid_part[e]) &&
                  mat.cp>0 && std::isfinite(mat.cp)))
                throw std::invalid_argument("Invalid solid element or material");
            if (!initial && !inactive) {
                auto& v0 = s.solid_state[e].kc.V0;
                if ((m.multiphysics.pore || m.multiphysics.thermal() ||
                     mat.kc || m.material(e).history_size() || mesh.form(e)==SolidForm::Tet4_NodalPressure ||
                     !m.initial_solid_data.empty())
                    && v0<=0) v0 = g.volume;
                s.step.stable_dt = std::min(s.step.stable_dt,double(g.length)/mat.cp);
            }
        }
        bptr.resize(nb+1);
        for (int e=0; e<eb; ++e) {
            const auto& b = m.beams[e];
            if (b.a<0 || b.a>=nb || b.b<0 || b.b>=nb)
                throw std::invalid_argument("Invalid beam end");
            ++bptr[b.a+1]; ++bptr[b.b+1];
            b.mat.validate_tables(m.beam_tables.size());
            const auto ref = make_beam_state(b,m.beam_x[b.b]-m.beam_x[b.a]);
            beam_part[e] = m.restart_beam_mass.empty() ? beam_mass(b,ref.length) : m.restart_beam_mass[e];
            if (!(beam_part[e]>0 && std::isfinite(beam_part[e])))
                throw std::invalid_argument("Invalid beam mass");
            if (!initial) {
                if (m.initial_beam_data.empty()) s.beam_state[e] = ref;
                else if (!(s.beam_state[e].length>0 && std::isfinite(s.beam_state[e].length)))
                    throw std::invalid_argument("Invalid initial beam length");
                s.step.stable_dt = std::min(s.step.stable_dt,beam_dt(b.mat,ref.length,curves.data()));
            }
        }
        std::vector<Vec<double>> bounds(nd ? nb : 0);
        for (int e=0; e<nd; ++e) {
            const auto& d=m.discrete[e];
            if (d.a<0 || d.a>=nb || d.b<0 || d.b>=nb || d.a==d.b)
                throw std::invalid_argument("Invalid discrete end");
            const auto ref=make_discrete_state(d,m.beam_x[d.b]-m.beam_x[d.a]);
            if (!initial) {
                s.discrete_state[e]=ref;
                if (!m.initial_discrete_plastic.empty()) s.discrete_state[e].plastic=m.initial_discrete_plastic[e];
            }
            auto stiffness=discrete_bounds(d,m.beam_tables);
            if (!viscosity.empty()) {
                auto& dashpot=viscosity[es+eb+nh+e];
                dashpot*=stiffness.x;
                stiffness.y+=dashpot;
            }
            bounds[d.a]=bounds[d.a]+stiffness;
            bounds[d.b]=bounds[d.b]+stiffness;
            ++bptr[d.a+1]; ++bptr[d.b+1];
        }
        for (int i=0; i<nb; ++i) bptr[i+1] += bptr[i];
        bidx.resize(2*(eb+nd));
        auto cursor = bptr;
        for (int e=0; e<eb; ++e) {
            bidx[cursor[m.beams[e].a]++] = 2*e;
            bidx[cursor[m.beams[e].b]++] = 2*e+1;
        }
        for (int e=0; e<nd; ++e) {
            bidx[cursor[m.discrete[e].a]++]=2*(eb+e);
            bidx[cursor[m.discrete[e].b]++]=2*(eb+e)+1;
        }
        if (nh) {
            shell_part.resize(nh);
            shell_ptr.resize(nb+1);
            for (int e=0; e<nh; ++e) {
                const auto& h=m.shells[e];
                if (h.count!=3 && h.count!=4) throw std::invalid_argument("Invalid shell count");
                Vec<T> pos[4]{};
                for (int a=0; a<h.count; ++a) {
                    const int n=h.node[a];
                    if (n<0 || n>=nb || std::find(h.node,h.node+a,n)!=h.node+a)
                        throw std::invalid_argument("Invalid shell connectivity");
                    pos[a]=m.beam_x[n]-m.beam_x[h.node[0]];
                    ++shell_ptr[n+1];
                }
                h.mat.dynamic.validate(m.beam_tables.size());
                const auto ply=m.laminates.find(e);
                const auto elastomer=m.shell_rubber.find(e);
                if (ply!=m.laminates.end()) {
                    const auto& l=ply->second;
                    if (l.count<1 || l.count>Laminate::capacity || h.nip!=l.count ||
                        T(l.thickness)!=h.h || elastomer!=m.shell_rubber.end() || m.shell_jc.count(e))
                        throw std::invalid_argument("Inconsistent laminate section");
                    for (int k=0;k<l.count;++k) l.layers[k].mat.validate();
                }
                if (elastomer!=m.shell_rubber.end()) {
                    if (m.shell_jc.count(e)) throw std::invalid_argument("Conflicting shell materials");
                    elastomer->second.validate();
                }
                const auto ref=make_shell_state(h,pos,ply!=m.laminates.end());
                if (!initial) {
                    if (!m.initial_shell_data.empty()) s.shell_state[e]=m.initial_shell_data[e];
                    s.shell_state[e].area=m.restart_shell_mass.empty() ? ref.area :
                        m.restart_shell_mass[e]/(h.mat.rho*h.h);
                }
                shell_part[e]=m.restart_shell_mass.empty() ? h.mat.rho*h.h*ref.area : m.restart_shell_mass[e];
                if (!(shell_part[e]>0 && std::isfinite(shell_part[e])))
                    throw std::invalid_argument("Invalid shell mass");
            }
            for (int i=0; i<nb; ++i) shell_ptr[i+1]+=shell_ptr[i];
            shell_idx.resize(shell_ptr.back());
            cursor=shell_ptr;
            for (int e=0; e<nh; ++e)
                for (int a=0; a<m.shells[e].count; ++a)
                    shell_idx[cursor[m.shells[e].node[a]]++]=4*e+a;
        }
        auto selected_parts=[&](int psid) {
            std::unordered_set<int> set;
            if (psid) {
                const auto it=m.part_sets.find(psid);
                if (it==m.part_sets.end()) throw std::invalid_argument("Unknown part set");
                set.insert(it->second.begin(),it->second.end());
            }
            return set;
        };
        const auto selected=selected_parts(m.load_body_psid);
        if (m.load_body_psid) {
            solid_gravity.resize(ns);
            beam_gravity.resize(nb);
        }
        for (int i=0; i<ns; ++i) {
            for (int j=mesh.node_corner_ptr[i]; j<mesh.node_corner_ptr[i+1]; ++j) {
                const int e=mesh.node_corner_idx[j]%es;
                const T part=solid_part[e]/T(mesh.corners(e));
                solid_phys[i]+=part;
                if (m.load_body_psid && selected.count(m.solid_part_id.empty()?1:m.solid_part_id[e]))
                    solid_gravity[i]+=part;
            }
        }
        if (!m.point_masses.empty()) point_mass.resize(nb);
        for (const auto& p : m.point_masses) {
            if (p.node<0 || p.node>=nb || !(p.mass>0 && std::isfinite(p.mass)))
                throw std::invalid_argument("Invalid point mass");
            point_mass[p.node]+=p.mass;
            result.physical_mass+=p.mass;
            if (m.load_body_psid && selected.count(p.pid)) beam_gravity[p.node]+=p.mass;
        }
        for (int i=0; i<nb; ++i) {
            if (!point_mass.empty()) beam_phys[i]=point_mass[i];
            if (!to_solid.empty() && to_solid[i]>=0) {
                beam_phys[i]+=solid_phys[to_solid[i]];
                if (m.load_body_psid) beam_gravity[i]+=solid_gravity[to_solid[i]];
            }
            for (int j=bptr[i]; j<bptr[i+1]; ++j) {
                const int e=bidx[j]/2;
                if (e>=eb) continue;
                const T part=beam_part[e]*T(.5);
                beam_phys[i]+=part;
                if (m.load_body_psid && selected.count(m.beam_part_id.empty()?2:m.beam_part_id[e]))
                    beam_gravity[i]+=part;
            }
            if (nh) for (int j=shell_ptr[i]; j<shell_ptr[i+1]; ++j) {
                const int e=shell_idx[j]/4;
                const T part=shell_part[e]/T(m.shells[e].count);
                beam_phys[i]+=part;
                if (m.load_body_psid && selected.count(m.shell_part_id.empty()?3:m.shell_part_id[e]))
                    beam_gravity[i]+=part;
            }
            // Gershgorin bounds for the mass-normalized spring/dashpot
            // system include all parallel connectors incident on the node.
            if (nd && beam_phys[i]>0 && (bounds[i].x>0 || bounds[i].y>0)) {
                const double d=bounds[i].y/beam_phys[i], w2=2*bounds[i].x/beam_phys[i];
                discrete_dt=std::min(discrete_dt,2/(std::sqrt(w2+d*d)+d));
            }
        }
        // A shared translation has one effective alpha, weighted by
        // tributary mass. Angular damping instead uses rotary inertia.
        if (!m.part_rayleigh_alpha.empty()) {
            nodal_alpha.resize(std::size_t(ns)+2ULL*nb);
            std::vector<double> rotary(nb);
            for (int e=0;e<es;++e) {
                const int count=mesh.corners(e);
                const double a=m.alpha_for(m.solid_part_id.empty()?1:m.solid_part_id[e]);
                for (int j=0;j<count;++j)
                    nodal_alpha[mesh.nodes[j*es+e]]+=a*solid_part[e]/count;
            }
            for (const auto& pair:m.shared_nodes) nodal_alpha[ns+pair.beam]+=nodal_alpha[pair.solid];
            for (const auto& p:m.point_masses) nodal_alpha[ns+p.node]+=m.alpha_for(p.pid)*p.mass;
            const auto add=[&](int i,double mass,double r2,double a) {
                nodal_alpha[ns+i]+=a*mass;
                nodal_alpha[ns+nb+i]+=a*mass*r2;
                rotary[i]+=mass*r2;
            };
            for (int e=0;e<eb;++e) {
                const auto& b=m.beams[e];
                const double a=m.alpha_for(m.beam_part_id.empty()?2:m.beam_part_id[e]);
                const double half=.5*beam_part[e], r2=beam_gyration2(b.mat);
                add(b.a,half,r2,a);
                add(b.b,half,r2,a);
            }
            for (int e=0;e<nh;++e) {
                const auto& h=m.shells[e];
                const double a=m.alpha_for(m.shell_part_id.empty()?3:m.shell_part_id[e]);
                for (int j=0;j<h.count;++j)
                    add(h.node[j],double(shell_part[e])/h.count,shell_gyration2(h,s.shell_state[e]),a);
            }
            for (int i=0;i<ns;++i) if (solid_phys[i]>0) nodal_alpha[i]/=solid_phys[i];
            for (int i=0;i<nb;++i) {
                if (beam_phys[i]>0) nodal_alpha[ns+i]/=beam_phys[i];
                if (rotary[i]>0) nodal_alpha[ns+nb+i]/=rotary[i];
            }
        }
        if (!initial) {
            s.step.stable_dt = std::max(s.step.stable_dt,-m.dt2ms);
            if (!m.initial_stress_solid.empty()) import_solid(s,m);
            if (!m.initial_stress_beam.empty())
                apply_dynain_beam_state(s.beam_state,m.beams,m.beam_x,m.initial_stress_beam,m.beam_ids);
        }
        if (!initial && !m.initial_solid_ip_data.empty()) {
            s.solid_ip_state=m.initial_solid_ip_data;
        } else if (!initial && !ip_offset.empty()) {
            for (int e=0; e<es; ++e) {
                const int count=solid_extra_ips(mesh.form(e));
                for (int p=0; p<count; ++p) {
                    auto& ip=s.solid_ip_state[ip_offset[e]+p];
                    ip=s.solid_state[e];
                    ip.ie/=count;
                }
            }
        }
        setup_history(initial!=nullptr);
        initialize_scalars(m,s,reference_temp,initial!=nullptr);
        applied.setup(m.applied,mesh,m.beam_x,m.shells,shell_ptr,shell_idx,x,materials,m.solid_material_id,m.rigid_bodies,
                      curves,s.blast_pulses,initial!=nullptr);
        pressure.setup(mesh,m.solid_material_id,s.solid_state,m.cfg.assembly==AssemblyMode::Atomic);
        rigid.setup(m,s,x,solid_phys,beam_phys,solid_gravity,beam_gravity,initial!=nullptr,capacity,curves);
        for (int i=0; i<nb; ++i) {
            if (!std::isfinite(beam_phys[i])) throw std::invalid_argument("Invalid structural nodal mass");
            if (beam_phys[i]>0 || (!rigid.membership.empty() && rigid.membership[ns+i])) continue;
            if (bptr[i]==bptr[i+1]) throw std::invalid_argument("Unconnected beam node");
            if (!(bbc[i].mask&7)) throw std::invalid_argument("Unconstrained massless discrete node");
        }
        if (!initial) for (const auto pair : m.shared_nodes) s.solid_v[pair.solid]=s.beam_v[pair.beam];
        for (const auto& body : m.rigid_bodies)
            for (const auto& point : body.points) result.physical_mass+=point.mass;
        interfaces.setup(m,result,capacity,initial!=nullptr);
        auto& db=s.dynamics;
        // Keep cumulative work on a live solver handoff. Binary restarts
        // deliberately start a new diagnostics interval as before.
        if (!m.database.enabled || !initial ||
            (!m.implicit.enabled && initial->unified.phase==UnifiedState::Phase::Explicit)) db={};
        if (m.database.enabled) {
            db.nodes.resize(ns+nb);
            db.rigid.resize(m.rigid_bodies.size());
            db.previous.resize(m.rigid_bodies.size()+std::size_t(m.contact && m.contact_body<0));
            db.lines.resize(eb+nd);
            db.shells.resize(nh);
            db.hg.resize(nh);
            db.contact.resize(interfaces.nodes.size());
            db.normal.resize(m.contacts.size());
            if (m.contact) db.plate.resize(std::size_t(ns)+3);
        }
        clock.step = s.step;
        if (m.cbis) cbis = make_cbis(mesh,m.beam_x,m.beams,beam_part,m.ncoup);
        // Partition by reference position. A cut through a layer of nodes
        // includes only elements on the positive side, avoiding double counts.
        cut_ptr.push_back(0);
        auto cut=[&](SectionPlane plane) {
            const auto point=plane.point;
            const double norm=std::sqrt(dot(plane.normal,plane.normal));
            if (!(norm>0 && std::isfinite(norm) && std::isfinite(point.x) &&
                  std::isfinite(point.y) && std::isfinite(point.z)))
                throw std::invalid_argument("Invalid section plane");
            const auto normal=plane.normal*(1/norm);
            normals.push_back(normal);
            const auto parts=selected_parts(plane.psid);
            auto upper=[&](Vec<T> p) {
                return (double(p.x)-T(point.x))*normal.x+(double(p.y)-T(point.y))*normal.y+
                       (double(p.z)-T(point.z))*normal.z>0;
            };
            for (int e=0; e<es; ++e) {
                if (plane.psid && !parts.count(m.solid_part_id.empty()?1:m.solid_part_id[e])) continue;
                int mask=0;
                const int count=mesh.corners(e);
                for (int j=0; j<count; ++j)
                    if (upper(x[mesh.nodes[j*es+e]])) mask |= 1<<j;
                if (mask && mask!=(1<<count)-1) cuts.push_back({e,mask});
            }
            for (int e=0; e<eb; ++e) {
                if (plane.psid && !parts.count(m.beam_part_id.empty()?2:m.beam_part_id[e])) continue;
                const auto& b=m.beams[e];
                const int mask=upper(m.beam_x[b.a])+2*upper(m.beam_x[b.b]);
                if (mask==1 || mask==2) cuts.push_back({es+e,mask});
            }
            for (int e=0; e<nd; ++e) {
                if (plane.psid && !parts.count(m.discrete_part_id.empty()?4:m.discrete_part_id[e])) continue;
                const auto& d=m.discrete[e];
                const int mask=upper(m.beam_x[d.a])+2*upper(m.beam_x[d.b]);
                if (mask==1 || mask==2) cuts.push_back({es+eb+e,mask});
            }
            for (int e=0; e<nh; ++e) {
                if (plane.psid && !parts.count(m.shell_part_id.empty()?3:m.shell_part_id[e])) continue;
                const auto& h=m.shells[e];
                int mask=0;
                for (int a=0; a<h.count; ++a)
                    if (upper(m.beam_x[h.node[a]])) mask|=1<<a;
                if (mask && mask!=(1<<h.count)-1) cuts.push_back({es+eb+nd+e,mask});
            }
            if (cuts.size()>INT_MAX) throw std::length_error("Too many section cuts");
            cut_ptr.push_back(int(cuts.size()));
        };
        for (double y : m.section_y) cut({{0,y,0},{0,1,0}});
        for (auto plane : m.section_planes) cut(plane);
        frames.resize(capacity);
        sections.resize(capacity*normals.size());
    }

    template<class Map>
    View<T> view(Map& map) {
        const auto& m = model;
        const auto& a = m.solid;
        auto& s = result.state;
        // Patch each pointer on the host before uploading the material array.
        // Map only the active concrete table. The host map aliases
        // immutable model data, so no duplicate host tables are needed.
        const auto* points=map(curves);
        for (std::size_t i=0; i<materials.size(); ++i) {
            const auto& cfg=m.solid_materials.empty() ? m.cfg : m.solid_materials[i];
            if (materials[i].kc) materials[i].kc=map.scalar(cfg.kc);
            if (materials[i].cscm) materials[i].cscm=map.scalar(cfg.cscm);
            materials[i].points=points;
        }
        const Nodes<T> nodes{map(x),map(load),map(sbc),map(a.node_corner_ptr),map(a.node_corner_idx),
                             map(s.solid_u),map(s.solid_v),map(s.solid_force),
                             map(solid_gravity.empty()?solid_phys:solid_gravity),map(result.solid_mass)};
        const Nodes<T> beams{map(m.beam_x),map(m.beam_load),map(bbc),map(bptr),map(bidx),
                             map(s.beam_u),map(s.beam_v),map(s.beam_force),
                             map(beam_gravity.empty()?beam_phys:beam_gravity),map(result.beam_mass)};
        auto rb=rigid.view(map,s.rigid_bodies);
        auto plate=m.contact ? contact.view(s.contact,map) : ContactView<T>{};
        if (m.contact_body>=0) {
            plate.body_index=m.contact_body;
            plate.properties=rb.properties+m.contact_body;
            plate.body=rb.state+m.contact_body;
        }
        return {ClockInputs(m.cfg),{map(s.ext_history),map(s.ext_history_offset),s.layout},
                map(extensions),map(section_laws),map(section_ids),map(laminates),map(rubber),
                map(materials),map(m.solid_material_id),map(a.forms),map(ip_offset),
                map(s.solid_ip_state),pressure.view(map),applied.view(map,s.blast_pulses),rb,
                map.scalar(clock),-m.dt2ms,m.cfg.assembly==AssemblyMode::Atomic,
                a.node_count(),int(m.beam_x.size()),a.element_count(),int(m.beams.size()),m.beam_probe,
                nodes,beams,map(a.nodes),map(m.beams),points,damping,gravity_x,gravity_y,gravity_z,uy,vy,
                map(solid_part),map(beam_part),map(inertia),map(m.beam_torque),map(s.beam_omega),
                map(s.beam_moment),map(s.contact_force),map(s.solid_state),map(s.beam_state),
                map(s.solid_alive),map(s.beam_alive),map(s.solid_scale),map(s.beam_scale),
                map(s.subcycle_stable.empty()?stable:s.subcycle_stable),
                map(s.subcycle_force.empty()?corner_force:s.subcycle_force),map(end_force),cbis.view(map),plate,
                int(normals.size()),map(normals),map(cuts),map(cut_ptr),map(frames),map(sections),
                int(m.shells.size()),int(m.discrete.size()),int(m.shared_nodes.size()),
                map(m.shells),map(m.discrete),map(s.shell_state),map(s.discrete_state),map(shell_force),
                map(s.shell_alive),map(s.shell_scale),map(shell_part),map(point_mass),
                map(shell_ptr),map(shell_idx),map(m.shared_nodes),map(to_solid),map(to_beam),discrete_dt,
                interfaces.view(map,result),s.dynamics.view(map),map(s.beam_rotation),map(viscosity),map(nodal_alpha)};
    }

    void output(StructuralOutput<T>& sink, unsigned mask) {
        result.state.step=clock.step;
        std::vector<SectionForce> cut_forces;
        if ((mask&OutputSchedule::databases) && clock.slot>=0) {
            const auto begin=sections.begin()+clock.slot*normals.size();
            cut_forces.assign(begin,begin+normals.size());
        }
        sink.append(result.state,cut_forces,mask);
    }

    void collect() {
        auto convert = [](Vec<T> a) { return Vec<double>{a.x,a.y,a.z}; };
        const auto n = normals.size(), nr=model.rigid_bodies.size();
        for (int i=0; i<clock.count; ++i) {
            const auto& f = frames[i];
            // A database-only record must not change the legacy CSV cadence.
            if (!f.step.finished(model.cfg) &&
                (!model.cfg.sample_every || int(f.step.step)%model.cfg.sample_every)) continue;
            const auto begin = sections.begin()+i*n;
            const auto rb=rigid.samples.begin()+i*nr;
            const auto nc=model.contacts.size();
            const auto force=interfaces.samples.begin()+i*nc;
            result.samples.push_back({f.step.step,f.step.time,f.step.dt,convert(f.u),
                                      convert(f.force),convert(f.moment),f.plate,{begin,begin+n},f.applied_force,
                                      {rb,rb+nr},{force,force+nc}});
        }
    }

    // The caller has recorded the current state into slot zero. On a
    // sense-switch stop this can be outside every configured sample grid.
    void stopped_sample() {
        if (!result.samples.empty() && result.samples.back().step==clock.step.step) return;
        const auto& f=frames.front();
        const auto vec=[](Vec<T> x){ return Vec<double>{x.x,x.y,x.z}; };
        result.samples.push_back({f.step.step,f.step.time,f.step.dt,vec(f.u),vec(f.force),vec(f.moment),
            f.plate,{sections.begin(),sections.begin()+normals.size()},f.applied_force,
            result.state.rigid_bodies,result.state.contact_resultants});
    }

    StructuralResult<T> finish() {
        auto& s = result.state;
        s.step = clock.step;
        result.peak_normal_force = clock.peak_normal_force;
        auto mass = [&](const std::vector<T>& part, const std::vector<double>& scale) {
            for (std::size_t i=0; i<part.size(); ++i) {
                result.physical_mass += part[i];
                result.added_mass += part[i]*(scale[i]-1);
            }
        };
        mass(solid_part,s.solid_scale); mass(beam_part,s.beam_scale); mass(shell_part,s.shell_scale);
        return std::move(result);
    }
};

} // namespace structural_detail
} // namespace fhy
