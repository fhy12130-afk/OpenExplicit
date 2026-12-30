#pragma once

#include "structural_checkpoint.hpp"
#include "structural_steps.hpp"

namespace fhy {
namespace structural_detail {

inline Curve append(std::vector<TimePoint>& data, const TimeCurve& c, bool positive=false) {
    if (data.size()+c.size() > INT_MAX) throw std::length_error("Too many curve points");
    const int begin = int(data.size());
    for (auto p : c) {
        if (!(std::isfinite(p.time) && std::isfinite(p.value)) || (positive && p.value<0) ||
            (int(data.size())>begin && p.time<=data.back().time))
            throw std::invalid_argument("Invalid time curve");
        data.push_back(p);
    }
    return {begin,int(data.size())};
}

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
    apply_dynain_solid_state(c,m.solid,m.cfg,m.initial_stress_solid);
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
    std::vector<int> bptr, bidx;
    std::vector<T> solid_part, beam_part, solid_phys, beam_phys, inertia;
    std::vector<double> stable;
    std::vector<TimePoint> curves;
    std::vector<Dofs> sbc, bbc;
    Curve damping, gravity, uy, vy;
    CBIS<T> cbis;
    ContactData<T> contact;
    std::vector<int> cut_ptr;
    std::vector<Cut> cuts;
    std::vector<Frame<T>> frames;
    std::vector<SectionForce> sections;

    Workspace(const StructuralModel<T>& m, const StructuralState<T>* initial, int capacity)
        : model(m) {
        m.cfg.validate();
        const Material<T> mat(m.cfg);
        const auto& mesh = m.solid;
        if (mesh.X0.size()+m.beam_x.size()>INT_MAX || mesh.nodes.size()>INT_MAX ||
            m.beams.size()>INT_MAX/2 || m.section_y.size()>INT_MAX)
            throw std::length_error("Structural model exceeds CSR capacity");
        const int ns = mesh.node_count(), es = mesh.element_count();
        const int nb = int(m.beam_x.size()), eb = int(m.beams.size());
        auto optional_size = [](const auto& v, int count) {
            return v.empty() || v.size()==std::size_t(count);
        };
        if (!optional_size(m.initial_solid_data,es) || !optional_size(m.initial_solid_alive,es) ||
            !optional_size(m.initial_beam_data,eb) || !optional_size(m.solid_part_id,es) ||
            !optional_size(m.beam_part_id,eb))
            throw std::invalid_argument("Incorrect element history or part ID count");
        if ((!m.initial_stress_solid.empty() &&
             (!m.initial_solid_data.empty() || !m.initial_solid_alive.empty())) ||
            (!m.initial_stress_beam.empty() && !m.initial_beam_data.empty()))
            throw std::invalid_argument("Conflicting file and in-memory initial histories");
        if (!(es || eb) || !(m.dt2ms<=0 && std::isfinite(m.dt2ms)) ||
            (m.cfg.assembly!=AssemblyMode::Gather && m.cfg.assembly!=AssemblyMode::Atomic) ||
            (m.cbis && (!es || !eb)) || (m.contact && !es) ||
            (nb && (m.beam_probe<0 || m.beam_probe>=nb)) ||
            (!eb && !m.initial_stress_beam.empty()) || (!es && !m.initial_stress_solid.empty()))
            throw std::invalid_argument("Invalid structural model, probe or DT2MS");
        if (ns || !mesh.nodes.empty()) {
            mesh.validate();
            if (mesh.node_corner_ptr[0]!=0 || mesh.node_corner_ptr[ns]!=8*es)
                throw std::invalid_argument("Invalid solid adjacency");
            std::vector<unsigned char> seen(8*es);
            for (int n=0; n<ns; ++n) {
                const int end = mesh.node_corner_ptr[n+1];
                if (end<=mesh.node_corner_ptr[n] || end>8*es)
                    throw std::invalid_argument("Invalid solid node degree");
                for (int j=mesh.node_corner_ptr[n]; j<end; ++j) {
                    const int a = mesh.node_corner_idx[j];
                    if (a<0 || a>=8*es || mesh.nodes[a]!=n || seen[a]++)
                        throw std::invalid_argument("Invalid solid connectivity or CSR");
                }
            }
        }
        auto& s = result.state;
        if (m.contact) {
            contact = make_contact(mesh,m.plate,m.cfg.material==MaterialModel::KCConcrete);
            contact.init(s.contact);
        }
        if (initial) {
            check_state(*initial,m,s.contact.friction.size());
            if (initial->step.finished(m.cfg)) throw std::invalid_argument("Restart target already reached");
            s = *initial;
        } else {
            resize_state(s,m);
            s.setup_hash = fingerprint(m);
            s.step.stable_dt = DBL_MAX;
            if (!m.initial_solid_data.empty()) s.solid_state = m.initial_solid_data;
            if (!m.initial_solid_alive.empty()) {
                for (auto flag : m.initial_solid_alive)
                    if (flag>1) throw std::invalid_argument("Invalid initial deletion flag");
                s.solid_alive = m.initial_solid_alive;
            }
            if (!m.initial_beam_data.empty()) s.beam_state = m.initial_beam_data;
        }
        auto check = [](const std::vector<Vec<T>>& v, int size) {
            if (!v.empty() && int(v.size())!=size)
                throw std::invalid_argument("Inconsistent nodal field size");
            for (auto a : v)
                if (!(std::isfinite(a.x) && std::isfinite(a.y) && std::isfinite(a.z)))
                    throw std::invalid_argument("Nonfinite nodal field");
        };
        check(m.beam_load,nb); check(m.beam_torque,nb);
        check(m.solid_v,ns); check(m.beam_v,nb); check(m.beam_omega,nb);
        if (!initial) {
            if (!m.solid_v.empty()) s.solid_v = m.solid_v;
            if (!m.beam_v.empty()) s.beam_v = m.beam_v;
            if (!m.beam_omega.empty()) s.beam_omega = m.beam_omega;
        }
        damping = append(curves,m.damping_global,true);
        gravity = append(curves,m.load_body_y);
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
        stable.resize(es+eb);
        if (m.cfg.assembly==AssemblyMode::Gather || !m.section_y.empty()) {
            corner_force.resize(8*es); end_force.resize(eb);
        }
        for (int e=0; e<es; ++e) {
            Vec<T> ref[8];
            for (int j=0; j<8; ++j) ref[j] = x[mesh.nodes[j*es+e]]-x[mesh.nodes[e]];
            const auto g = geometry(ref);
            solid_part[e] = g.volume*mat.rho;
            if (!(g.length>0 && solid_part[e]>0 && std::isfinite(solid_part[e]) &&
                  mat.cp>0 && std::isfinite(mat.cp)))
                throw std::invalid_argument("Invalid solid element or material");
            if (!initial) {
                auto& v0 = s.solid_state[e].kc.V0;
                if ((m.cfg.material==MaterialModel::KCConcrete || !m.initial_solid_data.empty())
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
            const auto ref = make_beam_state(b,m.beam_x[b.b]-m.beam_x[b.a]);
            beam_part[e] = b.mat.rho*b.mat.area()*ref.length;
            if (!(beam_part[e]>0 && std::isfinite(beam_part[e])))
                throw std::invalid_argument("Invalid beam mass");
            if (!initial) {
                if (m.initial_beam_data.empty()) s.beam_state[e] = ref;
                else if (!(s.beam_state[e].length>0 && std::isfinite(s.beam_state[e].length)))
                    throw std::invalid_argument("Invalid initial beam length");
                s.step.stable_dt = std::min(s.step.stable_dt,beam_dt(b.mat,ref.length));
            }
        }
        for (int i=0; i<nb; ++i) bptr[i+1] += bptr[i];
        bidx.resize(2*eb);
        auto cursor = bptr;
        for (int e=0; e<eb; ++e) {
            bidx[cursor[m.beams[e].a]++] = 2*e;
            bidx[cursor[m.beams[e].b]++] = 2*e+1;
        }
        for (int i=0; i<ns; ++i) {
            for (int j=mesh.node_corner_ptr[i]; j<mesh.node_corner_ptr[i+1]; ++j)
                solid_phys[i] += solid_part[mesh.node_corner_idx[j]%es]*T(.125);
        }
        for (int i=0; i<nb; ++i) {
            for (int j=bptr[i]; j<bptr[i+1]; ++j) beam_phys[i] += beam_part[bidx[j]/2]*T(.5);
            if (!(beam_phys[i]>0)) throw std::invalid_argument("Unconnected beam node");
        }
        if (!initial) {
            s.step.stable_dt = std::max(s.step.stable_dt,-m.dt2ms);
            if (!m.initial_stress_solid.empty()) import_solid(s,m);
            if (!m.initial_stress_beam.empty())
                apply_dynain_beam_state(s.beam_state,m.beams,m.beam_x,m.initial_stress_beam,m.beam_ids);
        }
        clock.step = s.step;
        if (m.cbis) cbis = make_cbis(mesh,m.beam_x,m.beams,beam_part,m.ncoup);
        // Partition by reference position. A cut through a layer of nodes
        // includes only elements on the positive side, avoiding double counts.
        cut_ptr.push_back(0);
        for (double y : m.section_y) {
            if (!std::isfinite(y)) throw std::invalid_argument("Invalid section coordinate");
            for (int e=0; e<es; ++e) {
                int mask = 0;
                for (int j=0; j<8; ++j)
                    if (x[mesh.nodes[j*es+e]].y>T(y)) mask |= 1<<j;
                if (mask && mask!=255) cuts.push_back({e,mask});
            }
            for (int e=0; e<eb; ++e) {
                const auto& b = m.beams[e];
                const int mask = (m.beam_x[b.a].y>T(y)) + 2*(m.beam_x[b.b].y>T(y));
                if (mask==1 || mask==2) cuts.push_back({es+e,mask});
            }
            if (cuts.size()>INT_MAX) throw std::length_error("Too many section cuts");
            cut_ptr.push_back(int(cuts.size()));
        }
        frames.resize(capacity);
        sections.resize(capacity*m.section_y.size());
    }

    template<class Map>
    View<T> view(Map& map) {
        const auto& m = model;
        const auto& a = m.solid;
        auto& s = result.state;
        Material<T> mat(m.cfg);
        if (mat.kc) mat.kc = map.scalar(m.cfg.kc);
        const Nodes<T> nodes{map(x),map(load),map(sbc),map(a.node_corner_ptr),map(a.node_corner_idx),
                             map(s.solid_u),map(s.solid_v),map(s.solid_force),
                             map(solid_phys),map(result.solid_mass)};
        const Nodes<T> beams{map(m.beam_x),map(m.beam_load),map(bbc),map(bptr),map(bidx),
                             map(s.beam_u),map(s.beam_v),map(s.beam_force),
                             map(beam_phys),map(result.beam_mass)};
        return {m.cfg,mat,map.scalar(clock),-m.dt2ms,m.cfg.assembly==AssemblyMode::Atomic,
                a.node_count(),int(m.beam_x.size()),a.element_count(),int(m.beams.size()),m.beam_probe,
                nodes,beams,map(a.nodes),map(m.beams),map(curves),damping,gravity,uy,vy,
                map(solid_part),map(beam_part),map(inertia),map(m.beam_torque),map(s.beam_omega),
                map(s.beam_moment),map(s.contact_force),map(s.solid_state),map(s.beam_state),
                map(s.solid_alive),map(s.beam_alive),map(s.solid_scale),map(s.beam_scale),map(stable),
                map(corner_force),map(end_force),cbis.view(map),
                m.contact ? contact.view(s.contact,map) : ContactView<T>{},
                int(m.section_y.size()),map(cuts),map(cut_ptr),map(frames),map(sections)};
    }

    void collect() {
        auto convert = [](Vec<T> a) { return Vec<double>{a.x,a.y,a.z}; };
        const auto n = model.section_y.size();
        for (int i=0; i<clock.count; ++i) {
            const auto& f = frames[i];
            const auto begin = sections.begin()+i*n;
            result.samples.push_back({f.step.step,f.step.time,f.step.dt,convert(f.u),
                                      convert(f.force),convert(f.moment),f.plate,{begin,begin+n}});
        }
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
        mass(solid_part,s.solid_scale); mass(beam_part,s.beam_scale);
        return std::move(result);
    }
};

} // namespace structural_detail
} // namespace fhy
