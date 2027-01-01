#pragma once
#include "structural_model.hpp"
#include "contact_setup.hpp"
#include "mixed_solid.hpp"
#include <cmath>
#include <cstring>
#include <cstdint>
#include <cstddef>

namespace fhy {
namespace structural_detail {

// Hash inputs that determine the evolution. Targets, probes, assembly mode
// and cold-start files may change. Never hash vector internals or bool padding.
template<class T>
std::uint64_t fingerprint(const StructuralModel<T>& m, bool legacy=false, bool old_beams=false) {
    checkpoint_detail::Hash h;
    auto add = [&](auto x) { h.add(&x,sizeof(x)); };
    auto field = [&](const auto& a) { add(std::uint64_t(a.size())); h.add(a); };
    add(checkpoint_detail::topology(m.solid));
    add(checkpoint_detail::setup(m.solid,m.cfg));
    add(m.cfg.material);
    if (m.preload) { add('P'); add(m.preload->cfg.tend); add(fingerprint(*m.preload)); }
    if (m.has_rayleigh()) {
        add('R'); add(m.cfg.rayleigh_alpha); add(m.cfg.rayleigh_beta);
        for (const auto* coefs:{&m.part_rayleigh_alpha,&m.part_rayleigh_beta}) {
            add(std::uint64_t(coefs->size()));
            for (const auto& entry:*coefs) { add(entry.first); add(entry.second); }
        }
        field(m.solid_part_id); field(m.beam_part_id); field(m.shell_part_id); field(m.discrete_part_id);
    }
    if (subcycle_requested(m)) { add('Z'); add(m.cfg.subcycle_max_ratio); }
    // The extension is opt-in. Inactive models retain their v6 fingerprint
    // and record layout bit for bit, including the existing EXT1 histories.
    const auto& mp=m.multiphysics;
    if (mp.thermal() || mp.pore) {
        add('U'); add(mp.soln); add(mp.pore); field(m.solid_part_id);
        const auto nodes=[&](const std::vector<ScalarNode>& list) {
            add(std::uint64_t(list.size()));
            for (const auto& n:list) { add(n.node); field(n.value); add(n.loc); }
        };
        if (mp.thermal()) {
            add(mp.atype); add(mp.ptype); add(mp.solver); add(mp.gpt); add(mp.ts);
            add(mp.cgtol); add(mp.eqheat); add(mp.fwork); add(mp.tip); add(mp.its);
            add(mp.tmin); add(mp.tmax); add(mp.dtemp); add(mp.tscp); field(mp.lcts);
            add(std::uint64_t(mp.thermal_material.size()));
            for (const auto& entry:mp.thermal_material) {
                const auto& mat=entry.second;
                add(entry.first); add(mat.rho); add(mat.cp); add(mat.k);
                for (const auto& c:mat.alpha) field(c);
                field(mat.modulus); field(mat.yield); field(mat.generation);
                for (double t:mat.t) add(t);
            }
            nodes(mp.initial_temp); nodes(mp.temp_bc); nodes(mp.heat);
            add(std::uint64_t(mp.surfaces.size()));
            for (const auto& face:mp.surfaces) {
                add(face.count); add(face.radiation); add(face.type);
                for (int n:face.node) add(n);
                field(face.coefficient); field(face.ambient);
            }
        }
        if (mp.pore) {
            add(mp.pore_atype); add(mp.wtype); add(mp.rho_w); add(mp.k_w); add(mp.grav); add(mp.sigv0);
            add(std::uint64_t(mp.permeability.size()));
            for (const auto& entry:mp.permeability) {
                const auto& mat=entry.second;
                add(entry.first);
                for (double k:mat.perm) add(k);
                add(mat.porosity); add(mat.biot); add(mat.visc); add(mat.ks);
            }
            nodes(mp.initial_pore); nodes(mp.pore_bc);
        }
    }
    for (const auto& entry:m.beam_jc) { add('j'); add(entry.first); add(entry.second); }
    for (const auto& entry:m.shell_jc) { add('J'); add(entry.first); add(entry.second); }
    for (const auto& entry:m.shell_rubber) { add('R'); add(entry.first); h.add(entry.second); }
    for (const auto& entry:m.laminates) {
        const auto& l=entry.second;
        add('L'); add(entry.first); add(l.count); add(l.thickness);
        for (int k=0;k<l.count;++k) {
            const auto& p=l.layers[k];
            add(p.mid); add(p.thickness); add(p.degrees); add(p.c); add(p.s); add(p.center);
            const auto& a=p.mat;
            add(a.tsai_wu); add(a.rho); add(a.ea); add(a.eb); add(a.prba);
            add(a.gab); add(a.gbc); add(a.gca); add(a.xt); add(a.xc); add(a.yt); add(a.yc);
            add(a.sc); add(a.beta); add(a.tfail); add(a.dfailt); add(a.dfailc); add(a.dfailm); add(a.dfails);
        }
    }
    for (const auto& entry:m.initial_solid_ext) { add('X'); add(entry.first); field(entry.second); }
    for (const auto& entry:m.initial_beam_ext) { add('Y'); add(entry.first); field(entry.second); }
    for (const auto& entry:m.initial_shell_ext) { add('Z'); add(entry.first); field(entry.second); }
    add(m.dt2ms); add(m.cbis); add(m.ncoup);
    field(m.beam_x); field(m.beam_bc); field(m.solid_bc);
    field(m.beam_load); field(m.beam_torque);
    if (!m.beam_tables.empty()) { add('T'); field(m.beam_tables); }
    auto material = [&](const auto& p, T diameter) {
        add(p.E); add(p.nu); add(p.rho); add(p.sigy);
        add(p.etan); add(p.beta); add(p.fs_fail); add(diameter);
        if (p.dynamic.tabulated() || p.dynamic.rate_sensitive()) {
            add('Y'); add(p.dynamic.src); add(p.dynamic.srp);
            add(p.dynamic.hardening); add(p.dynamic.rate);
        }
    };
    for (const auto& b : m.beams) {
        add(b.a); add(b.b); add(b.orient);
        const auto& p=b.mat;
        material(p,p.D);
        if (!old_beams) {
            add(p.elform); add(p.cst); add(p.inner); add(p.b); add(p.h); add(p.shrf);
            add(p.A); add(p.Iss); add(p.Itt); add(p.J); add(p.volume);
            add(p.f0); add(p.tmax); add(p.tramp); add(p.lread); add(p.cable);
            add(p.nfiber);
            for (const auto& r : p.fibers) add(r);
        }
    }
    if (!m.shared_nodes.empty()) { add('U'); field(m.shared_nodes); }
    if (!m.point_masses.empty()) {
        add('P'); add(std::uint64_t(m.point_masses.size()));
        for (const auto& p : m.point_masses) { add(p.node); add(p.mass); add(p.pid); }
    }
    if (!m.shells.empty()) {
        add('H'); add(std::uint64_t(m.shells.size()));
        if (m.load_body_psid) field(m.shell_part_id);
        for (const auto& e : m.shells) {
            for (int n : e.node) add(n);
            add(e.count); add(e.nip); add(e.h); add(e.shrf); add(e.qh); add(e.ihq); add(e.lobatto);
            material(e.mat,T(0));
        }
    }
    if (!m.discrete.empty()) {
        add('D'); add(std::uint64_t(m.discrete.size()));
        for (const auto& e : m.discrete) {
            add(e.a); add(e.b); add(e.dro); add(e.kind); add(e.scale); add(e.pf);
            add(e.offset); add(e.k); add(e.curve); add(e.rate_scale); add(e.ctf);
            if (e.kind==3 || e.kind==6 || e.kind==7) {
                add(e.kt); add(e.fy); add(e.unloading); add(e.beta); add(e.tyi); add(e.cyi);
                add(e.ki); add(e.tc); add(e.fc); add(e.continuous); add(e.restarted); add(e.start_force);
            }
        }
    }
    const std::vector<PrescribedMotion>* const motion_sets[] = {&m.beam_motion,&m.solid_motion};
    for (auto set : motion_sets) {
        add(std::uint64_t(set->size()));
        for (const auto& bc : *set) {
            add(bc.node); add(bc.axis); field(bc.displacement);
            if (bc.velocity) add(bc.velocity);
        }
    }
    field(m.damping_global); field(m.load_body_y);
    if (!m.solid.forms.empty()) { add('F'); field(m.solid.forms); }
    if (!m.solid_materials.empty() || !m.solid_material_id.empty()) {
        add('M'); field(m.solid_material_id); add(std::uint64_t(m.solid_materials.size()));
        // Avoid re-hashing the entire mesh for each part.
        const Mesh<T> empty{};
        for (const auto& c : m.solid_materials) {
            add(c.material); add(checkpoint_detail::setup(empty,c));
        }
    }
    if (!m.load_body_x.empty() || !m.load_body_z.empty() || m.load_body_psid) {
        add('G'); field(m.load_body_x); field(m.load_body_z); add(m.load_body_psid);
        if (m.load_body_psid) {
            field(m.part_sets.at(m.load_body_psid)); field(m.solid_part_id); field(m.beam_part_id);
        }
    }
    // Segment adjacency and impedances are deterministic functions of the
    // hashed mesh, material table and face definitions. There is no cursor
    // in the load curves. The actual blast fits are saved with the clock.
    const auto& a=m.applied;
    if (!a.faces.empty() || !a.nodes.empty() || !a.blasts.empty()) {
        add('L'); add(std::uint64_t(a.curves.size()));
        for (const auto& f : a.curves) field(f);
        add(std::uint64_t(a.blasts.size()));
        for (const auto& b : a.blasts) {
            add(b.mass); add(b.origin); add(b.tbo); add(b.unit); add(b.mode);
            add(b.cfm); add(b.cfl); add(b.cft); add(b.cfp); add(b.death);
        }
        add(std::uint64_t(a.faces.size()));
        for (const auto& f : a.faces) {
            add(f.kind); add(f.body);
            for (int n : f.node) add(n);
            add(f.history); add(f.scale); add(f.start); add(f.normal); add(f.shear);
        }
        add(std::uint64_t(a.nodes.size()));
        for (const auto& n : a.nodes) { add(n.node); add(n.axis); add(n.history); add(n.scale); }
    }
    hash_rigid(h,m.rigid_bodies);
    if (!m.contacts.empty()) {
        add('C'); add(std::uint64_t(m.contacts.size()));
        field(m.solid_part_id); field(m.shell_part_id); field(m.beam_part_id);
        auto face=[&](const ContactFace& f) {
            add(f.count); add(f.thickness); add(f.shell); add(f.bulk); add(f.volume);
            for (const auto& p : f.p) { add(p.node); add(p.body); }
        };
        for (const auto& c : m.contacts) {
            add(c.kind); add(c.automatic); add(c.eroding); add(c.id); add(c.ssid); add(c.msid);
            add(c.sstyp); add(c.mstyp); add(c.sboxid); add(c.mboxid); add(c.spr); add(c.mpr);
            add(c.fs); add(c.fd); add(c.dc); add(c.vc); add(c.vdc); add(c.penchk); add(c.bt); add(c.dt);
            add(c.sfs); add(c.sfm); add(c.sst); add(c.mst); add(c.sfst); add(c.sfmt); add(c.fsf); add(c.vsf);
            add(c.isym); add(c.erosop); add(c.iadj); add(c.soft); add(c.sofscl);
            add(c.explicit_slave); add(c.explicit_master);
            if (c.sstyp==2) field(m.part_sets.at(c.ssid));
            if (c.mstyp==2 && c.kind!=ContactKind::Single) field(m.part_sets.at(c.msid));
            field(c.slave_nodes); field(c.master_nodes);
            add(std::uint64_t(c.slave_faces.size()));
            for (const auto& f : c.slave_faces) face(f);
            add(std::uint64_t(c.master_faces.size()));
            for (const auto& f : c.master_faces) face(f);
        }
        add(std::uint64_t(m.rigid_contact_faces.size()));
        for (const auto& f : m.rigid_contact_faces) { add(f.first); face(f.second); }
        add(std::uint64_t(m.rigid_contact_nodes.size()));
        for (const auto& p : m.rigid_contact_nodes) { add(p.first); add(p.second); }
    }
    add(m.contact);
    if (m.contact_body>=0) { add('P'); add(m.contact_body); add(m.plate.bottom_y); }
    if (m.contact) {
        const auto& p = m.plate;
        add(p.center); add(p.half); add(p.mass); add(p.Izz);
        add(p.free_rz); add(p.sofscl); add(p.mu); add(p.vdc); add(p.nx); add(p.nz);
        field(m.plate_uy); field(m.plate_vy);
    }
    // Tag optional histories separately. Older readers used shorter
    // histories for both solids (v1-v2) and beams (v1-v3).
    static_assert(sizeof(State<T>) == 32*sizeof(T)+3*sizeof(double)+sizeof(CSCMState<T>), "Padded solid history");
    static_assert(offsetof(BeamState<T>,reference)==56*sizeof(T), "Changed legacy beam layout");
    static_assert(sizeof(BeamState<T>)==253*sizeof(T), "Padded beam history");
    static_assert(sizeof(ShellState<T>)==128*sizeof(T), "Padded shell history");
    static_assert(sizeof(DiscreteState<T>)==5*sizeof(T), "Padded connector history");
    if (!m.initial_solid_data.empty()) {
        add('S'); add(std::uint64_t(m.initial_solid_data.size()));
        for (const auto& s : m.initial_solid_data)
            h.add(&s,legacy ? offsetof(State<T>,cscm) : sizeof(s));
    }
    if (!m.initial_solid_alive.empty()) { add('A'); field(m.initial_solid_alive); }
    if (!m.initial_solid_ip_data.empty()) { add('I'); field(m.initial_solid_ip_data); }
    if (!m.initial_shell_data.empty()) { add('s'); field(m.initial_shell_data); }
    if (!m.initial_beam_alive.empty()) { add('b'); field(m.initial_beam_alive); }
    if (!m.initial_shell_alive.empty()) { add('h'); field(m.initial_shell_alive); }
    if (!m.restart_solid_mass.empty() || !m.restart_beam_mass.empty() || !m.restart_shell_mass.empty()) {
        add('R');
        field(m.restart_solid_mass); field(m.restart_beam_mass); field(m.restart_shell_mass);
        field(m.restart_solid_scale); field(m.restart_beam_scale); field(m.restart_shell_scale);
    }
    if (!m.restart_springs.empty()) {
        add('r'); add(std::uint64_t(m.restart_springs.size()));
        for (const auto& spring : m.restart_springs) {
            add(spring.group); add(spring.domain); add(spring.nid); add(spring.side); add(spring.slip);
            for (int id : spring.host) add(id);
        }
    }
    if (!m.restart_contact_reference.empty()) {
        add('p'); add(std::uint64_t(m.restart_contact_reference.size()));
        for (const auto& pos : m.restart_contact_reference) { add(pos.first); add(pos.second); }
    }
    if (!m.initial_discrete_plastic.empty()) { add('d'); field(m.initial_discrete_plastic); }
    if (!m.initial_beam_data.empty()) {
        add('B'); add(std::uint64_t(m.initial_beam_data.size()));
        for (const auto& b : m.initial_beam_data)
            h.add(&b,old_beams ? offsetof(BeamState<T>,reference) : sizeof(b));
    }
    if (m.implicit.arc_length()) {
        add(std::uint32_t(0x31435241));
        add(m.implicit.arcmth); add(m.implicit.arcpsi);
    }
    return h.value;
}

template<class T>
std::size_t ip_count(const Mesh<T>& m) {
    std::size_t n=0;
    for (auto f : m.forms) n+=solid_extra_ips(f);
    return n;
}

inline std::size_t pulse_count(const AppliedLoads& applied) {
    std::size_t n=0;
    for (const auto& face : applied.faces) n+=face.kind==SurfaceLoad::Kind::BlastWave;
    return n;
}

template<class T>
int allocate_history(HistoryPool<T>& s,const StructuralModel<T>& m,bool layout_only=false) {
    bool needed=!m.beam_jc.empty() || !m.shell_jc.empty() || !m.laminates.empty() ||
                !m.shell_rubber.empty() || m.cfg.history_size();
    for (const auto& law:m.solid_materials) needed=needed || law.history_size();
    if (!needed) return 0;
    const int es=m.solid.element_count(), eb=int(m.beams.size());
    return s.allocate(es+eb+int(m.shells.size()),[&](int e)->std::pair<int,int> {
        if (e<es) return {m.material(e).history_size(),std::max(1,solid_extra_ips(m.solid.form(e)))};
        e-=es;
        if (e<eb) return {m.beam_jc.count(e) ? 5 : 0,m.beams[e].mat.fiber_count()};
        e-=eb;
        return {shell_history_width(m,e),m.shells[e].nip};
    },layout_only);
}

template<class T>
void resize_state(StructuralState<T>& s, const StructuralModel<T>& m) {
    s.unified.arc=m.implicit.arc_length();
    s.unified.preloaded_arc=s.unified.arc && m.preload;
    allocate_history(s,m);
    const auto ns = m.solid.X0.size(), nb = m.beam_x.size();
    const auto es = m.solid.nodes.size()/8, eb = m.beams.size();
    if (subcycle_requested(m)) {
        s.subcycle_stable.resize(es);
        s.subcycle_force.resize(8*es);
    }
    s.blast_pulses.resize(pulse_count(m.applied));
    s.solid_u.resize(ns); s.solid_v.resize(ns); s.solid_force.resize(ns);
    const auto& mp=m.multiphysics;
    s.node_temp.resize(mp.thermal() ? ns : 0);
    s.plastic_heat.resize(mp.soln==2 ? ns : 0);
    s.thermal_lag.resize(mp.soln==2 ? ns : 0);
    s.node_pore_pressure.resize(mp.pore ? ns : 0);
    s.vertical_effective_reference.resize(mp.pore ? ns : 0);
    s.contact_force.resize(m.contact ? ns : 0);
    s.beam_rotation.resize(nb);
    s.beam_u.resize(nb); s.beam_v.resize(nb); s.beam_omega.resize(nb);
    s.beam_force.resize(nb); s.beam_moment.resize(nb);
    s.solid_ip_state.resize(ip_count(m.solid)); s.rigid_bodies.resize(m.rigid_bodies.size());
    s.solid_state.resize(es); s.solid_alive.resize(es,1); s.solid_scale.resize(es,1);
    s.shell_state.resize(m.shells.size()); s.shell_alive.resize(m.shells.size(),1);
    s.shell_scale.resize(m.shells.size(),1); s.discrete_state.resize(m.discrete.size());
    s.beam_state.resize(eb); s.beam_alive.resize(eb,1); s.beam_scale.resize(eb,1);
}

template<class T>
void check_state(const StructuralState<T>& s, const StructuralModel<T>& m, std::size_t friction) {
    const auto ns = m.solid.X0.size(), nb = m.beam_x.size();
    const auto es = m.solid.nodes.size()/8, eb = m.beams.size();
    for (const auto& pulse : s.blast_pulses)
        if (!(pulse.duration>0 && pulse.pr>0 && pulse.ps>0 && pulse.br>0 && pulse.bs>0 &&
              std::isfinite(pulse.arrival) && std::isfinite(pulse.duration) &&
              std::isfinite(pulse.pr) && std::isfinite(pulse.ps) && std::abs(pulse.cosine)<=1))
            throw std::runtime_error("Invalid blast pulse in restart");
    HistoryPool<T> expected;
    const int words=allocate_history(expected,m,true);
    if (expected.ext_history_offset!=s.ext_history_offset || s.ext_history.size()!=std::size_t(words) ||
        !std::equal(std::begin(expected.layout.stride),std::end(expected.layout.stride),s.layout.stride))
        throw std::runtime_error("Incompatible extended history layout");
    for (T value:s.ext_history)
        if (!std::isfinite(value)) throw std::runtime_error("Invalid extended material history");
    const auto check_scalar=[&](const auto& field,bool active) {
        if (field.size()!=(active ? ns : 0))
            throw std::runtime_error("Incompatible multiphysics checkpoint field size");
        for (auto x:field)
            if (!std::isfinite(x)) throw std::runtime_error("Nonfinite multiphysics checkpoint field");
    };
    const auto& mp=m.multiphysics;
    check_scalar(s.node_temp,mp.thermal());
    check_scalar(s.plastic_heat,mp.soln==2);
    check_scalar(s.thermal_lag,mp.soln==2);
    check_scalar(s.node_pore_pressure,mp.pore);
    check_scalar(s.vertical_effective_reference,mp.pore);
    const auto subcycle_cells=subcycle_requested(m) ? es : 0;
    if (s.subcycle_stable.size()!=subcycle_cells || s.subcycle_force.size()!=8*subcycle_cells)
        throw std::runtime_error("Invalid subcycling checkpoint dimensions");
    for (double dt:s.subcycle_stable)
        if (!(dt>0 && std::isfinite(dt))) throw std::runtime_error("Invalid subcycling checkpoint CFL");
    for (auto f:s.subcycle_force)
        if (!std::isfinite(f.x) || !std::isfinite(f.y) || !std::isfinite(f.z))
            throw std::runtime_error("Invalid subcycling checkpoint force");
    if (s.contact_resultants.size()!=m.contacts.size() ||
        s.rigid_contact.size()!=(m.contacts.empty()?0:m.rigid_bodies.size()) ||
        (m.contacts.empty() && !s.contact_springs.empty()) ||
        s.blast_pulses.size()!=pulse_count(m.applied) ||
        s.setup_hash != fingerprint(m) || s.solid_u.size()!=ns || s.solid_v.size()!=ns ||
        s.solid_ip_state.size()!=ip_count(m.solid) || s.rigid_bodies.size()!=m.rigid_bodies.size() ||
        s.solid_force.size()!=ns || s.contact_force.size()!=(m.contact ? ns : 0) ||
        s.beam_rotation.size()!=nb || s.beam_u.size()!=nb || s.beam_v.size()!=nb || s.beam_omega.size()!=nb ||
        s.beam_force.size()!=nb || s.beam_moment.size()!=nb || s.solid_state.size()!=es ||
        s.solid_alive.size()!=es || s.solid_scale.size()!=es || s.beam_state.size()!=eb ||
        s.shell_state.size()!=m.shells.size() || s.shell_scale.size()!=m.shells.size() ||
        s.shell_alive.size()!=m.shells.size() || s.discrete_state.size()!=m.discrete.size() ||
        s.beam_alive.size()!=eb || s.beam_scale.size()!=eb || s.contact.friction.size()!=friction)
        throw std::runtime_error("Structural restart model or state size mismatch");
    const auto nrev = m.contact ? (1ULL+m.plate.nx)*(1ULL+m.plate.nz) : 0;
    if (s.contact.reverse_host.size()!=nrev) throw std::runtime_error("Invalid contact history size");
    for (int e : s.contact.reverse_host)
        if (e < -1 || e >= int(es)) throw std::runtime_error("Invalid reverse contact host");
    const auto& c = s.step;
    // A pause can precede step one. Forces and the stable step are already assembled.
    const bool fresh=c.step==0 && c.time==0 && c.dt==0 && c.kick==0 &&
                     c.stable_dt>0 && std::isfinite(c.stable_dt);
    if (!fresh && !(c.step >= 1 && c.step <= 2147483647. && std::floor(c.step)==c.step &&
          c.time > 0 && c.dt > 0 && c.stable_dt > 0 && c.kick > 0 &&
          std::isfinite(c.time) && std::isfinite(c.dt) && std::isfinite(c.stable_dt)))
        throw std::runtime_error("Invalid structural restart clock");
    const std::vector<unsigned char>* const flag_sets[] = {&s.solid_alive,&s.beam_alive,&s.shell_alive};
    for (const auto* flags : flag_sets)
        for (auto a : *flags) if (a > 1) throw std::runtime_error("Invalid deletion flag");
    const std::vector<double>* const scale_sets[] = {&s.solid_scale,&s.beam_scale,&s.shell_scale};
    for (const auto* scales : scale_sets)
        for (double a : *scales)
            if (!(a >= 1 && std::isfinite(a))) throw std::runtime_error("Invalid mass ratio");
}

// Native, little-endian POD records. Length prefixes are checked against
// model-derived extents before reading any field, never used for allocation.
template<class S, class IO>
void payload(S& s, IO io, int version=6) {
    auto field = [&](auto& v) {
        using U = typename std::decay_t<decltype(v)>::value_type;
        static_assert(std::is_trivially_copyable<U>::value,"Checkpoint field must be POD");
        std::uint64_t size = v.size()*sizeof(U);
        io(&size,sizeof(size));
        if (size != v.size()*sizeof(U)) throw std::runtime_error("Invalid checkpoint field size");
        if (size) io(v.data(),size);
    };
    // Older records have a shorter stride, so read the common prefix of
    // each record separately. The new tail is value-initialized by resize.
    auto history = [&](auto& v, int current, std::size_t prefix) {
        if (version>=current) { field(v); return; }
        std::uint64_t size=v.size()*prefix;
        io(&size,sizeof(size));
        if (size!=v.size()*prefix) throw std::runtime_error("Invalid legacy history size");
        for (auto& a : v) io(&a,prefix);
    };
    using Solid=typename std::decay_t<decltype(s.solid_state)>::value_type;
    using Beam=typename std::decay_t<decltype(s.beam_state)>::value_type;
    io(&s.step,sizeof(s.step));
    field(s.solid_u); field(s.solid_v); field(s.solid_force); field(s.contact_force);
    field(s.beam_u); field(s.beam_v); field(s.beam_omega); field(s.beam_force); field(s.beam_moment);
    history(s.solid_state,3,offsetof(Solid,cscm));
    history(s.beam_state,4,offsetof(Beam,reference));
    field(s.solid_alive); field(s.beam_alive);
    field(s.solid_scale); field(s.beam_scale);
    io(&s.contact.plate,sizeof(s.contact.plate)); field(s.contact.friction);
    field(s.contact.reverse_host);
    if (version>=2) { history(s.solid_ip_state,3,offsetof(Solid,cscm)); field(s.rigid_bodies); }
    if (version>=3) field(s.blast_pulses);
    if (version>=4) {
        field(s.shell_state); field(s.shell_alive); field(s.shell_scale); field(s.discrete_state);
    }
    if (version>=5) {
        field(s.contact_springs); field(s.rigid_contact); field(s.contact_resultants);
    }
    if (version>=6) {
        auto& u=s.unified;
        io(&u.phase,sizeof(u.phase)); io(&u.implicit_steps,sizeof(u.implicit_steps));
        io(&u.load_factor,sizeof(u.load_factor)); io(&u.implicit_dt,sizeof(u.implicit_dt));
        field(s.beam_rotation);
        std::uint64_t count=u.acceleration.size();
        io(&count,sizeof(count));
        if (count>3*s.solid_u.size()+6*(s.beam_u.size()+s.rigid_bodies.size()) ||
            u.phase>UnifiedState::Phase::Dynamic || !std::isfinite(u.load_factor) ||
            !(u.implicit_dt>=0 && std::isfinite(u.implicit_dt)))
            throw std::runtime_error("Invalid unified checkpoint metadata");
        if constexpr (!std::is_const<S>::value) u.acceleration.resize(std::size_t(count));
        if (count) io(u.acceleration.data(),std::size_t(count)*sizeof(double));
        if (!s.subcycle_stable.empty()) {
            std::uint32_t tag=0x31425553; // SUB1
            io(&tag,sizeof(tag));
            if (tag!=0x31425553) throw std::runtime_error("Invalid v6 subcycle extension");
            field(s.subcycle_stable); field(s.subcycle_force);
        }
        if (u.arc) {
            std::uint32_t tag=0x31435241; // ARC1
            io(&tag,sizeof(tag));
            io(&u.arc_delta_lambda,sizeof(double));
            io(&u.peak_load_factor,sizeof(double));
            io(&u.arc_initial_energy,sizeof(double));
            io(&u.post_peak_steps,sizeof(u.post_peak_steps));
            if (tag!=0x31435241 || !std::isfinite(u.arc_initial_energy) ||
                !std::isfinite(u.arc_delta_lambda) || !std::isfinite(u.peak_load_factor))
                throw std::runtime_error("Invalid v6 arc-length extension");
            if (u.preloaded_arc) {
                std::uint32_t preload_tag=0x31444c50; // PLD1, two-step Riks only
                io(&preload_tag,sizeof(preload_tag));
                io(&u.preload_steps,sizeof(u.preload_steps));
                if (preload_tag!=0x31444c50 || u.preload_steps>u.implicit_steps)
                    throw std::runtime_error("Invalid Riks preload metadata");
            }
            for (auto* values : {&u.arc_increment,&u.arc_reference,&u.arc_dead}) {
                if (values==&u.arc_dead && !u.preloaded_arc) continue;
                std::uint64_t n=values->size();
                io(&n,sizeof(n));
                if (n>3*s.solid_u.size()+6*(s.beam_u.size()+s.rigid_bodies.size()))
                    throw std::runtime_error("Invalid arc-length field size");
                if constexpr (!std::is_const<S>::value) values->resize(std::size_t(n));
                if (n) io(values->data(),std::size_t(n)*sizeof(double));
                for (double x:*values) if (!std::isfinite(x))
                    throw std::runtime_error("Invalid arc-length field");
            }
            // Line energy is integrated work. Starting a fresh diagnostics
            // interval here would introduce a jump at the restart frame.
            auto& db=s.dynamics;
            std::uint32_t present=!db.nodes.empty();
            io(&present,sizeof(present));
            if (present>1) throw std::runtime_error("Invalid arc diagnostics flag");
            if (present) {
                if constexpr (!std::is_const<S>::value) {
                    db.nodes.resize(s.solid_u.size()+s.beam_u.size());
                    db.lines.resize(s.beam_state.size()+s.discrete_state.size());
                    db.shells.resize(s.shell_state.size());
                    db.hg.resize(s.shell_state.size());
                }
                field(db.nodes); field(db.lines); field(db.shells); field(db.hg);
            }
        }
        // v6.1 extension. Offsets and column pitches follow from the
        // fingerprinted topology. Legacy payloads have no extra bytes.
        if (!s.ext_history.empty()) {
            std::uint32_t tag=0x31545845; // EXT1
            io(&tag,sizeof(tag));
            if (tag!=0x31545845) throw std::runtime_error("Invalid v6 history extension");
            field(s.ext_history);
        }
        if (!s.node_temp.empty() || !s.node_pore_pressure.empty()) {
            std::uint32_t tag=0x3158504d; // MPX1
            io(&tag,sizeof(tag));
            if (tag!=0x3158504d) throw std::runtime_error("Invalid v6 multiphysics extension");
            field(s.node_temp); field(s.plastic_heat); field(s.thermal_lag);
            field(s.node_pore_pressure); field(s.vertical_effective_reference);
        }
    }
}

} // namespace structural_detail

template<class T>
void save_structural_checkpoint(const std::string& path, const StructuralState<T>& state) {
    std::ofstream out(path,std::ios::binary);
    checkpoint_detail::Hash h;
    auto write = [&](const void* p, std::size_t bytes) {
        h.add(p,bytes);
        out.write(static_cast<const char*>(p),std::streamsize(bytes));
    };
    const std::uint64_t header[] = {6,sizeof(T),state.setup_hash};
    write("FHYSTR06",8); write(header,sizeof(header));
    structural_detail::payload(state,write);
    out.write(reinterpret_cast<const char*>(&h.value),sizeof(h.value));
    out.close();
    if (!out) throw std::runtime_error("Cannot write structural checkpoint " + path);
}

template<class T>
StructuralState<T> load_structural_checkpoint(const std::string& path, const StructuralModel<T>& m) {
    std::ifstream in(path,std::ios::binary);
    checkpoint_detail::Hash h;
    auto read = [&](void* p, std::size_t bytes) {
        if (!in.read(static_cast<char*>(p),std::streamsize(bytes)))
            throw std::runtime_error("Cannot read structural checkpoint " + path);
        h.add(p,bytes);
    };
    char magic[8];
    std::uint64_t header[3];
    read(magic,8); read(header,sizeof(header));
    if (header[0]<1 || header[0]>6 || (header[0]<5 && !m.contacts.empty()) || std::memcmp(magic,"FHYSTR0",7) ||
        (header[0]<6 && (m.multiphysics.thermal() || m.multiphysics.pore)) ||
        magic[7]!='0'+int(header[0]) || header[1]!=sizeof(T) ||
        (header[0]==1 && (structural_detail::ip_count(m.solid) || !m.rigid_bodies.empty())) ||
        header[2]!=structural_detail::fingerprint(m,header[0]<3,header[0]<4))
        throw std::runtime_error("Incompatible structural checkpoint");
    StructuralState<T> s;
    s.setup_hash=structural_detail::fingerprint(m);
    structural_detail::resize_state(s,m);
    if (m.contact)
        make_contact(m.solid,m.plate,m.has_concrete()).init(s.contact);
    if (!m.contacts.empty()) {
        contact3d::Workspace<T> topology;
        topology.build(m);
        s.contact_springs.resize(topology.queries.size());
        s.rigid_contact.resize(m.rigid_bodies.size());
        s.contact_resultants.resize(m.contacts.size());
    }
    const auto count = s.contact.friction.size();
    structural_detail::payload(s,read,int(header[0]));
    if (header[0]<4) {
        for (const auto& b : m.beams) {
            if (b.mat.elform!=1 || b.mat.cst!=1 || b.mat.inner!=0 || b.mat.nfiber)
                throw std::runtime_error("Incompatible legacy beam section");
        }
    }
    std::uint64_t footer;
    if (!in.read(reinterpret_cast<char*>(&footer),sizeof(footer)) || footer!=h.value ||
        in.peek()!=std::char_traits<char>::eof() || in.bad())
        throw std::runtime_error("Invalid structural checkpoint checksum or length");
    structural_detail::check_state(s,m,count);
    return s;
}

} // namespace fhy
