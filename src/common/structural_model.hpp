#pragma once

#include "beam_hl.hpp"
#include "multiphysics/config.hpp"
#include "unified_state.hpp"
#include "implicit/eigen_mode.hpp"
#include "discrete.hpp"
#include "shell.hpp"
#include "cbis.hpp"
#include "rigid_contact.hpp"
#include "contact_types.hpp"
#include "database_state.hpp"
#include "checkpoint.hpp"
#include "output_schedule.hpp"
#include "rigid_body.hpp"
#include "surface_load.hpp"
#include <array>
#include <cstdint>
#include <map>
#include <unordered_map>

namespace fhy {

struct SharedNode { int solid, beam; };

// Directional contact pass, slave node and ordered host NIDs. The local
// face index can change when an updated mesh exposes interior segments.
struct RestartSpring {
    int group, domain, nid, host[4], side;
    Vec<double> slip;
};

template<class T>
struct PointMass { int node; T mass; int pid=0; };

struct SectionPlane {
    Vec<double> point, normal;
    int psid = 0;
    int secid = 0;
};

// Output-only metadata. IDs are those of the original deck, even after
// partitioning, rigid body merging and shared-node compaction.
struct RigidCell {
    int eid, pid, vtk_type;
    std::vector<int> nodes;
};
struct RigidMesh {
    int pid = 0;
    std::vector<int> node_ids;
    std::vector<Vec<double>> points; // legacy plate only
    std::vector<RigidCell> cells;
};

struct DatabaseConfig {
    bool enabled = false;
    double dt[8]{}; // GLSTAT, MATSUM, SPCFORC, RCFORC, RBDOUT, NODOUT, SECFORC, ELOUT
    std::vector<int> nodes, solids, beams, shells, section_ids;
    std::map<int,std::vector<int>> spc_sets;
    std::map<int,std::vector<unsigned char>> spc_masks;
};

enum StructuralBC : unsigned char {
    FixX = 1, FixY = 2, FixZ = 4, FixRX = 8, FixRY = 16, FixRZ = 32
};

struct PrescribedMotion {
    int node, axis; // 0,1,2 = x,y,z. For beams 3,4,5 prescribe rotations (rad).
    TimeCurve displacement;
    bool velocity = false; // If set, the supplied ordinates are rates (VAD=0).
};

// Coordinates are in the same translated reference frame as Mesh::Y0.
// Displacement curves hold their endpoint values outside their tabulated span.
template<class T>
struct StructuralModel {
    SolverConfig cfg{};
    ImplicitConfig implicit{};
    // The final procedure owns this model. A static first step has its own
    // loading and constraints on the same ordered mesh and material domains.
    std::shared_ptr<const StructuralModel<T>> preload;
    std::map<int,double> part_rayleigh_alpha, part_rayleigh_beta;

    bool has_rayleigh() const {
        return cfg.rayleigh_alpha || cfg.rayleigh_beta ||
               !part_rayleigh_alpha.empty() || !part_rayleigh_beta.empty();
    }
    double alpha_for(int pid) const {
        const auto it=part_rayleigh_alpha.find(pid);
        return it==part_rayleigh_alpha.end()?cfg.rayleigh_alpha:it->second;
    }
    double beta_for(int pid) const {
        const auto it=part_rayleigh_beta.find(pid);
        return it==part_rayleigh_beta.end()?cfg.rayleigh_beta:it->second;
    }
    MultiphysicsConfig multiphysics{};
    Mesh<T> solid{};
    std::vector<Vec<T>> beam_x;
    std::vector<BeamElement<T>> beams;
    // Shells, lines and concentrated masses all index the six-DOF beam_x
    // domain. A shared solid corner is a mirror of one such node.
    std::vector<ShellElement<T>> shells;
    std::vector<DiscreteElement<T>> discrete;
    std::vector<PointMass<T>> point_masses;
    std::vector<SharedNode> shared_nodes;
    std::vector<int> shell_ids, shell_part_id, discrete_ids, discrete_part_id;
    std::vector<TimePoint> beam_tables;
    AppliedLoads applied;
    // Optional nodal fields. Empty solid_bc inherits Bottom/LockX/LockZ from
    // the mesh. Top is a surface label, motion is prescribed explicitly.
    std::vector<unsigned char> solid_bc, beam_bc;
    std::vector<PrescribedMotion> solid_motion, beam_motion;
    std::vector<Vec<T>> solid_v, beam_v, beam_omega, beam_load, beam_torque;
    std::string initial_stress_solid, initial_stress_beam;
    std::vector<int> beam_ids; // optional external EIDs for dynain
    std::vector<int> beam_guide_ids; // external orientation nodes, 0 if absent
    bool cbis = false;
    int ncoup = 2;
    bool contact = false;
    RigidPlate<T> plate{};
    TimeCurve plate_uy, plate_vy;
    TimeCurve damping_global, load_body_y; // 1/s, signed acceleration (m/s^2)
    double dt2ms = 0;
    int beam_probe = 0;
    std::vector<double> section_y;
    // Optional export metadata and cold-start histories in local element order.
    std::vector<int> solid_part_id, beam_part_id;
    std::vector<State<T>> initial_solid_data;
    std::vector<State<T>> initial_solid_ip_data; // same compact order as solid_ip_state
    std::vector<unsigned char> initial_solid_alive;
    std::vector<BeamState<T>> initial_beam_data;
    std::vector<ShellState<T>> initial_shell_data;
    std::vector<unsigned char> initial_beam_alive, initial_shell_alive;
    // An updated-geometry dynamic restart retains the original lumped
    // inertia, including contributions from subsequently eroded elements.
    std::vector<T> restart_solid_mass, restart_beam_mass, restart_shell_mass;
    std::vector<double> restart_solid_scale, restart_beam_scale, restart_shell_scale;
    std::vector<RestartSpring> restart_springs;
    std::map<int,Vec<double>> restart_contact_reference;
    std::vector<T> initial_discrete_plastic;
    // Empty tables use cfg for all elements. Otherwise IDs index the table.
    std::map<int,SectionLaw> beam_jc, shell_jc;
    std::map<int,Laminate> laminates;
    std::map<int,RubberConfig> shell_rubber;
    std::map<int,std::vector<T>> initial_solid_ext, initial_beam_ext, initial_shell_ext;
    std::vector<SolverConfig> solid_materials;
    std::vector<int> solid_material_id, solid_ids;
    TimeCurve load_body_x, load_body_z;
    int load_body_psid = 0;
    std::unordered_map<int,std::vector<int>> part_sets;
    std::vector<SectionPlane> section_planes;
    std::vector<RigidBodySpec> rigid_bodies;
    int contact_body = -1; // optional index into rigid_bodies, otherwise the M3 plate

    std::vector<ContactSpec> contacts;
    std::vector<std::pair<int,ContactFace>> rigid_contact_faces;
    std::vector<std::pair<int,ContactPoint>> rigid_contact_nodes;

    std::vector<int> solid_node_ids, beam_node_ids, point_mass_ids;
    std::vector<std::pair<int,Vec<double>>> extra_nodes;
    std::vector<RigidMesh> rigid_meshes;
    RigidMesh plate_mesh;
    int plate_contact_id=0;
    bool plate_is_slave=false;
    DatabaseConfig database;
    double plot_dt = 0;
    bool springback = false;
    std::string title;
    // Import metadata in external node/element numbering, before partitioning.
    std::map<std::string,std::vector<int>> named_node_sets, named_element_sets;
    std::map<std::string,int> named_part_ids;
    bool reference_steel = false;

    const SolverConfig& material(int e) const {
        if (solid_materials.empty()) return cfg;
        return solid_materials.at(solid_material_id.empty() ? 0 : solid_material_id.at(e));
    }
    bool has_concrete() const {
        if (solid_materials.empty()) return cfg.material==MaterialModel::KCConcrete || cfg.material==MaterialModel::CSCM;
        for (const auto& c : solid_materials)
            if (c.material==MaterialModel::KCConcrete || c.material==MaterialModel::CSCM) return true;
        return false;
    }
};

struct SubcycleStats {
    bool enabled=false;
    int max_ratio=1;
    std::array<std::uint64_t,5> tier_counts{}; // live elements by log2(ratio)
    std::uint64_t evaluations=0;
    double eval_savings_pct=0;
    std::string diagnostic;
};

template<class T>
const char* subcycle_incompatibility(const StructuralModel<T>& m) {
    if (m.preload || m.implicit.enabled || m.implicit.post_modal) return "implicit or modal analysis";
    if (m.multiphysics.thermal() || m.multiphysics.pore) return "multiphysics";
    if (m.contact || !m.contacts.empty()) return "contact";
    if (m.cbis) return "CBIS";
    if (m.solid.nodes.empty() || !m.beam_x.empty() || !m.beams.empty() || !m.shells.empty() ||
        !m.discrete.empty() || !m.point_masses.empty()) return "requires a solid mesh without shell or line nodes";
    if (m.cfg.assembly!=AssemblyMode::Gather) return "requires Gather assembly";
    return nullptr;
}

template<class T>
bool subcycle_requested(const StructuralModel<T>& m) {
    return m.cfg.subcycle_max_ratio>1 && !subcycle_incompatibility(m);
}

template<class T>
struct StructuralState : HistoryPool<T> {
    // Synchronized macro boundaries retain the force split, including
    // viscous tractions that cannot be reconstructed from final velocities.
    std::vector<Vec<T>> subcycle_force;
    std::vector<double> subcycle_stable;
    std::uint64_t setup_hash = 0;
    Step step{};
    UnifiedState unified{};
    // Solid node order. No field buffers or history records in a dry mechanical run.
    std::vector<T> node_temp, node_pore_pressure, vertical_effective_reference;
    std::vector<double> plastic_heat; // cumulative converted work, J/node
    std::vector<T> thermal_lag; // local plastic heating since the last stress update
    std::vector<Vec<T>> beam_rotation;
    std::vector<BlastPulse> blast_pulses; // fitted on the original reference faces
    std::vector<Vec<T>> solid_u, solid_v, solid_force, contact_force;
    std::vector<Vec<T>> beam_u, beam_v, beam_omega, beam_force, beam_moment;
    std::vector<State<T>> solid_state;
    std::vector<BeamState<T>> beam_state;
    std::vector<ShellState<T>> shell_state;
    std::vector<DiscreteState<T>> discrete_state;
    std::vector<unsigned char> solid_alive, beam_alive, shell_alive;
    // Effective / physical mass per element. Retained on erosion and restart.
    std::vector<double> solid_scale, beam_scale, shell_scale;
    ContactHistory<T> contact;
    std::vector<ContactSpring<T>> contact_springs;
    std::vector<ContactWrench> rigid_contact;
    std::vector<Vec<double>> contact_resultants;
    std::vector<State<T>> solid_ip_state; // compact, only multi-point elements
    DatabaseState dynamics;
    std::vector<RigidBodyState> rigid_bodies;
    std::vector<Vec<double>> rigid_centers; // rebuilt on restart, includes attached nodal masses
};

template<class T>
int shell_history_width(const StructuralModel<T>& m,int e) {
    return m.laminates.count(e) ? Laminate::slots : m.shell_rubber.count(e) ? 9 :
           m.shell_jc.count(e) ? 5 : 0;
}

template<class T>
shell_detail::Gauss shell_rule(const StructuralModel<T>& m,int e,int k) {
    const auto it=m.laminates.find(e);
    return shell_rule(m.shells[e],k,it==m.laminates.end() ? nullptr : &it->second);
}

// The fixed legacy record remains unchanged for v6 checkpoints and for
// models without extended history. Laminate stresses live in the pool.
template<class T>
ShellPoint<T> shell_point(const StructuralModel<T>& m,const StructuralState<T>& s,int e,int k) {
    if (!m.laminates.count(e)) return s.shell_state[e].ip[k];
    const int offset=m.solid.element_count()+int(m.beams.size())+e;
    return ply_point(s.point(offset,Laminate::slots).ip(k));
}

// For a fracturing metal the scalar history channel carries the most
// damaged point (including a deleted point). Otherwise it carries epsp.
template<class T>
T jc_peak(const StructuralState<T>& s,int e,int n) {
    T peak=0;
    for (int k=0;k<n;++k) peak=std::max(peak,s.ext_value(e,k,1));
    return peak;
}

template<class T>
T solid_scalar(const StructuralModel<T>& m,const StructuralState<T>& s,int e) {
    const auto& law=m.material(e);
    if (law.material==MaterialModel::JohnsonCook && law.extended().jc.deletable())
        return jc_peak(s,e,std::max(1,solid_extra_ips(m.solid.form(e))));
    return s.solid_state[e].epsp;
}

struct PointMotion { Vec<double> u, v; };

// Physical element masses used for output and stage transfer. The scale
// applied by DT2MS is a separate, evolving field in StructuralState.
template<class T>
T reference_solid_mass(const StructuralModel<T>& m,std::size_t e) {
    if (!m.restart_solid_mass.empty()) return m.restart_solid_mass.at(e);
    const auto& a=m.solid;
    const auto reference=[&](int i) { return Vec<T>{a.X0[i],a.Y0[i],a.Z0[i]}; };
    Vec<T> x[8]{};
    const auto origin=reference(a.nodes[e]);
    for (int j=1; j<a.corners(int(e)); ++j) x[j]=reference(a.nodes[j*a.element_count()+e])-origin;
    const auto& cfg=m.material(int(e));
    const T rho=T(cfg.material==MaterialModel::KCConcrete ? cfg.kc.rho : cfg.rho);
    return solid_geometry(a.form(int(e)),x).volume*rho;
}

template<class T>
T reference_beam_mass(const StructuralModel<T>& m,std::size_t e) {
    if (!m.restart_beam_mass.empty()) return m.restart_beam_mass.at(e);
    const auto& b=m.beams[e];
    const auto chord=m.beam_x[b.b]-m.beam_x[b.a];
    return beam_mass(b,root(dot(chord,chord)));
}

template<class T>
T reference_shell_mass(const StructuralModel<T>& m,const StructuralState<T>& s,std::size_t e) {
    if (!m.restart_shell_mass.empty()) return m.restart_shell_mass.at(e);
    const auto& h=m.shells[e];
    return h.mat.rho*h.h*s.shell_state[e].area;
}

template<class T>
PointMotion rigid_point_motion(const StructuralModel<T>& m, const StructuralState<T>& s,
                               std::size_t i, Vec<double> reference) {
    const auto& b=s.rigid_bodies.at(i);
    Vec<double> center{};
    if (i<s.rigid_centers.size()) center=s.rigid_centers[i];
    else {
        double mass=0;
        for (const auto& p : m.rigid_bodies.at(i).points) {
            center=center+p.x*p.mass;
            mass+=p.mass;
        }
        if (mass>0) center=center*(1/mass);
    }
    const auto arm=reference-center;
    const auto rotated=structural_detail::rigid_detail::rotate(b.q,arm);
    return {b.u_cm+(rotated-arm),b.v_cm+cross(b.omega,rotated)};
}

template<class T>
PointMotion plate_point_motion(const StructuralModel<T>& m, const StructuralState<T>& s,
                               Vec<double> reference) {
    const auto& p=s.contact.plate;
    const double c=std::cos(double(p.theta_z)), d=std::sin(double(p.theta_z));
    const double x=reference.x-m.plate.center.x, y=reference.y-m.plate.center.y;
    const double rx=c*x-d*y, ry=d*x+c*y;
    return {{rx-x,p.uy+(ry-y),0},{-p.omega_z*ry,p.vy+p.omega_z*rx,0}};
}

struct SectionForce {
    double concrete_axial_force, rebar_axial_force; // positive in compression
    Vec<double> force{}, moment{}, centroid{}; // positive-side cut nodes, translated frame
};

// Synchronous host observer. References expire on return from append.
template<class T>
struct StructuralOutput {
    OutputSchedule schedule{};
    RuntimeControl* control=nullptr; // host only, polled at completed step/batch boundaries
    bool plot_energy=false;
    // General observers may inspect any field. The standard file writers
    // opt in to transferring only the arrays used by the selected tables.
    virtual bool needs_full_state() const { return true; }
    virtual void append(const StructuralState<T>& state, const std::vector<SectionForce>& sections,
                        unsigned mask)=0;
    virtual ~StructuralOutput()=default;
};

template<class T>
struct StructuralSample {
    double step, time, dt;
    Vec<double> beam_u, beam_force, beam_moment;
    PlateState<T> plate;
    std::vector<SectionForce> sections;
    Vec<double> applied_force{};
    std::vector<RigidBodyState> rigid_bodies;
    std::vector<Vec<double>> contact_resultants;
};

template<class T>
struct StructuralResult {
    SubcycleStats subcycling;
    StructuralState<T> state;
    std::vector<EigenMode> modes;
    std::vector<double> intact_frequencies;
    std::vector<double> load_factors;
    double max_arc_residual=0;
    std::string implicit_solver;
    std::vector<StructuralSample<T>> samples;
    double physical_mass = 0, added_mass = 0;
    std::vector<T> solid_mass, beam_mass; // final effective lumped nodal masses
    std::size_t device_bytes = 0;
    double loop_seconds = 0;
    std::vector<Vec<double>> peak_contact_force;
    std::vector<int> exposed_contacts;
    double peak_normal_force = 0; // over all cycles of this invocation
};

} // namespace fhy
