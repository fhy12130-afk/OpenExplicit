#pragma once

#include "beam_hl.hpp"
#include "discrete.hpp"
#include "shell.hpp"
#include "cbis.hpp"
#include "rigid_contact.hpp"
#include "contact_types.hpp"
#include "dynain_io.hpp"
#include "rigid_body.hpp"
#include "surface_load.hpp"
#include <cstdint>
#include <unordered_map>

namespace fhy {

struct SharedNode { int solid, beam; };

template<class T>
struct PointMass { int node; T mass; int pid=0; };

struct SectionPlane {
    Vec<double> point, normal;
    int psid = 0;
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
    std::vector<unsigned char> initial_solid_alive;
    std::vector<BeamState<T>> initial_beam_data;
    // Empty tables use cfg for all elements. Otherwise IDs index the table.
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

template<class T>
struct StructuralState {
    std::uint64_t setup_hash = 0;
    Step step{};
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
    std::vector<RigidBodyState> rigid_bodies;
};

struct SectionForce {
    double concrete_axial_force, rebar_axial_force; // positive in compression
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
    StructuralState<T> state;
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
