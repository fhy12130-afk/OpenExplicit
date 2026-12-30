#pragma once

#include "beam_hl.hpp"
#include "cbis.hpp"
#include "rigid_contact.hpp"
#include "dynain_io.hpp"

namespace fhy {

struct TimePoint { double time, value; };
using TimeCurve = std::vector<TimePoint>;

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
};

template<class T>
struct StructuralState {
    std::uint64_t setup_hash = 0;
    Step step{};
    std::vector<Vec<T>> solid_u, solid_v, solid_force, contact_force;
    std::vector<Vec<T>> beam_u, beam_v, beam_omega, beam_force, beam_moment;
    std::vector<State<T>> solid_state;
    std::vector<BeamState<T>> beam_state;
    std::vector<unsigned char> solid_alive, beam_alive;
    // Effective / physical mass per element. Retained on erosion and restart.
    std::vector<double> solid_scale, beam_scale;
    ContactHistory<T> contact;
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
};

template<class T>
struct StructuralResult {
    StructuralState<T> state;
    std::vector<StructuralSample<T>> samples;
    double physical_mass = 0, added_mass = 0;
    std::vector<T> solid_mass, beam_mass; // final effective lumped nodal masses
    std::size_t device_bytes = 0;
    double loop_seconds = 0;
    double peak_normal_force = 0; // over all cycles of this invocation
};

} // namespace fhy
