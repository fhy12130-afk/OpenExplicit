#pragma once
#include "common/structural_model.hpp"
#include <cstdint>
#include <cstring>

namespace test_detail {
using namespace fhy;

inline void require(bool ok, const char* why) {
    if (!ok) throw std::runtime_error(why);
}

template<class U>
void exact(const std::vector<U>& a, const std::vector<U>& b, const char* why) {
    require(a.size()==b.size() && (a.empty() ||
            !std::memcmp(a.data(),b.data(),a.size()*sizeof(U))),why);
}

template<class T>
void exact_state(const StructuralState<T>& a, const StructuralState<T>& b) {
    require(a.setup_hash==b.setup_hash && !std::memcmp(&a.step,&b.step,sizeof(Step)),
            "structural restart clock");
    exact(a.blast_pulses,b.blast_pulses,"restart blast pulses");
    exact(a.solid_u,b.solid_u,"restart u"); exact(a.solid_v,b.solid_v,"restart v");
    exact(a.solid_force,b.solid_force,"restart solid force");
    exact(a.contact_force,b.contact_force,"restart contact force");
    exact(a.beam_u,b.beam_u,"restart beam u"); exact(a.beam_v,b.beam_v,"restart beam v");
    exact(a.beam_omega,b.beam_omega,"restart beam omega");
    exact(a.beam_force,b.beam_force,"restart beam force");
    exact(a.beam_moment,b.beam_moment,"restart moment");
    exact(a.solid_alive,b.solid_alive,"restart solid deletion");
    exact(a.beam_alive,b.beam_alive,"restart beam deletion");
    exact(a.solid_scale,b.solid_scale,"restart solid scaling");
    exact(a.beam_scale,b.beam_scale,"restart beam scaling");
    exact(a.beam_state,b.beam_state,"restart beam history");
    exact(a.shell_state,b.shell_state,"restart shell history");
    exact(a.shell_scale,b.shell_scale,"restart shell scaling");
    exact(a.shell_alive,b.shell_alive,"restart shell deletion");
    exact(a.discrete_state,b.discrete_state,"restart discrete history");
    exact(a.solid_state,b.solid_state,"restart solid history");
    exact(a.solid_ip_state,b.solid_ip_state,"restart integration points");
    exact(a.rigid_bodies,b.rigid_bodies,"restart rigid state");
    exact(a.contact.friction,b.contact.friction,"restart tangential spring");
    exact(a.contact.reverse_host,b.contact.reverse_host,"restart reverse host");
    require(!std::memcmp(&a.contact.plate,&b.contact.plate,sizeof(a.contact.plate)),
            "restart plate");
}

} // namespace test_detail
