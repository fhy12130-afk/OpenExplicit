#pragma once

#include "structural_model.hpp"
#include <algorithm>
#include <cfloat>
#include <climits>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace fhy {
namespace structural_detail {

struct RigidWorkspace {
    std::vector<rigid_detail::Properties> properties;
    std::vector<rigid_detail::Member> members;
    std::vector<rigid_detail::Law> laws;
    std::vector<unsigned char> membership;
    std::vector<RigidBodyState> samples;
    std::vector<double> events;

    template<class T>
    void setup(const StructuralModel<T>& m, StructuralState<T>& s,
               const std::vector<Vec<T>>& x, const std::vector<T>& solid_mass,
               const std::vector<T>& beam_mass, const std::vector<T>& solid_gravity,
               const std::vector<T>& beam_gravity, bool restart, int capacity,
               std::vector<TimePoint>& curves) {
        using namespace rigid_detail;
        if (m.rigid_bodies.empty()) return;
        if (m.rigid_bodies.size()>INT_MAX) throw std::length_error("Too many rigid bodies");
        const int ns = int(x.size());
        membership.resize(x.size()+m.beam_x.size());
        std::vector<double> rotary(m.beam_x.size());
        for (std::size_t e=0; e<m.beams.size(); ++e) {
            const auto& beam = m.beams[e];
            const auto chord = m.beam_x[beam.b]-m.beam_x[beam.a];
            const double mass = m.restart_beam_mass.empty() ?
                double(beam.mat.rho)*beam.mat.area()*std::sqrt(double(dot(chord,chord))) : m.restart_beam_mass[e];
            const double r = .5*mass*beam_gyration2(beam.mat);
            rotary[beam.a] += r;
            rotary[beam.b] += r;
        }
        for (std::size_t e=0; e<m.shells.size(); ++e) {
            const auto& h=m.shells[e];
            const auto& history=s.shell_state[e];
            const double r=double(h.mat.rho)*h.h*history.area*shell_gyration2(h,history)/h.count;
            for (int a=0; a<h.count; ++a) rotary[h.node[a]]+=r;
        }
        std::vector<int> shared;
        if (!m.shared_nodes.empty()) {
            shared.assign(ns,-1);
            for (const auto pair : m.shared_nodes) shared[pair.solid]=pair.beam;
        }
        const auto finite = [](V a) {
            return std::isfinite(a.x) && std::isfinite(a.y) && std::isfinite(a.z);
        };
        properties.resize(m.rigid_bodies.size());
        s.rigid_centers.resize(properties.size());
        if (!restart) s.rigid_bodies.resize(properties.size());
        samples.resize(capacity*properties.size());
        for (std::size_t i=0; i<properties.size(); ++i) {
            const auto& body = m.rigid_bodies[i];
            auto& b = properties[i];
            auto& state = s.rigid_bodies[i];
            if (body.locks>=64 || !finite(body.v_cm) || !finite(body.omega) ||
                !(body.rotary_inertia>=0 && std::isfinite(body.rotary_inertia)))
                throw std::invalid_argument("Invalid rigid locks, inertia or initial velocity");
            b.locks = body.locks;
            auto add = [&](V p, double mass, double gravity) {
                if (!finite(p) || !(mass>=0 && std::isfinite(mass) &&
                                    gravity>=0 && std::isfinite(gravity)))
                    throw std::invalid_argument("Invalid rigid point mass or position");
                b.center = b.center+p*mass;
                b.mass += mass; b.grav_mass += gravity;
            };
            for (const auto& pt : body.points) add(pt.x,pt.mass,pt.grav_mass);
            b.begin = int(members.size());
            auto attach = [&](int n, bool beam) {
                if (n<0 || n>=int(beam ? m.beam_x.size() : x.size()))
                    throw std::invalid_argument("Invalid rigid member index");
                const int id = n+(beam ? ns : 0);
                if (membership[id]) throw std::invalid_argument("Duplicate rigid member");
                membership[id] = 1;
                const V pos = fp64(beam ? m.beam_x[n] : x[n]);
                const auto& gravity = beam ? beam_gravity : solid_gravity;
                const T mass = beam ? beam_mass[n] : solid_mass[n];
                add(pos,mass,gravity.empty() ? mass : gravity[n]);
                members.push_back({id,pos});
            };
            for (int n : body.solid_nodes) {
                if (!shared.empty() && shared.at(n)>=0) attach(shared[n],true);
                else attach(n,false);
            }
            for (int n : body.beam_nodes) attach(n,true);
            b.end = int(members.size());
            if (!(b.mass>0 && std::isfinite(b.mass) && std::isfinite(b.grav_mass)))
                throw std::invalid_argument("Invalid rigid body mass");
            b.center = b.center*(1./b.mass);
            s.rigid_centers[i]=b.center;
            auto& J = b.J;
            J.xx = J.yy = J.zz = body.rotary_inertia;
            auto inertia = [&](V r, double mass, double spin) {
                J.xx += mass*(r.y*r.y+r.z*r.z)+spin;
                J.yy += mass*(r.x*r.x+r.z*r.z)+spin;
                J.zz += mass*(r.x*r.x+r.y*r.y)+spin;
                J.xy -= mass*r.x*r.y;
                J.xz -= mass*r.x*r.z;
                J.yz -= mass*r.y*r.z;
            };
            for (const auto& pt : body.points) inertia(pt.x-b.center,pt.mass,0);
            V momentum{}, angular{};
            if (!restart) for (const auto& pt : body.points) {
                const V mv=pt.velocity*pt.mass;
                momentum=momentum+mv;
                // An INITIAL_VELOCITY[_NODE] angular field adds spin about
                // the CoM. GENERATION already includes this orbital velocity.
                const auto r=pt.x-b.center;
                angular=angular+cross(r,mv+cross(pt.explicit_spin,r)*pt.mass)+pt.spin*pt.rotary;
            }
            for (int j=b.begin; j<b.end; ++j) {
                auto& a = members[j];
                a.r = a.r-b.center;
                const bool bar = a.index>=ns;
                const int n = bar ? a.index-ns : a.index;
                const double mass = bar ? beam_mass[n] : solid_mass[n];
                inertia(a.r,mass,bar ? rotary[n] : 0.);
                if (!restart) {
                    const V mv = fp64(bar ? s.beam_v[n] : s.solid_v[n])*mass;
                    momentum = momentum+mv;
                    angular = angular+cross(a.r,mv);
                    if (bar) angular = angular+fp64(s.beam_omega[n])*rotary[n];
                }
            }
            // A collinear nodal cluster has a null spin about its own axis.
            const double trace = J.xx+J.yy+J.zz;
            const double eps = 64*DBL_EPSILON*(trace>0 ? trace : b.mass);
            J.xx += eps; J.yy += eps; J.zz += eps;
            b.inv = J.inverse();

            if (body.loads.size()+body.motions.size()+laws.size()>INT_MAX ||
                events.size()+2*body.motions.size()>INT_MAX)
                throw std::length_error("Too many rigid loads or motions");
            b.first_law = int(laws.size());
            for (const auto& f : body.loads) {
                if (f.axis<0 || f.axis>=6 || f.curve.empty())
                    throw std::invalid_argument("Invalid rigid load");
                laws.push_back({f.axis,-1,append(curves,f.curve),0,DBL_MAX,
                                f.at_point ? f.point-b.center : V{}});
            }
            for (const auto& d : body.motions) {
                if (d.axis<0 || d.axis>=6 || d.vad<0 || d.vad>2 || d.curve.empty() ||
                    !(std::isfinite(d.birth) && std::isfinite(d.death) && d.birth<d.death))
                    throw std::invalid_argument("Invalid rigid motion or time window");
                for (int j=b.first_law; j<int(laws.size()); ++j) {
                    const auto& f = laws[j];
                    if (f.vad>=0 && f.axis==d.axis && f.birth<d.death && d.birth<f.death)
                        throw std::invalid_argument("Overlapping rigid motions");
                }
                laws.push_back({d.axis,d.vad,append(curves,d.curve),d.birth,d.death});
                if (d.birth>0) events.push_back(d.birth);
                if (d.death>0 && d.death<DBL_MAX) events.push_back(d.death);
            }
            b.last_law = int(laws.size());
            if (restart) continue;
            // Project supplied nodal velocities to the rigid subspace unless
            // an explicit body velocity was provided. Respect active controls
            // before the initial zero-duration constitutive evaluation.
            state.v_cm = dot(body.v_cm,body.v_cm)>0 ? body.v_cm : momentum*(1./b.mass);
            state.omega = dot(body.omega,body.omega)>0 ? body.omega : b.inv.apply(angular);
            for (int k=0; k<3; ++k) {
                if (b.locks&(1<<k)) component(state.v_cm,k)=0;
                if (b.locks&(8<<k)) component(state.omega,k)=0;
            }
            for (int j=b.first_law; j<b.last_law; ++j) {
                const auto& d = laws[j];
                if (d.vad<0 || d.vad==1 || d.birth>0 || d.death<=0) continue;
                component(d.axis>=3 ? state.omega : state.v_cm,d.axis%3) =
                    d.vad==0 ? d.curve.value(curves.data(),0) : d.curve.initial_rate(curves.data());
            }
            for (int j=b.begin; j<b.end; ++j) {
                const auto& a = members[j];
                const auto speed = cast<T>(state.v_cm+cross(state.omega,a.r));
                if (a.index>=ns) {
                    s.beam_v[a.index-ns] = speed;
                    s.beam_omega[a.index-ns] = cast<T>(state.omega);
                } else s.solid_v[a.index] = speed;
            }
        }
        std::sort(events.begin(),events.end());
        events.erase(std::unique(events.begin(),events.end()),events.end());
    }

    template<class Map>
    RigidView view(Map& map, std::vector<RigidBodyState>& state) {
        return {int(properties.size()),map(properties),map(members),map(laws),map(membership),
                map(state),map(samples),int(events.size()),map(events)};
    }
};

} // namespace structural_detail
} // namespace fhy
