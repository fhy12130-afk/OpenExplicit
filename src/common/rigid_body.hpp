#pragma once

#include "time_curve.hpp"
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace fhy {

// LS-DYNA global CON1/CON2 constraint numbers, translated to StructuralBC.
inline unsigned char rigid_locks(int con1, int con2) {
    if (con1<0 || con1>7 || con2<0 || con2>7)
        throw std::invalid_argument("Invalid rigid CON1 or CON2");
    const int mask[] = {0,1,2,4,3,6,5,7};
    return static_cast<unsigned char>(mask[con1] | (mask[con2]<<3));
}

// Points contribute the mass of rigid elements. Solid and beam node indices
// add the physical tributary masses of their deformable elements separately.
struct RigidPoint {
    Vec<double> x;
    double mass = 0, grav_mass = mass;
    Vec<double> velocity{}, spin{}, explicit_spin{};
    double rotary=0;
};

struct RigidLoad {
    int axis; // 0..2 force, 3..5 moment
    TimeCurve curve;
    Vec<double> point{};
    bool at_point=false;
};

struct RigidMotion {
    int axis, vad; // 0..2 translation, 3..5 rotation; velocity/accel/displacement
    TimeCurve curve;
    double birth = 0, death = DBL_MAX;
};

struct RigidBodySpec {
    int pid = 0;
    unsigned char locks = 0;
    std::vector<int> solid_nodes, beam_nodes;
    std::vector<RigidPoint> points;
    std::vector<RigidLoad> loads;
    std::vector<RigidMotion> motions;
    Vec<double> v_cm{}, omega{};
    double rotary_inertia = 0; // isotropic contribution from rigid beam ends
};

struct RigidBodyState {
    Vec<double> u_cm{}, v_cm{}, omega{}; // global frame
    double q[4] = {1,0,0,0};            // body to global, scalar first
    Vec<double> force{}, moment{};       // external minus resisting resultants
    Vec<double> contact_moment{};        // previous plate contact about the COM
    Vec<double> angle{};                 // integrated global spin, for VAD=2
};

// Explicit fields keep hashes independent of struct padding and allocations.
template<class Hash>
void hash_rigid(Hash& h, const std::vector<RigidBodySpec>& bodies) {
    if (bodies.empty()) return;
    auto add = [&](const auto& x) { h.add(&x,sizeof(x)); };
    auto field = [&](const auto& x) { add(std::uint64_t(x.size())); h.add(x); };
    add('R'); add(std::uint64_t(bodies.size()));
    for (const auto& b : bodies) {
        add(b.pid); add(b.locks); add(b.v_cm); add(b.omega); add(b.rotary_inertia);
        field(b.solid_nodes); field(b.beam_nodes);
        add(std::uint64_t(b.points.size()));
        for (const auto& p : b.points) { add(p.x); add(p.mass); add(p.grav_mass); }
        for (const auto& p : b.points) {
            if (dot(p.velocity,p.velocity) || dot(p.spin,p.spin)) {
                add('V'); add(p.x); add(p.velocity); add(p.spin); add(p.explicit_spin); add(p.rotary);
            }
        }
        add(std::uint64_t(b.loads.size()));
        for (const auto& f : b.loads) {
            add(f.axis); field(f.curve);
            if (f.at_point) { add('N'); add(f.point); }
        }
        add(std::uint64_t(b.motions.size()));
        for (const auto& d : b.motions) {
            add(d.axis); add(d.vad); add(d.birth); add(d.death); field(d.curve);
        }
    }
}

namespace structural_detail {

namespace rigid_detail {

using V = Vec<double>;

FHY_HD inline double& component(V& x, int k) {
    return k==0 ? x.x : k==1 ? x.y : x.z;
}

template<class T>
FHY_HD inline V fp64(Vec<T> v) { return {double(v.x),double(v.y),double(v.z)}; }

template<class T>
FHY_HD inline Vec<T> cast(V v) { return {T(v.x),T(v.y),T(v.z)}; }

FHY_HD inline V rotate(const double* q, V r, bool inverse=false) {
    const V axis{q[1],q[2],q[3]};
    const V d = cross(axis,r)*(2./(q[0]*q[0]+dot(axis,axis)));
    return r + d*(inverse ? -q[0] : q[0]) + cross(axis,d);
}

// Left multiply by exp(0.5 dt omega_world).
FHY_HD inline void advance(double* q, V w, double dt) {
    const double speed = sqrt(dot(w,w));
    if (speed==0) return;
    const double a = .5*dt*speed;
    const double c = cos(a);
    const V d = w*(sin(a)/speed), v{q[1],q[2],q[3]};
    const V v1 = v*c + d*q[0] + cross(d,v);
    const double s = c*q[0] - dot(d,v);
    const double scale = 1./sqrt(s*s + dot(v1,v1));
    q[0] = s*scale; q[1] = v1.x*scale; q[2] = v1.y*scale; q[3] = v1.z*scale;
}

struct Inertia {
    double xx=0, yy=0, zz=0, xy=0, xz=0, yz=0;

    FHY_HD V apply(V v) const {
        return {xx*v.x+xy*v.y+xz*v.z,xy*v.x+yy*v.y+yz*v.z,xz*v.x+yz*v.y+zz*v.z};
    }

    Inertia inverse() const {
        Inertia c{yy*zz-yz*yz,xx*zz-xz*xz,xx*yy-xy*xy,
                  xz*yz-xy*zz,xy*yz-xz*yy,xy*xz-xx*yz};
        const double det = xx*c.xx+xy*c.xy+xz*c.xz;
        if (!(det>0 && std::isfinite(det)))
            throw std::invalid_argument("Singular rigid inertia");
        return {c.xx/det,c.yy/det,c.zz/det,c.xy/det,c.xz/det,c.yz/det};
    }
};

struct Member { int index; V r; };
struct Law {
    int axis, vad; // -1 for a force or moment
    Curve curve;
    double birth, death;
    V arm{};
};

struct Properties {
    double mass=0, grav_mass=0;
    V center{};
    Inertia J{}, inv{};
    int locks=0;
    int begin=0, end=0, first_law=0, last_law=0;
};

// Solve the free rows of J_world * dw = impulse with given dw on the
// constrained rows. Simply zeroing components after a full inverse would
// produce an incorrect free-axis acceleration for non-principal axes.
FHY_HD inline V increment(const Properties& b, const double* q, V impulse, int lock, V fixed) {
    if (!lock) return rotate(q,b.inv.apply(rotate(q,impulse,true)));
    if (lock==7) return fixed;
    const V axes[] = {{1,0,0},{0,1,0},{0,0,1}};
    const int i = !(lock&1) ? 0 : !(lock&2) ? 1 : 2;
    const V u = rotate(q,axes[i],true), ju = b.J.apply(u);
    const V rhs = rotate(q,impulse,true) - b.J.apply(rotate(q,fixed,true));
    const double a = dot(u,ju), x = dot(u,rhs);
    if (lock==3 || lock==5 || lock==6) return fixed + axes[i]*(x/a);
    const int j = lock==4 ? 1 : 2;
    const V v = rotate(q,axes[j],true);
    const double d = dot(v,b.J.apply(v)), c = dot(v,ju), y = dot(v,rhs);
    const double det = a*d-c*c;
    return fixed + axes[i]*((d*x-c*y)/det) + axes[j]*((a*y-c*x)/det);
}

// Implicit midpoint Euler equation in body coordinates. Taking its dot
// product with w_mid or J*w_mid gives exact conservation of rotational
// energy and squared angular momentum, respectively, up to roundoff.
FHY_HD inline V midpoint(const Inertia& J, V w0, double dt) {
    V w = w0;
    const V axes[] = {{1,0,0},{0,1,0},{0,0,1}};
    for (int it=0; it<12; ++it) {
        const V h = J.apply(w);
        // The midpoint update of J*w is a Cayley rotation. Matching its
        // angle to the quaternion exponential conserves the direction of
        // global angular momentum as well as its magnitude.
        const double w2 = dot(w,w), a = .5*dt*sqrt(w2);
        const double t = tan(a);
        const double scale = a>0 ? .5*dt*(t/a) : .5*dt;
        const double derivative = w2>0 ? (.5*dt*(1.+t*t)-scale)/w2 : 0.;
        const V gyro = cross(w,h);
        const V residual = J.apply(w-w0)+gyro*scale;
        if (dot(residual,residual)==0) break;
        V col[3];
        for (int j=0; j<3; ++j) {
            const V axis = J.apply(axes[j]);
            col[j] = axis+(cross(axes[j],h)+cross(w,axis))*scale
                     + gyro*(derivative*component(w,j));
        }
        const V c = cross(col[1],col[2]);
        const V dw = V{dot(c,residual),dot(cross(col[2],col[0]),residual),
                       dot(cross(col[0],col[1]),residual)}*(1./dot(col[0],c));
        w = w-dw;
        if (dot(dw,dw)<=DBL_EPSILON*DBL_EPSILON*dot(w,w)) break;
    }
    return w;
}

FHY_HD inline void spin(RigidBodyState& s, const Properties& b, int lock, double dt) {
    if (dot(s.omega,s.omega)==0) return;
    if (!lock) {
        const V w0 = rotate(s.q,s.omega,true);
        const V wmid = midpoint(b.J,w0,dt);
        const V global = rotate(s.q,wmid);
        s.angle = s.angle+global*dt;
        advance(s.q,global,dt);
        s.omega = rotate(s.q,wmid*2.-w0);
    } else {
        // A global constraint rotates relative to J. Impose its prescribed
        // rate in the spatial frame at the midpoint of the free drift.
        V w = s.omega;
        if (lock!=7) {
            for (int it=0; it<12; ++it) {
                double q[] = {s.q[0],s.q[1],s.q[2],s.q[3]};
                advance(q,w,.5*dt);
                const V h = rotate(q,b.J.apply(rotate(q,w,true)));
                const V next = s.omega+increment(b,q,cross(h,w)*(.5*dt),lock,{});
                const V diff = next-w;
                w = next;
                if (dot(diff,diff)<=DBL_EPSILON*DBL_EPSILON*dot(w,w)) break;
            }
        }
        s.omega = w*2.-s.omega;
        s.angle = s.angle+w*dt;
        advance(s.q,w,dt);
    }
}

} // namespace rigid_detail

template<class T> struct View;

// Bodies own disjoint member ranges. One work item per body accumulates
// loads in fixed order and updates its members without device-side atomics.
struct RigidView {
    int count;
    const rigid_detail::Properties* properties;
    const rigid_detail::Member* members;
    const rigid_detail::Law* laws;
    const unsigned char* membership;
    RigidBodyState *state, *samples;
    int n_events;
    const double* events;

    FHY_HD bool member(int i) const { return membership && membership[i]; }

    FHY_HD void clip(double start, double& end, double& dt) const {
        int lo = 0, hi = n_events;
        while (lo<hi) {
            const int k = lo+(hi-lo)/2;
            if (events[k]<=start) lo=k+1;
            else hi=k;
        }
        if (lo<n_events && events[lo]<=end+8*DBL_EPSILON*end) {
            end=events[lo];
            dt=end-start;
        }
    }

    template<class T>
    FHY_HD void sync(const View<T>& v, int i, bool move) const {
        using namespace rigid_detail;
        const auto& b = properties[i];
        const auto& s = state[i];
        for (int j=b.begin; j<b.end; ++j) {
            const auto& a = members[j];
            const bool bar = a.index>=v.ns;
            const int n = bar ? a.index-v.ns : a.index;
            const auto& nodes = bar ? v.beam : v.solid;
            const V r = rotate(s.q,a.r);
            nodes.v[n] = cast<T>(s.v_cm+cross(s.omega,r));
            if (move) nodes.u[n] = cast<T>(s.u_cm+(r-a.r));
            if (bar) v.omega[n] = cast<T>(s.omega);
        }
    }

    template<class T>
    FHY_HD void kick(const View<T>& v, int i, bool first) const {
        using namespace rigid_detail;
        const auto& b = properties[i];
        auto& s = state[i];
        const auto& c = *v.clock;
        const auto& k = first ? c.first : c.second;
        const double mid = c.start+.5*c.step.dt;
        const double from = first ? c.start : mid, to = first ? mid : c.step.time;
        const auto applied=v.applied.on_body(i,s.q,b.center,v.curves,first ? c.start : c.step.time);
        V f = k.gravity*b.grav_mass+applied.force, torque=applied.torque;
        if (v.interfaces.rigid) {
            f=f+v.interfaces.rigid[i].force;
            torque=torque+v.interfaces.rigid[i].torque;
        }
        if (v.contact.body_index==i) {
            f=f+fp64(v.contact.plate->force);
            torque=torque+s.contact_moment;
        }
        V resistance{}, couple{};
        if (v.dynamics.rigid) {
            resistance=k.gravity*b.grav_mass+applied.force-f;
            couple=applied.torque-torque;
        }
        for (int j=b.begin; j<b.end; ++j) {
            const auto& a = members[j];
            const bool bar = a.index>=v.ns;
            const int n = bar ? a.index-v.ns : a.index;
            const auto& nodes = bar ? v.beam : v.solid;
            V df = (nodes.load ? fp64(nodes.load[n]) : V{})-fp64(nodes.force[n]);
            if (v.applied.loads) {
                const auto& load=v.applied.loads[a.index];
                df=df+load.force;
                torque=torque+load.torque;
            }
            if (bar) {
                torque = torque + (v.torque ? fp64(v.torque[n]) : V{}) - fp64(v.moment[n]);
                if (v.to_solid) df=df+fp64(v.extra_load(n));
            } else if (v.external) df = df+fp64(v.external[n]);
            if (v.dynamics.rigid) {
                auto r=fp64(nodes.force[n]);
                const int jsolid=bar ? (v.to_solid ? v.to_solid[n] : -1) : n;
                if (v.external && jsolid>=0) r=r-fp64(v.external[jsolid]);
                resistance=resistance+r;
                couple=couple+cross(rotate(s.q,a.r),r);
                if (bar) couple=couple+fp64(v.moment[n]);
            }
            f = f + df;
            torque = torque + cross(rotate(s.q,a.r),df);
        }
        int mask = b.locks;
        V vel{}, spin_rate{};
        for (int j=b.first_law; j<b.last_law; ++j) {
            const auto& law = laws[j];
            const int axis = law.axis%3;
            const bool rot = law.axis>=3;
            if (law.vad<0) {
                V value{};
                component(value,axis)=law.curve.integral(v.curves,from,to)/(to-from);
                if (rot) torque=torque+value;
                else {
                    f=f+value;
                    torque=torque+cross(rotate(s.q,law.arm),value);
                }
            } else if (c.start>=law.birth && c.start<law.death) {
                mask |= 1<<law.axis;
                auto& value = component(rot ? spin_rate : vel,axis);
                if (law.vad==0) {
                    value = first ? law.curve.integral(v.curves,c.start,c.step.time)/c.step.dt
                                  : law.curve.value(v.curves,c.step.time);
                } else if (law.vad==1) {
                    value = component(rot ? s.omega : s.v_cm,axis)
                            + law.curve.integral(v.curves,from,to);
                } else if (first) {
                    value = (law.curve.value(v.curves,c.step.time)
                            - component(rot ? s.angle : s.u_cm,axis))/c.step.dt;
                } else value = component(rot ? s.omega : s.v_cm,axis);
            }
        }
        s.force = f;
        s.moment = torque;
        const V v0=s.v_cm, w0=s.omega;
        s.v_cm = s.v_cm*k.decay + f*(k.impulse/b.mass);
        V base = s.omega*k.decay, fixed{};
        for (int j=0; j<3; ++j) {
            if (mask&(1<<j)) component(s.v_cm,j) = component(vel,j);
            if (mask&(8<<j)) component(fixed,j) = component(spin_rate,j)-component(base,j);
        }
        s.omega = base + increment(b,s.q,torque*k.impulse,mask>>3,fixed);
        for (int j=0; j<3; ++j)
            if (mask&(8<<j)) component(s.omega,j) = component(spin_rate,j);
        if (v.dynamics.rigid) {
            // Sum external load, drag and actuator impulses. Contact and
            // attached-element resistance are internal to the whole model.
            const double half=.5*c.step.dt;
            const V rate=first ? s.v_cm : v0, angular=first ? s.omega : w0;
            const V dp=(s.v_cm-v0)*b.mass;
            const V dh=rotate(s.q,b.J.apply(rotate(s.q,s.omega-w0,true)));
            // Use the same drift rates for both sides of each internal
            // impulse. Only a prescribed velocity jump needs its kick mean.
            V linear=rate, spin_rate_work=angular;
            V mean_v=(s.v_cm+v0)*.5, mean_w=(s.omega+w0)*.5;
            for (int j=0; j<3; ++j) {
                if (mask&(1<<j)) component(linear,j)=component(mean_v,j);
                if (mask&(8<<j)) component(spin_rate_work,j)=component(mean_w,j);
            }
            v.dynamics.rigid[i]+=dot(dp,linear)+dot(dh,spin_rate_work)
                                 +half*(dot(resistance,rate)+dot(couple,angular));
        }
        sync(v,i,false);
        if (v.contact.body_index==i) v.contact.sync_plate();
    }

    template<class T>
    FHY_HD void drift(const View<T>& v, int i) const {
        using namespace rigid_detail;
        const auto& b = properties[i];
        auto& s = state[i];
        const auto& c = *v.clock;
        s.u_cm = s.u_cm+s.v_cm*c.step.dt;
        int mask = b.locks;
        for (int j=b.first_law; j<b.last_law; ++j) {
            const auto& d = laws[j];
            if (d.vad<0 || c.start<d.birth || c.start>=d.death) continue;
            mask |= 1<<d.axis;
            if (d.axis<3 && d.vad==2)
                component(s.u_cm,d.axis) = d.curve.value(v.curves,c.step.time);
        }
        spin(s,b,mask>>3,c.step.dt);
        sync(v,i,true);
    }

    FHY_HD void record(int i, int slot) const {
        samples[std::size_t(slot)*count+i] = state[i];
    }
};

} // namespace structural_detail
} // namespace fhy
