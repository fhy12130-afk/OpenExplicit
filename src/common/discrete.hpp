#pragma once

#include "beam_hl.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace fhy {

// kind is the number in MAT_Sxx. All curves refer to the packed material
// table shared by the structural host and device views.
template<class T>
struct DiscreteElement {
    int a{}, b{}, dro{}, kind=1, ctf=1;
    T scale=T(1), pf{}, offset{}, k{};
    structural_detail::Curve curve{}, rate_scale{}; // optional S04 relative-rate multiplier
};

template<class T>
struct DiscreteState {
    T length{}, extension{}, rate{}, force{}, plastic{}; // length = reference chord norm
};

template<class T>
DiscreteState<T> make_discrete_state(const DiscreteElement<T>& e,Vec<T> chord) {
    const T length=root(dot(chord,chord));
    if (!(std::isfinite(length) && e.a!=e.b && e.dro>=0 && e.dro<=3 &&
          std::isfinite(e.scale) && std::isfinite(e.pf) && std::isfinite(e.offset) &&
          std::isfinite(e.k) && e.k>=0 && (e.kind!=8 || e.ctf==1 || e.ctf==-1) &&
          (e.kind==1 || e.kind==2 || e.kind==4 || e.kind==5 || e.kind==8)))
        throw std::invalid_argument("Invalid discrete element");
    return {length};
}

// Bounds on |dF/dx| and |dF/dv| for explicit stability. A relative-rate
// multiplier affects both bounds, including where the loading curve is flat.
template<class T>
Vec<double> discrete_bounds(const DiscreteElement<T>& e,const std::vector<TimePoint>& table) {
    const auto maximum=[&](structural_detail::Curve f) {
        if (f.begin<0 || f.end<f.begin || std::size_t(f.end)>table.size())
            throw std::invalid_argument("Invalid discrete material curve interval");
        double peak=0;
        for (auto i=std::size_t(f.begin);i<std::size_t(f.end);++i) {
            const auto p=table[i];
            if (!(std::isfinite(p.value) && std::isfinite(p.time) &&
                  (i==std::size_t(f.begin) || p.time>table[i-1].time)))
                throw std::invalid_argument("Invalid discrete material curve data");
            peak=std::max(peak,std::abs(p.value));
        }
        return peak;
    };
    const double load=maximum(e.curve), rate=maximum(e.rate_scale);
    if (e.kind>=4 && e.curve.begin==e.curve.end)
        throw std::invalid_argument("Missing nonlinear discrete element curve");
    const double slope=peak_slope(e.curve,table.data());
    double stiffness=0, damping=0;
    if (e.kind==1) stiffness=e.k;
    else if (e.kind==2) damping=e.k;
    else if (e.kind==4) {
        stiffness=slope*(e.rate_scale.begin==e.rate_scale.end ? 1. : rate);
        damping=load*peak_slope(e.rate_scale,table.data());
    } else if (e.kind==5) damping=slope;
    else stiffness=std::max(slope,double(e.k));
    const double scale=e.scale==0 ? 1. : std::abs(double(e.scale));
    return {scale*stiffness,scale*damping,0};
}

template<class T>
FHY_HD inline void advance_discrete(const DiscreteElement<T>& e,Vec<T> reference,
                                     Vec<T> du,Vec<T> dv,double dt,DiscreteState<T>& s,
                                     BeamForces<T>& out,const TimePoint* points) {
    out={};
    Vec<T> direction{};
    T extension;
    if (e.dro) {
        if (e.dro==1) direction.x=T(1);
        else if (e.dro==2) direction.y=T(1);
        else direction.z=T(1);
        extension=dot(du,direction);
    } else {
        const Vec<T> current=reference+du;
        const T length=root(dot(current,current));
        if (length>0) direction=current*(T(1)/length);
        else if (s.length>0) direction=reference*(T(1)/s.length);
        else if (dot(dv,dv)>0) direction=beam_detail::unit(dv);
        else direction.x=T(1);
        // Rationalize L-L0 for short strokes on long links, especially FP32.
        const T sum=length+s.length;
        extension=sum>0 ? dot(du,reference+current)/sum : T(0);
    }
    s.extension=extension+e.offset;
    s.rate=dot(dv,direction);
    T force;
    if (e.kind==1) force=e.k*s.extension;
    else if (e.kind==2) force=e.k*s.rate;
    else if (e.kind==4) force=T(e.curve.value(points,s.extension)*e.rate_scale.value(points,s.rate,1.));
    else if (e.kind==5) force=T(e.curve.value(points,s.rate));
    else {
        // S08 loads on a first-quadrant envelope and unloads along a
        // straight line to the permanent set. Reopening carries no force.
        const T sign=e.ctf<0 ? T(1) : T(-1);
        const T x=sign*s.extension;
        const T ku=T(fmax(double(e.k),peak_slope(e.curve,points)));
        const T envelope=T(e.curve.value(points,x));
        const T trial=ku*(x-s.plastic);
        if (trial>envelope && ku>0 && dt>0) s.plastic=x-envelope/ku;
        const T value=trial<envelope ? trial : envelope;
        force=value>0 ? sign*value : T(0);
    }
    s.force=e.pf+(e.scale==0 ? T(1) : e.scale)*force;
    out.force[1]=direction*s.force;
    out.force[0]=out.force[1]*T(-1);
}

} // namespace fhy
