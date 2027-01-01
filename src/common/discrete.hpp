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
    T kt{}, fy{}; // S03 post-yield stiffness and initial yield force
    structural_detail::Curve unloading{}; // S06 unloading force vs. displacement
    T beta{}, tyi{}, cyi{};
    T ki{}, tc=T(1.e20), fc{}; // S07 long-term stiffness, cutoff time and force
    bool continuous=false, restarted=false;
    T start_force{};
};

template<class T>
struct DiscreteState {
    // The history scalar carries accumulated plastic extension (S03),
    // yield-surface shift (S06), viscous extension (S07) or set (S08).
    T length{}, extension{}, rate{}, force{}, plastic{}; // length = reference chord norm
};

template<class T>
DiscreteState<T> make_discrete_state(const DiscreteElement<T>& e,Vec<T> chord) {
    const T length=root(dot(chord,chord));
    if (!(std::isfinite(length) && e.a!=e.b && e.dro>=0 && e.dro<=3 &&
          std::isfinite(e.scale) && std::isfinite(e.pf) && std::isfinite(e.offset) &&
          std::isfinite(e.k) && e.k>=0 && (e.kind!=8 || e.ctf==1 || e.ctf==-1) &&
          e.kind>=1 && e.kind<=8 && std::isfinite(e.beta) && std::isfinite(e.start_force) &&
          (e.kind!=3 || (e.kt>=0 && e.kt<e.k && e.fy>0 && std::isfinite(e.fy))) &&
          (e.kind!=6 || (e.beta==0 || (e.tyi>0 && e.cyi<0 &&
                         std::isfinite(e.tyi) && std::isfinite(e.cyi)))) &&
          (e.kind!=7 || (e.k>=e.ki && e.ki>=0 && e.beta>=0 && e.tc>=0 &&
                         std::isfinite(e.tc) && std::isfinite(e.fc)))))
        throw std::invalid_argument("Invalid discrete element");
    DiscreteState<T> s{length};
    if (e.kind==3 || e.kind==6 || e.kind==7) {
        s.extension=e.restarted ? e.offset : T(0);
        s.force=e.restarted ? e.start_force : e.pf;
    }
    return s;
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
    if (e.kind>=4 && e.kind!=7 && e.curve.begin==e.curve.end)
        throw std::invalid_argument("Missing nonlinear discrete element curve");
    const double slope=peak_slope(e.curve,table.data());
    double stiffness=0, damping=0;
    if (e.kind==1 || e.kind==3 || e.kind==7) stiffness=e.k;
    else if (e.kind==2) damping=e.k;
    else if (e.kind==4) {
        stiffness=slope*(e.rate_scale.begin==e.rate_scale.end ? 1. : rate);
        damping=load*peak_slope(e.rate_scale,table.data());
    } else if (e.kind==5) damping=slope;
    else if (e.kind==6) {
        maximum(e.unloading);
        const auto invertible=[&](structural_detail::Curve c) {
            if (c.end-c.begin<2) return false;
            for (int i=c.begin+1;i<c.end;++i)
                if (!(table[i].value>table[i-1].value)) return false;
            return true;
        };
        if (!invertible(e.unloading) || (e.beta!=0 && !invertible(e.curve)))
            throw std::invalid_argument("S06 requires increasing unloading and hardening curves");
        stiffness=std::max(slope,peak_slope(e.unloading,table.data()));
    } else stiffness=std::max(slope,double(e.k));
    const double scale=e.scale==0 ? 1. : std::abs(double(e.scale));
    return {scale*stiffness,scale*damping,0};
}

namespace spring_detail {

FHY_HD inline double slope(structural_detail::Curve curve,const TimePoint* table,double t) {
    if (curve.begin+1>=curve.end || t<table[curve.begin].time || t>table[curve.end-1].time) return 0;
    int a=curve.begin,b=curve.end-1;
    while (a+1<b) {
        const int i=a+(b-a)/2;
        if (t<table[i].time) b=i;
        else a=i;
    }
    return (table[b].value-table[a].value)/(table[b].time-table[a].time);
}

FHY_HD inline double inverse(structural_detail::Curve curve,const TimePoint* table,double f) {
    int a=curve.begin,b=curve.end-1;
    if (f<=table[a].value) return table[a].time;
    if (f>=table[b].value) return table[b].time;
    while (a+1<b) {
        const int i=a+(b-a)/2;
        if (f<table[i].value) b=i;
        else a=i;
    }
    return table[a].time+(table[b].time-table[a].time)*(f-table[a].value)/
                          (table[b].value-table[a].value);
}

// Force and tangent use the same branch, including steps which pass
// through reverse yield. The full history fits the existing restart
// record: previous force, extension and a single internal variable.
template<class T>
FHY_HD T history_force(const DiscreteElement<T>& e,DiscreteState<T>& s,T x,double dt,
                       double time,const TimePoint* table,double* tangent) {
    const double dx=double(x)-s.extension;
    const double previous=(double(s.force)-e.pf)/(e.scale==0 ? 1. : e.scale);
    if (e.kind==3) {
        const double hardening=e.k*(double(e.kt)/(e.k-e.kt));
        const double trial=previous+e.k*dx;
        const double yield=e.fy+hardening*s.plastic;
        if (fabs(trial)<=yield) {
            if (tangent) *tangent=e.k;
            return T(trial);
        }
        const double dp=(fabs(trial)-yield)/(e.k+hardening);
        s.plastic+=T(dp);
        if (tangent) *tangent=e.kt;
        return T(trial-(trial<0 ? -1. : 1.)*e.k*dp);
    }
    if (e.kind==7) {
        if (time>=e.tc) {
            if (tangent) *tangent=0;
            return e.fc;
        }
        // Exact convolution of the relaxation modulus over a linear
        // extension increment. COPT!=0 evaluates the absolute-time law.
        const double a=e.beta*(e.continuous ? time : dt);
        const double decay=exp(-a);
        const double phi=e.continuous ? decay : a>0 ? -expm1(-a)/a : 1.;
        const double viscous=e.continuous ? (1.-decay)*x :
            decay*s.plastic+(1.-decay)*s.extension+(1.-phi)*dx;
        s.plastic=T(viscous);
        if (tangent) *tangent=e.ki+(e.k-e.ki)*phi;
        return T(e.ki*double(x)+(e.k-e.ki)*(x-viscous));
    }

    // S06. Translate the unloading graph to pass through the last point.
    // For hardening laws the elastic force interval expands (isotropic)
    // or translates at constant width (kinematic) after yield.
    const auto load=e.curve,unload=e.unloading;
    const double y=inverse(unload,table,previous)+dx;
    const double trial=unload.value(table,y);
    if (e.beta==0) {
        const double envelope=load.value(table,x);
        if (trial*x<0) {
            if (tangent) *tangent=0;
            return 0;
        }
        const bool loading=fabs(trial)>=fabs(envelope);
        if (tangent) *tangent=loading ? slope(load,table,x) : slope(unload,table,y);
        return T(loading ? envelope : trial);
    }
    const bool isotropic=e.beta==1;
    const double high=double(e.tyi)+s.plastic;
    const double low=double(e.cyi)+(isotropic ? -s.plastic : s.plastic);
    double position=x;
    if (s.plastic!=0) {
        if (low<=trial && trial<=high) {
            if (tangent) *tangent=slope(unload,table,y);
            return T(trial);
        }
        const double bound=trial>high ? high : low;
        position=inverse(load,table,bound)+y-inverse(unload,table,bound);
    }
    const double f=load.value(table,position);
    if (f>high) s.plastic=T(f-e.tyi);
    if (f<low) s.plastic=T(isotropic ? e.cyi-f : f-e.cyi);
    if (tangent) *tangent=slope(load,table,position);
    return T(f);
}

} // namespace spring_detail

template<class T>
FHY_HD inline void advance_discrete(const DiscreteElement<T>& e,Vec<T> reference,
                                     Vec<T> du,Vec<T> dv,double dt,DiscreteState<T>& s,
                                     BeamForces<T>& out,const TimePoint* points,
                                     double time=0,double* history_tangent=nullptr,double damping=0) {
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
    T history_result{};
    if (e.kind==3 || e.kind==6 || e.kind==7)
        history_result=spring_detail::history_force(e,s,extension+e.offset,dt,time,points,history_tangent);
    s.extension=extension+e.offset;
    s.rate=dot(dv,direction);
    T force;
    if (e.kind==1) force=e.k*s.extension;
    else if (e.kind==2) force=e.k*s.rate;
    else if (e.kind==3 || e.kind==6 || e.kind==7) force=history_result;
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
    out.force[1]=direction*(s.force+T(damping*s.rate));
    out.force[0]=out.force[1]*T(-1);
}

} // namespace fhy
