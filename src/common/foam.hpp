#pragma once

#include "dynamic_strength.hpp"
#include "history_pool.hpp"
#include "hyperelastic.hpp"
#include "tensor.hpp"
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <stdexcept>

namespace fhy {

// LCID and the optional rate scale use the same packed TimePoint storage
// as MAT_024. Compression is positive on both axes of the input curve.
struct FoamConfig {
    double tc=0,hu=1,shape=1,damp=0;

    void validate(MaterialModel kind,const TimeCurve& curve) const {
        if (!(tc>=0 && std::isfinite(tc) && hu>=0 && hu<=1 && shape>=0 &&
              std::isfinite(shape) && damp>=0 && std::isfinite(damp)))
            throw std::invalid_argument("Invalid foam cutoff, hysteresis or damping");
        if (curve.size()<2 || curve.front().time!=0 ||
            (kind==MaterialModel::LowDensityFoam && curve.front().value!=0))
            throw std::invalid_argument("Foam LCID must start at zero strain (and zero stress for MAT_057)");
        for (std::size_t i=0;i<curve.size();++i) {
            const auto p=curve[i];
            if (!std::isfinite(p.time) || !std::isfinite(p.value) || p.value<0 ||
                (i && p.time<=curve[i-1].time))
                throw std::invalid_argument("Invalid foam compression curve");
        }
    }
};

namespace foam_detail {

// Principal stretches and proper polar rotation. Use material-frame strain
// U-I for directional history so a superposed rotation never crushes a cell.
struct Stretch {
    double value[3]{},axis[9]{},rotation[9]{},strain[6]{},j{};

    FHY_HD bool compute(const double* f) {
        j=rubber_detail::determinant(f);
        if (!(j>0. && j<DBL_MAX)) return false;
        double c[9]{};
        for (int i=0;i<3;++i) for (int k=0;k<3;++k)
            for (int a=0;a<3;++a) c[3*i+k]+=f[3*a+i]*f[3*a+k];
        spectral3(c,value,axis);
        if (!(value[0]>0)) return false;
        for (int i=0;i<3;++i) value[i]=sqrt(value[i]);
        for (int p=0;p<3;++p) {
            for (int i=0;i<3;++i) {
                double n=0;
                for (int a=0;a<3;++a) n+=f[3*i+a]*axis[3*a+p];
                for (int k=0;k<3;++k) rotation[3*i+k]+=n*axis[3*k+p]/value[p];
            }
            for (int a=0;a<6;++a) {
                const int i=a%3,k=a<3 ? i : (i+1)%3;
                strain[a]+=(value[p]-1.)*axis[3*i+p]*axis[3*k+p];
            }
        }
        return true;
    }
};

FHY_HD inline void rotate(double* s,const double* q) {
    rotate_tensor<double>(s,{q[0],q[1],q[2]},{q[3],q[4],q[5]},{q[6],q[7],q[8]});
}

// Each branch is integrated by trapezoids, exactly for the tabulated
// piecewise-linear nominal stress. Hold the last ordinate outside LCID.
FHY_HD inline double compression_work(const Stretch& u,const structural_detail::Curve& curve,
                                       const TimePoint* points) {
    double w=0;
    for (double stretch:u.value)
        if (stretch<1) w+=curve.integral(points,0.,1.-stretch);
    return w;
}

// Locate changes of tensile branch on the straight segment in principal
// stretches. Two linear and two quadratic equations give at most six knots.
struct Knots {
    double t[8]{0.,1.};
    int n=2;

    FHY_HD void add(double x) {
        if (!(x>0. && x<1.)) return;
        int i=n++;
        while (x<t[i-1]) { t[i]=t[i-1]; --i; }
        t[i]=x;
    }
    FHY_HD void roots(double a,double b,double c) {
        if (a==0.) {
            if (b!=0.) add(-c/b);
            return;
        }
        const double disc=b*b-4.*a*c;
        if (disc<=0.) return;
        const double q=-.5*(b+copysign(sqrt(disc),b));
        add(q/a);
        add(c/q);
    }
};

// Tension is linear elastic with a nominal cutoff. Enforcing the same
// cutoff on Cauchy stress adds a moving nominal bound TC*lambda_j*lambda_k.
// Integrate the active linear or quadratic exactly on each subinterval.
FHY_HD inline double tensile_work(double tc,double young,const double* old_e,const double* e) {
    if (tc==0.) return 0.;
    double work=0.;
    for (int i=0;i<3;++i) {
        const double de=e[i]-old_e[i];
        if (de==0. || (old_e[i]<=0. && e[i]<=0.)) continue;
        const int j=(i+1)%3,k=(i+2)%3;
        const double dj=e[j]-old_e[j],dk=e[k]-old_e[k];
        const double y=1.+old_e[j],z=1.+old_e[k];
        const double a=tc*dj*dk,b=tc*(y*dk+z*dj),c=tc*y*z;
        Knots knots{};
        knots.add(-old_e[i]/de);
        knots.add((tc/young-old_e[i])/de);
        knots.roots(a,b,c-tc);
        knots.roots(a,b-young*de,c-young*old_e[i]);
        for (int l=1;l<knots.n;++l) {
            const double m=.5*(knots.t[l]+knots.t[l-1]),d=knots.t[l]-knots.t[l-1];
            const double linear=fmax(0.,fmin(tc,young*(old_e[i]+m*de)));
            const double bound=(a*m+b)*m+c;
            work+=de*d*(linear<=bound ? linear : bound+a*d*d/12.);
        }
    }
    return work;
}

template<class T>
FHY_HD inline double work_increment(double tc,double young,const double* old,HistoryPoint<T> h) {
    const double e[]={-double(h[12]),-double(h[13]),-double(h[14])};
    return (double(h[10])-old[0])+(double(h[11])-old[1])+tensile_work(tc,young,old+2,e);
}

} // namespace foam_detail

// History after F: peak compressive potential, recoverable energy,
// dissipated work and three compressions for 057. The six fields for
// 063 are irreversible compaction (positive in compression).
template<class T>
FHY_HD inline bool foam_update(MaterialModel kind,const FoamConfig& law,
                               const DynamicStrength& tables,const TimePoint* pts,
                               double young,const double* old_f,const double* f,double dt,
                               HistoryPoint<T> h,T* stress,T& epsp,
                               const TimePoint* rate_pts=nullptr,double wave_time=0.) {
    using foam_detail::Stretch;
    Stretch u{};
    if (!u.compute(f) || !tables.tabulated()) return false;
    const bool crush=kind==MaterialModel::CrushableFoam;
    double vel[6]{},rate2=0.;
    if (dt>0 && (law.damp>0 || tables.rate_sensitive())) {
        Stretch prev{};
        if (!prev.compute(old_f)) return false;
        for (int i=0;i<6;++i) {
            vel[i]=(u.strain[i]-prev.strain[i])/dt;
            rate2+=(i<3 ? 1. : 2.)*vel[i]*vel[i];
        }
    }
    const auto curve=tables.hardening;
    const double scale=tables.factor(rate_pts ? rate_pts : pts,sqrt(rate2));
    double principal[3]{},basis[9]{};
    if (crush) {
        double t[6]{};
        for (int i=0;i<6;++i) t[i]=young*(u.strain[i]+h[9+i]);
        const double trial[]={t[0],t[3],t[5],t[3],t[1],t[4],t[5],t[4],t[2]};
        spectral3(trial,principal,basis);
        const double yield=scale*curve.value(pts,1.-u.j);
        for (int i=0;i<3;++i) {
            const double increment=fmax(0.,-yield-principal[i])/young;
            if (increment>0) {
                for (int a=0;a<6;++a) {
                    const int k=a%3,l=a<3 ? k : (k+1)%3;
                    h[9+a]+=T(increment*basis[3*k+i]*basis[3*l+i]);
                }
                principal[i]=-yield;
            }
        }
        epsp=h[9]+h[10]+h[11];
    } else {
        const double w=foam_detail::compression_work(u,curve,pts);
        const double peak=fmax(w,double(h[9]));
        h[9]=T(peak);
        // For W <= Wmax take dW_unload/dW = (W/Wmax)^p. This joins
        // the envelope continuously and recovers Wmax/(1+p) on a full
        // unload, exactly HU*Wmax at SHAPE=1, even across LCID knots.
        const double shape=law.shape>0 ? law.shape : 1.;
        const double recovery=law.hu/(law.hu+shape*(1.-law.hu));
        double factor=1.;
        if (w<peak && law.hu<1)
            factor=law.hu>0 ? pow(w/peak,shape*(1.-law.hu)/law.hu) : 0.;
        // These energies exclude rate scaling, viscous and tensile work.
        h[10]=T(recovery*w*factor);
        h[11]=T((1.-recovery)*peak);
        for (int i=0;i<9;++i) basis[i]=u.axis[i];
        for (int i=0;i<3;++i) {
            const double e=u.value[i]-1.;
            h[12+i]=T(-e);
            principal[i]=e<0 ? -factor*scale*curve.value(pts,-e) : young*e;
        }
    }
    // Kelvin damping in principal directions. The transit time converts
    // dimensionless DAMP to a relaxation time independent of the solver dt.
    double s[6]{};
    for (int i=0;i<3;++i) {
        double speed=0.;
        for (int a=0;a<6;++a) {
            const int k=a%3,l=a<3 ? k : (k+1)%3;
            speed+=(a<3 ? 1. : 2.)*vel[a]*basis[3*k+i]*basis[3*l+i];
        }
        const double nominal=fmin(law.tc,principal[i]+law.damp*wave_time*young*speed);
        const double sigma=crush ? nominal : fmin(law.tc,nominal*u.value[i]/u.j);
        for (int a=0;a<6;++a) {
            const int k=a%3,l=a<3 ? k : (k+1)%3;
            s[a]+=sigma*basis[3*k+i]*basis[3*l+i];
        }
    }
    foam_detail::rotate(s,u.rotation);
    for (int i=0;i<6;++i) stress[i]=T(s[i]);
    return true;
}

} // namespace fhy
