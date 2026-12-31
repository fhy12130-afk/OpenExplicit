#pragma once
#include "types.hpp"
#include <cmath>
#include <cstdint>
#include <stdexcept>

namespace fhy {

enum class EosModel : int { None=0, LinearPolynomial=1, Gruneisen=4, TabulatedCompaction=8 };

// Pressure = cold + coupling * E. The derivatives are with respect to
// compression -ln(J), with E and the unloading anchor held fixed.
struct EosBranch {
    double cold{}, coupling{}, stiffness{}, thermal{}, floor{};
    FHY_HD double pressure(double energy) const { return cold+coupling*energy; }
    FHY_HD double bulk(double energy) const { return fmax(floor,stiffness+thermal*energy); }
};

struct EosView {
    EosModel model=EosModel::None;
    int count=0;
    double c[7]{}, sound=0,s1=0,s2=0,s3=0,gamma=0,a=0,e0=0,v0=1;
    double ev[10]{},p[10]{},t[10]{},k[10]{};

    FHY_HD EosBranch branch(double rho,double volume,double minimum=0.) const {
        const double r=1./volume, u=r-1.;
        if (model==EosModel::LinearPolynomial) {
            const double c2=u>=0 ? c[2] : 0., c6=u>=0 ? c[6] : 0.;
            return {c[0]+u*(c[1]+u*(c2+u*c[3])), c[4]+u*(c[5]+u*c6),
                    r*(c[1]+u*(2*c2+3*u*c[3])),r*(c[5]+2*u*c6),0.};
        }
        if (model==EosModel::Gruneisen) {
            const double b=rho*sound*sound;
            if (u<=0) return {b*u,gamma+a*u,b*r,a*r,b};
            const double x=u/r;
            const double den=1.-u*(s1-1.+x*(s2+x*s3));
            const double d=fmax(.05,den);
            const double dd=den>.05 ? 1.-s1-x*(s2+s3*x)-x/r*(s2+2*s3*x) : 0.;
            const double f=u*(1.+u*(1.-.5*gamma-.5*a*u));
            const double df=1.+u*(2.-gamma-1.5*a*u);
            return {b*f/(d*d),gamma+a*u,b*r*(df-2*f*dd/d)/(d*d),a*r,b};
        }
        if (model==EosModel::TabulatedCompaction) {
            const double strain=log(volume), anchor=fmin(minimum,strain);
            int i=0;
            while (i+2<count && ev[i+1]>anchor) ++i;
            const double h=ev[i]-ev[i+1], x=(ev[i]-anchor)/h;
            const double dc=p[i+1]-p[i], dt=gamma*(t[i+1]-t[i]);
            const double ku=k[i]+fmin(1.,fmax(0.,x))*(k[i+1]-k[i]);
            const bool unload=strain>anchor;
            return {p[i]+dc*x-ku*(strain-anchor),gamma*t[i]+dt*x,
                    unload ? ku : dc/h,unload ? 0. : dt/h,ku};
        }
        return {};
    }
    FHY_HD double pressure(double rho,double volume,double energy,double minimum=0.) const {
        const double value=branch(rho,volume,minimum).pressure(energy);
        return model==EosModel::TabulatedCompaction ? fmax(0.,value) : value;
    }
    FHY_HD double bulk(double rho) const { return branch(rho,v0).bulk(e0); }

    // The three slots are energy per initial volume, most negative log
    // volume and previous relative volume. No global energy reduction.
    template<class T>
    FHY_HD bool update(double rho,double volume,double old_pressure,double work,T* h,
                       double& pressure_out,double& modulus) const {
        const auto b=branch(rho,volume,h[1]);
        const double dv=volume-double(h[2]);
        const double denominator=1.+.5*b.coupling*dv;
        if (!(denominator>0. && volume>0.)) return false;
        const double energy=(double(h[0])-.5*old_pressure*dv+work)/denominator;
        pressure_out=b.pressure(energy);
        if (model==EosModel::TabulatedCompaction) {
            pressure_out=fmax(0.,pressure_out);
            h[1]=T(fmin(double(h[1]),log(volume)));
        }
        modulus=b.bulk(energy);
        h[0]=T(energy);
        h[2]=T(volume);
        return true;
    }
};

struct EosConfig : EosView {
    void validate() const {
        if (model==EosModel::None) return;
        const double values[]={sound,s1,s2,s3,gamma,a,e0,v0};
        for (double v:values) if (!std::isfinite(v)) throw std::invalid_argument("Nonfinite EOS data");
        if (!(v0>0)) throw std::invalid_argument("EOS requires V0 > 0");
        if (model==EosModel::Gruneisen) {
            if (!(sound>0 && s1>0 && gamma>=0)) throw std::invalid_argument("Invalid Gruneisen constants");
        } else if (model==EosModel::LinearPolynomial) {
            for (double v:c) if (!std::isfinite(v)) throw std::invalid_argument("Nonfinite EOS coefficient");
            if (c[1]<0) throw std::invalid_argument("Negative reference EOS modulus");
        } else if (model==EosModel::TabulatedCompaction) {
            if (count<2 || count>10 || gamma<0 || ev[0]!=0)
                throw std::invalid_argument("Invalid EOS compaction table");
            for (int i=0;i<count;++i)
                if (!std::isfinite(ev[i]) || !std::isfinite(p[i]) || !std::isfinite(t[i]) ||
                    !std::isfinite(k[i]) || !(k[i]>0) || p[i]<0 ||
                    (i && (ev[i]>=ev[i-1] || p[i]<p[i-1])))
                    throw std::invalid_argument("Invalid EOS compaction point");
        } else throw std::invalid_argument("Unknown EOS");
    }
};

} // namespace fhy
