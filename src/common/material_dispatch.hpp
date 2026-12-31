#pragma once
#include "j2.hpp"
#include <cstdint>

namespace fhy {

// A point view is passed down the element stack. It never becomes part of
// State, Material or any per-cell legacy record. Null law is the old path.
template<class T>
struct SolidHistory {
    const StrengthEos* law=nullptr;
    HistoryPoint<T> h{};
    double volume_ratio=0.;
    FHY_HD SolidHistory ip(int p) const { return {law,h.ip(p),volume_ratio}; }
};

namespace dispatch_detail {

template<class T>
FHY_HD inline double pressure(const T* s) { return -(double(s[0])+s[1]+s[2])/3.; }

template<class T>
FHY_HD inline void set_pressure(T* s,double p) {
    const double shift=pressure(s)-p;
    for (int i=0;i<3;++i) s[i]=T(double(s[i])+shift);
}

// Existing strengths may also be used with an independent EOS. For these
// the old return has run before entry. Only its deviatoric part survives.
template<class T,class Point>
FHY_HD inline double advance(const Material<T>& mat,Point& s,SolidHistory<T> ext,
                             const T* old,Vec<T> x,Vec<T> y,Vec<T> z,double dt) {
    const auto& law=*ext.law;
    const auto& eos=law.eos;
    const bool coupled=eos.model!=EosModel::None;
    const int slots=strength_slots(mat.model);
    const double g=mat.shear, rho=mat.rho;
    const double bulk=double(mat.lambda)+2.*g/3.;
    const double j=ext.volume_ratio;
    if (dt==0) {
        if (!coupled) return mat.cp;
        const auto b=eos.branch(rho,ext.h[slots+2],ext.h[slots+1]);
        return sqrt((b.bulk(ext.h[slots])+4*g/3.)/rho);
    }
    const T de[]={T(dt*x.x),T(dt*y.y),T(dt*z.z),T(.5*dt*(double(x.y)+y.x)),
                  T(.5*dt*(double(y.z)+z.y)),T(.5*dt*(double(z.x)+x.z))};
    const double tr=double(de[0])+de[1]+de[2];
    const double p0=pressure(old);
    T rotated[6]{};
    for (int i=0;i<6;++i) rotated[i]=old[i];
    const double a=.5*(double(x.y)-y.x),b=.5*(double(y.z)-z.y),c=.5*(double(z.x)-x.z);
    const double spin=a*a+b*b+c*c;
    if (T(spin)>0) rigid_spin<T>(rotated,nullptr,T(dt),T(a),T(b),T(c),T(spin));

    jc_detail::Return result{};
    if (mat.model==MaterialModel::JohnsonCook) {
        double dev[6]{}, norm=0.;
        for (int i=0;i<6;++i) {
            dev[i]=double(rotated[i])+2*g*de[i]+(i<3 ? p0-2*g*tr/3. : 0.);
            norm+=(i<3 ? 1. : 2.)*dev[i]*dev[i];
        }
        result=jc_detail::project(law.jc,ext.h[0],ext.h[2],dt,1.5*norm,0.,3*g,3*g);
        const double p=coupled ? 0. : p0-bulk*tr;
        for (int i=0;i<6;++i) s.stress[i]=T(result.first*dev[i]-(i<3 ? p : 0.));
    }
    double speed=mat.cp, p=p0;
    const bool soil=mat.model>=MaterialModel::SoilFoam;
    T geo[3]{}, eh[3]{};
    const double v=eos.v0*j;
    if (coupled) p=eos.pressure(rho,v,ext.h[slots],ext.h[slots+1]);
    // Pressure-sensitive returns need the pressure of the *returned*
    // work state. Re-evaluate from n, never from a previous trial.
    for (int it=0;it<24;++it) {
        if (soil) {
            for (int i=0;i<slots;++i) geo[i]=ext.h[i];
            for (int i=0;i<6;++i) s.stress[i]=rotated[i];
            geotech_update(mat.model,law.geo,bulk,g,de,j,s.stress,geo,coupled ? &p : nullptr);
        }
        if (!coupled) break;
        const double prev=p, mean_pressure=pressure(s.stress);
        for (int i=0;i<3;++i) eh[i]=ext.h[slots+i];
        // Only irreversible deviatoric work enters the specified
        // pressure-energy update. The global IE integral also includes
        // recoverable elastic energy, hourglass work is kept separate.
        double work=0.;
        if (mat.model==MaterialModel::JohnsonCook) work=result.q*result.dp;
        else if (mat.model!=MaterialModel::Elastic) {
            for (int i=0;i<6;++i) {
                const double prev_dev=double(rotated[i])+(i<3 ? p0 : 0.);
                const double next_dev=double(s.stress[i])+(i<3 ? mean_pressure : 0.);
                const double plastic=de[i]-(i<3 ? tr/3. : 0.)-(next_dev-prev_dev)/(2*g);
                work+=(i<3 ? 1. : 2.)*next_dev*plastic;
            }
        }
        work*=.5*(v+double(eh[2]));
        double modulus=0.;
        if (!eos.update(rho,v,p0,work,eh,p,modulus)) return 0.;
        speed=sqrt((modulus+4*g/3.)/rho);
        if (!soil || fabs(p-prev)<=(sizeof(T)==4 ? 1.e-6 : 1.e-12)*fmax(1.,fabs(p))) break;
        if (it==23) return 0.;
    }
    if (soil) {
        for (int i=0;i<slots;++i) ext.h[i]=geo[i];
        s.epsp=geo[mat.model==MaterialModel::SoilFoam || mat.model==MaterialModel::GeologicCap ? 1 : 0];
    }
    if (coupled) {
        for (int i=0;i<3;++i) ext.h[slots+i]=eh[i];
        set_pressure(s.stress,p);
    }
    if (mat.model==MaterialModel::JohnsonCook) {
        if (jc_detail::commit(law.jc,ext.h,rho,dt,result,pressure(s.stress))) s.failed=1;
        s.epsp=ext.h[0];
    }
    return speed;
}

} // namespace dispatch_detail
} // namespace fhy
