#pragma once
#include "j2.hpp"
#include <cstdint>

namespace fhy {

// Scratch for one mechanical force evaluation. Interpolate prescribed
// fields on the host and share the same quadrature update on CPU/CUDA.
// No per-point thermal or pressure columns are added to State or Material.
struct CoupledSolid {
    double pore=0, undrained=0;
    double temperature=0, strain[3]{}, volume_factor=1;
    double modulus=1, yield=1, modulus_change=1, yield_change=1;
    double work=0;
    bool thermal=false;
};

// A point view is passed down the element stack. It never becomes part of
// State, Material or any per-cell legacy record. Null law is the old path.
template<class T>
struct SolidHistory {
    const StrengthEos* law=nullptr;
    HistoryPoint<T> h{};
    double volume_ratio=0.;
    const double* deformation=nullptr;
    CoupledSolid* thermal=nullptr;
    FHY_HD SolidHistory ip(int p) const { return {law,h.ip(p),volume_ratio,nullptr,thermal}; }
};

namespace dispatch_detail {

template<class T>
FHY_HD inline double pressure(const T* s) { return -(double(s[0])+s[1]+s[2])/3.; }

template<class T>
FHY_HD inline void set_pressure(T* s,double p) {
    const double shift=pressure(s)-p;
    for (int i=0;i<3;++i) s[i]=T(double(s[i])+shift);
}

// Current-configuration gradient: dx_old/dx_new = I - dt L_new.
// This exact incremental map preserves the pre-import deformation when a
// dynain file uses updated nodal coordinates as its new reference.
template<class T>
FHY_HD inline bool increment(double* f,const double* prev,Vec<T> x,Vec<T> y,Vec<T> z,double dt) {
    const Vec<double> a{1.-dt*x.x,-dt*x.y,-dt*x.z};
    const Vec<double> b{-dt*y.x,1.-dt*y.y,-dt*y.z};
    const Vec<double> c{-dt*z.x,-dt*z.y,1.-dt*z.z};
    const Vec<double> inv[]={cross(b,c),cross(c,a),cross(a,b)};
    const double det=dot(a,inv[0]);
    if (!(det>0.)) return false;
    for (int i=0;i<3;++i) {
        const auto v=(inv[0]*prev[i]+inv[1]*prev[3+i]+inv[2]*prev[6+i])*(1./det);
        f[i]=v.x; f[3+i]=v.y; f[6+i]=v.z;
    }
    return true;
}

template<class T>
FHY_HD inline bool inelastic(const Material<T>& mat,const StrengthEos& law,
                             const double* prev,const double* f,double dt,double length,
                             HistoryPoint<T> h,T* stress,T& epsp) {
    const double g=mat.shear,lambda=mat.lambda;
    if (foam_model(mat.model))
        return foam_update(mat.model,law.foam,mat.dynamic,mat.flow_points(),2.*g,prev,f,dt,
                           h,stress,epsp,mat.points,length/mat.cp);
    const double nu=.5*lambda/(lambda+g);
    return brittle_update(law.brittle,2.*g*(1.+nu),nu,length,f,h,stress,epsp);
}

template<class T>
FHY_HD inline bool potential_foam(const Material<T>& mat,const StrengthEos* law) {
    return mat.model==MaterialModel::LowDensityFoam && law && law->foam.damp==0. &&
           !mat.dynamic.rate_sensitive();
}

// For the higher-order Ogden penalty, K=J dp/dJ and rho=rho0/J.
// Keep the reference CFL bound as a floor in compression.
template<class T>
FHY_HD inline double rubber_speed(const Material<T>& mat,const RubberConfig& r,double j) {
    if (!r.inv_d2 && !r.inv_d3) return mat.cp;
    const double k=(j>1. ? j*j : 1.)*r.volume_slope(j);
    return sqrt((k+4.*mat.shear/3.)/mat.rho);
}

template<class T,class Point>
FHY_HD inline double finite_update(const Material<T>& mat,Point& s,SolidHistory<T> ext,
                                   Vec<T> x,Vec<T> y,Vec<T> z,double dt,double weight) {
    double prev[9]{},next[9]{};
    for (int i=0;i<9;++i) prev[i]=ext.h[i];
    const double* f=ext.deformation;
    if (!f) {
        if (!increment(next,prev,x,y,z,dt)) return 0.;
        f=next;
    } else if (rubber_model(mat.model) && ext.thermal && ext.thermal->volume_factor!=1.) {
        // Total deformation bypasses the thermally corrected velocity
        // gradient. Remove the isotropic thermal stretch from F itself.
        const double inverse_stretch=cbrt(ext.thermal->volume_factor);
        for (int i=0;i<9;++i) next[i]=f[i]*inverse_stretch;
        f=next;
    }
    const double j=rubber_detail::determinant(f);
    if (!(j>0. && j<DBL_MAX)) return 0.;
    if (rubber_model(mat.model)) {
        const auto& r=ext.law->rubber;
        double stress[6]{};
        if (!rubber_stress(r,f,stress)) return 0.;
        for (int i=0;i<6;++i) s.stress[i]=T(stress[i]);
        s.ie+=(rubber_energy(r,f)-rubber_energy(r,prev))*weight/j;
    } else {
        const bool potential=potential_foam(mat,ext.law);
        double old[5]{};
        if (potential) {
            old[0]=ext.h[10];
            old[1]=ext.h[11];
            for (int i=0;i<3;++i) old[i+2]=-double(ext.h[12+i]);
        }
        if (!inelastic(mat,*ext.law,prev,f,dt,cbrt(double(s.kc.V0)),ext.h,s.stress,s.epsp))
            return 0.;
        if (potential)
            s.ie+=foam_detail::work_increment(ext.law->foam.tc,2.*mat.shear,old,ext.h)*weight/j;
    }
    for (int i=0;i<9;++i) ext.h[i]=T(f[i]);
    return rubber_model(mat.model) ? rubber_speed(mat,ext.law->rubber,j) : mat.cp;
}

// Existing strengths may also be used with an independent EOS. For these
// the old return has run before entry. Only its deviatoric part survives.
template<class T,class Point>
FHY_HD inline double advance(const Material<T>& mat,Point& s,SolidHistory<T> ext,
                             const T* old,Vec<T> x,Vec<T> y,Vec<T> z,double dt,double weight) {
    const auto& law=*ext.law;
    const auto& eos=law.eos;
    const bool coupled=eos.model!=EosModel::None;
    const int slots=strength_slots(mat.model);
    const double g=mat.shear, rho=mat.rho;
    const double bulk=double(mat.lambda)+2.*g/3.;
    const double j=ext.volume_ratio*(ext.thermal ? ext.thermal->volume_factor : 1.);
    if (dt==0) {
        if (rubber_model(mat.model) && (law.rubber.inv_d2 || law.rubber.inv_d3)) {
            double f[9]{};
            for (int i=0;i<9;++i) f[i]=ext.h[i];
            return rubber_speed(mat,law.rubber,rubber_detail::determinant(f));
        }
        if (!coupled) return mat.cp;
        const auto b=eos.branch(rho,ext.h[slots+2],ext.h[slots+1]);
        return sqrt((b.bulk(ext.h[slots])+4*g/3.)/rho);
    }
    if (finite_solid(mat.model)) return finite_update(mat,s,ext,x,y,z,dt,weight);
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
        if (ext.thermal) ext.h[2]=T(ext.thermal->temperature);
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
    const bool soil=mat.model>=MaterialModel::SoilFoam && mat.model<=MaterialModel::GeologicCap;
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
        if (ext.thermal) {
            // Recover the plastic increment by subtracting elastic
            // compliance from the strain in the corotated frame.
            const double dp=pressure(s.stress)-p0;
            double work=0.;
            for (int i=0;i<6;++i) {
                const double dev=double(s.stress[i])-rotated[i]+(i<3 ? dp : 0.);
                const double trace_correction=coupled ? -tr/3. : dp/(3*bulk);
                const double plastic=de[i]-dev/(2*g)+(i<3 ? trace_correction : 0.);
                work+=(i<3 ? 1. : 2.)*s.stress[i]*plastic;
            }
            ext.thermal->work+=fmax(0.,work)*weight;
        }
        for (int i=0;i<slots;++i) ext.h[i]=geo[i];
        s.epsp=geo[mat.model==MaterialModel::SoilFoam || mat.model==MaterialModel::GeologicCap ? 1 : 0];
    }
    if (coupled) {
        for (int i=0;i<3;++i) ext.h[slots+i]=eh[i];
        set_pressure(s.stress,p);
    }
    if (mat.model==MaterialModel::JohnsonCook) {
        if (ext.thermal) ext.thermal->work+=result.q*result.dp*weight;
        if (jc_detail::commit(law.jc,ext.h,rho,dt,result,pressure(s.stress),!ext.thermal)) s.failed=1;
        s.epsp=ext.h[0];
    }
    return speed;
}

} // namespace dispatch_detail
} // namespace fhy
