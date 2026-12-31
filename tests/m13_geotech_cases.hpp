#pragma once

#include "common/geotech.hpp"
#include <array>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>

namespace m13_geo_test {

using fhy::GeotechConfig;
using fhy::MaterialModel;
using fhy::geotech_update;
constexpr double bulk=80.e6,shear=35.e6,deg=3.14159265358979323846/180.;

inline void require(bool ok,const char* what) {
    if (!ok) throw std::runtime_error(std::string("M13 geotech: ")+what);
}
inline void near(double actual,double expected,double tolerance,const char* what) {
    if (!(std::abs(actual-expected)<=tolerance))
        throw std::runtime_error(std::string("M13 geotech: ")+what+" expected "+
                                 std::to_string(expected)+" got "+std::to_string(actual));
}

// Solve the two equal lateral strains at each axial increment. Prescribing
// a hydrostatic trial pressure instead would not enforce constant confinement.
template<class T>
inline double triaxial(MaterialModel kind,const GeotechConfig& g,double confining,double expected) {
    std::array<T,6> stress={T(-confining),T(-confining),T(-confining),0,0,0};
    std::array<T,2> hist{};
    g.validate(kind);
    for (int step=0; step<8; ++step) {
        double lo=-.003,hi=.015;
        for (int it=0; it<48; ++it) {
            const T er=T(.5*(lo+hi));
            const T de[]={er,er,T(-.002),0,0,0};
            auto trial=stress;
            auto h=hist;
            geotech_update(kind,g,bulk,shear,de,1.,trial.data(),h.data());
            if (trial[0]<-confining) lo=er;
            else hi=er;
            if (it==47) { stress=trial; hist=h; }
        }
        near(stress[0],-confining,.1,"radial confinement");
    }
    require(hist[0]>0,"triaxial plastic flow");
    near((-stress[2]-confining)/expected,1.,sizeof(T)==4 ? 1.e-5 : 1.e-10,"triaxial peak");
    return hist[1];
}

template<class T>
inline void friction() {
    GeotechConfig g{};
    g.phi=30.*deg; g.cval=20.e3;
    const double sn=std::sin(g.phi),cs=std::cos(g.phi);
    for (double p:{50.e3,100.e3,200.e3}) {
        const double q=(2.*g.cval*cs+2.*p*sn)/(1.-sn);
        g.psi=0;
        const double zero=triaxial<T>(MaterialModel::MohrCoulomb,g,p,q);
        g.psi=10.*deg;
        const double dilate=triaxial<T>(MaterialModel::MohrCoulomb,g,p,q);
        near(zero,0.,1.e-9,"zero Mohr-Coulomb dilation");
        require(dilate>zero && dilate>0,"positive Mohr-Coulomb dilation");
    }
    const double a=2.*sn/(std::sqrt(3.)*(3.-sn));
    const double k=6.*g.cval*cs/(std::sqrt(3.)*(3.-sn));
    for (double p:{50.e3,150.e3}) {
        const double q=(a*p+k)/(1./std::sqrt(3.)-a/3.);
        require(triaxial<T>(MaterialModel::DruckerPrager,g,p,q)>0,"Drucker-Prager dilation");
    }
    T apex[]={T(1.e6),T(1.e6),T(1.e6),0,0,0}, de[6]{},h[2]{};
    geotech_update(MaterialModel::DruckerPrager,g,bulk,shear,de,1.,apex,h);
    for (int i=0; i<3; ++i) near(apex[i],k/a,.01,"Drucker-Prager apex");
}

// Superpose known non-associated plastic flows on exact yield states.
// Their elastic trial stresses target the face, each of the two edges,
// the apex and the intersection with the Rankine tension cutoff.
inline std::array<double,6> rotate(double x,double y,double z) {
    const double r[3][3]={{.36,-.8,.48},{.48,.6,.64},{-.8,0.,.6}};
    std::array<double,6> tensor{};
    for (int n=0; n<6; ++n) {
        const int i=n%3,j=n<3 ? i : (i+1)%3;
        tensor[n]=r[i][0]*r[j][0]*x+r[i][1]*r[j][1]*y+r[i][2]*r[j][2]*z;
    }
    return tensor;
}

inline void mohr_regions() {
    GeotechConfig g{};
    g.phi=30.*deg; g.psi=10.*deg; g.cval=20.e3;
    const double a=1.+std::sin(g.psi),b=1.-std::sin(g.psi);
    for (int region=0; region<6; ++region) {
        const double l13=.0007,l23=region==1 ? .0003 : 0.,l12=region==2 ? .0003 : 0.;
        const double tensile=region==4 ? .00015 : 0.;
        const auto de=region==3 ? rotate(.0001,.0001,.0001) :
            rotate(a*(l13+l12)+tensile,a*l23-b*l12,-b*(l13+l23));
        // In the final case prescribe p externally, with a cohesion
        // increment independently obtained from the plastic strain norm.
        g.tval=region==4 ? 5000. : -1.;
        g.et=region==5 ? 1.e7 : 0.;
        const double dep=l13*std::sqrt(2./3.*(a*a+b*b-(a-b)*(a-b)/3.));
        const double high=region==3 ? g.cval/std::tan(g.phi) : region==4 ? 5000. : -1.e5;
        const double low=(high*(1.+std::sin(g.phi))-2.*(g.cval+g.et*dep)*std::cos(g.phi))/(1.-std::sin(g.phi));
        const double mid=region==1 ? high : region==2 ? low : .5*(low+high);
        const double pressure=-(high+mid+low)/3.;
        const auto exact=rotate(high,mid,low);
        auto stress=exact;
        double hist[2]{};
        geotech_update(MaterialModel::MohrCoulomb,g,bulk,shear,de.data(),1.,stress.data(),hist,
                       region==5 ? &pressure : nullptr);
        for (int i=0; i<6; ++i) near(stress[i],exact[i],1.e-7,"rotated Mohr-Coulomb return");
        near(hist[1],de[0]+de[1]+de[2],1.e-12,"non-associated volume correction");
        if (region==5) near(hist[0],dep,1.e-12,"Mohr-Coulomb hardening");
    }
}

template<class T>
inline void soil() {
    constexpr auto kind=MaterialModel::SoilFoam;
    GeotechConfig g{};
    g.kun=1.e8; g.pc=-1.e3; g.a0=1.e8; g.a1=5000.; g.a2=.01; g.count=3;
    for (double sign:{-1.,1.}) {
        g.eps[1]=sign*.01; g.eps[2]=sign*.03;
        g.p[1]=2.e5; g.p[2]=9.e5;
        g.validate(kind);
        for (double ev:{.005,.02}) {
            const double p=ev==.005 ? 1.e5 : 5.5e5;
            T stress[6]{},hist[2]{},de[]={0,0,0,T(.01),0,0};
            geotech_update(kind,g,bulk,shear,de,std::exp(-ev),stress,hist);
            const double q=std::sqrt(3.*(g.a0+g.a1*p+g.a2*p*p));
            near(-stress[0],p,.1,"soil confining pressure");
            near(std::sqrt(3.)*stress[3]/q,1.,1.e-6,"soil shear yield");
            require(hist[1]>0,"soil plastic strain");
        }
        T stress[6]{},hist[2]{},de[6]{};
        const auto load=[&](double ev,double p) {
            geotech_update(kind,g,bulk,shear,de,std::exp(-ev),stress,hist);
            near(-stress[0],p,.15,"soil compaction loop");
        };
        load(.03,9.e5);
        load(.029,8.e5);
        load(.021,0.); // zero pressure at nonzero compaction
        load(0.,g.pc);
        load(.029,8.e5);
        near(hist[0],.03,1.e-8,"peak compaction memory");
    }
}

template<class T>
inline void cap() {
    constexpr auto kind=MaterialModel::GeologicCap;
    GeotechConfig g{};
    g.alpha=4.e4; g.theta=.10; g.gamma=2.e4; g.beta=1.e-6;
    g.r=2.; g.d=2.e-6; g.w=.05; g.x0=1.e6; g.toff=5.e3;
    g.validate(kind);
    const double stress_tol=sizeof(T)==4 ? .3 : 1.e-6;
    const double k0=g.initial_kappa();
    const auto envelope=[&](double i) { return g.alpha-g.gamma*std::exp(-g.beta*i)+g.theta*i; };
    near(k0+g.r*envelope(k0),g.x0,1.e-7,"cap initial root");
    for (double i:{150.e3,k0}) {
        const double dl=.0004;
        const double slope=g.theta+g.beta*g.gamma*std::exp(-g.beta*i);
        const T vol=T((i==k0 ? .5 : 1.)*dl*slope);
        const T n=T(-i/3.);
        T stress[]={n,n,n,T(envelope(i)),0,0},hist[]={T(k0),0,0},de[]={vol,vol,vol,T(.5*dl),0,0};
        geotech_update(kind,g,bulk,shear,de,1.,stress,hist);
        near(-3.*stress[0],i,stress_tol,"cap envelope or corner pressure");
        near(stress[3],envelope(i),stress_tol,"cap shear envelope");
        require(hist[1]>0 && hist[2]==0,"shear flow without cap hardening");
    }
    {
        T stress[6]{},hist[]={T(k0),0,0},de[]={T(.001),T(.001),T(.001),0,0,0};
        geotech_update(kind,g,bulk,shear,de,1.,stress,hist);
        near(-3.*stress[0],-g.toff,stress_tol,"cap tensile cutoff");
    }
    {
        T stress[6]{},hist[]={T(k0),0,0},de[]={T(-.02),T(-.02),T(-.02),0,0,0};
        geotech_update(kind,g,bulk,shear,de,1.,stress,hist);
        const double x=hist[0]+g.r*envelope(hist[0]);
        require(hist[0]>k0 && hist[2]>0,"hydrostatic cap hardening");
        near(-3.*stress[0],x,stress_tol,"cap tip");
        near(hist[2],g.w*(1.-std::exp(-g.d*(x-g.x0))),1.e-8,"crush law");
        const double unload=-double(stress[0])/(3.*bulk);
        near(.06-3.*unload,hist[2],1.e-8,"residual volumetric compaction");
        de[0]=de[1]=de[2]=T(unload);
        geotech_update(kind,g,bulk,shear,de,1.,stress,hist);
        near(stress[0],0.,stress_tol,"unloading from the cap");
    }
    {
        // Inverse solution at an interior point of the hardening ellipse.
        const double k=k0+25.e3, x=k+g.r*envelope(k), u=.6*(x-k), s=.8*(x-k)/g.r;
        const double ev=g.w*(1.-std::exp(-g.d*(x-g.x0)));
        const double dl=g.r*g.r*s*ev/(3.*u);
        const T axial=T(-(k+u)/(9.*bulk)-ev/3.);
        T stress[6]{},hist[]={T(k0),0,0},de[]={axial,axial,axial,T(.5*(s/shear+dl)),0,0};
        geotech_update(kind,g,bulk,shear,de,1.,stress,hist);
        near(hist[0],k,stress_tol,"eccentric cap kappa");
        near(-3.*stress[0],k+u,stress_tol,"eccentric cap pressure");
        near(stress[3],s,stress_tol,"eccentric cap shear stress");
        near(hist[2],ev,1.e-8,"eccentric cap compaction");
    }
}

} // namespace m13_geo_test

inline void test_m13_geotech() {
    using namespace m13_geo_test;
    friction<double>();
    friction<float>();
    mohr_regions();
    soil<double>();
    soil<float>();
    cap<double>();
    cap<float>();
}
