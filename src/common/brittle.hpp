#pragma once

#include "foam.hpp"
#include <cmath>
#include <cstdint>
#include <stdexcept>

namespace fhy {

struct BrittleConfig {
    double fn=0,gf=0,beta=0,fc=0,fs=0;
    void validate() const {
        if (!(fn>0 && gf>0 && beta>=0 && beta<=1 && fc>=0 && fs>=0 &&
              std::isfinite(fn) && std::isfinite(gf) && std::isfinite(fc) && std::isfinite(fs)))
            throw std::invalid_argument("Invalid brittle strength, fracture energy or shear retention");
    }
};

namespace brittle_detail {

// Rows are orthogonal plane normals in the material frame. Once a crack
// forms only the uncracked subspace may rotate to seek the next normal.
template<class T>
FHY_HD inline void crack_axes(const double* s,HistoryPoint<T> h,double* axes) {
    if (h[18]==0) {
        const double trial[]={s[0],s[3],s[5],s[3],s[1],s[4],s[5],s[4],s[2]};
        double value[3]{},v[9]{};
        spectral3(trial,value,v);
        for (int i=0;i<3;++i) for (int k=0;k<3;++k) axes[3*i+k]=v[3*k+2-i];
        return;
    }
    for (int i=0;i<9;++i) axes[i]=h[9+i];
    if (h[19]!=0) return;
    double local[6]{};
    for (int i=0;i<6;++i) local[i]=s[i];
    foam_detail::rotate(local,axes);
    const double angle=.5*atan2(2.*local[4],local[1]-local[2]);
    const double c=cos(angle),sn=sin(angle);
    for (int i=0;i<3;++i) {
        const double a=axes[3+i],b=axes[6+i];
        axes[3+i]=c*a+sn*b;
        axes[6+i]=c*b-sn*a;
    }
}

// Isochoric radial return in compression. The permanent strains are
// stored in the same corotating frame as the crack normals.
template<class T>
FHY_HD inline void compression(double fc,double two_g,double* s,HistoryPoint<T> h) {
    const double mean=(s[0]+s[1]+s[2])/3.;
    if (!(fc>0 && mean<0)) return;
    double norm=0.;
    for (int i=0;i<6;++i) {
        const double x=s[i]-(i<3 ? mean : 0.);
        norm+=(i<3 ? 1. : 2.)*x*x;
    }
    const double q=sqrt(1.5*norm);
    if (q<=fc) return;
    for (int i=0;i<6;++i) {
        const double correction=(1.-fc/q)*(s[i]-(i<3 ? mean : 0.));
        h[21+i]+=T(correction/two_g);
        s[i]-=correction;
    }
}

} // namespace brittle_detail

// History: F(9), orthonormal frame(9), peak effective tractions(3),
// compressive plastic strain(6). epsp reports the worst irreversible
// tensile stiffness loss. Closing a crack never clears this history.
template<class T>
FHY_HD inline bool brittle_update(const BrittleConfig& law,double young,double nu,
                                  double length,const double* f,HistoryPoint<T> h,
                                  T* stress,T& epsp) {
    foam_detail::Stretch u{};
    if (!(length>0.) || !u.compute(f)) return false;
    const double two_g=young/(1.+nu),lambda=two_g*nu/(1.-2.*nu);
    double s[6]{},axes[9]{};
    for (int i=0;i<6;++i) s[i]=two_g*(u.strain[i]-h[21+i]);
    const double spherical=lambda*(s[0]+s[1]+s[2])/two_g;
    for (int i=0;i<3;++i) s[i]+=spherical;
    brittle_detail::compression(law.fc,two_g,s,h);
    const bool first=h[18]>0,second=h[19]>0;
    brittle_detail::crack_axes(s,h,axes);
    foam_detail::rotate(s,axes);
    double retention[]={1.,1.,1.};
    for (int i=0;i<3;++i) {
        const double peak=fmax(double(h[18+i]),s[i]);
        if (peak<law.fn && h[18+i]==0) continue;
        h[18+i]=T(peak);
        // Crack opening w = L (e_max - e_0). The integral of normal
        // traction fn exp(-fn w/Gf) over w in [0,infinity) is exactly Gf.
        const double opening=length*fmax(0.,peak-law.fn)/young;
        const double residual=fmin(1.,law.fn*exp(-law.fn*opening/law.gf)/peak);
        epsp=T(fmax(double(epsp),1.-residual));
        if (s[i]>0) {
            s[i]*=residual;
            retention[i]=law.beta+(1.-law.beta)*residual;
        }
    }
    for (int i=0;i<3;++i) {
        const double scale=fmin(retention[i],retention[(i+1)%3]);
        if (scale<1. && law.fs>0) s[i+3]=fmax(-law.fs,fmin(law.fs,s[i+3]));
        s[i+3]*=scale;
    }
    // Store only newly fixed frames. Repeated FP32 rotations of an
    // undamaged transverse basis would accumulate roundoff over time.
    if ((!first && h[18]>0) || (!second && h[19]>0))
        for (int i=0;i<9;++i) h[9+i]=T(axes[i]);
    double q[9]{};
    for (int i=0;i<3;++i) for (int k=0;k<3;++k)
        for (int a=0;a<3;++a) q[3*i+k]+=u.rotation[3*i+a]*axes[3*k+a];
    foam_detail::rotate(s,q);
    for (int i=0;i<6;++i) stress[i]=T(s[i]);
    return true;
}

} // namespace fhy
