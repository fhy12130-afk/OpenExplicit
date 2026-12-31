#pragma once
#include "hex8.hpp"

namespace fhy {
namespace erosion_detail {

// Principal values in descending order. All invariants use tensor shears.
FHY_HD inline Vec<double> principal(const double* s) {
    const double mean=(s[0]+s[1]+s[2])/3;
    const double d[]={s[0]-mean,s[1]-mean,s[2]-mean,s[3],s[4],s[5]};
    const double r=sqrt(kc_detail::norm2(d)/6.);
    if (r==0) return {mean,mean,mean};
    const double a=acos(kc_detail::clamp_unit(kc_detail::determinant(d)/(2*r*r*r)))/3;
    const double hi=2*r*cos(a), lo=2*r*cos(a+2.09439510239319549);
    return {mean+hi,mean-hi-lo,mean+lo};
}

// Use the reference shape gradients at this IP. Log principal strains are
// invariant under a finite rigid rotation, unlike integrated global rates.
template<class T>
FHY_HD inline Vec<double> strain(const Vec<T>* x, const Geometry<T>& ref, int n) {
    Vec<double> a{}, b{}, c{};
    for (int i=1; i<n; ++i) {
        const auto dx=x[i]-x[0];
        const Vec<double> v{double(dx.x),double(dx.y),double(dx.z)};
        a=a+v*double(ref.grad[i].x);
        b=b+v*double(ref.grad[i].y);
        c=c+v*double(ref.grad[i].z);
    }
    const double C[]={dot(a,a),dot(b,b),dot(c,c),dot(a,b),dot(b,c),dot(c,a)};
    const auto v=principal(C);
    return {.5*log(fmax(DBL_MIN,v.x)),.5*log(fmax(DBL_MIN,v.y)),.5*log(fmax(DBL_MIN,v.z))};
}

template<class T>
FHY_HD inline bool fails(const Material<T>& m, const State<T>& h, double time,
                         const Vec<T>* x, const Geometry<T>& ref, int n) {
    if (h.failed || (m.fs_fail>0 && h.epsp>=m.fs_fail)) return true;
    const auto& e=m.erosion;
    int hits=e.failtm>0 && time>=e.failtm;
    if (e.mxpres || e.mnpres || e.sigp1 || e.sigvm) {
        double s[6];
        for (int i=0; i<6; ++i) s[i]=h.stress[i];
        const double p=-(s[0]+s[1]+s[2])/3;
        hits+=e.mxpres!=0 && p>e.mxpres;
        hits+=e.mnpres!=0 && p<e.mnpres;
        hits+=e.sigp1!=0 && principal(s).x>=e.sigp1;
        for (int i=0; i<3; ++i) s[i]+=p;
        hits+=e.sigvm!=0 && sqrt(1.5*kc_detail::norm2(s))>=e.sigvm;
    }
    const bool damage=m.cscm && m.cscm->erode>=1 && h.cscm.damage>=.99;
    if (damage || e.strains()) {
        const auto v=strain(x,ref,n);
        if (damage && (m.cscm->erode==1 || v.x>=m.cscm->erode-1)) return true;
        const double tr=v.x+v.y+v.z;
        hits+=e.voleps>0 ? tr>=e.voleps : e.voleps<0 && tr<=e.voleps;
        hits+=e.mxeps!=0 && v.x>=e.mxeps;
        hits+=e.mneps!=0 && v.z<=e.mneps;
        hits+=e.epssh!=0 && v.x-v.z>=e.epssh;
        if (e.effeps) {
            const auto d=v-Vec<double>{tr/3,tr/3,tr/3};
            const double eff=m.model==MaterialModel::J2Plastic || m.cscm
                             ? double(h.epsp) : sqrt(2*dot(d,d)/3);
            hits+=eff>=e.effeps;
        }
    }
    return hits>=e.ncs;
}

template<class T>
FHY_HD inline void remove(State<T>& h) {
    h.failed=1;
    h.kc.visc_p=0;
    for (int k=0; k<6; ++k) h.stress[k]=0;
}

} // namespace erosion_detail
} // namespace fhy
