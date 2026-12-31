#pragma once
#include "kc_concrete.hpp"
#include <cmath>
#include <cstdint>

namespace fhy {

struct Erosion {
    double mxpres=0, mneps=0, effeps=0, voleps=0, numfip=1, ncs=1;
    double mnpres=0, sigp1=0, sigvm=0, mxeps=0, epssh=0, failtm=0;

    FHY_HD bool strains() const { return mneps || effeps || voleps || mxeps || epssh; }
    FHY_HD bool active() const { return strains() || mxpres || mnpres || sigp1 || sigvm || failtm; }
    FHY_HD int required(int n) const {
        const double count = numfip<0 ? -numfip*n/100. : numfip<1 ? numfip*n : numfip;
        return count>n ? n : count>0 ? int(ceil(count)) : 1;
    }
};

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

template<class T>
FHY_HD inline int stress_hits(const Erosion& e,const T* stress,double time) {
    int hits=e.failtm>0 && time>=e.failtm;
    if (e.mxpres || e.mnpres || e.sigp1 || e.sigvm) {
        double s[6]{};
        for (int i=0; i<6; ++i) s[i]=stress[i];
        const double p=-(s[0]+s[1]+s[2])/3;
        hits+=e.mxpres!=0 && p>e.mxpres;
        hits+=e.mnpres!=0 && p<e.mnpres;
        hits+=e.sigp1!=0 && principal(s).x>=e.sigp1;
        for (int i=0; i<3; ++i) s[i]+=p;
        hits+=e.sigvm!=0 && sqrt(1.5*kc_detail::norm2(s))>=e.sigvm;
    }
    return hits;
}

FHY_HD inline int strain_hits(const Erosion& e,Vec<double> v,double epsp) {
    int hits=0;
    const double tr=v.x+v.y+v.z;
    hits+=e.voleps>0 ? tr>=e.voleps : e.voleps<0 && tr<=e.voleps;
    hits+=e.mxeps!=0 && v.x>=e.mxeps;
    hits+=e.mneps!=0 && v.z<=e.mneps;
    hits+=e.epssh!=0 && v.x-v.z>=e.epssh;
    if (e.effeps) {
        const auto d=v-Vec<double>{tr/3,tr/3,tr/3};
        const double eff=epsp>=0 ? epsp : sqrt(2*dot(d,d)/3);
        hits+=eff>=e.effeps;
    }
    return hits;
}

} // namespace erosion_detail
} // namespace fhy
