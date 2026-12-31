#pragma once
#include "hex8.hpp"
#include <cstdint>

namespace fhy {
namespace erosion_detail {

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
    int hits=stress_hits(e,h.stress,time);
    const bool damage=m.cscm && m.cscm->erode>=1 && h.cscm.damage>=.99;
    if (damage || e.strains()) {
        const auto v=strain(x,ref,n);
        if (damage && (m.cscm->erode==1 || v.x>=m.cscm->erode-1)) return true;
        const bool plastic=m.model==MaterialModel::J2Plastic || m.cscm ||
            (m.model>=MaterialModel::JohnsonCook && m.model<=MaterialModel::GeologicCap);
        hits+=strain_hits(e,v,plastic ? double(h.epsp) : -1.);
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
