#pragma once

#include "types.hpp"
#include <cmath>

namespace fhy {

template<class T>
FHY_HD inline T root(T x) {
#ifdef __CUDA_ARCH__
    if constexpr (sizeof(T) == sizeof(float)) return __fsqrt_rn(x);
    else return __dsqrt_rn(x);
#else
    return std::sqrt(x);
#endif
}

template<class T>
FHY_HD inline void project_back(T* back) {
    const T mean = (back[0] + back[1] + back[2])/T(3);
    back[0] -= mean;
    back[1] -= mean;
    back[2] = -(back[0] + back[1]);
}

template<class T>
FHY_HD inline void rotate_tensor(T* s, Vec<T> x, Vec<T> y, Vec<T> z) {
    const Vec<T> sx{s[0],s[3],s[5]}, sy{s[3],s[1],s[4]}, sz{s[5],s[4],s[2]};
    const Vec<T> rx{dot(x,sx),dot(x,sy),dot(x,sz)};
    const Vec<T> ry{dot(y,sx),dot(y,sy),dot(y,sz)};
    const Vec<T> rz{dot(z,sx),dot(z,sy),dot(z,sz)};
    s[0] = dot(rx,x); s[1] = dot(ry,y); s[2] = dot(rz,z);
    s[3] = dot(rx,y); s[4] = dot(ry,z); s[5] = dot(rz,x);
}

// For pure spin integrate the same Jaumann rate exactly: exp(h W) S exp(-h W).
// Euler spin alone stretches the yield surface radius at O((h W)^2) per step.
template<class T>
FHY_HD inline void rigid_spin(T* stress, T* back, T h, T a, T b, T c, T w2) {
    const T w = root(w2);
    const T sn = T(sin(double(h)*double(w)));
    const T cs = T(cos(double(h)*double(w)));
    const T d = T(1) - cs;
    const T i = -b/w, j = -c/w, k = -a/w;
    const Vec<T> x{cs+d*i*i, d*i*j-sn*k, d*i*k+sn*j};
    const Vec<T> y{d*j*i+sn*k, cs+d*j*j, d*j*k-sn*i};
    const Vec<T> z{d*k*i-sn*j, d*k*j+sn*i, cs+d*k*k};
    rotate_tensor(stress,x,y,z);
    if (back) {
        rotate_tensor(back,x,y,z);
        project_back(back);
    }
}

} // namespace fhy
