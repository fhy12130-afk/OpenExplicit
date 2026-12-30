#pragma once
#include "types.hpp"

namespace fhy {

// The CPU scatter loop is serial. On CUDA each component is shared by
// potentially many element, coupling-point or contact-point threads.
template<class T>
FHY_HD inline void structural_add(T* p, T value) {
#if defined(__CUDA_ARCH__)
#if __CUDA_ARCH__ < 600
    if constexpr (sizeof(T) == sizeof(double)) {
        auto* bits = reinterpret_cast<unsigned long long*>(p);
        auto old = *bits;
        unsigned long long prev;
        do {
            prev = old;
            old = atomicCAS(bits,prev,__double_as_longlong(value + __longlong_as_double(prev)));
        } while (old != prev);
    } else
#endif
    atomicAdd(p,value);
#else
    *p += value;
#endif
}

template<class T>
FHY_HD inline void structural_add(Vec<T>* p, Vec<T> value) {
    structural_add(&p->x,value.x);
    structural_add(&p->y,value.y);
    structural_add(&p->z,value.z);
}

} // namespace fhy
