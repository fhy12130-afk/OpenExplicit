#pragma once
#include "types.hpp"
#if defined(_MSC_VER)
#include <cstring>
#include <intrin.h>
#include <type_traits>
#endif

namespace fhy {

// Only the updates within each scatter phase contend. The phase barrier
// publishes the result to later readers, so relaxed ordering suffices.
FHY_HD inline int structural_increment(int* p) {
#if defined(__CUDA_ARCH__)
    return atomicAdd(p,1);
#elif defined(_MSC_VER)
    return int(_InterlockedExchangeAdd(reinterpret_cast<volatile long*>(p),1));
#else
    return __atomic_fetch_add(p,1,__ATOMIC_RELAXED);
#endif
}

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
#elif defined(_MSC_VER)
    using Word = std::conditional_t<sizeof(T)==4,long,long long>;
    static_assert(sizeof(Word)==sizeof(T),"Unsupported atomic width");
    auto cas = [p](Word desired, Word expected) {
        if constexpr (sizeof(T)==4) {
            return _InterlockedCompareExchange(reinterpret_cast<volatile long*>(p),desired,expected);
        } else {
            return _InterlockedCompareExchange64(reinterpret_cast<volatile long long*>(p),
                                                 desired,expected);
        }
    };
    Word observed = cas(0,0), expected;
    do {
        expected = observed;
        T sum;
        std::memcpy(&sum,&expected,sizeof(T));
        sum += value;
        Word desired;
        std::memcpy(&desired,&sum,sizeof(T));
        observed = cas(desired,expected);
    } while (observed != expected);
#else
    // Generic builtins operate on float/double directly, avoiding type punning.
    T old, desired;
    __atomic_load(p,&old,__ATOMIC_RELAXED);
    do {
        desired = old + value;
    } while (!__atomic_compare_exchange(p,&old,&desired,true,__ATOMIC_RELAXED,__ATOMIC_RELAXED));
#endif
}

template<class T>
FHY_HD inline void structural_add(Vec<T>* p, Vec<T> value) {
    structural_add(&p->x,value.x);
    structural_add(&p->y,value.y);
    structural_add(&p->z,value.z);
}

} // namespace fhy
