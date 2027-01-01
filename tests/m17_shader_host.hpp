#pragma once

#include "gpu/metal_kernels.hpp"
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <memory>

namespace fhy::metal_detail {

// Compile the same material and kernel bodies even on sandboxed hosts.
// Serial dispatch exercises the equations and data flow, but cannot test
// Metal's compiler, scheduling, hardware rounding or atomic contention.
namespace shader_host {

using float2 = float __attribute__((ext_vector_type(2)));
using float3 = float __attribute__((ext_vector_type(3)));
using uint = std::uint32_t;
using atomic_uint = uint;
using std::acos;
using std::asin;
using std::exp;
using std::ceil;
using std::cos;
using std::fabs;
using std::fma;
using std::fmax;
using std::fmin;
using std::isfinite;
using std::log;
using std::pow;
using std::sin;
using std::sqrt;

template<class To,class From>
To as_type(From value) {
    static_assert(sizeof(From)==sizeof(To));
    To bits;
    std::memcpy(&bits,&value,sizeof(bits));
    return bits;
}

enum Order { memory_order_relaxed };

inline uint atomic_load_explicit(const atomic_uint* address,Order) {
    uint bits;
    std::memcpy(&bits,address,sizeof(bits));
    return bits;
}

inline bool atomic_compare_exchange_weak_explicit(atomic_uint* address,uint* expected,
                                                  uint next,Order read,Order) {
    const uint bits=atomic_load_explicit(address,read);
    if (*expected!=bits) {
        *expected=bits;
        return false;
    }
    std::memcpy(address,&next,sizeof(next));
    return true;
}

#define thread
#define device
#define constant const
#define kernel inline
#include "m17_materials.inc"
#include "m17_kernels.inc"
#include "m17_loads.inc"
#undef kernel
#undef constant
#undef device
#undef thread

} // namespace shader_host

struct ShaderHost {
    std::array<std::unique_ptr<unsigned char[]>,buffer_slots> buffers;
    std::size_t bytes=0;

    ShaderHost(bool,bool) {}

    void* allocate(int slot,std::size_t size) {
        size=std::max<std::size_t>(size,16);
        auto& buffer=buffers.at(slot);
        buffer=std::make_unique<unsigned char[]>(size);
        bytes+=size;
        return buffer.get();
    }

    template<class T>
    T* data(int slot) { return reinterpret_cast<T*>(buffers.at(slot).get()); }

    void begin() {}
    void finish() {}

    void dispatch(Kernel kernel,const Params& p,int count) {
        if (kernel==Kernel::Solid) {
            for (int i=0;i<count;++i)
                shader_host::hex8(p,data<Node>(1),data<Triple>(2),data<Triple>(3),
                    data<shader_host::atomic_uint>(4),data<Triple>(5),data<int>(6),
                    data<Cell>(9),data<MetalPoint>(10),data<Modes>(11),data<MetalMat>(12),
                    data<shader_host::float2>(13),data<MetalCSCMState>(16),data<MetalCSCM>(17),
                    data<int>(19),data<Triple>(24),i);
        } else if (kernel==Kernel::Project) {
            for (int i=0;i<count;++i)
                shader_host::pressure_project(p,data<Node>(1),data<Triple>(2),data<Triple>(3),
                    data<int>(6),data<Cell>(9),data<int>(18),data<int>(19),data<float>(22),
                    data<Triple>(23),i);
        } else if (kernel==Kernel::Finish) {
            for (int i=0;i<count;++i)
                shader_host::pressure_finish(p,data<int>(20),data<int>(21),data<Triple>(23),
                    data<Triple>(24),i);
        } else if (kernel==Kernel::Loads) {
            for (int i=0;i<count;++i)
                shader_host::applied_loads(p,data<Node>(1),data<Triple>(2),data<Triple>(3),
                    data<Cell>(9),data<MetalSurface>(25),data<MetalBlastPulse>(26),data<int>(27),
                    data<MetalTimePoint>(28),data<MetalLoadEntry>(29),data<Triple>(30),i);
        } else if (kernel==Kernel::Nodes) {
            for (int i=0;i<count;++i)
                shader_host::advance_nodes(p,data<Node>(1),data<Triple>(2),data<Triple>(3),
                    data<Triple>(4),data<Triple>(5),data<int>(7),data<int>(8),data<Cell>(9),
                    data<Motion>(14),data<Diagnostic>(15),data<Triple>(30),i);
        }
    }
};

} // namespace fhy::metal_detail
