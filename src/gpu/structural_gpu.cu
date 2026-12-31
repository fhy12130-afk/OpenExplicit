#include <cuda_runtime.h>
#include <chrono>
#include <cstdint>
#include <algorithm>
#include <cmath>
#include "structural_gpu.hpp"
#include "common/structural_setup.hpp"

namespace fhy {
namespace structural_detail {
namespace {

constexpr int threads = 128, batch_size = 128;

void checked(cudaError_t status) {
    if (status != cudaSuccess)
        throw std::runtime_error(std::string("Structural CUDA: ")+cudaGetErrorString(status));
}

struct Device {
    std::vector<void*> allocations;
    std::size_t bytes = 0;
    Device() { allocations.reserve(96); }
    Device(const Device&) = delete;
    Device& operator=(const Device&) = delete;
    ~Device() { for (auto* p : allocations) cudaFree(p); }

    template<class U>
    U* copy(const U* data, std::size_t n) {
        static_assert(std::is_trivially_copyable<U>::value,"Device field must be POD");
        if (!n) return nullptr;
        U* d = nullptr;
        checked(cudaMalloc(&d,n*sizeof(U)));
        allocations.push_back(d);
        bytes += n*sizeof(U);
        if (data) checked(cudaMemcpy(d,data,n*sizeof(U),cudaMemcpyHostToDevice));
        return d;
    }
    template<class U>
    U* operator()(const std::vector<U>& v) { return copy(v.data(),v.size()); }
    template<class U>
    U* scalar(const U& x) { return copy(&x,1); }
};

template<class U>
void read(U* dst, const U* src, std::size_t n=1) {
    if (n) checked(cudaMemcpy(dst,src,n*sizeof(U),cudaMemcpyDeviceToHost));
}
template<class U>
void read(std::vector<U>& dst, const U* src) { read(dst.data(),src,dst.size()); }

template<Phase P, class T>
__global__ void execute(const View<T>* v, int count, bool reset) {
    const int i = blockIdx.x*blockDim.x+threadIdx.x;
    if (i<count) v->template run<P>(i,reset);
}

// Two passes for the current geometry / EOS wave speed minimum. The clock
// stays on device, so even a changing CFL or early termination needs no
// host decision between steps. DBL_MAX denotes an entirely deleted domain.
template<bool Finish>
__global__ void reduce_minimum(Control* clock, const double* in, int n, double* out) {
    if (!clock->active) return;
    __shared__ double shared[threads];
    const int t = threadIdx.x;
    double low = DBL_MAX;
    for (int i=blockIdx.x*blockDim.x+t; i<n; i+=gridDim.x*blockDim.x)
        low = fmin(low,in[i]);
    shared[t] = low;
    __syncthreads();
    for (int stride=threads/2; stride; stride/=2) {
        if (t<stride) shared[t] = fmin(shared[t],shared[t+stride]);
        __syncthreads();
    }
    if (t!=0) return;
    if constexpr (Finish) {
        if (!(shared[0]>0)) { clock->failed=1; clock->active=0; }
        else if (shared[0]<DBL_MAX) clock->step.stable_dt = shared[0];
    } else out[blockIdx.x] = shared[0];
}

inline int blocks(int n) { return n>0 ? (n-1)/threads+1 : 0; }

template<class T>
struct Gpu {
    const View<T>& v;
    const View<T>* device_view;
    double* partial;
    template<Phase P>
    void launch(int count, bool reset=false) {
        if (count>0) execute<P><<<blocks(count),threads>>>(device_view,count,reset);
    }
    void minimum(int n) {
        const int count = blocks(n);
        if (count>1) reduce_minimum<false><<<count,threads>>>(v.clock,v.stable,n,partial);
        reduce_minimum<true><<<1,threads>>>(v.clock,count>1 ? partial : v.stable,
                                            count>1 ? count : n,nullptr);
    }
};

template<class T>
void download_state(StructuralResult<T>& r, const View<T>& v) {
    auto& s = r.state;
    read(s.solid_u,v.solid.u); read(s.solid_v,v.solid.v); read(s.solid_force,v.solid.force);
    read(s.beam_u,v.beam.u); read(s.beam_v,v.beam.v); read(s.beam_force,v.beam.force);
    read(s.beam_omega,v.omega); read(s.beam_moment,v.moment);
    read(s.solid_ip_state,v.ip); read(s.rigid_bodies,v.rigid.state);
    read(s.solid_state,v.hex); read(s.beam_state,v.bar);
    read(s.shell_state,v.shell_state); read(s.discrete_state,v.discrete_state);
    read(s.shell_alive,v.shell_alive); read(s.shell_scale,v.shell_scale);
    read(s.solid_alive,v.alive); read(s.beam_alive,v.bar_alive);
    read(s.solid_scale,v.solid_scale); read(s.beam_scale,v.beam_scale);
    read(r.solid_mass,v.solid.mass); read(r.beam_mass,v.beam.mass);
    if (v.interfaces.nl) {
        read(s.contact_springs,v.interfaces.history);
        read(s.rigid_contact,v.interfaces.rigid);
        read(s.contact_resultants,v.interfaces.resultants);
        read(r.peak_contact_force,v.interfaces.peak);
        read(r.exposed_contacts,v.interfaces.exposed);
    }
    if (v.contact.plate) {
        read(s.contact_force,v.external);
        read(&s.contact.plate,v.contact.plate);
        read(s.contact.friction,v.contact.friction);
        read(s.contact.reverse_host,v.contact.reverse_host);
    }
}

} // namespace
} // namespace structural_detail

template<class T>
StructuralResult<T> solve_structural_gpu(const StructuralModel<T>& m,
                                        const StructuralState<T>* initial) {
    using namespace structural_detail;
    Workspace<T> w(m,initial,batch_size);
    Device mem;
    const auto v = w.view(mem);
    Gpu<T> gpu{v,mem.scalar(v),mem.copy<double>(nullptr,blocks(v.wave_count()))};
    w.result.device_bytes = mem.bytes;
    if (initial) {
        gpu.template launch<Phase::RestoreMass>(v.ns+v.nb);
        if (v.shared_count) gpu.template launch<Phase::JoinMass>(v.shared_count);
    } else cycle(gpu,v,true,false);
    checked(cudaStreamSynchronize(0));
    const auto start = std::chrono::steady_clock::now();
    // Do not transfer mesh fields, histories, forces or per-element minima
    // during integration. Only the clock and requested output leave a batch.
    while (!w.clock.step.finished(m.cfg)) {
        const int count = m.cfg.steps ? std::min(batch_size,int(m.cfg.steps-w.clock.step.step))
                                      : batch_size;
        for (int i=0; i<count; ++i) cycle(gpu,v,false,i==0);
        checked(cudaGetLastError());
        read(&w.clock,v.clock);
        if (w.clock.failed) throw std::runtime_error("Invalid CUDA structural geometry or time step");
        if (w.clock.count) {
            read(w.frames.data(),v.output,w.clock.count);
            read(w.sections.data(),v.sections,std::size_t(w.clock.count)*v.nplanes);
            read(w.rigid.samples.data(),v.rigid.samples,std::size_t(w.clock.count)*v.rigid.count);
            read(w.interfaces.samples.data(),v.interfaces.samples,std::size_t(w.clock.count)*v.interfaces.nl);
            w.collect();
        }
    }
    w.result.loop_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    download_state(w.result,v);
    return w.finish();
}

template StructuralResult<float> solve_structural_gpu(const StructuralModel<float>&,
                                                      const StructuralState<float>*);
template StructuralResult<double> solve_structural_gpu(const StructuralModel<double>&,
                                                       const StructuralState<double>*);
} // namespace fhy
