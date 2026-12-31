#include "io/runtime_control.hpp"
#include "implicit/unified_solver.hpp"
#include <cuda_runtime.h>
#include <chrono>
#include <cstdint>
#include <algorithm>
#include <cmath>
#include "structural_gpu.hpp"
#include "common/structural_setup.hpp"
#include "gpu/coupled_fields.hpp"

namespace fhy {
namespace structural_detail {
namespace {

constexpr int threads = 128, batch_size = 128, coupled_batch_size = 64;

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

template<class U>
void upload(U* dst,const std::vector<U>& src) {
    checked(cudaMemcpy(dst,src.data(),src.size()*sizeof(U),cudaMemcpyHostToDevice));
}

template<Phase P, bool Extended, class T>
__global__ void execute(const View<T>* v, int count, bool reset) {
    const int i = blockIdx.x*blockDim.x+threadIdx.x;
    if (i<count) v->template run<P,Extended>(i,reset);
}

// The coupled path has separate kernel arguments so the mechanical
// device view and allocations have exactly their original sizes.
template<class T>
__global__ void advance_temperature_kernel(const View<T>* v,coupled_gpu::Fields<T> d) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i<v->ns && v->clock->active) d.temperature(*v,i);
}

template<class T>
__global__ void pore_divergence_kernel(const View<T>* v,coupled_gpu::Fields<T> d) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i<v->es && v->clock->active) d.divergence(*v,i);
}

template<class T>
__global__ void explicit_undrained_pore_kernel(const View<T>* v,coupled_gpu::Fields<T> d) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i<v->ns && v->clock->active) d.pressure(*v,i);
}

template<class T>
__global__ void prepare_coupled_fields_kernel(const View<T>* v,coupled_gpu::Fields<T> d,bool initial) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i<v->es && v->clock->active) d.prepare(*v,i,initial);
}

template<class T>
__global__ void execute_coupled(const View<T>* v,CoupledSolid* fields,double* work,int* deletions) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i>=v->es || !v->clock->active) return;
    const bool live=v->alive[i]!=0;
    v->template evaluate_solid<true,true>(i,fields,work);
    if (deletions && live && !v->alive[i]) deletions[1+atomicAdd(deletions,1)]=i;
}

template<class T>
__global__ void deposit_plastic_heat_kernel(const View<T>* v,coupled_gpu::Fields<T> d) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i<v->ns && v->clock->active) d.deposit(*v,i);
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
    template<Phase P,bool Extended=false>
    void launch(int count, bool reset=false) {
        if (count>0) execute<P,Extended><<<blocks(count),threads>>>(device_view,count,reset);
    }
    void minimum(int n) {
        const int count = blocks(n);
        if (count>1) reduce_minimum<false><<<count,threads>>>(v.clock,v.stable,n,partial);
        reduce_minimum<true><<<1,threads>>>(v.clock,count>1 ? partial : v.stable,
                                            count>1 ? count : n,nullptr);
    }
};

template<class T>
void download_state(StructuralResult<T>& r,const View<T>& v,const coupled_gpu::Fields<T>& d,
                    unsigned selected=0) {
    using S=OutputSchedule;
    auto& s = r.state;
    // A zero mask requests a complete snapshot for the caller. File output
    // never needs restart-only IP histories, contact springs or mass arrays.
    const unsigned fields=selected ? selected : S::databases|S::plot;
    const unsigned energy=S::glstat|S::matsum;
    if (d.d_coupled_fields && (fields&(S::plot|S::glstat))) {
        read(s.node_temp,d.d_node_temp);
        read(s.node_pore_pressure,d.d_node_pore);
        if (fields&S::glstat) read(s.plastic_heat,d.heat);
        if (!selected) read(s.thermal_lag,d.d_thermal_lag);
    }
    if (fields&(S::plot|S::nodout|S::spcforc)) {
        read(s.solid_u,v.solid.u); read(s.beam_u,v.beam.u);
    }
    if (fields&(S::plot|S::nodout|energy)) {
        read(s.solid_v,v.solid.v); read(s.beam_v,v.beam.v);
    }
    if (fields&(S::plot|S::nodout|S::rbdout|energy)) read(s.rigid_bodies,v.rigid.state);
    if (fields&(S::plot|S::elout|energy)) {
        read(s.ext_history,v.history.data);
        read(s.solid_state,v.hex); read(s.shell_state,v.shell_state);
        read(s.solid_alive,v.alive); read(s.beam_alive,v.bar_alive); read(s.shell_alive,v.shell_alive);
    }
    if (fields&(S::plot|S::elout)) read(s.beam_state,v.bar);
    if (fields&S::plot) read(s.discrete_state,v.discrete_state);
    if (fields&(energy|S::nodout)) read(s.beam_omega,v.omega);
    if (!selected) read(s.beam_rotation,v.rotation);
    if (fields&energy) {
        read(s.shell_scale,v.shell_scale);
        read(s.solid_scale,v.solid_scale); read(s.beam_scale,v.beam_scale);
    }
    if (fields&(energy|S::spcforc|S::rcforc|S::nodout|S::rbdout))
        s.dynamics.download(v.dynamics,[](auto& a,auto ptr){ read(a,ptr); });
    if (v.interfaces.nl && (fields&S::rcforc)) read(s.contact_resultants,v.interfaces.resultants);
    if (v.contact.plate && (fields&(S::plot|S::nodout|S::rbdout|S::rcforc|energy)))
        read(&s.contact.plate,v.contact.plate);
    if (selected) return;
    read(s.solid_force,v.solid.force); read(s.beam_force,v.beam.force);
    read(s.beam_moment,v.moment); read(s.solid_ip_state,v.ip);
    read(r.solid_mass,v.solid.mass); read(r.beam_mass,v.beam.mass);
    if (v.interfaces.nl) {
        read(s.contact_springs,v.interfaces.history);
        read(s.rigid_contact,v.interfaces.rigid);
        read(r.peak_contact_force,v.interfaces.peak);
        read(r.exposed_contacts,v.interfaces.exposed);
    }
    if (v.contact.plate) {
        read(s.contact_force,v.external);
        read(s.contact.friction,v.contact.friction);
        read(s.contact.reverse_host,v.contact.reverse_host);
    }
}

} // namespace
} // namespace structural_detail

bool structural_gpu_available() {
    int count=0;
    const auto status=cudaGetDeviceCount(&count);
    if (status==cudaErrorNoDevice || status==cudaErrorInsufficientDriver) return false;
    structural_detail::checked(status);
    return count>0;
}

template<class T>
StructuralResult<T> solve_structural_gpu_stream(const StructuralModel<T>& m,
                                               const StructuralState<T>* initial,
                                               StructuralOutput<T>* output) {
    using namespace structural_detail;
    if (m.cfg.subcycle_max_ratio>1)
        throw std::invalid_argument("Subcycling requires the CPU Gather backend");
    if (m.implicit.enabled || m.implicit.post_modal || m.multiphysics.soln==1) {
        const auto ops=implicit_gpu_ops();
        return solve_unified(m,initial,output,solve_structural_gpu_stream<T>,&ops);
    }
    const bool handoff=initial && initial->unified.phase!=UnifiedState::Phase::Explicit;
    Workspace<T> w(m,initial,batch_size);
    if (handoff) {
        // Reassemble the explicit forces and CFL with zero history increment.
        w.clock.step.dt=0;
        w.result.state.unified.phase=UnifiedState::Phase::Explicit;
        w.result.state.unified.acceleration.clear();
    }
    const unsigned first=output && !handoff ? output->schedule.enabled & (initial ? (OutputSchedule::plot|OutputSchedule::progress) : ~0u) : 0;
    if (output) w.clock.schedule=output->schedule;
    if (first&OutputSchedule::databases) w.clock.slot=0;
    const bool complete=!output || output->needs_full_state();
    const auto selected=[&](unsigned mask) {
        if ((mask&OutputSchedule::progress) || ((mask&OutputSchedule::plot) && output->plot_energy))
            mask|=OutputSchedule::glstat;
        return mask;
    };
    Device mem;
    auto& state=w.result.state;
    const auto d=coupled_gpu::Tables(m,w.reference_temp,state.solid_alive).view(mem,state,m.multiphysics);
    const bool diffusion=d.conduction || d.pore_rhs;
    // Check the host laws before view() replaces their table pointers.
    const bool track_erosion=diffusion && std::any_of(w.materials.begin(),w.materials.end(),
        [](const Material<T>& x){return x.enable_erosion || x.check_failure();});
    const auto v = w.view(mem);
    Gpu<T> gpu{v,mem.scalar(v),mem.copy<double>(nullptr,blocks(v.wave_count()))};
    const auto thermal_ops=d.conduction ? implicit_scalar_gpu_ops() : ImplicitGpuOps{};
    const auto pore_ops=d.pore_rhs ? implicit_scalar_gpu_ops() : ImplicitGpuOps{};
    scalar_fem::Field pore_rhs(d.pore_rhs ? v.ns : 0);

    // A changing scalar domain affects the host diffusion matrices. Log
    // deletion indices once, rather than copying the full alive mask.
    int* deletions=nullptr;
    int consumed=0;
    if (track_erosion) {
        deletions=mem.copy<int>(nullptr,std::size_t(v.es)+1);
        checked(cudaMemset(deletions,0,sizeof(int)));
    }
    const auto coupled=[&](bool initial_force) {
        if (!d.d_coupled_fields) return false;
        if (!initial_force) {
            if (d.d_node_temp)
                advance_temperature_kernel<<<blocks(v.ns),threads>>>(gpu.device_view,d);
            if (d.d_node_pore) {
                pore_divergence_kernel<<<blocks(v.es),threads>>>(gpu.device_view,d);
                explicit_undrained_pore_kernel<<<blocks(v.ns),threads>>>(gpu.device_view,d);
            }
            if (diffusion) {
                read(&w.clock,v.clock);
                if (!w.clock.active) return true;
                if (deletions) {
                    int total=0;
                    read(&total,deletions);
                    if (total>consumed) {
                        std::vector<int> erased(total-consumed);
                        read(erased,deletions+1+consumed);
                        for (int e:erased) state.solid_alive[e]=0;
                        consumed=total;
                    }
                }
                const auto& step=w.clock.step;
                if (d.conduction) {
                    read(state.node_temp,d.d_node_temp);
                    advance_thermal(m,state,step.dt,step.time,&thermal_ops);
                    upload(d.d_node_temp,state.node_temp);
                }
                if (d.pore_rhs) {
                    read(pore_rhs,d.pore_rhs);
                    const PoreStep pore(m,state,step.dt,step.time,&pore_ops,&pore_rhs);
                    pore.solve_projected(state.node_pore_pressure);
                    upload(d.d_node_pore,state.node_pore_pressure);
                }
            }
        }
        prepare_coupled_fields_kernel<<<blocks(v.es),threads>>>(gpu.device_view,d,initial_force);
        execute_coupled<<<blocks(v.es),threads>>>(gpu.device_view,d.d_coupled_fields,
                                                  d.d_plastic_work,deletions);
        if (!initial_force && d.d_node_temp)
            deposit_plastic_heat_kernel<<<blocks(v.ns),threads>>>(gpu.device_view,d);
        return true;
    };
    w.result.device_bytes = mem.bytes;
    if (initial && !handoff) {
        gpu.template launch<Phase::RestoreMass>(v.ns+v.nb);
        if (v.shared_count) gpu.template launch<Phase::JoinMass>(v.shared_count);
    } else cycle(gpu,v,true,false,coupled);
    if ((first&OutputSchedule::databases) || (!initial && output && output->plot_energy))
        initial_diagnostics(gpu,v);
    if (first || (output && output->control)) {
        read(&w.clock,v.clock);
        if (w.clock.failed) throw std::runtime_error("Invalid initial CUDA structural geometry");
    }
    if (first) {
        download_state(w.result,v,d,complete ? 0u : selected(first));
        if (first&OutputSchedule::databases) read(w.sections.data(),v.sections,v.nplanes);
        w.output(*output,first);
    }
    checked(cudaStreamSynchronize(0));
    const auto start = std::chrono::steady_clock::now();
    // Local scalar updates use the same stream and device clock as mechanics.
    // Preserve the M15 diffusion cadence, one solve per mechanical drift.
    const int batch=diffusion ? 1 : d.d_coupled_fields ? coupled_batch_size : batch_size;
    auto* const control=output ? output->control : nullptr;
    unsigned written=first;
    bool stopped=false;
    while (!w.clock.step.finished(m.cfg)) {
        if (control && control->poll([&](bool stop) {
            download_state(w.result,v,d);
            if (stop) {
                // Re-record section cuts without taking another kick.
                w.clock.slot=0;
                w.clock.active=1;
                checked(cudaMemcpy(v.clock,&w.clock,sizeof(w.clock),cudaMemcpyHostToDevice));
                gpu.template launch<Phase::Record>(std::max(1,std::max(v.rigid.count,v.nplanes)));
                read(w.frames.data(),v.output);
                read(w.sections.data(),v.sections,v.nplanes);
                w.stopped_sample();
                stopped=true;
            }
            w.output(*output,OutputSchedule::sense | (stop ? output->schedule.enabled & ~written : 0u));
        })) break;
        const auto& s=w.clock.step;
        const int available=m.cfg.steps ? std::min(batch,int(m.cfg.steps-s.step)) : batch;
        const int count=w.clock.schedule.batch(s,m.cfg.dt>0 ? m.cfg.dt : m.cfg.tssfac*s.stable_dt,available);
        for (int i=0; i<count; ++i) cycle(gpu,v,false,i==0,coupled);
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
        written=w.clock.pending;
        if (written) {
            const bool full=complete || w.clock.step.finished(m.cfg);
            download_state(w.result,v,d,full ? 0u : selected(w.clock.pending));
            w.output(*output,w.clock.pending);
        }
    }
    w.result.loop_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    if (!stopped && !w.clock.pending) download_state(w.result,v,d);
    if (diffusion) w.result.device_bytes+=thermal_ops.device_bytes()+pore_ops.device_bytes();
    return w.finish();
}

template StructuralResult<float> solve_structural_gpu_stream(const StructuralModel<float>&,
                                                      const StructuralState<float>*, StructuralOutput<float>*);
template StructuralResult<double> solve_structural_gpu_stream(const StructuralModel<double>&,
                                                       const StructuralState<double>*, StructuralOutput<double>*);
} // namespace fhy
