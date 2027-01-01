#include "io/runtime_control.hpp"
#include "implicit/unified_solver.hpp"
#include <cuda_runtime.h>
#include <chrono>
#include <cstdint>
#include <algorithm>
#include <cmath>
#include "structural_gpu.hpp"
#include "common/structural_setup.hpp"
#include "common/subcycling.hpp"
#include <memory>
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

template<bool Extended, class T>
__global__ void execute_solids(const View<T>* v, int count, const int* indices, int* failed) {
    const int i = blockIdx.x*blockDim.x+threadIdx.x;
    if (i>=count) return;
    if (!indices && !v->clock->active) return;
    const int e = indices ? indices[i] : i;
    v->template evaluate_solid<Extended>(e);
    if (failed && !(v->stable[e]>0)) atomicExch(failed,1);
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
        if (count<=0) return;
        if constexpr (P == Phase::Solids)
            execute_solids<Extended><<<blocks(count),threads>>>(device_view,count,nullptr,nullptr);
        else
            execute<P,Extended><<<blocks(count),threads>>>(device_view,count,reset);
    }
    void minimum(int n) {
        const int count = blocks(n);
        if (count>1) reduce_minimum<false><<<count,threads>>>(v.clock,v.stable,n,partial);
        reduce_minimum<true><<<1,threads>>>(v.clock,count>1 ? partial : v.stable,
                                            count>1 ? count : n,nullptr);
    }
};

// One compact node entry per DOF triplet. A fine node is adjacent to at
// most one slower tier after the M19 smoothing pass.
struct TierNode { int node, interface_index; };

template<class T>
__global__ void subcycle_classify_kernel(const View<T>* v,const unsigned char* pinned,
                                          double h,int cap,int* raw,int* changed) {
    const int e=blockIdx.x*blockDim.x+threadIdx.x;
    if (e>=v->es) return;
    const int k=Subcycling<T>::candidate(v->alive[e]!=0,pinned[e]!=0,v->stable[e],h,cap);
    if (raw[e]!=k) {
        raw[e]=k;
        atomicExch(changed,1);
    }
}

template<class T>
__global__ void subcycle_tier_nodes_first_kernel(const View<T>* v,const TierNode* nodes,int size) {
    const int j=blockIdx.x*blockDim.x+threadIdx.x;
    if (j>=size) return;
    const int i=nodes[j].node;
    v->template run<Phase::KickFirst>(i);
    v->template run<Phase::Drift>(i);
}

template<class T>
__global__ void subcycle_interface_save_kernel(const View<T>* v,
                                                typename Subcycling<T>::Interface* finer,int size) {
    const int j=blockIdx.x*blockDim.x+threadIdx.x;
    if (j<size) finer[j].first=v->solid.v[finer[j].node];
}

template<bool Before,class T>
__global__ void subcycle_interface_correct_kernel(const View<T>* v,const int* levels,int k,
                                                   typename Subcycling<T>::Interface* finer,int size) {
    const int j=blockIdx.x*blockDim.x+threadIdx.x;
    if (j<size) Subcycling<T>::interface_velocity(*v,levels,k,finer[j],Before);
}

template<class T>
__global__ void subcycle_tier_nodes_second_kernel(const View<T>* v,const TierNode* nodes,int size,
                                                  typename Subcycling<T>::Interface* reconcile) {
    const int j=blockIdx.x*blockDim.x+threadIdx.x;
    if (j>=size) return;
    const auto n=nodes[j];
    v->assemble(n.node,false,false);
    auto* a=reconcile && n.interface_index>=0 ? reconcile+n.interface_index : nullptr;
    if (a) Subcycling<T>::correct(*v,*a,true);
    v->template run<Phase::KickSecond>(n.node);
    if (a) Subcycling<T>::correct(*v,*a,false);
}

template<class T>
class DeviceSubcycling {
    using Planner=Subcycling<T>;
    using Interface=typename Planner::Interface;
    struct HostMap {
        template<class V> auto operator()(V& v) const { return v.empty() ? nullptr : v.data(); }
        template<class U> U* scalar(U& x) const { return &x; }
    } map;
    const View<T> host;
    Planner planner;

    // Reserve once for all possible tier populations. No cudaMalloc/free
    // and no transfer of nodal/element state during a macro step.
    struct Tier {
        TierNode* nodes;
        int* elements;
        Interface* finer;
        int nn,ne,nf;
    };
    std::array<Tier,Planner::levels> tiers{};
    TierNode* nodes;
    Interface* finer;
    int *elements,*levels,*raw,*changed;
    const unsigned char* pinned;
    // 16 leaf intervals, 8 at ratio two, ..., one root interval.
    static constexpr int slots=(1<<Planner::levels)-1;
    Control* clocks;
    View<T>* views;
    std::array<Control,slots> schedule{};

    void upload_tiers() {
        std::vector<TierNode> compact;
        compact.reserve(host.ns);
        int ne=0,nf=0;
        for (int k=0;k<=planner.top();++k) {
            const auto& t=planner.tier(k);
            auto& d=tiers[k];
            d={nodes+compact.size(),elements+ne,finer+nf,
               int(t.nodes.size()),int(t.elements.size()),int(t.finer.size())};
            if (d.ne) upload(d.elements,t.elements);
            if (d.nf) upload(d.finer,t.finer);
            ne+=d.ne;
            nf+=d.nf;
            // Both lists are ordered by original node number. Merge
            // once, avoiding a CSR search at every second kick.
            int j=0;
            const auto* next=k<planner.top() ? &planner.tier(k+1).finer : nullptr;
            for (int i:t.nodes) {
                int index=-1;
                if (next && j<int(next->size()) && (*next)[j].node==i) index=j++;
                compact.push_back({i,index});
            }
            if (next && j!=int(next->size()))
                throw std::logic_error("Nonadjacent CUDA subcycle interface");
        }
        upload(nodes,compact);
        upload(levels,planner.element_levels());
    }

    template<Phase P>
    static void phase(const View<T>* v,int n) {
        if (n) execute<P,false><<<blocks(n),threads>>>(v,n,false);
    }

public:
    DeviceSubcycling(Workspace<T>& w,const View<T>& v,Device& mem)
        : host(w.view(map)),planner(w.model,host),
          nodes(mem.copy<TierNode>(nullptr,v.ns)),finer(mem.copy<Interface>(nullptr,v.ns)),
          elements(mem.copy<int>(nullptr,v.es)),levels(mem.copy<int>(nullptr,v.es)),
          raw(mem.copy<int>(nullptr,v.es)),changed(mem.copy<int>(nullptr,1)),
          pinned(mem(planner.pinned_mask())),clocks(mem.copy<Control>(nullptr,slots)) {
        checked(cudaMemset(raw,0x80,sizeof(int)*v.es)); // sentinel below -1
        // All views share fields. Only the integration interval differs.
        std::vector<View<T>> table(slots,v);
        for (int i=0;i<slots;++i) table[i].clock=clocks+i;
        views=mem(table);
    }

    void advance(Gpu<T>& gpu,SubcycleStats& stats) {
        const auto& v=gpu.v;
        const bool rebuild=planner.classify(host,planner.plan(host),
            [&](std::vector<int>& out,double h,int cap) {
                checked(cudaMemsetAsync(changed,0,sizeof(int)));
                subcycle_classify_kernel<<<blocks(v.es),threads>>>(gpu.device_view,pinned,h,cap,raw,changed);
                int flag=0;
                read(&flag,changed);
                if (flag) read(out,raw);
                return flag!=0;
            });
        const int count=planner.account(host,stats);
        if (count==1) {
            cycle(gpu,v,false,true,[](bool){return false;});
            return;
        }
        if (rebuild) upload_tiers();
        const int top=planner.top();
        std::array<int,Planner::levels> offset{};
        int n=0;
        for (int k=0;k<=top;++k) {
            offset[k]=n;
            for (int s=0;s<count;s+=1<<k) schedule[n++]=planner.interval(host,s,k);
        }
        const auto& last=schedule[count-1];
        checked(cudaMemcpy(clocks,schedule.data(),sizeof(Control)*n,cudaMemcpyHostToDevice));
        checked(cudaMemcpy(v.clock,&last,sizeof(Control),cudaMemcpyHostToDevice));

        // Same-stream launches traverse the nested Verlet intervals.
        // No device synchronization, reads or uploads inside this loop.
        for (int s=0;s<count;++s) {
            const auto* fine=views+s;
            phase<Phase::LoadsFirst>(fine,v.applied.count);
            for (int k=0;k<=top && s%(1<<k)==0;++k) {
                const auto& t=tiers[k];
                if (t.nn) subcycle_tier_nodes_first_kernel<<<blocks(t.nn),threads>>>(
                    views+offset[k]+(s>>k),t.nodes,t.nn);
            }
            phase<Phase::RigidFirst>(fine,v.rigid.count);
            phase<Phase::RigidDrift>(fine,v.rigid.count);

            const int end=s+1;
            for (int k=0;k<=top && end%(1<<k)==0;++k) {
                const auto& t=tiers[k];
                const auto* local=views+offset[k]+(s>>k);
                if (t.nf) subcycle_interface_correct_kernel<true><<<blocks(t.nf),threads>>>(
                    local,levels,k,t.finer,t.nf);
                if (v.pressure.ntet && k==planner.pressure_level()) {
                    phase<Phase::ProjectPressure>(local,v.pressure.ntet);
                    phase<Phase::FinishPressure>(local,v.pressure.ndof);
                }
                if (t.ne) {
                    if (v.extensions) execute_solids<true><<<blocks(t.ne),threads>>>(
                        local,t.ne,t.elements,&v.clock->failed);
                    else execute_solids<false><<<blocks(t.ne),threads>>>(
                        local,t.ne,t.elements,&v.clock->failed);
                    stats.evaluations+=t.ne;
                }
                if (t.nf) subcycle_interface_correct_kernel<false><<<blocks(t.nf),threads>>>(
                    local,levels,k,t.finer,t.nf);
                if (k<top && end%(2<<k)) {
                    const auto& next=tiers[k+1];
                    if (next.nf) subcycle_interface_save_kernel<<<blocks(next.nf),threads>>>(
                        local,next.finer,next.nf);
                }
            }
            phase<Phase::LoadsSecond>(fine,v.applied.count);
            for (int k=0;k<=top && end%(1<<k)==0;++k) {
                const auto& t=tiers[k];
                auto* reconcile=k<top && end%(2<<k)==0 ? tiers[k+1].finer : nullptr;
                if (t.nn) subcycle_tier_nodes_second_kernel<<<blocks(t.nn),threads>>>(
                    views+offset[k]+(s>>k),t.nodes,t.nn,reconcile);
            }
            phase<Phase::RigidSecond>(fine,v.rigid.count);
        }
        gpu.minimum(v.es);
        if (last.slot>=0) gpu.template launch<Phase::Record>(std::max(1,std::max(v.rigid.count,v.nplanes)));
    }

    void finish(SubcycleStats& stats) const { planner.finish(stats); }
};

template<bool Multirate,class T>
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
    if constexpr (Multirate) {
        read(s.subcycle_force,v.corner_force);
        read(s.subcycle_stable,v.stable);
    }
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

template<bool Multirate,class T>
struct SubcycleSlot {
    std::unique_ptr<structural_detail::DeviceSubcycling<T>> impl;
    void init(structural_detail::Workspace<T>& w,const structural_detail::View<T>& v,structural_detail::Device& mem) {
        impl=std::make_unique<structural_detail::DeviceSubcycling<T>>(w,v,mem);
    }
    void advance(structural_detail::Gpu<T>& gpu,SubcycleStats& stats) { impl->advance(gpu,stats); }
    void finish(SubcycleStats& stats) { impl->finish(stats); }
};
template<class T>
struct SubcycleSlot<false,T> {
    void init(structural_detail::Workspace<T>&,const structural_detail::View<T>&,structural_detail::Device&) {}
    void advance(structural_detail::Gpu<T>&,SubcycleStats&) {}
    void finish(SubcycleStats&) {}
};

template<bool Multirate,class T>
static StructuralResult<T> solve_explicit_gpu_stream(const StructuralModel<T>& m,
                                               const StructuralState<T>* initial,
                                               StructuralOutput<T>* output) {
    using namespace structural_detail;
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
    SubcycleSlot<Multirate,T> sub;
    sub.init(w,v,mem);
    w.result.device_bytes = mem.bytes;
    if (initial && !handoff) {
        gpu.template launch<Phase::RestoreMass>(v.ns+v.nb);
        if (v.shared_count) gpu.template launch<Phase::JoinMass>(v.shared_count);
    } else cycle(gpu,v,true,false,coupled);
    if ((first&OutputSchedule::databases) || (!initial && output && output->plot_energy))
        initial_diagnostics(gpu,v);
    const bool sync_initial_clock=Multirate || first || (output && output->control);
    if (sync_initial_clock) {
        read(&w.clock,v.clock);
        if (w.clock.failed) throw std::runtime_error("Invalid initial CUDA structural geometry");
    }
    if (first) {
        download_state<Multirate>(w.result,v,d,complete ? 0u : selected(first));
        if (first&OutputSchedule::databases) read(w.sections.data(),v.sections,v.nplanes);
        w.output(*output,first);
    }
    checked(cudaStreamSynchronize(0));
    const auto start = std::chrono::steady_clock::now();
    // Local scalar updates use the same stream and device clock as mechanics.
    // Preserve the M15 diffusion cadence, one solve per mechanical drift.
    auto* const control=output ? output->control : nullptr;
    unsigned written=first;
    bool stopped=false;
    while (!w.clock.step.finished(m.cfg)) {
        if (control && control->poll([&](bool stop) {
            download_state<Multirate>(w.result,v,d);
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
        if constexpr (Multirate) {
            sub.advance(gpu,w.result.subcycling);
        } else {
            const int batch=diffusion ? 1 : d.d_coupled_fields ? coupled_batch_size : batch_size;
            const auto& s=w.clock.step;
            const int available=m.cfg.steps ? std::min(batch,int(m.cfg.steps-s.step)) : batch;
            const int count=w.clock.schedule.batch(s,m.cfg.dt>0 ? m.cfg.dt : m.cfg.tssfac*s.stable_dt,available);
            for (int i=0; i<count; ++i) cycle(gpu,v,false,i==0,coupled);
        }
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
            download_state<Multirate>(w.result,v,d,full ? 0u : selected(w.clock.pending));
            w.output(*output,w.clock.pending);
        }
    }
    w.result.loop_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    if (!stopped && !w.clock.pending) download_state<Multirate>(w.result,v,d);
    if (diffusion) w.result.device_bytes+=thermal_ops.device_bytes()+pore_ops.device_bytes();
    sub.finish(w.result.subcycling);
    return w.finish();
}

template<class T>
StructuralResult<T> solve_structural_gpu_stream(const StructuralModel<T>& m,
                                               const StructuralState<T>* initial,
                                               StructuralOutput<T>* output) {
    if (m.cfg.subcycle_max_ratio>1) {
        if (const char* reason=subcycle_incompatibility(m))
            throw std::invalid_argument(std::string("CUDA subcycling: ")+reason);
        if (initial && initial->unified.phase!=UnifiedState::Phase::Explicit)
            throw std::invalid_argument("CUDA subcycling cannot resume an implicit state");
        return solve_explicit_gpu_stream<true>(m,initial,output);
    }
    const bool needs_preload=m.preload && (!initial || initial->step.time<m.preload->cfg.tend);
    if (needs_preload || m.implicit.enabled || m.implicit.post_modal || m.multiphysics.soln==1) {
        const auto ops=implicit_gpu_ops();
        return solve_unified(m,initial,output,solve_structural_gpu_stream<T>,&ops);
    }
    return solve_explicit_gpu_stream<false>(m,initial,output);
}

template StructuralResult<float> solve_structural_gpu_stream(const StructuralModel<float>&,
                                                      const StructuralState<float>*, StructuralOutput<float>*);
template StructuralResult<double> solve_structural_gpu_stream(const StructuralModel<double>&,
                                                       const StructuralState<double>*, StructuralOutput<double>*);
} // namespace fhy
