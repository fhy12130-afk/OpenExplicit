#include "io/runtime_control.hpp"
#include "explicit_hex8_gpu.hpp"
#include "common/fields.hpp"
#include <cuda_runtime.h>
#include <algorithm>
#include <cmath>
#include <chrono>
#include <cfloat>
#include <cstdint>
#include <string>

namespace fhy {
namespace {

constexpr int threads = 128;
constexpr int max_samples = 128;

void checked(cudaError_t result, const char* call) {
    if (result != cudaSuccess)
        throw std::runtime_error(std::string(call) + ": " + cudaGetErrorString(result));
}
#define FHY_CUDA(call) checked((call), #call)

int blocks(int n) { return (n-1)/threads + 1; }

class Allocations {
    std::vector<void*> data;
public:
    std::size_t bytes = 0;
    Allocations() { data.reserve(32); }
    Allocations(const Allocations&) = delete;
    Allocations& operator=(const Allocations&) = delete;
    ~Allocations() {
        for (auto p : data) cudaFree(p);
    }

    template<class T>
    T* allocate(std::size_t count, const T* source = nullptr) {
        if (!count) return nullptr;
        const std::size_t size = count * sizeof(T);
        T* p = nullptr;
        FHY_CUDA(cudaMalloc(&p, size));
        data.push_back(p);
        bytes += size;
        if (source) FHY_CUDA(cudaMemcpy(p, source, size, cudaMemcpyHostToDevice));
        else FHY_CUDA(cudaMemset(p, 0, size));
        return p;
    }

    template<class T>
    T* upload(const std::vector<T>& values) {
        return allocate<T>(values.size(), values.data());
    }
};

struct Event {
    cudaEvent_t handle;
    Event() { FHY_CUDA(cudaEventCreate(&handle)); }
    Event(const Event&) = delete;
    Event& operator=(const Event&) = delete;
    ~Event() { cudaEventDestroy(handle); }
    void mark() { FHY_CUDA(cudaEventRecord(handle)); }
    double seconds_to(const Event& end) const {
        float ms = 0;
        FHY_CUDA(cudaEventElapsedTime(&ms,handle,end.handle));
        return double(ms)*0.001;
    }
};

struct Control {
    Step step;
    int active, failed;
    OutputSchedule schedule;
    unsigned pending;
    checkpoint_detail::BarWork work;
    double external;
};

__device__ double block_min(double x) {
    __shared__ double tmp[threads];
    const int i = threadIdx.x;
    tmp[i] = x;
    __syncthreads();
    for (int d = threads/2; d; d /= 2) {
        if (i < d && tmp[i+d] < tmp[i]) tmp[i] = tmp[i+d];
        __syncthreads();
    }
    return tmp[0];
}

// Initial mass and CFL are computed on the device, without a CPU element pass.
template<class T>
__global__ void reference(Fields<T> a, Material<T> mat, T* parts, double* minima,
                          Control* control, bool cold) {
    const int e = blockIdx.x * blockDim.x + threadIdx.x;
    double length = DBL_MAX;
    if (e < a.ne) {
        const int r = a.nodes[e];
        Vec<T> x[8];
        for (int i = 0; i < 8; ++i) {
            const int n = a.nodes[i*a.ne+e];
            x[i] = {a.X0[n]-a.X0[r], a.Y0[n]-a.Y0[r], a.Z0[n]-a.Z0[r]};
        }
        const auto g = geometry(x);
        if (cold) {
            if (a.alive) a.alive[e] = 1;
            if (mat.kc) a.kc_V0[e] = g.volume;
            if (mat.cscm) a.initialize_cap(e,*mat.cscm,g.volume);
        }
        parts[e] = mat.rho*g.volume*T(0.125);
        length = double(g.length);
        if (!(length > 0 && parts[e] > 0) || !isfinite(length) || !isfinite(parts[e]))
            atomicExch(&control->failed, 1);
    }
    const double low = block_min(length);
    if (!threadIdx.x) minima[blockIdx.x] = low;
}

template<class T>
__global__ void assemble_mass(Fields<T> a, const T* parts, T* mass) {
    const int n = blockDim.x * blockIdx.x + threadIdx.x;
    if (n >= a.nn) return;
    T sum = 0;
    for (int i = a.ptr[n]; i < a.ptr[n+1]; ++i) sum += parts[a.idx[i] % a.ne];
    mass[n] = sum;
}

// A single block finishes the CFL reduction and advances the FP64 clock.
// All later launches in the same stream see this decision, including the
// shortened last step. Extra launches after tend leave the final state intact.
__global__ void plan(Control* control, SolverInputs cfg, const double* minima,
                     int count, double cp, bool resume) {
    double low = DBL_MAX;
    if (count) {
        for (int i = threadIdx.x; i < count; i += blockDim.x)
            if (minima[i] < low) low = minima[i];
        low = block_min(low);
    }
    if (!threadIdx.x) {
        Step& step = control->step;
        if (resume) control->pending=0;
        control->active = !control->failed && !step.finished(cfg) && !control->pending;
        if (!control->active) return;
        // When all elements have eroded, keep marching on the last finite grid.
        if (low < DBL_MAX) step.stable_dt = low/cp;
        const double previous=step.time;
        if (!checkpoint_detail::advance_bar(step,cfg,control->schedule)) {
            control->failed = 1;
            control->active = 0;
        } else {
            control->pending=control->schedule.due(previous,step,step.finished(cfg));
        }
    }
}

// Only the prescribed top nodes are traversed each step. Optional free
// DOF work accumulates in the nodal kernel and is summed on output frames.
template<class T,bool Gather>
__global__ void actuator_work(Fields<T> a,const int* top,int count,Control* control,bool initial,
                              const double* free_work) {
    if (!initial && !control->active) return;
    __shared__ double sum[threads], kinetic[threads], other[threads];
    const int t=threadIdx.x;
    double force=0,ke=0,extra=0;
    for (int j=t; j<count; j+=threads) {
        const int n=top[j];
        force+=Gather ? a.gather(n).y : a.f.y[n];
        const double vy=a.v.y[n];
        ke+=.5*a.mass[n]*vy*vy;
    }
    if (free_work && control->pending)
        for (int i=t; i<a.nn; i+=threads) extra+=free_work[i];
    sum[t]=force;
    kinetic[t]=ke;
    other[t]=extra;
    __syncthreads();
    for (int d=threads/2; d; d/=2) {
        if (t<d) {
            sum[t]+=sum[t+d];
            kinetic[t]+=kinetic[t+d];
            other[t]+=other[t+d];
        }
        __syncthreads();
    }
    if (!t) {
        if (count) control->work.record(sum[0],a.u.y[top[0]],kinetic[0],initial);
        control->external=control->work.total(kinetic[0])+other[0];
    }
}

template<class T, bool Gather>
__global__ void move_nodes(Fields<T> a, const Control* control, T damping,double* free_work) {
    const int n = blockIdx.x * blockDim.x + threadIdx.x;
    if (n >= a.nn || !control->active) return;
    const Vec<T> force = Gather ? a.gather(n) : a.f.get(n);
    checkpoint_detail::bar_move(a,n,force,control->step,damping,free_work);
    if (!Gather) a.f.set(n, {});
}

template<class T, bool Gather, bool Plastic, bool Concrete>
__global__ void evaluate_elements(Fields<T> a, Material<T> mat, Control* control,
                                  double* minima, bool refresh) {
    if (!control->active) return;
    const int e = blockIdx.x * blockDim.x + threadIdx.x;
    double length = DBL_MAX;
    if (e < a.ne) {
        Vec<T> force[8];
        length = a.template evaluate<Plastic,Concrete>(e, mat, control->step.dt, force,
                                                       control->step.time);
        if (!(length > 0) || !isfinite(length)) {
            atomicExch(&control->failed, 1);
        } else {
            a.assemble(e,force,Gather);
        }
    }
    if (refresh) {
        const double low = block_min(length);
        if (!threadIdx.x) minima[blockIdx.x] = low;
    }
}

// Fixed trees keep diagnostic reductions deterministic. No atomics, and
// no node or element arrays need to cross PCIe at output time.
template<class Sum>
__device__ Sum block_sum(Sum sum) {
    __shared__ Sum tmp[threads];
    const int i = threadIdx.x;
    tmp[i] = sum;
    __syncthreads();
    for (int d = threads/2; d; d /= 2) {
        if (i < d) tmp[i].add(tmp[i+d]);
        __syncthreads();
    }
    return tmp[0];
}

template<class T, bool Gather, bool Plastic>
__global__ void sample_partials(Fields<T> a, double* partial) {
    const int n = blockIdx.x * blockDim.x + threadIdx.x;
    std::conditional_t<Plastic,PlasticTotals,Totals> sum{};
    if (n < a.nn) sum.node(a,n,Gather);
    if (n < a.ne) sum.element(a,n);
    sum = block_sum(sum);
    if (!threadIdx.x) {
        const int b = blockIdx.x, stride = gridDim.x;
        partial[b] = sum.top;
        partial[b+stride] = sum.bottom;
        partial[b+2*stride] = sum.ke;
        partial[b+3*stride] = sum.ie;
        partial[b+4*stride] = sum.hg;
        if constexpr (Plastic) {
            partial[b+5*stride] = sum.peak;
            partial[b+6*stride] = sum.sum;
        }
    }
}

template<class T, bool Plastic>
__global__ void finish_sample(Fields<T> a, Probes probes, const Control* control,
                              const double* partial, int count, Sample* out) {
    std::conditional_t<Plastic,PlasticTotals,Totals> sum{};
    for (int b = threadIdx.x; b < count; b += blockDim.x) {
        const Totals base{partial[b],partial[b+count],partial[b+2*count],
                          partial[b+3*count],partial[b+4*count]};
        if constexpr (Plastic) sum.add({base,partial[b+5*count],partial[b+6*count]});
        else sum.add(base);
    }
    sum = block_sum(sum);
    if (!threadIdx.x) *out = sum.sample(control->step, a, probes);
}

template<class T>
void download(std::vector<T>& dst, const T* src) {
    if (!dst.empty())
        FHY_CUDA(cudaMemcpy(dst.data(),src,dst.size()*sizeof(T),cudaMemcpyDeviceToHost));
}

template<class T, bool Gather, bool Plastic, bool Concrete = false>
Result integrate(const Mesh<T>& m, const SolverConfig& cfg, const Checkpoint<T>* initial,
                 Checkpoint<T>* final_state, BarOutput<T>* stream) {
    Result result;
    Allocations mem;
    const int nn = m.node_count(), ne = m.element_count();
    const int nb = blocks(nn), eb = blocks(ne), sb = std::max(nb, eb);
    T* mass = mem.allocate<T>(nn);
    const double start_step = initial ? initial->step.step : 0;
    const int first_cfl = initial ? initial->until_cfl : cfg.cfl_every;
    T* resistance;
    if (initial && initial->assembly != cfg.assembly)
        resistance = mem.upload(initial->convert_resistance(m));
    else if (initial)
        resistance = mem.upload(Gather ? initial->corner : initial->f);
    else
        resistance = mem.allocate<T>(Gather ? 24ULL*ne : 3ULL*nn);
    const bool kc = cfg.material == MaterialModel::KCConcrete;
    const bool cap = cfg.material == MaterialModel::CSCM;
    const auto history = [&](auto field) {
        return kc ? mem.allocate<T>(ne, initial ? (initial->*field).data() : nullptr) : nullptr;
    };
    const Fields<T> a{
        nn, ne, mem.upload(m.nodes), mem.upload(m.node_corner_ptr), mem.upload(m.node_corner_idx),
        mem.upload(m.bc), mem.upload(m.X0), mem.upload(m.Y0), mem.upload(m.Z0), mass,
        mem.upload(m.load_x), mem.upload(m.load_y), mem.upload(m.load_z),
        planes(mem.allocate<T>(3ULL*nn, initial ? initial->u.data() : nullptr), nn),
        planes(mem.allocate<T>(3ULL*nn, initial ? initial->v.data() : nullptr), nn),
        Gather ? Axes<T>{} : planes(resistance,nn),
        Gather ? planes(resistance,8*ne) : Axes<T>{},
        mem.allocate<T>(6ULL*ne, initial ? initial->stress.data() : nullptr),
        mem.allocate<T>(12ULL*ne, initial ? initial->Q.data() : nullptr),
        mem.allocate<double>(ne, initial ? initial->ie.data() : nullptr),
        mem.allocate<double>(ne, initial ? initial->hg.data() : nullptr),
        Plastic || cap ? mem.allocate<T>(ne, initial ? initial->epsp.data() : nullptr) : nullptr,
        Plastic ? mem.allocate<T>(6ULL*ne, initial ? initial->back.data() : nullptr) : nullptr,
        cfg.deletable() ? mem.allocate<unsigned char>(ne, initial ? initial->alive.data() : nullptr) : nullptr,
        history(&Checkpoint<T>::kc_lam), history(&Checkpoint<T>::kc_ev_min),
        history(&Checkpoint<T>::kc_ev_p), history(&Checkpoint<T>::kc_V0),
        history(&Checkpoint<T>::kc_visc_p), history(&Checkpoint<T>::kc_V_prev),
        history(&Checkpoint<T>::kc_eta_slope),
        cap ? mem.allocate<CSCMState<T>>(ne,initial ? initial->cscm.data() : nullptr) : nullptr};
    Material<T> mat(cfg);
    std::vector<TimePoint> curves;
    mat.append_tables(cfg,curves);
    mat.points = mem.upload(curves);
    if constexpr (Concrete) {
        // Replace the host view with a resident device copy of the tables.
        if (cap) mat.cscm = mem.allocate<CSCMParams>(1,&cfg.cscm);
        else mat.kc = mem.allocate<KCParams>(1,&cfg.kc);
    }
    auto* parts = mem.allocate<T>(ne);
    auto* minima = mem.allocate<double>(eb);
    auto* partial = mem.allocate<double>((Plastic ? 7ULL : 5ULL)*sb);
    Control host{};
    if (initial) host.step = initial->step;
    if (stream) host.schedule=stream->schedule;
    const auto top=checkpoint_detail::actuator_nodes(m,host.schedule);
    const auto* prescribed=mem.upload(top);
    auto* free_work=mem.allocate<double>(checkpoint_detail::free_work_needed(m,cfg,host.schedule) ? nn : 0);
    auto* control = mem.allocate<Control>(1,&host);
    const int capacity = cfg.sample_every ? max_samples : 1;
    auto* output = mem.allocate<Sample>(capacity);
    result.device_bytes = mem.bytes;

    std::vector<Event> begin(capacity), end(capacity);
    if (!(mat.cp > 0) || !std::isfinite(mat.cp)) throw std::invalid_argument("Invalid wave speed");
    reference<<<eb,threads>>>(a,mat,parts,minima,control,!initial);
    assemble_mass<<<nb,threads>>>(a,parts,mass);
    if (prescribed)
        actuator_work<T,Gather><<<1,threads>>>(a,prescribed,int(top.size()),control,true,free_work);
    // Reference always reconstructs mass. Only a cold start needs its CFL.
    begin[0].mark();
    plan<<<1,threads>>>(control,cfg,minima,initial ? 0 : eb,double(mat.cp),true);
    end[0].mark();
    FHY_CUDA(cudaGetLastError());

    // Read one initial estimate for launch scheduling. All actual dt decisions
    // (including termination) are made by plan on the device.
    FHY_CUDA(cudaMemcpy(&host, control, sizeof(host), cudaMemcpyDeviceToHost));
    if (host.failed) throw std::runtime_error("Invalid initial geometry or step");
    result.loop_seconds = begin[0].seconds_to(end[0]);
    std::vector<Sample> batch(capacity);
    const auto sample = [&](int i) {
        sample_partials<T,Gather,Plastic><<<sb,threads>>>(a,partial);
        finish_sample<T,Plastic><<<1,threads>>>(a,m.probes,control,partial,sb,output+i);
    };
    // A single reusable host buffer serves all plot/database events as well
    // as checkpoint export. Normal diagnostic samples still reduce on GPU.
    Checkpoint<T> saved;
    const auto capture=[&](const Step& clock,unsigned selected) {
        if ((selected&OutputSchedule::progress) || ((selected&OutputSchedule::plot) && stream->plot_energy))
            selected|=OutputSchedule::glstat;
        const bool full=!selected || stream->needs_full_state() || (final_state && clock.finished(cfg));
        if (saved.u.empty()) {
            saved.material = cfg.material;
            saved.assembly = cfg.assembly;
            saved.stamp(m,cfg);
            saved.resize(nn,ne,cfg.deletable());
        }
        saved.step = clock;
        saved.until_cfl = first_cfl;
        if ((cfg.dt == 0 || cfg.rayleigh_beta>0) && clock.step>start_step) {
            // Inactive launches past tend must not shift the refresh phase.
            saved.until_cfl -= int(std::fmod(clock.step-start_step,double(cfg.cfl_every)));
            if (saved.until_cfl <= 0) saved.until_cfl += cfg.cfl_every;
            if (full && saved.until_cfl == cfg.cfl_every) {
                // The last evaluate produced minima that the next plan would
                // consume. Complete that pending reduction before serializing.
                std::vector<double> lengths(eb);
                download(lengths,minima);
                const double low = *std::min_element(lengths.begin(),lengths.end());
                if (low < DBL_MAX) saved.step.stable_dt = low/double(mat.cp);
            }
        }
        download(saved.u,a.u.x); download(saved.v,a.v.x);
        if (full || (selected & OutputSchedule::spcforc))
            download(Gather ? saved.corner : saved.f,resistance);
        if (full || (selected & (OutputSchedule::glstat|OutputSchedule::matsum))) {
            download(saved.ie,a.ie); download(saved.hg,a.hg);
        }
        if (full) { download(saved.Q,a.Q); download(saved.back,a.back); }
        download(saved.alive,a.alive);
        if (!full && !(selected & (OutputSchedule::plot|OutputSchedule::elout))) return;
        download(saved.stress,a.stress); download(saved.epsp,a.epsp);
        if constexpr (Concrete) {
            download(saved.cscm,a.cscm);
            download(saved.kc_lam,a.kc_lam);
            download(saved.kc_ev_min,a.kc_ev_min);
            download(saved.kc_ev_p,a.kc_ev_p);
            download(saved.kc_V0,a.kc_V0);
            download(saved.kc_visc_p,a.kc_visc_p);
            download(saved.kc_V_prev,a.kc_V_prev);
            download(saved.kc_eta_slope,a.kc_eta_slope);
        }
    };
    // plan updated only the clock. The fields still describe the initial
    // geometry, including the reference volumes computed on the device.
    Step first=initial ? initial->step : Step{};
    first.stable_dt=host.step.stable_dt;
    const unsigned initial_mask=host.schedule.enabled & (start_step ? (OutputSchedule::plot|OutputSchedule::progress) : ~0u);
    if (initial_mask) {
        capture(first,initial_mask);
        stream->append(saved,initial_mask,host.external);
    }
    double queued = 0, next_output = cfg.sample_every;
    int until_cfl = first_cfl;
    bool reduce = false;
    auto* const mailbox=stream ? stream->control : nullptr;
    bool stopped=false;
    do {
        if (mailbox && mailbox->poll([&](bool stop) {
            // The initial plan has advanced the device clock, but the
            // fields still correspond to 'first' until the first move.
            const auto& boundary=queued ? host.step : first;
            capture(boundary,0);
            const unsigned written=queued ? host.pending : initial_mask;
            const unsigned mask=OutputSchedule::sense | (stop ? host.schedule.enabled & ~written : 0u);
            stream->append(saved,mask,host.external);
        })) {
            stopped=true;
            if (!queued) {
                host.step=first;
                FHY_CUDA(cudaMemcpy(control,&host,sizeof(host),cudaMemcpyHostToDevice));
            }
            if (result.samples.empty() || result.samples.back().step!=host.step.step) {
                sample(0);
                FHY_CUDA(cudaMemcpy(batch.data(),output,sizeof(Sample),cudaMemcpyDeviceToHost));
                result.samples.push_back(batch.front());
            }
            break;
        }
        // A batch contains many cycles, even for sample_every=1. Estimation
        // affects only how many launches to submit before checking progress.
        const double time = queued ? host.step.time : (initial ? initial->step.time : 0.0);
        const double estimate = cfg.dt > 0 ? cfg.dt : cfg.tssfac*host.step.stable_dt;
        const double remaining = (cfg.tend - time) / estimate;
        double target = cfg.steps > 0 ? cfg.steps - start_step :
            queued + std::min(8192.0, std::max(1.0, std::ceil(remaining)));
        if (mailbox) target=std::min(target,queued+128.);
        const double batch_start=queued;
        if (host.schedule.enabled)
            target=queued+host.schedule.batch(queued ? host.step : first,estimate,int(target-queued));
        int count = 0, outputs = 0;
        while (queued < target && count < capacity) {
            const double stop = cfg.sample_every ? std::min(target, next_output) : target;
            begin[count].mark();
            for (; queued < stop; queued += 1) {
                if (queued > 0)
                    plan<<<1,reduce ? threads : 1>>>(control,cfg,minima,reduce ? eb : 0,
                                                   double(mat.cp),queued==batch_start);
                move_nodes<T,Gather><<<nb,threads>>>(a,control,T(cfg.damping+cfg.rayleigh_alpha),free_work);
                reduce = (cfg.dt == 0 || cfg.rayleigh_beta>0) && --until_cfl == 0;
                if (reduce) until_cfl = cfg.cfl_every;
                evaluate_elements<T,Gather,Plastic,Concrete><<<eb,threads>>>(a,mat,control,minima,reduce);
                if (prescribed || free_work)
                    actuator_work<T,Gather><<<1,threads>>>(a,prescribed,int(top.size()),control,false,free_work);
            }
            end[count].mark();
            if (stop == next_output) {
                sample(outputs++);
                next_output += cfg.sample_every;
            }
            ++count;
        }
        FHY_CUDA(cudaGetLastError());
        FHY_CUDA(cudaMemcpy(&host,control,sizeof(host),cudaMemcpyDeviceToHost));
        if (host.failed) throw std::runtime_error("Invalid CUDA element geometry or time step");
        if (host.pending) {
            capture(host.step,host.pending);
            stream->append(saved,host.pending,host.external);
            // CFL growth may reach a frame before the estimated launch
            // boundary. Discard inactive slots and resume the exact phases.
            const double done=host.step.step-start_step;
            if (done<queued) {
                queued=done;
                until_cfl=saved.until_cfl;
                reduce=(cfg.dt==0 || cfg.rayleigh_beta>0) && until_cfl==cfg.cfl_every;
                if (cfg.sample_every) {
                    const double complete=std::floor(done/cfg.sample_every);
                    outputs=int(complete-double(result.samples.size()));
                    next_output=(complete+1)*cfg.sample_every;
                }
            }
        }
        // At unscheduled group boundaries only the small clock is checked.
        if (host.step.finished(cfg) && outputs < count) sample(outputs++);
        if (outputs) {
            FHY_CUDA(cudaGetLastError());
            FHY_CUDA(cudaMemcpy(batch.data(),output,outputs*sizeof(Sample),cudaMemcpyDeviceToHost));
        }
        for (int i = 0; i < count; ++i) {
            result.loop_seconds += begin[i].seconds_to(end[i]);
            if (i >= outputs) continue;
            const auto& s = batch[i];
            const bool final = cfg.steps > 0 ? s.step >= cfg.steps : s.time >= cfg.tend;
            result.samples.push_back(s);
            if (final) break;
        }
    } while (!host.step.finished(cfg));
    result.executed_steps = host.step.step - start_step;
    if (final_state) {
        if (!stopped && !host.pending) capture(host.step,0);
        *final_state=std::move(saved);
    }
    return result;
}

} // namespace

template<class T>
Result solve_gpu_stream(const Mesh<T>& mesh, const SolverConfig& cfg,
                        typename Checkpoint<T>::Input initial_state,
                        typename Checkpoint<T>::Output final_state, BarOutput<T>* output) {
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    cfg.validate();
    if (cfg.history_size())
        throw std::invalid_argument("M13 material history requires the structural solver");
    mesh.validate();
    mesh.require_one_point_hex();
    if (initial_state) {
        initial_state->check_inputs(mesh,cfg);
        if (initial_state->step.finished(cfg)) throw std::invalid_argument("Restart target already reached");
    }
    const bool gather = cfg.assembly == AssemblyMode::Gather;
    Result result;
    if (cfg.material == MaterialModel::J2Plastic)
        result = gather ? integrate<T,true,true>(mesh,cfg,initial_state,final_state,output)
                        : integrate<T,false,true>(mesh,cfg,initial_state,final_state,output);
    else if (cfg.material == MaterialModel::KCConcrete || cfg.material == MaterialModel::CSCM)
        result = gather ? integrate<T,true,false,true>(mesh,cfg,initial_state,final_state,output)
                        : integrate<T,false,false,true>(mesh,cfg,initial_state,final_state,output);
    else
        result = gather ? integrate<T,true,false>(mesh,cfg,initial_state,final_state,output)
                        : integrate<T,false,false>(mesh,cfg,initial_state,final_state,output);
    result.wall_seconds = std::chrono::duration<double>(Clock::now()-start).count();
    return result;
}

template<class T>
Result solve_gpu(const Mesh<T>& mesh, const SolverConfig& cfg,
                 typename Checkpoint<T>::Input initial_state,
                 typename Checkpoint<T>::Output final_state) {
    return solve_gpu_stream<T>(mesh,cfg,initial_state,final_state,nullptr);
}

template Result solve_gpu_stream<float>(const Mesh<float>&, const SolverConfig&,
                                        const Checkpoint<float>*, Checkpoint<float>*, BarOutput<float>*);
template Result solve_gpu_stream<double>(const Mesh<double>&, const SolverConfig&,
                                         const Checkpoint<double>*, Checkpoint<double>*, BarOutput<double>*);

template Result solve_gpu<float>(const Mesh<float>&, const SolverConfig&,
                                 const Checkpoint<float>*, Checkpoint<float>*);
template Result solve_gpu<double>(const Mesh<double>&, const SolverConfig&,
                                  const Checkpoint<double>*, Checkpoint<double>*);

} // namespace fhy
