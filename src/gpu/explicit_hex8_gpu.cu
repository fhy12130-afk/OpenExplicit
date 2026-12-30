#include "explicit_hex8_gpu.hpp"
#include "common/fields.hpp"
#include <cuda_runtime.h>
#include <chrono>
#include <cfloat>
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
};

struct Control {
    Step step;
    int active, failed;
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
                          Control* control) {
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
__global__ void plan(Control* control, SolverConfig cfg, const double* minima,
                     int count, double cp) {
    double low = DBL_MAX;
    if (count) {
        for (int i = threadIdx.x; i < count; i += blockDim.x)
            if (minima[i] < low) low = minima[i];
        low = block_min(low);
    }
    if (!threadIdx.x) {
        Step& step = control->step;
        control->active = !control->failed && !step.finished(cfg);
        if (!control->active) return;
        if (count) step.stable_dt = low/cp;
        if (!step.next(cfg)) {
            control->failed = 1;
            control->active = 0;
        }
    }
}

template<class T, bool Gather>
__global__ void move_nodes(Fields<T> a, const Control* control, T damping) {
    const int n = blockIdx.x * blockDim.x + threadIdx.x;
    if (n >= a.nn || !control->active) return;
    const Vec<T> force = Gather ? a.gather(n) : a.f.get(n);
    a.move(n, force, control->step, damping);
    if (!Gather) a.f.set(n, {});
}

__device__ inline void scatter_add(float* p, float value) {
    atomicAdd(p, value);
}

__device__ inline void scatter_add(double* p, double value) {
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ < 600
    auto bits = reinterpret_cast<unsigned long long*>(p);
    auto old = *bits;
    unsigned long long prev;
    do {
        prev = old;
        old = atomicCAS(bits, prev, __double_as_longlong(value + __longlong_as_double(prev)));
    } while (prev != old);
#else
    atomicAdd(p, value);
#endif
}

template<class T, bool Gather>
__global__ void evaluate_elements(Fields<T> a, Material<T> mat, Control* control,
                                  double* minima, bool refresh) {
    if (!control->active) return;
    const int e = blockIdx.x * blockDim.x + threadIdx.x;
    double length = DBL_MAX;
    if (e < a.ne) {
        Vec<T> force[8];
        length = double(a.evaluate(e, mat, control->step.dt, force));
        if (!(length > 0) || !isfinite(length)) {
            atomicExch(&control->failed, 1);
        } else {
            for (int i = 0; i < 8; ++i) {
                const int slot = i*a.ne + e;
                if (Gather) a.corner.set(slot, force[i]);
                else {
                    const int n = a.nodes[slot];
                    scatter_add(a.f.x+n, force[i].x);
                    scatter_add(a.f.y+n, force[i].y);
                    scatter_add(a.f.z+n, force[i].z);
                }
            }
        }
    }
    if (refresh) {
        const double low = block_min(length);
        if (!threadIdx.x) minima[blockIdx.x] = low;
    }
}

// Fixed trees keep diagnostic reductions deterministic. No atomics, and
// no node or element arrays need to cross PCIe at output time.
__device__ Totals block_sum(Totals sum) {
    __shared__ Totals tmp[threads];
    const int i = threadIdx.x;
    tmp[i] = sum;
    __syncthreads();
    for (int d = threads/2; d; d /= 2) {
        if (i < d) tmp[i].add(tmp[i+d]);
        __syncthreads();
    }
    return tmp[0];
}

template<class T, bool Gather>
__global__ void sample_partials(Fields<T> a, double* partial) {
    const int n = blockIdx.x * blockDim.x + threadIdx.x;
    Totals sum{};
    if (n < a.nn) sum.node(a,n,Gather);
    if (n < a.ne) {
        sum.ie = a.ie[n];
        sum.hg = a.hg[n];
    }
    sum = block_sum(sum);
    if (!threadIdx.x) {
        const int b = blockIdx.x, stride = gridDim.x;
        partial[b] = sum.top;
        partial[b+stride] = sum.bottom;
        partial[b+2*stride] = sum.ke;
        partial[b+3*stride] = sum.ie;
        partial[b+4*stride] = sum.hg;
    }
}

template<class T>
__global__ void finish_sample(Fields<T> a, Probes probes, const Control* control,
                              const double* partial, int count, Sample* out) {
    Totals sum{};
    for (int b = threadIdx.x; b < count; b += blockDim.x) {
        sum.add({partial[b],partial[b+count],partial[b+2*count],
                 partial[b+3*count],partial[b+4*count]});
    }
    sum = block_sum(sum);
    if (!threadIdx.x) *out = sum.sample(control->step, a, probes);
}

template<class T, bool Gather>
Result integrate(const Mesh<T>& m, const SolverConfig& cfg) {
    Result result;
    Allocations mem;
    const int nn = m.node_count(), ne = m.element_count();
    const int nb = blocks(nn), eb = blocks(ne), sb = std::max(nb, eb);
    T* mass = mem.allocate<T>(nn);
    const Fields<T> a{
        nn, ne, mem.upload(m.nodes), mem.upload(m.node_corner_ptr), mem.upload(m.node_corner_idx),
        mem.upload(m.bc), mem.upload(m.X0), mem.upload(m.Y0), mem.upload(m.Z0), mass,
        mem.upload(m.load_x), mem.upload(m.load_y), mem.upload(m.load_z),
        planes(mem.allocate<T>(3ULL*nn), nn), planes(mem.allocate<T>(3ULL*nn), nn),
        Gather ? Axes<T>{} : planes(mem.allocate<T>(3ULL*nn), nn),
        Gather ? planes(mem.allocate<T>(24ULL*ne), 8*ne) : Axes<T>{},
        mem.allocate<T>(6ULL*ne), mem.allocate<T>(12ULL*ne),
        mem.allocate<double>(ne), mem.allocate<double>(ne)};
    auto* parts = mem.allocate<T>(ne);
    auto* minima = mem.allocate<double>(eb);
    auto* partial = mem.allocate<double>(5ULL*sb);
    auto* control = mem.allocate<Control>(1);
    auto* output = mem.allocate<Sample>(max_samples);
    result.device_bytes = mem.bytes;

    const Material<T> mat(cfg);
    if (!(mat.cp > 0) || !std::isfinite(mat.cp)) throw std::invalid_argument("Invalid wave speed");
    reference<<<eb,threads>>>(a,mat,parts,minima,control);
    assemble_mass<<<nb,threads>>>(a,parts,mass);
    plan<<<1,threads>>>(control,cfg,minima,eb,double(mat.cp));
    FHY_CUDA(cudaGetLastError());

    // Read one initial estimate for launch scheduling. All actual dt decisions
    // (including termination) are made by plan on the device.
    Control host{};
    FHY_CUDA(cudaMemcpy(&host, control, sizeof(host), cudaMemcpyDeviceToHost));
    if (host.failed) throw std::runtime_error("Invalid initial geometry or step");
    const int capacity = cfg.sample_every ? max_samples : 1;
    std::vector<Event> begin(capacity), end(capacity);
    std::vector<Sample> batch(capacity);
    const auto sample = [&](int i) {
        sample_partials<T,Gather><<<sb,threads>>>(a,partial);
        finish_sample<<<1,threads>>>(a,m.probes,control,partial,sb,output+i);
    };
    double queued = 0, next_output = cfg.sample_every;
    int until_cfl = cfg.cfl_every;
    bool reduce = false;
    do {
        // A batch contains many cycles, even for sample_every=1. Estimation
        // affects only how many launches to submit before checking progress.
        const double remaining = (cfg.tend - (queued ? host.step.time : 0.0)) / host.step.dt;
        const double target = cfg.steps > 0 ? cfg.steps :
            queued + std::min(8192.0, std::max(1.0, std::ceil(remaining)));
        int count = 0, outputs = 0;
        while (queued < target && count < capacity) {
            const double stop = cfg.sample_every ? std::min(target, next_output) : target;
            begin[count].mark();
            for (; queued < stop; queued += 1) {
                if (queued > 0)
                    plan<<<1,reduce ? threads : 1>>>(control,cfg,minima,reduce ? eb : 0,double(mat.cp));
                move_nodes<T,Gather><<<nb,threads>>>(a,control,T(cfg.damping));
                reduce = cfg.dt == 0 && --until_cfl == 0;
                if (reduce) until_cfl = cfg.cfl_every;
                evaluate_elements<T,Gather><<<eb,threads>>>(a,mat,control,minima,reduce);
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
        // At unscheduled group boundaries only the small clock is checked.
        if (host.step.finished(cfg) && outputs < count) sample(outputs++);
        if (outputs) {
            FHY_CUDA(cudaGetLastError());
            FHY_CUDA(cudaMemcpy(batch.data(),output,outputs*sizeof(Sample),cudaMemcpyDeviceToHost));
        }
        for (int i = 0; i < count; ++i) {
            float ms = 0;
            FHY_CUDA(cudaEventElapsedTime(&ms,begin[i].handle,end[i].handle));
            result.loop_seconds += double(ms)*0.001;
            if (i >= outputs) continue;
            const auto& s = batch[i];
            const bool final = cfg.steps > 0 ? s.step >= cfg.steps : s.time >= cfg.tend;
            result.samples.push_back(s);
            if (final) break;
        }
    } while (!host.step.finished(cfg));
    return result;
}

} // namespace

template<class T>
Result solve_gpu(const Mesh<T>& mesh, const SolverConfig& cfg) {
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    cfg.validate();
    mesh.validate();
    Result result = cfg.assembly == AssemblyMode::Gather ?
        integrate<T,true>(mesh,cfg) : integrate<T,false>(mesh,cfg);
    result.wall_seconds = std::chrono::duration<double>(Clock::now()-start).count();
    return result;
}

template Result solve_gpu<float>(const Mesh<float>&, const SolverConfig&);
template Result solve_gpu<double>(const Mesh<double>&, const SolverConfig&);

} // namespace fhy
