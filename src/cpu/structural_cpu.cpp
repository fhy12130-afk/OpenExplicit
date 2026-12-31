#include "structural_cpu.hpp"
#include <algorithm>
#include "thread_pool.hpp"
#include "common/structural_setup.hpp"
#include <chrono>
#include <cstdint>

namespace fhy {
namespace structural_detail {

struct Host {
    template<class V> auto operator()(V& v) const { return v.empty() ? nullptr : v.data(); }
    template<class U> U* scalar(U& x) const { return &x; }
};

template<class T>
struct Cpu {
    const View<T>& v;
    ThreadPool pool;
    std::vector<double> minima;

    Cpu(const View<T>& view, int threads)
        : v(view), pool(threads), minima(std::min(pool.num_threads(),v.wave_count())) {}

    template<Phase P>
    void launch(int count, bool reset=false) {
        // Waking workers for every small nodal or contact phase costs more
        // than the work on the verification column. Constitutive updates
        // are expensive enough to distribute even on a small mesh.
        constexpr int threshold = P==Phase::Solids || P==Phase::Beams ||
                                  P==Phase::Shells || P==Phase::Discrete ? 2 :
                                  P==Phase::Build3D || P==Phase::Detect3D ||
                                  P==Phase::Apply3D || P==Phase::Order3D ? 128 : 512;
        if (count < threshold) {
            for (int i=0; i<count; ++i) v.template run<P>(i,reset);
        } else {
            pool.parallel_for(count,[&](int i, int){ v.template run<P>(i,reset); });
        }
    }

    void minimum(int count) {
        pool.parallel_chunks(count,[&](int first, int end, int tid) {
            minima[tid] = *std::min_element(v.stable+first,v.stable+end);
        });
        const double dt = *std::min_element(minima.begin(),minima.end());
        if (!(dt>0)) throw std::runtime_error("Invalid structural element geometry or time step");
        if (dt<DBL_MAX) v.clock->step.stable_dt = dt;
    }
};

} // namespace structural_detail

template<class T>
StructuralResult<T> solve_structural_cpu(const StructuralModel<T>& m,
                                        const StructuralState<T>* initial) {
    using namespace structural_detail;
    Workspace<T> w(m,initial,1);
    Host host;
    const auto v = w.view(host);
    Cpu<T> cpu{v,m.cfg.threads};
    if (initial) {
        cpu.template launch<Phase::RestoreMass>(v.ns+v.nb);
        if (v.shared_count) cpu.template launch<Phase::JoinMass>(v.shared_count);
    } else cycle(cpu,v,true,false);
    const auto start = std::chrono::steady_clock::now();
    while (!w.clock.step.finished(m.cfg)) {
        cycle(cpu,v,false,true);
        if (w.clock.failed) throw std::runtime_error("Structural time step cannot advance");
        if (w.clock.count) w.collect();
    }
    w.result.loop_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    return w.finish();
}

template StructuralResult<float> solve_structural_cpu(const StructuralModel<float>&,
                                                      const StructuralState<float>*);
template StructuralResult<double> solve_structural_cpu(const StructuralModel<double>&,
                                                       const StructuralState<double>*);
} // namespace fhy
