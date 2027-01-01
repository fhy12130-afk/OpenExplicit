#include "io/runtime_control.hpp"
#include "implicit/unified_solver.hpp"
#include "structural_cpu.hpp"
#include <algorithm>
#include "thread_pool.hpp"
#include "common/structural_setup.hpp"
#include "common/subcycling.hpp"
#include "multiphysics/explicit_coupling.hpp"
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

    template<Phase P,bool Extended=false>
    void launch(int count, bool reset=false) {
        // Waking workers for every small nodal or contact phase costs more
        // than the work on the verification column. Constitutive updates
        // are expensive enough to distribute even on a small mesh.
        constexpr int threshold = P==Phase::Solids || P==Phase::Beams ||
                                  P==Phase::Shells || P==Phase::Discrete ? 2 :
                                  P==Phase::Build3D || P==Phase::Detect3D ||
                                  P==Phase::Apply3D || P==Phase::Order3D ? 128 : 512;
        if (count < threshold) {
            for (int i=0; i<count; ++i) v.template run<P,Extended>(i,reset);
        } else {
            pool.parallel_for(count,[&](int i, int){ v.template run<P,Extended>(i,reset); });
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
StructuralResult<T> solve_structural_cpu_stream(const StructuralModel<T>& m,
                                               const StructuralState<T>* initial,
                                               StructuralOutput<T>* output) {
    using namespace structural_detail;
    const bool needs_preload=m.preload && (!initial || initial->step.time<m.preload->cfg.tend);
    if (needs_preload || m.implicit.enabled || m.implicit.post_modal || m.multiphysics.soln==1) {
        if (m.cfg.subcycle_max_ratio<=1)
            return solve_unified(m,initial,output,solve_structural_cpu_stream<T>,nullptr);
        auto single=m;
        single.cfg.subcycle_max_ratio=0;
        auto result=solve_unified(single,initial,output,solve_structural_cpu_stream<T>,nullptr);
        result.subcycling.diagnostic="implicit, modal or thermal analysis";
        return result;
    }
    const bool handoff=initial && initial->unified.phase!=UnifiedState::Phase::Explicit;
    Workspace<T> w(m,initial,1);
    if (handoff) {
        // Reassemble the explicit forces and CFL with zero history increment.
        w.clock.step.dt=0;
        w.result.state.unified.phase=UnifiedState::Phase::Explicit;
        w.result.state.unified.acceleration.clear();
    }
    const unsigned first=output && !handoff ? output->schedule.enabled & (initial ? (OutputSchedule::plot|OutputSchedule::progress) : ~0u) : 0;
    if (output) w.clock.schedule=output->schedule;
    if (first&OutputSchedule::databases) w.clock.slot=0;
    Host host;
    const auto v = w.view(host);
    Cpu<T> cpu{v,m.cfg.threads};
    ExplicitCoupling<T> scalar(m);
    const auto coupled=[&](bool start) {
        if (scalar.fields.empty()) return false;
        if (!w.clock.active) return true;
        auto& s=w.result.state;
        scalar.prepare(m,s,w.reference_temp,w.clock.step,start,nullptr);
        cpu.pool.parallel_for(v.es,[&](int e,int) {
            v.template evaluate_solid<true,true>(e,scalar.fields.data(),
                                                  scalar.work.empty()?nullptr:scalar.work.data());
        });
        if (!start && !scalar.work.empty()) deposit_plastic_heat(m,s,scalar.work);
        return true;
    };
    if (initial && !handoff) {
        cpu.template launch<Phase::RestoreMass>(v.ns+v.nb);
        if (v.shared_count) cpu.template launch<Phase::JoinMass>(v.shared_count);
    } else cycle(cpu,v,true,false,coupled);
    if ((first&OutputSchedule::databases) || (!initial && output && output->plot_energy))
        initial_diagnostics(cpu,v);
    if (first) w.output(*output,first);
    const auto start = std::chrono::steady_clock::now();
    std::unique_ptr<Subcycling<T>> sub;
    if (m.cfg.subcycle_max_ratio>1) {
        if (const char* why=subcycle_incompatibility(m)) w.result.subcycling.diagnostic=why;
        else sub=std::make_unique<Subcycling<T>>(m,v);
    }
    auto* const control=output ? output->control : nullptr;
    unsigned written=first;
    while (!w.clock.step.finished(m.cfg)) {
        if (control && control->poll([&](bool stop) {
            if (stop) {
                w.clock.slot=0;
                cpu.template launch<Phase::Record>(std::max(1,std::max(v.rigid.count,v.nplanes)));
                w.stopped_sample();
            }
            w.output(*output,OutputSchedule::sense | (stop ? output->schedule.enabled & ~written : 0u));
        })) break;
        if (sub) sub->advance(cpu,v,w.result.subcycling);
        else cycle(cpu,v,false,true,coupled);
        if (w.clock.failed) throw std::runtime_error("Structural time step cannot advance");
        if (w.clock.count) w.collect();
        written=w.clock.pending;
        if (written) w.output(*output,written);
    }
    if (sub) sub->finish(w.result.subcycling);
    w.result.loop_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    return w.finish();
}

template StructuralResult<float> solve_structural_cpu_stream(const StructuralModel<float>&,
                                                      const StructuralState<float>*, StructuralOutput<float>*);
template StructuralResult<double> solve_structural_cpu_stream(const StructuralModel<double>&,
                                                       const StructuralState<double>*, StructuralOutput<double>*);
} // namespace fhy
