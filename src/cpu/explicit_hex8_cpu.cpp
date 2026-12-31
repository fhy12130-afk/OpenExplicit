#include "explicit_hex8_cpu.hpp"
#include <algorithm>
#include <cmath>
#include "thread_pool.hpp"
#include "common/fields.hpp"
#include <chrono>

namespace fhy {

namespace {

template<class T, bool Plastic, bool Concrete = false>
Result integrate(const Mesh<T>& m, const SolverConfig& cfg, const Checkpoint<T>* initial,
                 Checkpoint<T>* final_state) {
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    cfg.validate();
    m.require_one_point_hex();
    const Material<T> mat(cfg);
    const int nn = m.node_count(), ne = m.element_count();
    const bool gather = cfg.assembly == AssemblyMode::Gather;
    Checkpoint<T> state;
    Step& step = state.step;
    if (!initial) {
        state.material = cfg.material;
        state.assembly = cfg.assembly;
        state.until_cfl = cfg.cfl_every;
        state.resize(nn,ne);
    }
    const auto mass = lump_mass(m,mat,step.stable_dt,
                                Concrete && !initial ? state.kc_V0.data() : nullptr);
    if (initial) {
        initial->check_inputs(m,cfg);
        if (initial->step.finished(cfg)) throw std::invalid_argument("Restart target already reached");
        state = *initial;
        if (state.assembly != cfg.assembly) {
            (gather ? state.corner : state.f) = state.convert_resistance(m);
            (gather ? state.f : state.corner).clear();
            state.assembly = cfg.assembly;
        }
    }
    const double start_step = step.step;
    const auto a = state.host_fields(m,mass.data());
    ThreadPool pool(cfg.threads);
    using Length = std::conditional_t<Concrete,double,T>;
    std::vector<Length> lengths(std::min(pool.num_threads(),ne));

    Result result;
    auto interval = Clock::now();
    int& until_cfl = state.until_cfl;
    int until_sample = cfg.sample_every;
    while (!step.finished(cfg)) {
        if (!step.next(cfg)) throw std::runtime_error("Time step cannot advance");
        // The first kick uses zero initial internal force. Subsequent
        // kicks consume the forces from the preceding stress update.
        pool.parallel_for(nn,[&](int n, int) {
            const auto resistance = gather ? a.gather(n) : a.f.get(n);
            a.move(n, resistance, step, T(cfg.damping));
            if (!gather) a.f.set(n, {});
        });
        const bool refresh = cfg.dt == 0 && --until_cfl == 0;
        pool.parallel_chunks(ne,[&](int begin, int end, int tid) {
            Length shortest = std::numeric_limits<Length>::max();
            for (int e=begin; e<end; ++e) {
                Vec<T> force[8];
                const Length length = a.template evaluate<Plastic,Concrete>(e,mat,step.dt,force);
                if (!(length > 0) || !std::isfinite(length))
                    throw std::runtime_error("Nonpositive or nonfinite element geometry");
                if (refresh) shortest = std::min(shortest,length);
                a.assemble(e,force,gather);
            }
            if (refresh) lengths[tid] = shortest;
        });
        if (refresh) {
            const Length min_length = *std::min_element(lengths.begin(),lengths.end());
            // Once every element is deleted, keep the last finite step.
            if constexpr (Concrete) {
                if (min_length < DBL_MAX) step.stable_dt = min_length/double(mat.cp);
            } else {
                step.stable_dt = double(min_length)/double(mat.cp);
            }
            until_cfl = cfg.cfl_every;
        }
        if ((cfg.sample_every && --until_sample == 0) || step.finished(cfg)) {
            result.loop_seconds += std::chrono::duration<double>(Clock::now()-interval).count();
            // Preserve summation order independently of the CPU thread count.
            std::conditional_t<Plastic,PlasticTotals,Totals> sum{};
            for (int n = 0; n < nn; ++n) sum.node(a,n,gather);
            for (int e = 0; e < ne; ++e) sum.element(a,e);
            result.samples.push_back(sum.sample(step,a,m.probes));
            until_sample = cfg.sample_every;
            interval = Clock::now();
        }
    }
    result.executed_steps = step.step - start_step;
    if (final_state) {
        state.stamp(m,cfg);
        *final_state = std::move(state);
    }
    result.wall_seconds = std::chrono::duration<double>(Clock::now()-start).count();
    return result;
}

} // namespace

template<class T>
Result solve_cpu(const Mesh<T>& mesh, const SolverConfig& cfg,
                 typename Checkpoint<T>::Input initial_state,
                 typename Checkpoint<T>::Output final_state) {
    if (cfg.material == MaterialModel::KCConcrete)
        return integrate<T,false,true>(mesh,cfg,initial_state,final_state);
    if (cfg.material == MaterialModel::J2Plastic)
        return integrate<T,true>(mesh,cfg,initial_state,final_state);
    return integrate<T,false>(mesh,cfg,initial_state,final_state);
}

template Result solve_cpu<float>(const Mesh<float>&, const SolverConfig&,
                                 const Checkpoint<float>*, Checkpoint<float>*);
template Result solve_cpu<double>(const Mesh<double>&, const SolverConfig&,
                                  const Checkpoint<double>*, Checkpoint<double>*);

} // namespace fhy
