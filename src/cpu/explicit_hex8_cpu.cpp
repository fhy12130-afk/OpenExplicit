#include "io/runtime_control.hpp"
#include "explicit_hex8_cpu.hpp"
#include <algorithm>
#include <cmath>
#include "thread_pool.hpp"
#include "common/fields.hpp"
#include <chrono>
#include <cstdint>
#include <numeric>

namespace fhy {

namespace {

template<class T, bool Plastic, bool Concrete = false>
Result integrate(const Mesh<T>& m, const SolverConfig& cfg, const Checkpoint<T>* initial,
                 Checkpoint<T>* final_state, BarOutput<T>* output) {
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    cfg.validate();
    if (cfg.history_size())
        throw std::invalid_argument("M13 material history requires the structural solver");
    m.require_one_point_hex();
    Material<T> mat(cfg);
    std::vector<TimePoint> curves;
    mat.append_tables(cfg,curves);
    mat.points = curves.data();
    const int nn = m.node_count(), ne = m.element_count();
    const bool gather = cfg.assembly == AssemblyMode::Gather;
    Checkpoint<T> state;
    Step& step = state.step;
    if (!initial) {
        state.material = cfg.material;
        state.assembly = cfg.assembly;
        state.until_cfl = cfg.cfl_every;
        state.resize(nn,ne,cfg.deletable());
    }
    std::vector<T> reference(mat.cscm && !initial ? ne : 0);
    auto* volumes = mat.kc ? state.kc_V0.data() : mat.cscm ? reference.data() : nullptr;
    const auto mass = lump_mass(m,mat,step.stable_dt,initial ? nullptr : volumes);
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
    if (mat.cscm && !initial)
        for (int e=0; e<ne; ++e) a.initialize_cap(e,*mat.cscm,reference[e]);
    ThreadPool pool(cfg.threads);
    std::vector<double> lengths(std::min(pool.num_threads(),ne));

    Result result;
    const auto schedule=output ? output->schedule : OutputSchedule{};
    const unsigned first=schedule.enabled & (start_step ? (OutputSchedule::plot|OutputSchedule::progress) : ~0u);
    const auto top=checkpoint_detail::actuator_nodes(m,schedule);
    std::vector<double> free_work(checkpoint_detail::free_work_needed(m,cfg,schedule) ? nn : 0);
    auto* const work_data=free_work.empty() ? nullptr : free_work.data();
    checkpoint_detail::BarWork work;
    auto record_work=[&](bool first_state) {
        double force=0, kinetic=0;
        for (int n : top) {
            force+=gather ? a.gather(n).y : a.f.y[n];
            const double vy=a.v.y[n];
            kinetic+=.5*a.mass[n]*vy*vy;
        }
        work.record(force,a.u.y[top.front()],kinetic,first_state);
        return work.total(kinetic);
    };
    if (!top.empty()) record_work(true);
    auto* const control=output ? output->control : nullptr;
    if (schedule.enabled || control) state.stamp(m,cfg);
    if (first) output->append(state,first,work.external);
    auto interval = Clock::now();
    int& until_cfl = state.until_cfl;
    int until_sample = cfg.sample_every;
    const auto sample=[&]() {
        // Preserve summation order independently of the CPU thread count.
        std::conditional_t<Plastic,PlasticTotals,Totals> sum{};
        for (int n = 0; n < nn; ++n) sum.node(a,n,gather);
        for (int e = 0; e < ne; ++e) sum.element(a,e);
        result.samples.push_back(sum.sample(step,a,m.probes));
    };
    unsigned written=first;
    double actuator=work.external;
    while (!step.finished(cfg)) {
        if (control && control->poll([&](bool stop) {
            const unsigned mask=OutputSchedule::sense | (stop ? schedule.enabled & ~written : 0u);
            output->append(state,mask,std::accumulate(free_work.begin(),free_work.end(),actuator));
        })) {
            if (result.samples.empty() || result.samples.back().step!=step.step) sample();
            break;
        }
        const double previous=step.time;
        if (!checkpoint_detail::advance_bar(step,cfg,schedule))
            throw std::runtime_error("Time step cannot advance");
        // The first kick uses zero initial internal force. Subsequent
        // kicks consume the forces from the preceding stress update.
        pool.parallel_for(nn,[&](int n, int) {
            const auto resistance = gather ? a.gather(n) : a.f.get(n);
            checkpoint_detail::bar_move(a,n,resistance,step,T(cfg.damping+cfg.rayleigh_alpha),work_data);
            if (!gather) a.f.set(n, {});
        });
        const bool refresh = (cfg.dt == 0 || cfg.rayleigh_beta>0) && --until_cfl == 0;
        pool.parallel_chunks(ne,[&](int begin, int end, int tid) {
            double shortest = DBL_MAX;
            for (int e=begin; e<end; ++e) {
                Vec<T> force[8];
                const double length = a.template evaluate<Plastic,Concrete>(e,mat,step.dt,force,step.time);
                if (!(length > 0) || !std::isfinite(length))
                    throw std::runtime_error("Nonpositive or nonfinite element geometry");
                if (refresh) shortest = std::min(shortest,length);
                a.assemble(e,force,gather);
            }
            if (refresh) lengths[tid] = shortest;
        });
        if (refresh) {
            const double min_length = *std::min_element(lengths.begin(),lengths.end());
            // Once every element is deleted, keep the last finite step.
            if (min_length < DBL_MAX) step.stable_dt = min_length/double(mat.cp);
            until_cfl = cfg.cfl_every;
        }
        actuator=top.empty() ? 0. : record_work(false);
        const auto mask=schedule.due(previous,step,step.finished(cfg));
        written=mask;
        if (mask) {
            result.loop_seconds += std::chrono::duration<double>(Clock::now()-interval).count();
            output->append(state,mask,std::accumulate(free_work.begin(),free_work.end(),actuator));
            interval=Clock::now();
        }
        if ((cfg.sample_every && --until_sample == 0) || step.finished(cfg)) {
            result.loop_seconds += std::chrono::duration<double>(Clock::now()-interval).count();
            sample();
            until_sample = cfg.sample_every;
            interval = Clock::now();
        }
    }
    result.executed_steps = step.step - start_step;
    if (final_state) {
        if (!schedule.enabled) state.stamp(m,cfg);
        *final_state = std::move(state);
    }
    result.wall_seconds = std::chrono::duration<double>(Clock::now()-start).count();
    return result;
}

} // namespace

template<class T>
Result solve_cpu_stream(const Mesh<T>& mesh, const SolverConfig& cfg,
                        typename Checkpoint<T>::Input initial_state,
                        typename Checkpoint<T>::Output final_state, BarOutput<T>* output) {
    if (cfg.material == MaterialModel::KCConcrete || cfg.material == MaterialModel::CSCM)
        return integrate<T,false,true>(mesh,cfg,initial_state,final_state,output);
    if (cfg.material == MaterialModel::J2Plastic)
        return integrate<T,true>(mesh,cfg,initial_state,final_state,output);
    return integrate<T,false>(mesh,cfg,initial_state,final_state,output);
}

template<class T>
Result solve_cpu(const Mesh<T>& mesh, const SolverConfig& cfg,
                 typename Checkpoint<T>::Input initial_state,
                 typename Checkpoint<T>::Output final_state) {
    return solve_cpu_stream<T>(mesh,cfg,initial_state,final_state,nullptr);
}

template Result solve_cpu_stream<float>(const Mesh<float>&, const SolverConfig&,
                                        const Checkpoint<float>*, Checkpoint<float>*, BarOutput<float>*);
template Result solve_cpu_stream<double>(const Mesh<double>&, const SolverConfig&,
                                         const Checkpoint<double>*, Checkpoint<double>*, BarOutput<double>*);

template Result solve_cpu<float>(const Mesh<float>&, const SolverConfig&,
                                 const Checkpoint<float>*, Checkpoint<float>*);
template Result solve_cpu<double>(const Mesh<double>&, const SolverConfig&,
                                  const Checkpoint<double>*, Checkpoint<double>*);

} // namespace fhy
