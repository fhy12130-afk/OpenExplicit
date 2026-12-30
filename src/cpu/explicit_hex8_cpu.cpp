#include "explicit_hex8_cpu.hpp"
#include "common/fields.hpp"
#include <chrono>

namespace fhy {

namespace {

template<class T, bool Plastic>
Result integrate(const Mesh<T>& m, const SolverConfig& cfg, const Checkpoint<T>* initial,
                 Checkpoint<T>* final_state) {
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    cfg.validate();
    const Material<T> mat(cfg);
    const int nn = m.node_count(), ne = m.element_count();
    const bool gather = cfg.assembly == AssemblyMode::Gather;
    Checkpoint<T> state;
    Step& step = state.step;
    const auto mass = lump_mass(m, mat, step.stable_dt);
    if (initial) {
        initial->check_inputs(m,cfg);
        if (initial->step.finished(cfg)) throw std::invalid_argument("Restart target already reached");
        state = *initial;
        if (state.assembly != cfg.assembly) {
            (gather ? state.corner : state.f) = state.convert_resistance(m);
            (gather ? state.f : state.corner).clear();
            state.assembly = cfg.assembly;
        }
    } else {
        state.material = cfg.material;
        state.assembly = cfg.assembly;
        state.until_cfl = cfg.cfl_every;
        state.resize(nn,ne);
    }
    const double start_step = step.step;
    const Fields<T> a{
        nn, ne, m.nodes.data(), m.node_corner_ptr.data(), m.node_corner_idx.data(),
        m.bc.data(), m.X0.data(), m.Y0.data(), m.Z0.data(), mass.data(),
        m.load_x.empty() ? nullptr : m.load_x.data(), m.load_y.empty() ? nullptr : m.load_y.data(),
        m.load_z.empty() ? nullptr : m.load_z.data(),
        planes(state.u.data(),nn), planes(state.v.data(),nn),
        gather ? Axes<T>{} : planes(state.f.data(),nn),
        gather ? planes(state.corner.data(),8*ne) : Axes<T>{},
        state.stress.data(), state.Q.data(), state.ie.data(), state.hg.data(),
        Plastic ? state.epsp.data() : nullptr, Plastic ? state.back.data() : nullptr};

    Result result;
    auto interval = Clock::now();
    int& until_cfl = state.until_cfl;
    int until_sample = cfg.sample_every;
    while (!step.finished(cfg)) {
        if (!step.next(cfg)) throw std::runtime_error("Time step cannot advance");
        // The first kick uses zero initial internal force. Subsequent
        // kicks consume the forces from the preceding stress update.
        for (int n = 0; n < nn; ++n) {
            const auto resistance = gather ? a.gather(n) : a.f.get(n);
            a.move(n, resistance, step, T(cfg.damping));
            if (!gather) a.f.set(n, {});
        }
        const bool refresh = cfg.dt == 0 && --until_cfl == 0;
        T min_length = std::numeric_limits<T>::max();
        for (int e = 0; e < ne; ++e) {
            Vec<T> force[8];
            const T length = a.template evaluate<Plastic>(e, mat, step.dt, force);
            if (!(length > 0) || !std::isfinite(length))
                throw std::runtime_error("Nonpositive or nonfinite element geometry");
            if (refresh) min_length = std::min(min_length, length);
            for (int i = 0; i < 8; ++i) {
                const int slot = i*ne + e;
                if (gather) a.corner.set(slot, force[i]);
                else {
                    const int n = a.nodes[slot];
                    a.f.set(n, a.f.get(n) + force[i]);
                }
            }
        }
        if (refresh) {
            step.stable_dt = double(min_length)/double(mat.cp);
            until_cfl = cfg.cfl_every;
        }
        if ((cfg.sample_every && --until_sample == 0) || step.finished(cfg)) {
            result.loop_seconds += std::chrono::duration<double>(Clock::now()-interval).count();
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
    if (cfg.material == MaterialModel::J2Plastic)
        return integrate<T,true>(mesh,cfg,initial_state,final_state);
    return integrate<T,false>(mesh,cfg,initial_state,final_state);
}

template Result solve_cpu<float>(const Mesh<float>&, const SolverConfig&,
                                 const Checkpoint<float>*, Checkpoint<float>*);
template Result solve_cpu<double>(const Mesh<double>&, const SolverConfig&,
                                  const Checkpoint<double>*, Checkpoint<double>*);

} // namespace fhy
