#include "explicit_hex8_cpu.hpp"
#include "common/fields.hpp"
#include <chrono>

namespace fhy {

template<class T>
Result solve_cpu(const Mesh<T>& m, const SolverConfig& cfg) {
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    cfg.validate();
    const Material<T> mat(cfg);
    Step step{};
    const auto mass = lump_mass(m, mat, step.stable_dt);
    const int nn = m.node_count(), ne = m.element_count();
    const bool gather = cfg.assembly == AssemblyMode::Gather;
    std::vector<T> u(3ULL*nn), v(3ULL*nn), f(3ULL*nn), corner(gather ? 24ULL*ne : 0);
    std::vector<T> stress(6ULL*ne), Q(12ULL*ne);
    std::vector<double> ie(ne), hg(ne);
    const Fields<T> a{
        nn, ne, m.nodes.data(), m.node_corner_ptr.data(), m.node_corner_idx.data(),
        m.bc.data(), m.X0.data(), m.Y0.data(), m.Z0.data(), mass.data(),
        m.load_x.empty() ? nullptr : m.load_x.data(), m.load_y.empty() ? nullptr : m.load_y.data(),
        m.load_z.empty() ? nullptr : m.load_z.data(),
        planes(u.data(),nn), planes(v.data(),nn), planes(f.data(),nn),
        gather ? planes(corner.data(),8*ne) : Axes<T>{},
        stress.data(), Q.data(), ie.data(), hg.data()};

    Result result;
    auto interval = Clock::now();
    int until_cfl = cfg.cfl_every, until_sample = cfg.sample_every;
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
            const T length = a.evaluate(e, mat, step.dt, force);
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
            Totals sum{};
            for (int n = 0; n < nn; ++n) sum.node(a,n,gather);
            for (int e = 0; e < ne; ++e) {
                sum.ie += ie[e];
                sum.hg += hg[e];
            }
            result.samples.push_back(sum.sample(step,a,m.probes));
            until_sample = cfg.sample_every;
            interval = Clock::now();
        }
    }
    result.wall_seconds = std::chrono::duration<double>(Clock::now()-start).count();
    return result;
}

template Result solve_cpu<float>(const Mesh<float>&, const SolverConfig&);
template Result solve_cpu<double>(const Mesh<double>&, const SolverConfig&);

} // namespace fhy
