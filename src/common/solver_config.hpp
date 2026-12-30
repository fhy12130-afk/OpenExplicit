#pragma once

#include "types.hpp"
#include <cfloat>
#include <stdexcept>

namespace fhy {

struct SolverConfig {
    double young = 3.0e10;
    double poisson = 0.2;
    double rho = 2400;
    double qm = 0.05;
    double q1 = 1.5;
    double q2 = 0.06;
    double damping = 0;
    double delta = 0.001;
    double ramp = 0.020;
    double tssfac = 0.80;
    double dt = 0;   // Zero selects automatic CFL control.
    double steps = 0; // Positive integral values override tend.
    double tend = 0.020;
    int cfl_every = 1;
    int sample_every = 0;
    AssemblyMode assembly = AssemblyMode::Gather;

    void validate() const {
        for (double value : {young, poisson, rho, qm, q1, q2, damping, delta, ramp,
                             tssfac, dt, steps, tend}) {
            if (!std::isfinite(value)) throw std::invalid_argument("Nonfinite input");
        }
        if (young <= 0 || poisson <= -1 || poisson >= 0.5 || rho <= 0 ||
            qm < 0 || q1 < 0 || q2 < 0 || damping < 0 || ramp <= 0 ||
            tssfac <= 0 || dt < 0 || steps < 0 || steps > 2147483647.0 ||
            std::floor(steps) != steps || (steps == 0 && tend <= 0) ||
            cfl_every < 1 || sample_every < 0) {
            throw std::invalid_argument("Invalid material, time or sampling parameters");
        }
    }
};

template<class T>
struct Material {
    T lambda, shear, rho, cp, q1, q2, qm;

    explicit Material(const SolverConfig& c)
        : lambda(T(c.young * c.poisson / ((1 + c.poisson) * (1 - 2*c.poisson)))),
          shear(T(c.young / (2 * (1 + c.poisson)))), rho(T(c.rho)),
          cp(std::sqrt((lambda + T(2)*shear) / rho)),
          q1(T(c.q1)), q2(T(c.q2)), qm(T(c.qm)) {}
};

FHY_HD inline double ramp_value(double t, const SolverConfig& cfg) {
    if (t <= 0) return 0;
    if (t >= cfg.ramp) return -cfg.delta;
    const double r = t / cfg.ramp;
    return -cfg.delta * (r*r*r) * (10 + r * (6*r - 15));
}

// The step number, both step lengths and the boundary difference stay in FP64.
struct Step {
    double step, time, dt, stable_dt, kick, prescribed_u, prescribed_v;

    FHY_HD bool finished(const SolverConfig& c) const {
        return c.steps > 0 ? step >= c.steps : time >= c.tend;
    }

    FHY_HD bool next(const SolverConfig& c) {
        const double prev = dt;
        dt = c.dt > 0 ? c.dt : c.tssfac * stable_dt;
        // Compute fixed-grid times by multiplication to avoid accumulating
        // enough roundoff to create a near-zero extra step at tend.
        double end = c.dt > 0 ? (step + 1.0)*c.dt : time + dt;
        if (c.steps == 0 && c.tend - end <= 8*DBL_EPSILON*c.tend) {
            dt = c.tend - time;
            end = c.tend;
        }
        if (!(end > time && end <= DBL_MAX && dt > 0)) return false;
        kick = 0.5 * (prev + dt);
        const double u = ramp_value(end, c);
        prescribed_v = (u - prescribed_u) / dt;
        prescribed_u = u;
        time = end;
        step += 1.0;
        return true;
    }
};

} // namespace fhy
