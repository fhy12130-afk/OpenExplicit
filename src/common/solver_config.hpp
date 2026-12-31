#pragma once

#include "kc_concrete.hpp"
#include <cmath>
#include <cfloat>
#include <stdexcept>

namespace fhy {

// Keep the device clock kernel independent of the concrete lookup tables.
struct SolverInputs {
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
    MaterialModel material = MaterialModel::Elastic;
    LoadProfile profile = LoadProfile::Monotonic;
    double sigy = 2.0e7;
    double etan = 3.0e9;
    double beta = 0.5;
};

struct SolverConfig : SolverInputs {
    KCParams kc{};
    double voleps = 1.50, mxeps = 0.80;
    bool enable_erosion = true;
    int threads = 1; // Execution only. Zero selects hardware concurrency.

    void validate() const {
        if (material == MaterialModel::KCConcrete) {
            kc.validate();
            if (!(voleps > 0 && mxeps > 0 && std::isfinite(voleps) && std::isfinite(mxeps)))
                throw std::invalid_argument("K&C requires positive finite erosion thresholds");
        }
        if (threads < 0) throw std::invalid_argument("Negative CPU thread count");
        const double inputs[] = {young, poisson, rho, qm, q1, q2, damping, delta, ramp,
                                 tssfac, dt, steps, tend};
        for (double value : inputs) {
            if (!std::isfinite(value)) throw std::invalid_argument("Nonfinite input");
        }
        if (young <= 0 || poisson <= -1 || poisson >= 0.5 || rho <= 0 ||
            qm < 0 || q1 < 0 || q2 < 0 || damping < 0 || ramp <= 0 ||
            tssfac <= 0 || dt < 0 || steps < 0 || steps > 2147483647.0 ||
            std::floor(steps) != steps || (steps == 0 && tend <= 0) ||
            cfl_every < 1 || sample_every < 0) {
            throw std::invalid_argument("Invalid material, time or sampling parameters");
        }
        if (material == MaterialModel::J2Plastic &&
            (!(sigy > 0 && std::isfinite(sigy)) || !(etan >= 0 && etan < young) ||
             !(beta >= 0 && beta <= 1)))
            throw std::invalid_argument("J2 requires sigy > 0, 0 <= etan < E and 0 <= beta <= 1");
    }
};

template<class T>
struct Material {
    T lambda, shear, rho, cp, q1, q2, qm;
    T sigy, H, beta;
    MaterialModel model;
    // Non-owning view of the solver's table (device allocation on CUDA).
    const KCParams* kc = nullptr;
    double voleps = 0, mxeps = 0;
    bool enable_erosion = false;

    explicit Material(const SolverConfig& c)
        : lambda(T(c.young * c.poisson / ((1 + c.poisson) * (1 - 2*c.poisson)))),
          shear(T(c.young / (2 * (1 + c.poisson)))), rho(T(c.rho)),
          cp(std::sqrt((lambda + T(2)*shear) / rho)),
          q1(T(c.q1)), q2(T(c.q2)), qm(T(c.qm)), sigy(0), H(0), beta(0), model(c.material) {
        if (model == MaterialModel::KCConcrete) {
            kc = &c.kc;
            rho = T(kc->rho);
            shear = T(kc->shear(kc->eos_Ku[0]));
            lambda = T(kc->eos_Ku[0] - (2./3)*shear);
            cp = T(kc->speed(kc->eos_Ku[0]));
            voleps = c.voleps;
            mxeps = c.mxeps;
            enable_erosion = c.enable_erosion;
        }
        if (model == MaterialModel::J2Plastic) {
            sigy = T(c.sigy);
            H = T(c.young * c.etan / (c.young - c.etan));
            beta = T(c.beta);
            if (!(sigy > 0) || !std::isfinite(sigy) || !std::isfinite(H))
                throw std::invalid_argument("J2 parameters out of range for selected precision");
        }
    }
};

FHY_HD inline double smooth_step(double r) {
    return (r*r*r) * (10 + r * (6*r - 15));
}

FHY_HD inline double ramp_value(double t, const SolverInputs& cfg) {
    if (t <= 0) return 0;
    if (t >= cfg.ramp) return -cfg.delta;
    const double r = t / cfg.ramp;
    if (cfg.profile == LoadProfile::Cyclic) {
        const double u = 3*r;
        if (u < 1) return -cfg.delta * smooth_step(u);
        if (u < 2) return cfg.delta * (2*smooth_step(u - 1) - 1);
        return cfg.delta * (1 - 2*smooth_step(u - 2));
    }
    return -cfg.delta * (r*r*r) * (10 + r * (6*r - 15));
}

// The step number, both step lengths and the boundary difference stay in FP64.
struct Step {
    double step, time, dt, stable_dt, kick, prescribed_u, prescribed_v;

    FHY_HD bool finished(const SolverInputs& c) const {
        return c.steps > 0 ? step >= c.steps : time >= c.tend;
    }

    FHY_HD bool next(const SolverInputs& c) {
        const double prev = dt;
        dt = c.dt > 0 ? c.dt : c.tssfac * stable_dt;
        // Compute fixed-grid times by multiplication to avoid accumulating
        // enough roundoff to create a near-zero extra step at tend.
        double end = c.dt > 0 && time == step*c.dt ? (step + 1.0)*c.dt : time + dt;
        // A clipped run and a continuous run must share the same step grid.
        // Land on the inelastic half-ramp in continuous time-controlled runs too.
        // Fixed-dt, step-count runs retain their requested uniform grid.
        double stop = c.steps == 0 ? c.tend : DBL_MAX;
        const double half = 0.5*c.ramp;
        if (c.material != MaterialModel::Elastic && (c.dt == 0 || c.steps == 0) &&
            time < half && half < stop)
            stop = half;
        if (stop - end <= 8*DBL_EPSILON*stop) {
            // At an existing grid point, subtraction can change the last
            // bits of dt, hence also the half-step velocity and next kick.
            if (end != stop) dt = stop - time;
            end = stop;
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
