#pragma once

#include "kc_concrete.hpp"
#include "johnson_cook.hpp"
#include "geotech.hpp"
#include "hyperelastic.hpp"
#include "foam.hpp"
#include "brittle.hpp"
#include "eos.hpp"
#include <cstdint>
#include "dynamic_strength.hpp"
#include "cscm.hpp"
#include <algorithm>
#include <cmath>
#include <cfloat>
#include <climits>
#include <stdexcept>
#include <memory>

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
    double rayleigh_alpha=0, rayleigh_beta=0; // 1/s and s, respectively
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
    // Set only on an explicit subinterval ending at a switch-curve
    // crossing. A global cycle target can fall on either side of it.
    bool phase_boundary = false;
};

struct StrengthEos {
    JohnsonCookConfig jc{};
    GeotechConfig geo{};
    EosConfig eos{};
    RubberConfig rubber{};
    FoamConfig foam{};
    BrittleConfig brittle{};
    bool updated_reference=false; // dynain nodes already carry F at import

    FHY_HD int slots(MaterialModel model) const {
        return strength_slots(model)+(eos.model==EosModel::None ? 0 : 3);
    }
};

// Host-only optional card data. Copying a model must not alias mutable
// material constants (notably for staged implicit/explicit solves).
class MaterialOptions {
    std::unique_ptr<StrengthEos> data;
public:
    MaterialOptions()=default;
    MaterialOptions(const MaterialOptions& other)
        : data(other.data ? std::make_unique<StrengthEos>(*other.data) : nullptr) {}
    MaterialOptions(MaterialOptions&&) noexcept=default;
    MaterialOptions& operator=(MaterialOptions other) noexcept {
        data.swap(other.data);
        return *this;
    }
    StrengthEos& extended() {
        if (!data) data=std::make_unique<StrengthEos>();
        return *data;
    }
    const StrengthEos& extended() const {
        if (!data) throw std::invalid_argument("Missing extended material card");
        return *data;
    }
    EosModel eos_model() const { return data ? data->eos.model : EosModel::None; }
};

struct SolverConfig : SolverInputs, MaterialOptions {
    int history_size() const {
        return strength_slots(material)+(eos_model()==EosModel::None ? 0 : 3);
    }
    CSCMParams cscm{};
    double src=0, srp=0, fs_fail=0;
    TimeCurve hardening, rate;
    Erosion erosion{};

    bool deletable() const {
        return (material==MaterialModel::JohnsonCook && extended().jc.deletable()) ||
               material==MaterialModel::KCConcrete || material==MaterialModel::CSCM ||
               fs_fail>0 || erosion.active();
    }
    KCParams kc{};
    double voleps = 1.50, mxeps = 0.80;
    bool enable_erosion = true;
    int subcycle_max_ratio = 0; // structural Gather, 0 or 1 keeps single-rate integration
    int threads = 1; // Execution only. Zero selects hardware concurrency.

    void validate() const {
        if (eos_model()!=EosModel::None) extended().eos.validate();
        if (material==MaterialModel::JohnsonCook) extended().jc.validate();
        if (material>=MaterialModel::SoilFoam && material<=MaterialModel::GeologicCap)
            extended().geo.validate(material);
        if (finite_solid(material) && eos_model()!=EosModel::None)
            throw std::invalid_argument("M14 laws already specify the volumetric response");
        if (rubber_model(material)) {
            extended().rubber.validate();
            if ((material==MaterialModel::Ogden)!=(extended().rubber.n>0))
                throw std::invalid_argument("Rubber type and coefficient count disagree");
        }
        if (foam_model(material)) extended().foam.validate(material,hardening);
        if (material==MaterialModel::BrittleDamage) extended().brittle.validate();
        if (material == MaterialModel::KCConcrete) {
            kc.validate();
            if (!(voleps > 0 && mxeps > 0 && std::isfinite(voleps) && std::isfinite(mxeps)))
                throw std::invalid_argument("K&C requires positive finite erosion thresholds");
        }
        if (material==MaterialModel::CSCM) cscm.validate();
        if (!std::isfinite(src) || !std::isfinite(srp) || !std::isfinite(fs_fail))
            throw std::invalid_argument("Invalid material rate or failure parameters");
        if (!hardening.empty() && (hardening.size()<2 || hardening.front().time!=0))
            throw std::invalid_argument("Hardening requires two or more points starting at zero");
        auto validate_curve = [](const TimeCurve& curve, bool positive) {
            for (std::size_t i=0; i<curve.size(); ++i) {
                const auto& a=curve[i];
                if (!std::isfinite(a.time) || !std::isfinite(a.value) ||
                    (i && curve[i-1].time>=a.time) || (positive && a.value<=0))
                    throw std::invalid_argument("Invalid material curve point");
            }
        };
        validate_curve(hardening,!foam_model(material));
        validate_curve(rate,material!=MaterialModel::KCConcrete);
        if (subcycle_max_ratio<0 || subcycle_max_ratio>16 ||
            (subcycle_max_ratio & (subcycle_max_ratio-1)))
            throw std::invalid_argument("Subcycle ratio must be 0, 1, 2, 4, 8 or 16");
        if (threads < 0) throw std::invalid_argument("Negative CPU thread count");
        const double inputs[] = {young, poisson, rho, qm, q1, q2, damping, rayleigh_alpha, rayleigh_beta, delta, ramp,
                                 tssfac, dt, steps, tend};
        for (double value : inputs) {
            if (!std::isfinite(value)) throw std::invalid_argument("Nonfinite input");
        }
        if (young <= 0 || poisson <= -1 || poisson >= 0.5 || rho <= 0 ||
            qm < 0 || q1 < 0 || q2 < 0 || damping < 0 || rayleigh_alpha<0 || rayleigh_beta<0 || ramp <= 0 ||
            tssfac <= 0 || dt < 0 || steps < 0 || steps > 2147483647.0 ||
            std::floor(steps) != steps || (steps == 0 && tend <= 0) ||
            cfl_every < 1 || sample_every < 0) {
            throw std::invalid_argument("Invalid material, time or sampling parameters");
        }
        if (material == MaterialModel::J2Plastic && hardening.empty() &&
            (!(sigy > 0 && std::isfinite(sigy)) || !(etan >= 0 && etan < young) ||
             !(beta >= 0 && beta <= 1)))
            throw std::invalid_argument("J2 requires sigy > 0, 0 <= etan < E and 0 <= beta <= 1");
    }
};

template<class T>
struct Material {
    T lambda, shear, rho, cp, q1, q2, qm;
    T sigy, H, beta;
    double rayleigh_beta=0;
    MaterialModel model;
    // Non-owning view of the solver's table (device allocation on CUDA).
    const KCParams* kc = nullptr;
    const CSCMParams* cscm = nullptr;
    DynamicStrength dynamic{};
    const TimePoint* points = nullptr;
    const TimePoint* direct_hardening = nullptr;
    double fs_fail = 0;
    Erosion erosion{};

    FHY_HD const TimePoint* flow_points() const {
        return direct_hardening ? direct_hardening : points;
    }

    void append_tables(const SolverConfig& c, std::vector<TimePoint>& data) {
        // Solver views use offsets into one packed buffer. Clear all
        // pointers to the input vectors before patching the device view.
        direct_hardening = points = nullptr;
        dynamic = {c.src,c.srp,structural_detail::append(data,c.hardening),
                   structural_detail::append(data,c.rate)};
    }
    FHY_HD bool check_failure() const {
        return model==MaterialModel::JohnsonCook || fs_fail>0 || erosion.active() || (cscm && cscm->erode>=1);
    }
    double voleps = 0, mxeps = 0;
    bool enable_erosion = false;

    explicit Material(const SolverConfig& c)
        : lambda(T(c.young * c.poisson / ((1 + c.poisson) * (1 - 2*c.poisson)))),
          shear(T(c.young / (2 * (1 + c.poisson)))), rho(T(c.rho)),
          cp(std::sqrt((lambda + T(2)*shear) / rho)),
          q1(T(c.q1)), q2(T(c.q2)), qm(T(c.qm)), sigy(0), H(0), beta(0), rayleigh_beta(c.rayleigh_beta), model(c.material) {
        // For direct point/element calls the config owns both tables,
        // just as it owns the K&C and CSCM constants.
        if (c.hardening.size()>INT_MAX || c.rate.size()>INT_MAX)
            throw std::length_error("Too many material curve points");
        dynamic={c.src,c.srp,{0,int(c.hardening.size())},{0,int(c.rate.size())}};
        direct_hardening=c.hardening.empty() ? nullptr : c.hardening.data();
        points=c.rate.empty() ? nullptr : c.rate.data();
        fs_fail=c.fs_fail;
        erosion=c.erosion;
        if (model==MaterialModel::CSCM) {
            cscm=&c.cscm;
            shear=T(cscm->G);
            lambda=T(cscm->K-2*cscm->G/3);
            cp=T(std::sqrt((cscm->K+4*cscm->G/3)/c.rho));
        } else if (model == MaterialModel::KCConcrete) {
            kc = &c.kc;
            rho = T(kc->rho);
            shear = T(kc->shear(kc->eos_Ku[0]));
            lambda = T(kc->eos_Ku[0] - (2./3)*shear);
            cp = T(kc->speed(kc->eos_Ku[0]));
            voleps = c.voleps;
            mxeps = c.mxeps;
            enable_erosion = c.enable_erosion;
        }
        if (rubber_model(model)) {
            const auto& r=c.extended().rubber;
            shear=T(r.shear());
            lambda=T(r.bulk-2.*r.shear()/3.);
            cp=T(std::sqrt((r.bulk+4.*r.shear()/3.)/c.rho));
        }
        if (foam_model(model)) {
            shear=T(.5*c.young);
            lambda=0;
            double modulus=c.young;
            for (std::size_t i=1;i<c.hardening.size();++i) {
                const auto a=c.hardening[i-1], b=c.hardening[i];
                modulus=std::max(modulus,(b.value-a.value)/(b.time-a.time));
            }
            cp=T(std::sqrt(modulus/c.rho));
        }
        if (c.eos_model()!=EosModel::None) {
            const double bulk=c.extended().eos.bulk(rho);
            lambda=T(bulk-2.*shear/3.);
            cp=T(std::sqrt((bulk+4.*shear/3.)/rho));
        }
        if (model == MaterialModel::J2Plastic) {
            if (dynamic.tabulated()) {
                sigy = T(c.hardening.front().value);
                beta = T(1);
            } else {
                sigy = T(c.sigy);
                H = T(c.young * c.etan / (c.young - c.etan));
                beta = T(c.beta);
            }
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

// Rationalized central-difference bound. Avoid subtracting nearly equal
// large numbers when the viscous limit (dt0^2 / (2 beta)) dominates.
FHY_HD inline double rayleigh_dt(double dt0,double beta) {
    if (!(beta>0 && dt0>0 && dt0<DBL_MAX)) return dt0;
    const double xi=beta/dt0;
    return (.5*dt0)/(.5*hypot(1.,xi)+.5*xi);
}

// The step number, both step lengths and the boundary difference stay in FP64.
struct Step {
    double step, time, dt, stable_dt, kick, prescribed_u, prescribed_v;

    template<class Clock>
    FHY_HD bool finished(const Clock& c) const {
        return (c.steps>0 && step>=c.steps) || ((!c.steps || c.phase_boundary) && time>=c.tend);
    }

    FHY_HD bool next(const SolverInputs& c) {
        const double prev = dt;
        dt = c.dt > 0 ? c.dt : c.tssfac * stable_dt;
        if (c.rayleigh_beta>0 || c.rayleigh_alpha>0) {
            // The benchmark bar uses a staggered, explicit mass-damping kick.
            const double visc=c.rayleigh_beta+.25*(c.rayleigh_alpha+c.damping)*stable_dt*stable_dt;
            dt=fmin(dt,fmin(c.tssfac,1.)*rayleigh_dt(stable_dt,visc));
        }
        // Compute fixed-grid times by multiplication to avoid accumulating
        // enough roundoff to create a near-zero extra step at tend.
        double end = c.dt > 0 && dt==c.dt && time == step*c.dt ? (step + 1.0)*c.dt : time + dt;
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
