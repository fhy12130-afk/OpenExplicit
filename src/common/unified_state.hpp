#pragma once
#include "time_curve.hpp"
#include "implicit/spectral_config.hpp"
#include <cstdint>
#include <string>

namespace fhy {

struct ImplicitConfig {
    bool enabled=false;
    int imflag=0, iform=2, nsbs=0, igs=1, cnstn=0, form=0;
    double dt0=0;
    TimeCurve switch_curve;
    int iauto=0, iteopt=11, itewin=5, kfail=0, kcycle=0;
    double dtmin=0, dtmax=0, dtexp=0;
    int nsolvr=12, ilimit=40, maxref=15;
    double dctol=1.e-3, ectol=1.e-2, rctol=1.e-2, lstol=.9, abstol=0;
    int arcmth=1, lsmtp=0;
    double arclen=0, arcdmp=0, arcpsi=1, arcalf=0, arctim=0;
    bool arc_length() const { return nsolvr==9 || nsolvr==6; }
    int imass=0, irate=0;
    bool gamma_specified=false, beta_specified=false;
    double gamma=.5, beta=.25, tdybir=0, tdydth=0, tdybur=0, alpha=0;
    int neig=0, lflag=0, rflag=0, eigmth=0, buckling_modes=0, bckmth=0;
    double center=0, lftend=0, rhtend=0, shfscl=0;
    int post_modal=0;
    bool consistent_mass=false;
    SpectralConfig spectral{};
    std::string solver="auto", eigout, d3eigv;

    void validate() const {
        const double real_fields[]={arclen,arcdmp,arcpsi,arcalf,arctim,dt0,dtmin,dtmax,dtexp,dctol,ectol,rctol,lstol,abstol,
                                    gamma,beta,tdybir,tdydth,tdybur,alpha,center,lftend,rhtend,shfscl};
        for (double v:real_fields) if (!std::isfinite(v))
            throw std::invalid_argument("Nonfinite implicit parameter");
        if (imflag>2 || (iform!=1 && iform!=2) || dt0<0 || dtmin<0 || dtmax<0 ||
            (dtmax && dtmin>dtmax) || (iauto!=0 && iauto!=1) || iteopt<1 || itewin<0 ||
            (!arc_length() && nsolvr!=1 && nsolvr!=2 && nsolvr!=12) ||
            (arc_length() && (arclen<0 || arcdmp<0 || arcpsi<0 || arcalf<0 || arctim<0 ||
                (arcmth!=1 && arcmth!=3) || lsmtp<0 || (arcdmp && arcdmp<dtmin) ||
                imass || neig || buckling_modes || (enabled && imflag!=1) || iform!=2)) || ilimit<1 || maxref<1 ||
            dctol<0 || rctol<0 || ectol<0 || abstol<0 || lstol<0 ||
            (imass!=0 && imass!=1) || beta<=0 || gamma<=0 || alpha<-.3 || alpha>0 ||
            neig<0 || post_modal<0 || buckling_modes<0 || (neig && buckling_modes) ||
            (solver!="auto" && solver!="ldl" && solver!="pcg"))
            throw std::invalid_argument("Invalid implicit analysis parameters");
        if (imflag==2 || imflag<0) {
            if (switch_curve.empty()) throw std::invalid_argument("Missing implicit switching curve");
            TimeCurve checked;
            structural_detail::append(checked,switch_curve);
        }
    }
};

// Phase data live alongside the common structural fields. Acceleration is
// the Newmark history in global DOF order, never a half-step velocity.
struct UnifiedState {
    enum class Phase : std::uint32_t { Explicit, Static, Dynamic };
    Phase phase=Phase::Explicit;
    std::uint64_t implicit_steps=0;
    double load_factor=0, implicit_dt=0;
    std::vector<double> acceleration;
    // Continuation data for the next predictor, including restarts at a fold.
    bool arc=false,preloaded_arc=false;
    std::uint64_t preload_steps=0;
    std::vector<double> arc_dead;
    double arc_delta_lambda=0, peak_load_factor=0, arc_initial_energy=0;
    std::uint64_t post_peak_steps=0;
    std::vector<double> arc_increment, arc_reference;
};
} // namespace fhy
