#pragma once

#include "types.hpp"
#include <cmath>
#include <stdexcept>

namespace fhy {

// MAT_072R3, SI units. Defaults are the R12 auto-generated 40.43 MPa card.
// Keep the table contiguous and pointer-free for upload and checkpoint hashing.
struct KCParams {
    double rho = 2400., nu = .20, fc = 4.043e7, ft = 3.543e6;
    double a0 = 1.195e7, a1 = .4463, a2 = 1.999e-9;
    double a0y = 9.024e6, a1y = .6250, a2y = 6.369e-9;
    double a0f = 0., a1f = .4417, a2f = 2.926e-9;
    double b1 = 1.600, b2 = 1.350, b3 = 1.150, omega = .500;
    double wc = 2.540e-2, post_stretch = 4.287093;
    double lam_base[13] = {0.,8e-6,2.4e-5,4e-5,5.6e-5,7.2e-5,8.8e-5,3.2e-4,
                           5.2e-4,5.7e-4,1.,10.,1.e10};
    double eta_base[13] = {0.,.85,.97,.99,1.,.99,.97,.50,.10,0.,0.,0.,0.};
    double eos_ev[10] = {0.,-.0015,-.0043,-.0101,-.0305,-.0513,-.0726,-.0943,-.174,-.208};
    double eos_p[10] = {0.,2.508e7,5.468e7,8.779e7,1.668e8,2.516e8,3.569e8,
                        5.460e8,3.188e9,4.876e9};
    double eos_Ku[10] = {1.672e10,1.672e10,1.696e10,1.781e10,2.119e10,2.458e10,
                         2.796e10,3.052e10,6.866e10,8.361e10};

    FHY_HD double shear(double Ku) const { return 1.5*Ku*(1-2*nu)/(1+nu); }
    FHY_HD double speed(double Ku) const { return sqrt((Ku + 4*shear(Ku)/3)/rho); }

    void validate() const {
        const double vals[] = {rho,nu,fc,ft,a0,a1,a2,a0y,a1y,a2y,a0f,a1f,a2f,
                               b1,b2,b3,omega,wc,post_stretch};
        for (double v : vals)
            if (!std::isfinite(v)) throw std::invalid_argument("Nonfinite K&C parameter");
        if (!(rho > 0 && nu > -1 && nu < .5 && fc > 0 && ft > 0 && ft <= fc/3 &&
              a0 > 0 && a0y >= 0 && a0f >= 0 && a1 > 0 && a1y > 0 && a1f > 0 &&
              a2 >= 0 && a2y >= 0 && a2f >= 0 && b1 >= 0 && b2 >= 0 && b3 >= 0 &&
              omega >= 0 && wc > 0 && post_stretch > 0))
            throw std::invalid_argument("Invalid K&C parameters");
        for (int i = 0; i < 13; ++i)
            if (!std::isfinite(lam_base[i]) || !(eta_base[i] >= 0 && eta_base[i] <= 1) ||
                (i ? lam_base[i] <= lam_base[i-1] : lam_base[0] != 0) ||
                (i == 4 && eta_base[i] != 1))
                throw std::invalid_argument("Invalid K&C damage table");
        for (int i = 0; i < 10; ++i)
            if (!std::isfinite(eos_ev[i]) || !std::isfinite(eos_p[i]) ||
                !std::isfinite(eos_Ku[i]) || eos_Ku[i] <= 0 ||
                (i ? eos_ev[i] >= eos_ev[i-1] || eos_p[i] < eos_p[i-1]
                   : eos_ev[0] != 0 || eos_p[0] != 0))
                throw std::invalid_argument("Invalid compaction table");
    }
};

template<class T>
struct KCState {
    T lam, ev_min, ev_p, V0;
    T visc_p, V_prev, eta_slope;
};

FHY_HD inline double kc_delta(const KCParams& k, double lam) {
    return lam > 0 ? 2*lam/(lam+k.lam_base[4]) : 0.;
}

namespace kc_detail {

FHY_HD inline double clamp_unit(double x) { return fmin(1.,fmax(-1.,x)); }

struct EOS { double p, Ku; };

// Positive pressure means compression. Extend the last loading segment
// linearly beyond the table, holding its unloading modulus constant.
FHY_HD inline EOS eos(const KCParams& k, double ev_eff, double ev_min) {
    const double x = fmin(ev_min,ev_eff);
    int i = 0;
    while (i < 8 && x < k.eos_ev[i+1]) ++i;
    const double t = (x-k.eos_ev[i])/(k.eos_ev[i+1]-k.eos_ev[i]);
    const double p = k.eos_p[i] + t*(k.eos_p[i+1]-k.eos_p[i]);
    const double Ku = k.eos_Ku[i] + fmin(t,1.)*(k.eos_Ku[i+1]-k.eos_Ku[i]);
    return {p - Ku*(ev_eff-x), Ku};
}

struct Damage { double eta, slope; };

FHY_HD inline Damage damage(const KCParams& k, double lam, double stretch) {
    // Map back onto the base abscissae so no per-element table is needed.
    const double peak = k.lam_base[4];
    const double scale = lam > peak ? stretch : 1.;
    const double x = lam > peak ? peak + (lam-peak)/scale : lam;
    int i = lam > peak ? 4 : 0;
    while (i < 12 && x > k.lam_base[i+1]) ++i;
    if (i == 12) return {k.eta_base[i],0.};
    const double slope = (k.eta_base[i+1]-k.eta_base[i])/(k.lam_base[i+1]-k.lam_base[i]);
    return {k.eta_base[i]+slope*(x-k.lam_base[i]),slope/scale};
}

FHY_HD inline double cutoff(const KCParams& k, double lam, double eta) {
    return lam > k.lam_base[4] ? -eta*k.ft : -k.ft;
}

// Willam-Warnke section: ct = 1/2 on the compression meridian, 1 on tension.
FHY_HD inline double radius(const KCParams& k, double ct, double p) {
    const double x = p/k.fc, psi1 = .5 + 1.5*k.ft/k.fc;
    if (x >= 4.76) return 1.;
    const double psi = x <= 0 ? .5 :
        x <= 1./3 ? .5 + 3*x*(psi1-.5) :
        x <= 2. ? psi1 + (x-1./3)*(.753-psi1)/(2.-1./3) :
                   .753 + (x-2.)*(1.-.753)/2.76;
    const double a = 1.-psi*psi, b = 2*psi-1, d = 4*a*ct*ct;
    return (2*a*ct + b*sqrt(fmax(0.,d + 5*psi*psi - 4*psi)))/(d+b*b);
}

FHY_HD inline double surface(const KCParams& k, double p, double lam, double eta, double ct) {
    const bool pre = lam <= k.lam_base[4];
    const double cut = cutoff(k,lam,eta);
    if (p <= cut) return 0.;
    double strength;
    if (p >= 0) {
        const double ym = k.a0 + p/(k.a1+k.a2*p);
        const double yr = k.a0f + p/(k.a1f+k.a2f*p);
        const double raw = k.a0y + p/(k.a1y+k.a2y*p);
        const double yy = p >= k.fc/3 ? raw : fmin(raw,.45*ym);
        strength = pre ? yy + eta*(ym-yy) : yr + eta*(ym-yr);
    } else {
        const double y0 = k.a0*(pre ? .45+.55*eta : eta);
        const double yt = pre ? 3*(p+k.ft)*(.45+.55*eta) : 3*(p-cut);
        strength = fmin(y0,yt);
    }
    return radius(k,ct,p)*fmax(0.,strength);
}

// A radial enhancement scales both pressure and deviatoric strength.
// Keep the compaction EOS elastic constants independent of the DIF.
FHY_HD inline double enhanced(const KCParams& k, double p, double lam, double eta,
                              double ct, double dif) {
    return dif*surface(k,p/dif,lam,eta,ct);
}

FHY_HD inline double determinant(const double* s) {
    return s[0]*s[1]*s[2] + 2*s[3]*s[4]*s[5] - s[0]*s[4]*s[4]
         - s[1]*s[5]*s[5] - s[2]*s[3]*s[3];
}

FHY_HD inline double norm2(const double* s) {
    return s[0]*s[0]+s[1]*s[1]+s[2]*s[2]+2*(s[3]*s[3]+s[4]*s[4]+s[5]*s[5]);
}

struct ReturnPoint {
    double dg, p, lam, residual;
};

struct Trial {
    const KCParams& k;
    double p0, q0, Ku, G, lam0, stretch, ct;
    double dif = 1.;

    FHY_HD ReturnPoint evaluate(double dg) const {
        double p = p0, lam = lam0;
        for (int i = 0; i < 3; ++i) {
            const double dp = fmax(100.,1.e-4*(fabs(p)+dif*k.ft));
            const double eta = damage(k,lam,stretch).eta;
            const double yp = (enhanced(k,p+dp,lam,eta,ct,dif)-
                               enhanced(k,p-dp,lam,eta,ct,dif))/(2*dp);
            p = p0 + Ku*(k.omega*yp*dg);
            lam = lam0 + dg/pow(fmax(.05,1+p/(dif*k.ft)),p >= 0 ? k.b1 : k.b2);
        }
        const double eta = damage(k,lam,stretch).eta;
        const double cut = dif*cutoff(k,lam,eta);
        double y = 0;
        if (p < cut) {
            lam += k.b3*(cut-p)/Ku;
            p = cut;
        } else {
            y = enhanced(k,p,lam,eta,ct,dif);
        }
        return {dg,p,lam,fmax(0.,q0-3*G*dg)-y};
    }

    FHY_HD ReturnPoint solve(double overstress) const {
        ReturnPoint lo{0.,p0,lam0,overstress}, hi = evaluate(q0/(3*G));
        // The upper endpoint projects onto the hydrostatic axis. Keep the
        // bracket even when the pressure derivative crosses a surface kink.
        hi.residual = fmin(0.,hi.residual);
        const double rtol = 1.e-7*(q0 + k.ft) + 1.e-7;
        for (int i = 0; i < 18; ++i) {
            const double width = hi.dg-lo.dg;
            const double t = lo.residual/(lo.residual-hi.residual);
            const double dg = lo.dg + width*(((t > .05 && t < .95) || i == 0) ? t : .5);
            const auto r = evaluate(dg);
            if (fabs(r.residual) <= rtol) return r;
            if (r.residual > 0) lo = r;
            else hi = r;
        }
        return lo.residual < -hi.residual ? lo : hi;
    }
};

// Deviatoric elastic predictor is already objectively rotated. Update the
// pressure, damage and plastic dilation together, entirely in FP64.
template<class T>
FHY_HD inline void correct(const KCParams& k, KCState<T>& s, double* dev,
                           double ev, EOS trial, T* stress, double dif=1.,
                           double* work=nullptr,double weight=0.) {
    const double q = sqrt(1.5*norm2(dev));
    const double c3 = q > 1.e-3 ? clamp_unit(13.5*determinant(dev)/(q*q*q)) : -1.;
    const double ct = cos(acos(c3)/3.);
    double lam = s.lam, p = trial.p, scale = 1.;
    double stretch = 1.;
    if (lam > k.lam_base[4]) stretch = k.post_stretch/fmax(1.,cbrt(double(s.V0))/k.wc);
    const double eta = damage(k,lam,stretch).eta;
    const double cut = dif*cutoff(k,lam,eta);
    if (p < cut && q <= 1.e-6) {
        if (lam <= k.lam_base[4]) stretch = k.post_stretch/fmax(1.,cbrt(double(s.V0))/k.wc);
        lam += k.b3*(cut-p)/trial.Ku;
        p = dif*cutoff(k,lam,damage(k,lam,stretch).eta);
        scale = 0;
    } else {
        const double over = q - enhanced(k,p,lam,eta,ct,dif);
        if (over > 0) {
            if (lam <= k.lam_base[4]) stretch = k.post_stretch/fmax(1.,cbrt(double(s.V0))/k.wc);
            const Trial t{k,p,q,trial.Ku,k.shear(trial.Ku),lam,stretch,ct,dif};
            const auto r = t.solve(over);
            scale = fmax(0.,q-3*t.G*r.dg)/q;
            lam = r.lam;
            p = r.p;
        }
    }
    s.lam = T(lam);
    s.eta_slope = T(damage(k,lam,stretch).slope);
    s.ev_p = T(double(s.ev_p)+(p-trial.p)/trial.Ku);
    s.ev_min = T(fmin(double(s.ev_min),ev-double(s.ev_p)));
    if (work) {
        const double shear=scale*(1.-scale)*norm2(dev)/(2.*k.shear(trial.Ku));
        const double dilation=(p-trial.p)/trial.Ku;
        *work+=weight*fmax(0.,shear-p*dilation);
    }
    for (int i = 0; i < 6; ++i) stress[i] = T(scale*dev[i] - (i < 3 ? p : 0.));
}

// Jacobian columns at the parent center, omitting the common factor 1/8.
// The volume-averaged gradients used for forces differ here on warped bricks.
struct CenterJacobian { Vec<double> u, v, w; };

template<class T>
FHY_HD inline CenterJacobian center(const Vec<T>* x) {
    CenterJacobian j{};
    for (int i = 0; i < 8; ++i) {
        const Vec<double> v{double(x[i].x),double(x[i].y),double(x[i].z)};
        j.u = j.u + v*((0x66 >> i & 1) ? 1. : -1.);
        j.v = j.v + v*((0xcc >> i & 1) ? 1. : -1.);
        j.w = j.w + v*(i >= 4 ? 1. : -1.);
    }
    return j;
}

// F = J J0^-1 = sum_a x_a (x) grad0_a. Cardano's largest eigenvalue of
// C = F^T F gives the maximum logarithmic principal strain.
FHY_HD inline double principal_strain(CenterJacobian j, CenterJacobian j0, double min_trace = 0.) {
    const auto vw = cross(j0.v,j0.w);
    const double inv = 1./dot(j0.u,vw);
    const auto u = vw*inv, v = cross(j0.w,j0.u)*inv, w = cross(j0.u,j0.v)*inv;
    const auto a = j.u*u.x + j.v*v.x + j.w*w.x;
    const auto b = j.u*u.y + j.v*v.y + j.w*w.y;
    const auto c = j.u*u.z + j.v*v.z + j.w*w.z;
    const double tr = dot(a,a)+dot(b,b)+dot(c,c);
    if (tr < min_trace) return 0.;
    const double tr3 = tr/3;
    const double d[6] = {dot(a,a)-tr3,dot(b,b)-tr3,dot(c,c)-tr3,dot(a,b),dot(b,c),dot(c,a)};
    const double r = sqrt(norm2(d)/6.);
    const double angle = r > 0 ? acos(clamp_unit(determinant(d)/(2*r*r*r)))/3. : 0.;
    return .5*log(tr3 + 2*r*cos(angle));
}

template<class T>
FHY_HD inline double principal_strain(const Vec<T>* x, const Vec<T>* ref, double min_trace = 0.) {
    return principal_strain(center(x),center(ref),min_trace);
}

template<class Positions>
FHY_HD inline bool erodes_impl(Positions x, Positions ref, double volume,
                          double V0, double voleps, double mxeps) {
    if (volume <= 0) return true;
    // Strict Taylor lower bounds on exp(voleps) and exp(2*mxeps) for positive thresholds.
    const double v_lb = voleps > 0 ? (1. + voleps*(1. + .5*voleps)) : 0.;
    if (volume >= V0*v_lb && log(volume/V0) >= voleps) return true;
    const double s = 2.*mxeps;
    const double c_lb = s > 0 ? (1. + s*(1. + s*(.5 + s/6.))) : 0.;
    return principal_strain(x,ref,c_lb) >= mxeps;
}

template<class T>
FHY_HD inline bool erodes(const Vec<T>* x, const Vec<T>* ref, double volume,
                           double V0, double voleps, double mxeps) {
    return erodes_impl(x,ref,volume,V0,voleps,mxeps);
}

} // namespace kc_detail
} // namespace fhy
