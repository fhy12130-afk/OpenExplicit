#pragma once

#include "types.hpp"
#include "tensor.hpp"
#include <cmath>
#include <cstdint>
#include <stdexcept>

namespace fhy {

// The elastic constants (and density) belong to Material. This table is
// shared by all integration points of one geotechnical material.
struct GeotechConfig {
    double kun=0, a0=0, a1=0, a2=0, pc=0, vcr=0, ref=0;
    double eps[10]{}, p[10]{};
    int lcur=0, count=0;
    double phi=0, cval=0, psi=0, tval=-1, et=0;
    double alpha=0, theta=0, gamma=0, beta=0, r=0, d=0, w=0, x0=0, c=0, toff=0;
    int nplot=0;

    FHY_HD double envelope(double i) const {
        return alpha+theta*i-(gamma>0 ? gamma*exp(-beta*i) : 0.);
    }
    FHY_HD double slope(double i) const {
        return theta+(gamma>0 ? gamma*beta*exp(-beta*i) : 0.);
    }
    FHY_HD double initial_kappa() const {
        // Solve X(k) = X0. Start on the concave side of the root, also
        // when the shoulder lies at L=0 and k<0.
        double k=fmin(0.,(x0-r*(alpha-gamma))/(1.+r*(theta+gamma*beta)));
        if (beta>0 && gamma>0) k=fmax(k,log(gamma/alpha)/beta);
        for (int j=0; j<32; ++j) {
            const double dk=(x0-k-r*envelope(k))/(1.+r*slope(k));
            k+=dk;
            if (fabs(dk)<=1.e-14*x0) break;
        }
        return k;
    }
    void validate(MaterialModel kind) const;
};

inline void GeotechConfig::validate(MaterialModel kind) const {
    const double fields[]={kun,a0,a1,a2,pc,vcr,ref,phi,cval,psi,tval,et,
                           alpha,theta,gamma,beta,r,d,w,x0,c,toff};
    for (double value:fields)
        if (!std::isfinite(value)) throw std::invalid_argument("Nonfinite soil parameter");
    if (kind==MaterialModel::SoilFoam) {
        if (!(kun>0 && pc<=0 && a0>=0 && (vcr==0 || vcr==1) && count>=2 && count<=10))
            throw std::invalid_argument("Invalid MAT_005 parameters or compaction table size");
        const bool reverse=std::abs(eps[0])>std::abs(eps[count-1]);
        const int last=reverse ? 0 : count-1;
        for (int j=0; j<count; ++j) {
            const int i=reverse ? count-1-j : j;
            const int prev=i+(reverse ? 1 : -1);
            if (!std::isfinite(eps[i]) || !std::isfinite(p[i]) || p[i]<0 ||
                (eps[i]!=0 && std::signbit(eps[i])!=std::signbit(eps[last])) ||
                (j && (std::abs(eps[i])<=std::abs(eps[prev]) || p[i]<p[prev])))
                throw std::invalid_argument("MAT_005 requires monotone compaction and pressure");
        }
    } else if (kind==MaterialModel::GeologicCap) {
        if (!(alpha>=gamma && gamma>=0 && theta>=0 && beta>=0 && r>0 && d>=0 &&
              w>=0 && x0>0 && toff>=0 && envelope(-toff)>=0 && std::isfinite(initial_kappa())))
            throw std::invalid_argument("Invalid MAT_025 cap or tension cutoff");
    } else if (kind==MaterialModel::MohrCoulomb || kind==MaterialModel::DruckerPrager) {
        constexpr double half_pi=1.57079632679489661923;
        if (!(phi>=0 && phi<half_pi && fabs(psi)<half_pi && cval>=0 &&
              (tval==-1 || tval>=0) && et>=0))
            throw std::invalid_argument("Invalid friction or dilation angle (radians), cohesion or hardening");
    }
}

namespace geotech_detail {

constexpr double sqrt3=1.73205080756887729353;

// The curve can be listed in order of either increasing or decreasing
// signed strain. Work internally in positive logarithmic compression.
FHY_HD inline double soil_pressure(const GeotechConfig& g,double e) {
    const int last=g.count-1;
    const int inc=fabs(g.eps[0])>fabs(g.eps[last]) ? -1 : 1;
    int i=inc>0 ? 0 : last;
    double x=fabs(g.eps[i]);
    if (x>0 && e<x) return e*g.p[i]/x;
    for (int j=1; j<last; ++j) {
        const double y=fabs(g.eps[i+inc]);
        if (e<=y) break;
        x=y;
        i+=inc;
    }
    return g.p[i]+(e-x)*(g.p[i+inc]-g.p[i])/(fabs(g.eps[i+inc])-x);
}

struct Principal {
    double hi,mid,lo;
    FHY_HD double mean() const { return (hi+mid+lo)/3.; }
};

// Jacobi rotations avoid the singular eigenvector cross products at
// triaxial compression/extension. Columns of v are the principal axes.
FHY_HD inline Principal principal(const double* s,double v[3][3]) {
    double a[3][3]={{s[0],s[3],s[5]},{s[3],s[1],s[4]},{s[5],s[4],s[2]}};
    for (int k=0; k<3; ++k) v[k][k]=1.;
    for (int it=0; it<24; ++it) {
        int i=0,j=1;
        if (fabs(a[0][2])>fabs(a[i][j])) j=2;
        if (fabs(a[1][2])>fabs(a[i][j])) { i=1; j=2; }
        if (fabs(a[i][j])<=1.e-16*(fabs(a[i][i])+fabs(a[j][j]))) break;
        const double tau=.5*(a[j][j]-a[i][i])/a[i][j];
        const double t=copysign(1.,tau)/(fabs(tau)+sqrt(1.+tau*tau));
        const double cs=1./sqrt(1.+t*t), sn=t*cs;
        const int k=3-i-j;
        const double x=a[k][i], y=a[k][j];
        a[k][i]=a[i][k]=cs*x-sn*y;
        a[k][j]=a[j][k]=sn*x+cs*y;
        a[i][i]-=t*a[i][j];
        a[j][j]+=t*a[i][j];
        a[i][j]=a[j][i]=0;
        for (int n=0; n<3; ++n) {
            const double z=v[n][i];
            v[n][i]=cs*z-sn*v[n][j];
            v[n][j]=sn*z+cs*v[n][j];
        }
    }
    for (int i=0; i<2; ++i) for (int j=i+1; j<3; ++j) {
        if (a[i][i]>=a[j][j]) continue;
        const double tmp=a[i][i];
        a[i][i]=a[j][j]; a[j][j]=tmp;
        for (int n=0; n<3; ++n) {
            const double x=v[n][i];
            v[n][i]=v[n][j]; v[n][j]=x;
        }
    }
    return {a[0][0],a[1][1],a[2][2]};
}

struct Mohr {
    double sf,cf,sg,bulk,shear,tension;

    // Each face uses its own plastic potential. On an edge the *sum*
    // of its two multipliers fixes the return, their difference cancels
    // the trial split of the equal principal stresses.
    FHY_HD Principal project(Principal t,double cohesion,double& dilation) const {
        const double a=1.+sf, b=1.-sf, h=2.*cohesion*cf;
        const double x=2.*shear*(1.+sg), y=2.*shear*(1.-sg);
        const double lambda=bulk-2.*shear/3., z=2.*sg*lambda;
        dilation=0;
        Principal s=t;
        const double f=a*t.hi-b*t.lo-h;
        if (f>0) {
            const double denom=a*x+b*y+2.*sf*z;
            const double dl=denom>0 ? f/denom : 0.;
            const double apex=sf>0 && bulk>0 ? h/(2.*sf) : t.mean();
            s={apex,apex,apex};
            if (dl>0 && x*dl<=t.hi-t.mid && y*dl<=t.mid-t.lo) {
                s={t.hi-(x+z)*dl,t.mid-z*dl,t.lo+(y-z)*dl};
                dilation=2.*sg*dl;
            } else if (x*dl>t.hi-t.mid) {
                const double avg=.5*(t.hi+t.mid);
                const double den=.5*a*x+b*y+2.*sf*z;
                const double de=den>0 ? (a*avg-b*t.lo-h)/den : 0.;
                const double hi=avg-(.5*x+z)*de, lo=t.lo+(y-z)*de;
                if (de>=0 && hi>=lo) { s={hi,hi,lo}; dilation=2.*sg*de; }
            } else if (y*dl>t.mid-t.lo) {
                const double avg=.5*(t.mid+t.lo);
                const double den=a*x+.5*b*y+2.*sf*z;
                const double de=den>0 ? (a*t.hi-b*avg-h)/den : 0.;
                const double hi=t.hi-(x+z)*de, lo=avg+(.5*y-z)*de;
                if (de>=0 && hi>=lo) { s={hi,lo,lo}; dilation=2.*sg*de; }
            }
        }
        if (tension<0 || s.hi<=tension) return s;

        // Rankine cutoff. Test one, two, then three active tensile faces.
        const double u=tension;
        dilation=(t.hi-u)/(2.*shear+lambda);
        const double one=lambda*dilation;
        Principal cut{u,t.mid-one,t.lo-one};
        if (cut.mid>u) {
            dilation=(t.hi+t.mid-2.*u)/(2.*shear+2.*lambda);
            const double two=lambda*dilation;
            cut={u,u,t.lo-two};
            if (cut.lo>u) cut={u,u,u};
        }
        if (a*cut.hi-b*cut.lo<=h) return cut;
        // Joint MC/tension return. The elastic middle stress is bounded
        // by the two possible edge intersections.
        const double low=(a*u-h)/b;
        dilation=(t.hi-u+t.lo-low)/(2.*shear+2.*lambda);
        const double shift=lambda*dilation;
        return {u,fmax(low,fmin(u,t.mid-shift)),low};
    }
};

FHY_HD inline double equivalent(Principal t,Principal s,double shear) {
    const double mean=t.mean()-s.mean();
    const double x=t.hi-s.hi-mean, y=t.mid-s.mid-mean, z=t.lo-s.lo-mean;
    return sqrt((x*x+y*y+z*z)/6.)/shear;
}

template<class T>
FHY_HD inline void mohr(const GeotechConfig& g,double bulk,double shear,double p,
                         const double* dev,T* stress,T* hist) {
    double axes[3][3]{};
    Principal t=principal(dev,axes);
    t.hi-=p; t.mid-=p; t.lo-=p;
    const Mohr mc{sin(g.phi),cos(g.phi),sin(g.psi),bulk,shear,g.tval};
    const double c0=g.cval+g.et*double(hist[0]);
    const double trial_c=((1.+mc.sf)*t.hi-(1.-mc.sf)*t.lo)/(2.*mc.cf);
    if (trial_c<=c0 && (g.tval<0 || t.hi<=g.tval)) {
        for (int i=0; i<6; ++i) stress[i]=T(dev[i]-(i<3 ? p : 0.));
        return;
    }
    double dilation=0;
    Principal s=mc.project(t,c0,dilation);
    double dep=equivalent(t,s,shear);
    if (g.et>0 && dep>0) {
        // Isotropic hardening in cohesion vs equivalent plastic strain.
        // Above 'hi' the shear surface is inactive even at the trial point.
        double lo=c0;
        double hi=fmax(trial_c,c0+g.et*dep);
        for (int j=0; j<52 && hi>lo; ++j) {
            const double c=.5*(lo+hi);
            s=mc.project(t,c,dilation);
            dep=equivalent(t,s,shear);
            if (c<c0+g.et*dep) lo=c;
            else hi=c;
        }
    }
    hist[0]+=T(dep);
    // Independently prescribed pressures cannot be used to infer the
    // plastic dilation. Retain the potential's multiplier in that case.
    hist[1]+=T(bulk>0 ? (t.mean()-s.mean())/bulk : dilation);
    const double shift=bulk>0 ? 0. : s.mean()+p;
    for (int n=0; n<6; ++n) {
        const int i=n%3,j=n<3 ? i : (i+1)%3;
        stress[n]=T((s.hi-shift)*axes[i][0]*axes[j][0]+
                    (s.mid-shift)*axes[i][1]*axes[j][1]+
                    (s.lo-shift)*axes[i][2]*axes[j][2]);
    }
}

template<class T>
FHY_HD inline void drucker(const GeotechConfig& g,double bulk,double shear,
                           double& p,double& s,T* hist) {
    // f = sqrt(J2) - alpha*p - k. Here p=-trace(sigma)/3, not -trace.
    const double sf=sin(g.phi), sg=sin(g.psi);
    const double a=2.*sf/(sqrt3*(3.-sf)), b=2.*sg/(sqrt3*(3.-sg));
    const double kc=6.*cos(g.phi)/(sqrt3*(3.-sf));
    const double k=kc*(g.cval+g.et*double(hist[0]));
    const double f=s-a*p-k;
    if (f<=0) return;
    const double den=shear+a*bulk*b+kc*g.et/sqrt3;
    const double dl=den>0 ? f/den : s/shear;
    const double old=p;
    if (shear*dl<s) {
        s-=shear*dl;
        p+=bulk*b*dl;
        hist[0]+=T(dl/sqrt3);
    } else {
        const double dep=s/(shear*sqrt3);
        hist[0]+=T(dep);
        if (a>0 && bulk>0) p=-(k+kc*g.et*dep)/a;
        s=0;
    }
    hist[1]+=T(bulk>0 ? (p-old)/bulk : b*dl);
}

struct Meridian { double i,s; }; // I1=3p and sqrt(J2)

// On the shear side, normality gives I-Itrial = 9K/G (strial-F) F'.
// The two endpoint inequalities are the tension cut and the corner.
FHY_HD inline Meridian shear_return(const GeotechConfig& g,double ratio,
                                    Meridian trial,double shoulder) {
    double lo=fmax(-g.toff,trial.i), hi=shoulder, i=lo;
    for (int j=0; j<56; ++j) {
        const double y=g.envelope(i), excess=fmax(0.,trial.s-y);
        const double slope=g.slope(i);
        const double residual=i-trial.i-ratio*excess*slope;
        if ((i==lo && residual>=0) || (i==hi && residual<=0) ||
            fabs(residual)<=1.e-13*g.x0) break;
        if (residual<0) lo=i;
        else hi=i;
        const double deriv=1.+ratio*(slope*slope+excess*g.beta*(slope-g.theta));
        i-=residual/deriv;
        if (i>hi) i=hi;
        if (i<=lo || (i==hi && residual>0)) i=.5*(lo+hi);
    }
    return {i,fmin(trial.s,g.envelope(i))};
}

// Perfectly plastic limiting case. Parameterize the normal correction
// by t=G*lambda/(1+G*lambda) on [0,1], including the hydrostatic tip.
FHY_HD inline Meridian fixed_cap(const GeotechConfig& g,double ratio,
                                 Meridian trial,double shoulder,double width) {
    const double u=trial.i-shoulder;
    if (ratio==0)
        return {trial.i,sqrt(fmax(0.,(width-u)*(width+u)))/g.r};
    double lo=0,hi=1;
    for (int j=0; j<54; ++j) {
        const double t=.5*(lo+hi);
        const double a=u*(1.-t)/(1.-t+t*ratio/(g.r*g.r));
        const double b=g.r*trial.s*(1.-t);
        if (a*a+b*b>width*width) lo=t;
        else hi=t;
    }
    return {shoulder+u*(1.-hi)/(1.-hi+hi*ratio/(g.r*g.r)),trial.s*(1.-hi)};
}

template<class T>
FHY_HD inline Meridian cap_return(const GeotechConfig& g,double bulk,double shear,
                                  Meridian trial,T* hist) {
    const double old=double(hist[0]), l0=fmax(0.,old);
    const double xold=old+g.r*g.envelope(old);
    if (trial.i<=l0) {
        if (trial.i>=-g.toff && trial.s<=g.envelope(trial.i)) return trial;
        return shear_return(g,9.*bulk/shear,trial,l0);
    }
    if (trial.i<=xold && g.r*g.r*trial.s*trial.s<=(xold-trial.i)*(xold+trial.i-2.*l0))
        return trial;
    if (g.d==0 || g.w==0) {
        const Meridian ret=fixed_cap(g,9.*bulk/shear,trial,l0,xold-l0);
        if (bulk>0) hist[2]+=T((trial.i-ret.i)/(3.*bulk));
        return ret;
    }
    // Eliminate the plastic multiplier with the incremental crush law.
    // For u=I-L and e=Delta(e_v^p), cap normality requires
    //   I=Itrial-3 K e,   s=strial u/(u+G R^2 e/3).
    // The remaining equation u^2 + (R s)^2 = (X-L)^2 is monotone in
    // kappa. The bracket includes the hydrostatic solution (s=0).
    const double factor=shear*g.r*g.r/3.;
    const double remaining=g.w*exp(-g.d*(xold-g.x0));
    double lo=old, hi=trial.i, k=old, e=0;
    Meridian ret=trial;
    for (int j=0; j<64; ++j) {
        const double l=fmax(k,0.), dl=k>=0 ? 1. : 0.;
        const double x=k+g.r*g.envelope(k), dx=1.+g.r*g.slope(k);
        const double width=x-l;
        e=-remaining*expm1(-g.d*(x-xold));
        const double de=(remaining-e)*g.d*dx;
        ret.i=trial.i-3.*bulk*e;
        const double u=ret.i-l;
        if (u<=0) {
            hi=k; k=.5*(lo+hi);
            continue;
        }
        const double du=-3.*bulk*de-dl, denom=u+factor*e;
        ret.s=trial.s*u/denom;
        const double ds=((trial.s-ret.s)*du-ret.s*factor*de)/denom;
        const double norm=sqrt(u*u+g.r*g.r*ret.s*ret.s);
        const double residual=norm-width;
        if (fabs(residual)<=1.e-13*x || hi-lo<=1.e-14*x) {
            // Near the shoulder the normality expression for s divides
            // by a small distance to L. Use the well-conditioned ellipse
            // there, keeping normality near the hydrostatic tip.
            if (u<.5*width)
                ret.s=fmin(trial.s,sqrt((width-u)*(width+u))/g.r);
            break;
        }
        if (residual>0) lo=k;
        else hi=k;
        const double deriv=(u*du+g.r*g.r*ret.s*ds)/norm-(dx-dl);
        if (deriv<0) k-=residual/deriv;
        if (!(k>lo && k<hi)) k=.5*(lo+hi);
    }
    hist[0]=T(k);
    hist[2]+=T(e); // only irreversible cap compaction hardens the cap
    return ret;
}

} // namespace geotech_detail

// de is a tensor increment (xy, yz, zx), stress has already been rotated.
// With an independent EOS the pressure is prescribed during the strength
// solve, so the plastic correction sees zero incremental bulk stiffness.
template<class T>
FHY_HD inline void geotech_update(MaterialModel kind,const GeotechConfig& cfg,
                                  double bulk,double shear,const T* de,double rel_vol,
                                  T* stress,T* hist,const double* pressure=nullptr) {
    namespace geo=geotech_detail;
    const double tr=double(de[0])+double(de[1])+double(de[2]);
    const double mean=(double(stress[0])+double(stress[1])+double(stress[2]))/3.;
    double dev[6]{},j2=0.;
    for (int i=0; i<6; ++i) {
        dev[i]=double(stress[i])-(i<3 ? mean : 0.)+
               2.*shear*(double(de[i])-(i<3 ? tr/3. : 0.));
        j2+=(i<3 ? .5 : 1.)*dev[i]*dev[i];
    }
    const double trial=sqrt(j2), k=pressure ? 0. : bulk;
    double p=pressure ? *pressure : -(mean+k*tr), s=trial;
    if (kind==MaterialModel::MohrCoulomb) {
        geo::mohr(cfg,k,shear,p,dev,stress,hist);
        return;
    }
    if (kind==MaterialModel::DruckerPrager) {
        geo::drucker(cfg,k,shear,p,s,hist);
    } else if (kind==MaterialModel::SoilFoam) {
        const double ev=-log(rel_vol), peak=fmax(ev,double(hist[0]));
        hist[0]=T(peak);
        if (!pressure) {
            const double ref=cfg.vcr==0 ? peak : fmax(0.,ev);
            p=fmax(cfg.pc,geo::soil_pressure(cfg,ref)+cfg.kun*(ev-ref));
        }
        const double radius2=fmax(0.,cfg.a0+p*(cfg.a1+p*cfg.a2));
        s=fmin(s,sqrt(radius2));
        hist[1]+=T((trial-s)/(geo::sqrt3*shear));
    } else if (kind==MaterialModel::GeologicCap) {
        const auto ret=geo::cap_return(cfg,k,shear,{3.*p,s},hist);
        if (!pressure) p=ret.i/3.;
        s=ret.s;
        hist[1]+=T((trial-s)/(geo::sqrt3*shear));
    }
    const double factor=trial>0 ? s/trial : 0.;
    for (int i=0; i<6; ++i) stress[i]=T(factor*dev[i]-(i<3 ? p : 0.));
}

} // namespace fhy
