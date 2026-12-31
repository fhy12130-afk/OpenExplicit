#pragma once

#include "kc_concrete.hpp"
#include "tensor.hpp"
#include <cmath>
#include <stdexcept>

namespace fhy {

// MAT_159. Material data are in deck units throughout the constitutive update.
// See Murray, FHWA-HRT-05-062, ch. 2 (figures 18-73). The parameters below
// use the R12 concrete fits, which differ from the original FHWA tables.
struct CSCMParams {
    double irate=0, erode=0, pred=0, recov=0, itract=0, incre=0;
    double G=0, K=0, alpha=0, theta=0, lambda=0, beta=0, NH=1, CH=0;
    double alpha1=0, theta1=0, lambda1=0, beta1=0;
    double alpha2=0, theta2=0, lambda2=0, beta2=0;
    double R=0, X0=0, W=0, D1=0, D2=0;
    double B=100, Gfc=0, D=.1, Gft=0, Gfs=0, pwrc=5, pwrt=1, pmod=0;
    double eta0c=0, nc=0, eta0t=0, nt=0, overc=0, overt=0, sratio=1, repow=1;

    FHY_HD double young() const { return 9*K*G/(3*K+G); }

    void generate(double fpc, double dagg, int units) {
        if (units<0 || units>4 || !(std::isfinite(fpc) && fpc>=0 && std::isfinite(dagg)))
            throw std::invalid_argument("Invalid MAT_CSCM_CONCRETE input");
        // SI quantity corresponding to one input unit.
        const double pa[] = {1.e9,1.e6,1.e6,6894.757293168361,1.};
        const double length[] = {.001,.001,.001,.0254,1.};
        const double u=pa[units], l=length[units], t=units<2 ? .001 : 1.;
        const double f=fpc>0 ? fpc*u*1.e-6 : 30.;
        const double d=dagg>0 ? dagg*l*1000 : 19.;
        const double E=18.275e9*std::cbrt(f/10)/u;
        G=E/2.3; K=E/2.1;
        alpha=(-2.99974e3*f*f+3.15778e5*f+7.72643e6)/u;
        theta=1.31372e-5*f*f+2.36334e-3*f+.213776;
        lambda=1.051e7/u; beta=1.929e-8*u;
        alpha1=.7473; lambda1=.17;
        theta1=fmax(1.e-12,-3.88312e-13*f*f-2.73745e-12*f+1.58261e-9)*u;
        beta1=fmax(1.e-10,-1.99692e-11*f*f+2.26179e-10*f+8.17569e-8)*u;
        alpha2=.66; lambda2=.16;
        theta2=fmax(1.e-12,-4.88831e-13*f*f-1.71737e-12*f+1.87847e-9)*u;
        beta2=beta1; NH=1; CH=0;
        R=5; X0=(8.63535e3*f*f-6.36049e4*f+8.46763e7)/u;
        W=.05; D1=2.5e-10*u; D2=3.492e-19*u*u;
        Gft=(20+.615*d)*std::pow(f/10,.7)/(u*l);
        Gfs=Gft; Gfc=100*Gft;
        B=100; D=.1; pwrc=5; pwrt=1; pmod=0;
        // eta = eta0 / rate^n, hence eta0 has dimensions time^(1-n).
        nc=.78; nt=.48;
        eta0c=(2.68094e-7*f*f-1.53440e-5*f+3.19335e-4)*std::pow(t,nc-1.);
        eta0t=(1.69436e-8*f*f-1.40602e-7*f+5.07289e-5)*std::pow(t,nt-1.);
        overc=(1.31199e4*f*f-3.94794e5*f+2.14859e7)/u;
        overt=overc; sratio=1; repow=1;
    }

    void validate() const {
        const double inputs[]={irate,erode,pred,recov,itract,incre,G,K,alpha,theta,lambda,beta,NH,CH,
            alpha1,theta1,lambda1,beta1,alpha2,theta2,lambda2,beta2,R,X0,W,D1,D2,
            B,Gfc,D,Gft,Gfs,pwrc,pwrt,pmod,eta0c,nc,eta0t,nt,overc,overt,sratio,repow};
        for (double x : inputs)
            if (!std::isfinite(x)) throw std::invalid_argument("Nonfinite CSCM parameter");
        if (!((irate==0 || irate==1) && (itract==0 || itract==1) && pred>=0 && pred<1 &&
              ((recov>=0 && recov<=1) || (recov>=10 && recov<=11)) && incre>=0 &&
              G>0 && K>0 && alpha>lambda && lambda>=0 && theta>=0 && beta>=0 &&
              theta+lambda*beta>0 && NH>0 && NH<=1 && CH>=0 &&
              R>0 && X0>0 && W>0 && D1>=0 && D2>=0 && (D1>0 || D2>0) &&
              B>0 && D>0 && Gft>0 && Gfc>0 && Gfs>0 && pwrt>=0 && pwrc>=0 &&
              pmod>=0 && eta0c>=0 && eta0t>=0 && nc>=0 && nt>=0 &&
              overc>=0 && overt>=0 && sratio>=0 && repow>=0))
            throw std::invalid_argument("Invalid CSCM parameters");
    }
};

template<class T>
struct CSCMState {
    T V0, kappa, evp;             // evp: positive plastic compaction
    T dt, dc, damage;             // tensile, compressive, active
    T rt, rc, at, ac;             // initial thresholds and regularized slopes
    T vp[6], strain[6], back[6]; // undamaged stress, total strain, translation
};

template<class T>
FHY_HD inline void accumulate_cscm(CSCMState<T>& a, const CSCMState<T>& b, T w) {
    a.V0+=w*b.V0; a.kappa+=w*b.kappa; a.evp+=w*b.evp;
    a.dt+=w*b.dt; a.dc+=w*b.dc; a.damage+=w*b.damage;
    a.rt+=w*b.rt; a.rc+=w*b.rc; a.at+=w*b.at; a.ac+=w*b.ac;
    for (int j=0; j<6; ++j) {
        a.vp[j]+=w*b.vp[j];
        a.strain[j]+=w*b.strain[j];
        a.back[j]+=w*b.back[j];
    }
}

namespace cscm_detail {

constexpr double sqrt3=1.7320508075688772935;

FHY_HD inline double shear(const CSCMParams& p, double I) {
    return p.alpha-p.lambda*exp(-p.beta*I)+p.theta*I;
}

// Solve I + R Ff(I) = X. The same equation with R Ff + I replaced
// by Ff alone gives the tensile apex.
FHY_HD inline double intersection(const CSCMParams& p, double X, bool tip=false) {
    const double a=tip ? 0. : 1./p.R;
    // Starting on the tensile side avoids an unbounded exponential
    // on the first Newton step for explicit cards with small lambda.
    double k=0;
    if (p.alpha-p.lambda>a*X && p.beta>0 && p.lambda>0)
        k=fmax((p.lambda+a*X-p.alpha)/(p.theta+a+p.beta*p.lambda),
               log(p.lambda/p.alpha)/p.beta);
    for (int j=0; j<16; ++j) {
        const double l=p.lambda*exp(-p.beta*k);
        const double dx=(p.alpha-l+(p.theta+a)*k-a*X)/(p.theta+a+p.beta*l);
        k-=dx;
        if (fabs(dx)<1.e-12*p.X0) break;
    }
    return k;
}

// Rubin's quadratic (Fig. 31). The stress sign is reversed in the Lode
// angle, so the triaxial compression meridian is at beta_hat=+pi/6.
struct Lode {
    double sn, cs;
    FHY_HD double cosine(Lode other) const { return sn*other.sn+cs*other.cs; }
    FHY_HD double sine(Lode other) const { return sn*other.cs-cs*other.sn; }
};

struct Rubin {
    double a,b,q2;

    FHY_HD double factor(Lode l) const {
        const double z=l.cs-a*l.sn, b1=a*z, b2=z*z+b*l.sn*l.sn, b0=-(3+b-a*a)*.25;
        return (-2*b0)/(b1+sqrt(fmax(0.,b1*b1-4*b2*b0)));
    }

    // In a 60-degree sector, set x=R sin(beta), y=R cos(beta).
    // The quadratic becomes (y-ax+a/2)^2 + b x^2 = (3+b)/4.
    // Project the trial deviator normally onto this arc, retaining the
    // corner when its adjacent faces bracket the return direction.
    FHY_HD Lode closest(Lode trial, double q) const {
        if (fabs(trial.sn)>=.5-1.e-10 || q<=factor(trial)) return trial;
        const double u=q*trial.sn, v=q*trial.cs, c=.25*(3+b);
        double lo=-.5*q2, hi=.5;
        double x=fmin(hi,fmax(lo,u)), y=0;
        for (int j=0; j<12; ++j) {
            const double z=sqrt(c-b*x*x);
            y=a*(x-.5)+z;
            const double slope=a-b*x/z;
            const double r=x-u+(y-v)*slope;
            if (fabs(r)<1.e-12 || (x==lo && r>0) || (x==hi && r<0)) break;
            if (r>0) hi=x;
            else lo=x;
            const double d=1+slope*slope-(y-v)*b*c/(z*z*z);
            x-=r/d;
            if (!(x>=lo && x<=hi)) x=.5*(lo+hi);
        }
        y=a*(x-.5)+sqrt(c-b*x*x);
        const double inv=1./sqrt(x*x+y*y);
        return {x*inv,y*inv};
    }
};

FHY_HD inline Rubin rubin(const CSCMParams& p, double I) {
    if (I<=0) return {1./sqrt3,0.,.5}; // triangular section
    const double q2=fmin(1.,fmax(.5,p.alpha2-p.lambda2*exp(-p.beta2*I)+p.theta2*I));
    const double q1=fmin(1.,fmax(sqrt3*q2/(1.+q2),
                          p.alpha1-p.lambda1*exp(-p.beta1*I)+p.theta1*I));
    const double a1=sqrt3*q2+2*q1*(q2-1);
    const double a0=2*q1*q1*(q2-1);
    const double a=(-a1+sqrt(a1*a1-4*q2*a0))/(2*q2);
    return {a,fmax(0.,(2*q1+a)*(2*q1+a)-3),q2};
}

// Rotate the principal values on the deviatoric plane, without changing
// their eigenvectors. Differentiating sin(3 beta) gives dS/d beta.
FHY_HD inline void turn(double* s, double q, double sin3, double sn, double cs) {
    if (fabs(sn)<1.e-14 || fabs(sin3)>=1 || q==0) return;
    const double xx=s[0], yy=s[1], zz=s[2], xy=s[3], yz=s[4], zx=s[5];
    const double m=2*q*q/9;
    const double sq[]={xx*xx+xy*xy+zx*zx-m,yy*yy+xy*xy+yz*yz-m,zz*zz+yz*yz+zx*zx-m,
                       (xx+yy)*xy+yz*zx,(yy+zz)*yz+zx*xy,(zz+xx)*zx+xy*yz};
    const double k=sn/sqrt(1-sin3*sin3);
    for (int j=0; j<6; ++j) s[j]=cs*s[j]-k*(3*sq[j]/q+sin3*s[j]);
}

FHY_HD inline double trace(const double* a) { return a[0]+a[1]+a[2]; }

FHY_HD inline double max_principal(const double* a) {
    const double m=trace(a)/3.;
    const double s[]={a[0]-m,a[1]-m,a[2]-m,a[3],a[4],a[5]};
    const double r=sqrt(kc_detail::norm2(s)/6.);
    if (r==0) return m;
    return m+2*r*cos(acos(kc_detail::clamp_unit(kc_detail::determinant(s)/(2*r*r*r)))/3.);
}

struct Cap { double X, k; };

FHY_HD inline Cap cap(const CSCMParams& p, double evp) {
    const double y=-log1p(-fmin(1.-1.e-14,evp/p.W));
    const double X=y>0 ? p.X0+2*y/(p.D1+sqrt(p.D1*p.D1+4*p.D2*y)) : p.X0;
    return {X,intersection(p,X)};
}

// Radius in (I=-trace(sigma), q=sqrt(3 J2)) space.
FHY_HD inline double meridian(const CSCMParams& p, Cap c, double I) {
    const double x=fmax(0.,I-c.k)/(c.X-c.k);
    const double fc=sqrt(fmax(0.,(1-x)*(1+x)));
    return sqrt3*p.NH*shear(p,I)*fc;
}

FHY_HD inline double radius(const CSCMParams& p, Cap c, Lode l, double I) {
    return meridian(p,c,I)*rubin(p,I).factor(l);
}

// Unconfined compression has q = I and Rubin factor 1. Intersect the
// ultimate meridian (before NH scaling) with that line on the initial cap.
// This also works for explicit cards that supply no compressive strength.
FHY_HD inline double unconfined_strength(const CSCMParams& p) {
    const Cap c=cap(p,0.);
    double lo=0., hi=c.X;
    for (int j=0; j<40; ++j) {
        const double I=.5*(lo+hi);
        if (meridian(p,c,I)>p.NH*I) lo=I;
        else hi=I;
    }
    return .5*(lo+hi);
}

struct Point { double I, q; };

// Closest point in the elastic compliance metric. For each I, first
// minimize over the Rubin arc, then set the pressure derivative to zero.
// The pressure also fixes the plastic compaction, so we solve for cap
// motion in the same scalar equation.
FHY_HD inline Point project(const CSCMParams& p, Point trial, Lode& l, Cap c, double evp) {
    const double K3=3*p.K;
    if (trial.I>=c.X && trial.q<1.e-12*p.X0) {
        // The meridional slope is singular at the hydrostatic endpoint.
        // Solve the crush law there directly, starting at the old cap.
        double X=c.X;
        for (int j=0; j<16; ++j) {
            const double d=X-p.X0;
            const double m=p.W*exp(-d*(p.D1+p.D2*d));
            const double r=X+K3*(p.W-m-evp)-trial.I;
            X-=r/(1.+K3*m*(p.D1+2*p.D2*d));
            if (fabs(r)<1.e-11*p.X0) break;
        }
        return {X,0.};
    }
    double lo=intersection(p,0,true);
    double hi=fmax(c.X,trial.I);
    double I=fmax(lo,fmin(trial.I,c.X));
    const Lode initial=l;
    double lastI=I, lastR=0;
    const double h=1.e-6*p.X0;
    double q=0;
    for (int j=0; j<52; ++j) {
        double e=evp+(trial.I-I)/K3;
        e=fmax(p.itract>0 ? 0. : evp,e);
        const Cap cur=e==evp ? c : cap(p,e);
        if (I>=cur.X && I>lo) {
            hi=I;
            I=.5*(lo+hi);
            continue;
        }
        const double y=fmax(0.,meridian(p,cur,I));
        const Rubin arc=rubin(p,I);
        l=y>0 ? arc.closest(initial,trial.q/y) : initial;
        q=y*arc.factor(l);
        // Differentiate the shear and cap surfaces at fixed kappa.
        const double slope=(radius(p,cur,l,I+h)-radius(p,cur,l,I-h))/(2*h);
        const double r=I-trial.I-K3/p.G*fmax(0.,trial.q*l.cosine(initial)-q)*slope;
        if (fabs(r)<1.e-10*p.X0 || hi-lo<1.e-11*p.X0 || (I==lo && r>=0))
            return {I,fmin(q,trial.q)};
        if (r<0) lo=I;
        else hi=I;
        // Safeguarded secant with a consistent tangent for the first guess.
        const double d=(I-lastI)*(r-lastR)>0 ? (r-lastR)/(I-lastI)
                                              : 1.+K3/p.G*slope*slope;
        lastI=I;
        lastR=r;
        I-=r/d;
        if (!(I>lo && I<hi) || j>15) I=.5*(lo+hi);
    }
    // lo always stays on the admissible side of the hydrostatic apex.
    const double e=fmax(p.itract>0 ? 0. : evp,evp+(trial.I-lo)/K3);
    const double y=fmax(0.,meridian(p,cap(p,e),lo));
    const Rubin arc=rubin(p,lo);
    l=y>0 ? arc.closest(initial,trial.q/y) : initial;
    return {lo,fmin(trial.q,y*arc.factor(l))};
}

// Integral in Fig. 51 is -Li2(-B)/B. Reduce to [0,1/2] with the
// inversion and Landen identities before applying the power series.
FHY_HD inline double dilog(double B) {
    const double b=B>1 ? 1./B : B;
    const double z=b/(1+b), l=log1p(b);
    double sum=.5*l*l, v=z;
    for (int i=1; i<=42; ++i) {
        sum+=v/(i*i);
        v*=z;
        if (v<1.e-15*sum) break;
    }
    if (B>1) sum=1.64493406684822644+.5*log(B)*log(B)-sum;
    return sum/B;
}

FHY_HD inline double transition(const CSCMParams& p, Point s) {
    const double t=s.q>0 ? fmin(1.,fabs(s.I)/s.q) : 1.;
    return pow(t,s.I<0 ? p.pwrt : p.pwrc);
}

// Interpolate on the inviscid surface. Using the trial stress here
// would make the rate multiplier depend strongly on substep length.
FHY_HD inline double fluidity(const CSCMParams& p, Point s, double rate) {
    if (p.irate==0 || rate<=0) return 0;
    const double t=transition(p,s);
    const double et=p.eta0t/pow(rate,p.nt), es=p.sratio*et;
    const double eta=es+t*((s.I<0 ? et : p.eta0c/pow(rate,p.nc))-es);
    const double overstress=s.I<0 ? p.overt : p.overc;
    return overstress>0 ? fmin(eta,overstress/(p.young()*rate)) : eta;
}

template<class T>
FHY_HD inline void soften(const CSCMParams& p, CSCMState<T>& h, const double* strain,
                          const double* ep, Point s, double excess) {
    const bool tensile=s.I<0;
    const double E=p.young();
    double tau=0;
    if (tensile) {
        tau=sqrt(E)*max_principal(strain);
    } else {
        // sqrt(sigma:epsilon) convention in the crack-band integral
        // (Fig. 52). The sqrt(2) factor applies to the threshold too.
        double work=0;
        for (int i=0; i<6; ++i) work+=(i<3 ? 1. : 2.)*strain[i]*ep[i];
        tau=sqrt(fmax(0.,work));
    }
    if (tau<=0) return;
    T& r=tensile ? h.rt : h.rc;
    T& a=tensile ? h.at : h.ac;
    T& damage=tensile ? h.dt : h.dc;
    const double shape=tensile ? p.D : p.B;
    if (r==0) {
        // FHWA-HRT-05-062, ch. 2, default damage parameters. Early shear
        // yielding can occur well below the peak unconfined compression
        // energy. Keep that energy as the ductile threshold floor, then
        // apply the viscoplastic shift. Compute it only at initiation.
        const double onset=tensile ? tau : fmax(tau,unconfined_strength(p)/sqrt(E));
        const double factor=1.+excess/(sqrt(E)*onset);
        const double gf=p.Gfs+transition(p,s)*((tensile ? p.Gft : p.Gfc)-p.Gfs);
        const double w=cbrt(double(h.V0))/(gf*pow(factor,p.repow));
        r=T(onset*factor);
        const double b=r*w*(1.+shape)*log1p(shape)/shape;
        a=T(tensile ? b : b+sqrt(b*b+2*w*(1.+shape)*dilog(shape)));
    }
    if (tau<=r) return;
    double dmax=.999;
    if (!tensile && s.I>s.q)
        dmax=fmin(dmax,pow((s.q/s.I)*(1.+excess/(sqrt(E)*r)),1.5));
    const double x=exp(-a*pow(dmax+.001,p.pmod)*(tau-r));
    const double d=dmax*(1.-x)/(1.+shape*x);
    damage=T(fmax(double(damage),fmin(double(damage)+.1,d)));
}

} // namespace cscm_detail

template<class T>
FHY_HD inline void advance_cscm(const CSCMParams& p, CSCMState<T>& h, T* stress,
                                T& epsp, T volume, double dt, Vec<T> x, Vec<T> y, Vec<T> z,
                                double* work=nullptr,double weight=0.) {
    using namespace cscm_detail;
    if (h.V0==0) {
        h.V0=volume;
        h.kappa=T(intersection(p,p.X0));
        h.damage=h.dc=h.dt=T(p.pred);
        for (int j=0; j<6; ++j) h.vp[j]=T(double(stress[j])/(1.-p.pred));
    }
    if (dt==0) return;
    const double a=.5*(double(x.y)-y.x), b=.5*(double(y.z)-z.y), c=.5*(double(z.x)-x.z);
    const double spin2=a*a+b*b+c*c;
    double strain[6], vp[6], back[6];
    for (int j=0; j<6; ++j) {
        strain[j]=h.strain[j];
        vp[j]=h.vp[j];
        back[j]=h.back[j];
    }
    if (spin2>0) {
        rigid_spin<double>(strain,nullptr,dt,a,b,c,spin2);
        rigid_spin<double>(vp,nullptr,dt,a,b,c,spin2);
        if (p.NH<1) rigid_spin<double>(back,nullptr,dt,a,b,c,spin2);
    }
    const double d[]={double(x.x),double(y.y),double(z.z),
                      .5*(double(x.y)+y.x),.5*(double(y.z)+z.y),.5*(double(z.x)+x.z)};
    const double tr=trace(d);
    const double dev_rate[]={d[0]-tr/3,d[1]-tr/3,d[2]-tr/3,d[3],d[4],d[5]};
    const double rate=sqrt((2./3)*kc_detail::norm2(dev_rate));
    // When INCRE is blank, resolve a quarter of the characteristic
    // zero-pressure shear strain per substep. Bound work for collapsed cells.
    const double max_inc=p.incre>0 ? p.incre : (p.alpha-p.lambda)/(4*p.G);
    const int n=int(fmin(256.,fmax(1.,ceil(dt*sqrt(kc_detail::norm2(d))/max_inc))));
    const double step=dt/n;
    double dissipation=0.;
    const T initial_dt=h.dt, initial_dc=h.dc;
    for (int k=0; k<n; ++k) {
        double dev[6];
        for (int j=0; j<6; ++j) {
            strain[j]+=step*d[j];
            vp[j]+=step*(2*p.G*d[j]+(j<3 ? (p.K-2*p.G/3)*tr : 0.));
            dev[j]=vp[j]-back[j];
        }
        const double I=-trace(dev);
        for (int j=0; j<3; ++j) dev[j]+=I/3;
        const double q=sqrt(1.5*kc_detail::norm2(dev));
        const double sin3=q>0 ? kc_detail::clamp_unit(-13.5*kc_detail::determinant(dev)/(q*q*q)) : 0.;
        const double angle=asin(sin3)/3;
        Lode l{sin(angle),cos(angle)};
        const Cap start{h.kappa+p.R*shear(p,h.kappa),double(h.kappa)};
        if (I>=start.X || q>radius(p,start,l,I)) {
            const Point trial{I,q};
            const Lode initial=l;
            const Point r=project(p,trial,l,start,h.evp);
            const double eta=fluidity(p,r,rate);
            const double gamma=step/(step+eta);
            const double de=gamma*(I-r.I)/(3*p.K);
            if (de>0 || (p.itract>0 && h.evp>0)) {
                h.evp=T(fmin(p.W,fmax(0.,double(h.evp)+de)));
                h.kappa=T(cap(p,h.evp).k);
            }
            const double sn=l.sine(initial), cs=l.cosine(initial);
            const double dr=q-r.q;
            const double dq=sqrt(dr*dr+2*q*r.q*sn*sn/(1.+cs));
            epsp+=T(gamma*dq/(3*p.G));
            turn(dev,q,sin3,sn,cs);
            const double scale=q>0 ? r.q/q : 0.;
            double ep[6];
            for (int j=0; j<6; ++j) ep[j]=scale*dev[j]-(j<3 ? r.I/3 : 0.)+back[j];
            if (p.NH<1 && p.CH>0) {
                // Translate only inside the ultimate shear surface.
                const double full=radius(p,start,l,-trace(ep))/p.NH;
                const double trans=r.I<=0 ? 0. : transition(p,r);
                double q2=0;
                for (int j=0; j<6; ++j) {
                    const double sj=ep[j]-(j<3 ? trace(ep)/3 : 0.);
                    q2+=(j<3 ? 1.5 : 3.)*sj*sj;
                }
                const double gap=full*full-r.q*r.q;
                // Figure 72 uses the squared fraction of the available
                // difference in J2 consumed by the translation.
                const double used=gap>0 ? (q2-r.q*r.q)/gap : 1.;
                const double g=fmax(0.,1.-used*used);
                const double f=fmin((1./p.NH-1.)*g,(10.-9.*trans)*p.CH*rate*step*g);
                for (int j=0; j<6; ++j) {
                    const double shift=f*(ep[j]-back[j]);
                    back[j]+=gamma*shift;
                    ep[j]+=shift;
                }
            }
            if (work) {
                // Recover the plastic strain correction via C^-1 in
                // each return subincrement, before updating vp in place.
                const double dm=gamma*(trace(vp)-trace(ep))/3.;
                double dw=0.;
                for (int j=0;j<6;++j) {
                    const double delta=gamma*(vp[j]-ep[j]);
                    const double plastic=(delta-(j<3 ? dm : 0.))/(2*p.G)+(j<3 ? dm/(3*p.K) : 0.);
                    dw+=(j<3 ? 1. : 2.)*(vp[j]-delta)*plastic;
                }
                dissipation+=fmax(0.,dw);
            }
            for (int j=0; j<6; ++j) vp[j]+=gamma*(ep[j]-vp[j]);
            // Compaction alone cannot initiate fracture.
            if (r.I<0 || (de<=0 && r.q>0)) soften(p,h,strain,ep,r,p.young()*rate*eta);
        }
    }
    // FHWA-HRT-05-062 ch. 2, following Fig. 46: the 10% maximum
    // increment is per physical time step. The return-map subincrements
    // can each reach that cap. Bound the two irreversible histories before
    // crack closure, which can legitimately switch the active damage by more.
    if (n>1) {
        h.dt=T(fmin(double(h.dt),double(initial_dt)+.1));
        h.dc=T(fmin(double(h.dc),double(initial_dc)+.1));
    }
    const bool closed=trace(vp)<0 && (p.recov<10 || trace(strain)<0);
    const double recover=p.recov>=10 ? p.recov-10 : p.recov;
    h.damage=T(fmax(double(h.dc),double(h.dt)*(closed ? recover : 1.)));
    if (work) *work+=weight*(1.-h.damage)*dissipation;
    for (int j=0; j<6; ++j) {
        h.vp[j]=T(vp[j]);
        h.strain[j]=T(strain[j]);
        h.back[j]=T(back[j]);
        stress[j]=T((1.-h.damage)*vp[j]);
    }
}

} // namespace fhy
