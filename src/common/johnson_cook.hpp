#pragma once
#include "history_pool.hpp"
#include "failure.hpp"
#include <cmath>
#include <cstdint>
#include <stdexcept>

namespace fhy {

struct JohnsonCookConfig {
    double a=0,b=0,n=0,c=0,m=0,tm=1800,tr=293,epso=1;
    double cp=0,pc=0,spall=0,d1=0,d2=0,d3=0,d4=0,d5=0,efmin=1.e-6;
    FHY_HD bool fracture() const { return d1 || d2 || d3 || d4 || d5; }
    FHY_HD bool deletable() const { return fracture() || (pc<0 && spall!=0); }
    void validate() const {
        const double values[]={a,b,n,c,m,tm,tr,epso,cp,pc,spall,d1,d2,d3,d4,d5,efmin};
        for (double v:values) if (!std::isfinite(v)) throw std::invalid_argument("Nonfinite MAT_015 data");
        if (!(a>0 && b>=0 && n>=0 && c>=0 && m>=0 && tm>tr && epso>0 && cp>=0 && pc<=0 && efmin>0))
            throw std::invalid_argument("Invalid MAT_015 flow, temperature or fracture parameters");
    }
    FHY_HD double homologous(double temp) const {
        return fmin(1.,fmax(0.,(temp-tr)/(tm-tr)));
    }
    FHY_HD double log_rate(double rate) const { return log(fmax(1.,rate/epso)); }
    FHY_HD double flow(double ep,double rate,double temp) const {
        const double soft=m>0 ? 1.-pow(homologous(temp),m) : 1.;
        return (a+b*pow(ep,n))*(1.+c*log_rate(rate))*soft;
    }
};

struct SectionLaw : JohnsonCookConfig {
    Erosion erosion{};
    SectionLaw()=default;
    SectionLaw(const JohnsonCookConfig& card,const Erosion& failure={})
        : JohnsonCookConfig(card),erosion(failure) {}
};

namespace jc_detail {

struct Return {
    double dp{},q{},first=1,second=1;
};

// In the principal modes of the reduced elasticity operator the two
// denominators are Y + H_i dp. A solid has H_1=H_2=3G. A beam has
// H_1=E, and the in-plane shell trace has H_1=E/(2(1-nu)).
FHY_HD inline Return project(const JohnsonCookConfig& j,double ep,double temp,double dt,
                             double q1sq,double q2sq,double h1,double h2) {
    const double trial=sqrt(q1sq+q2sq);
    if (dt<=0 || trial<=j.flow(ep,0.,temp)) return {0.,trial,1.,1.};
    const double soft=j.m>0 ? 1.-pow(j.homologous(temp),j.m) : 1.;
    double lo=0., hi=trial/fmin(h1,h2);
    double dp=(trial-j.flow(ep,0.,temp))/fmax(h1,h2);
    // Near first yield n<1 gives an infinite initial slope. Bound the
    // root by inverting the hardening law without elastic or rate terms.
    if (j.b>0 && j.n>0 && soft>0) {
        const double bound=pow((trial/soft-j.a)/j.b,1./j.n)-ep;
        if (bound>0.) {
            hi=fmin(hi,bound);
            dp=fmin(dp,hi);
        }
    }
    for (int iter=0;iter<64;++iter) {
        const double rate=dp/dt, x=ep+dp, xn=pow(x,j.n);
        const double r=1.+j.c*j.log_rate(rate);
        const double y=(j.a+j.b*xn)*r*soft;
        const double dy=soft*(r*j.b*j.n*xn/x+(rate>j.epso ? (j.a+j.b*xn)*j.c/dp : 0.));
        const double u=y+h1*dp, v=y+h2*dp;
        const double f=q1sq/(u*u), g=q2sq/(v*v);
        const double norm=sqrt(f+g);
        if (fabs(norm-1.)<2.e-14 || iter==63) return {dp,y,y/u,y/v};
        if (norm>1.) lo=dp; else hi=dp;
        // Newton on 1/norm - 1 reduces to the scalar radial return
        // residual for equal moduli. Safeguard the logarithmic rate kink.
        const double next=dp+(norm-1.)*norm*norm/(f*(dy+h1)/u+g*(dy+h2)/v);
        dp=next>lo && next<hi ? next : .5*(lo+hi);
    }
    return {};
}

// Explicit thermal split. Every trial of a return uses the committed T.
// Only the accepted plastic work heats the point, exactly once.
template<class T>
FHY_HD inline bool commit(const JohnsonCookConfig& j,HistoryPoint<T> h,double rho,double dt,
                          const Return& r,double pressure,bool adiabatic=true) {
    if (dt<=0) return h[1]>=1;
    const double rate=r.dp/dt, tri=fmin(3.,fmax(-1.5,-pressure/fmax(1.,r.q)));
    h[0]+=T(r.dp);
    // With a nodal thermal solve the Taylor-Quinney source is assembled
    // on the global mesh. Adding it locally as well would count it twice.
    if (adiabatic && j.cp>0) h[2]+=T(.9*r.q*r.dp/(rho*j.cp));
    h[3]=T(rate);
    h[4]=T(fmax(double(h[4]),tri));
    if (r.dp>0 && j.fracture()) {
        const double ef=(j.d1+j.d2*exp(j.d3*tri))*(1.+j.d4*j.log_rate(rate))*
                        (1.+j.d5*j.homologous(h[2]));
        h[1]+=T(r.dp/fmax(j.efmin,ef));
    }
    if (j.spall && j.pc<0 && pressure<j.pc) h[1]=T(fmax(1.,double(h[1])));
    return h[1]>=1;
}

template<class T>
struct Section {
    const SectionLaw* law=nullptr;
    HistoryPoint<T> history{};
    double time=0;
    FHY_HD bool removed(int active,int count) const {
        return !active || (law && law->erosion.active() && count-active>=law->erosion.required(count));
    }
    template<class U>
    FHY_HD void erosion(HistoryPoint<T> h,const U* stress,const double* strain) const {
        const auto& rule=law->erosion;
        const int hits=erosion_detail::stress_hits(rule,stress,time)+
            (rule.strains() ? erosion_detail::strain_hits(rule,erosion_detail::principal(strain),h[0]) : 0);
        if (hits>=rule.ncs) h[1]=T(fmax(1.,double(h[1])));
    }
    FHY_HD bool failed(int k) const { return law && history.ip(k)[1]>=1; }

    template<class Fiber,class Mat>
    FHY_HD void fiber(int k,Fiber& f,const Mat& mat,Vec<T> de,double dt) const {
        if (dt<=0 || failed(k)) return;
        auto h=history.ip(k);
        const double g=mat.shear();
        const double x=f.stress.x+double(mat.E)*de.x,y=f.stress.y+g*de.y,z=f.stress.z+g*de.z;
        const auto r=project(*law,h[0],h[2],dt,x*x,3*(y*y+z*z),mat.E,3*g);
        f.stress={T(x*r.first),T(y*r.second),T(z*r.second)};
        commit(*law,h,mat.rho,dt,r,-x*r.first/3.);
        if (law->erosion.active()) {
            // Isotropic JC has no backstress. Use these existing slots
            // for accumulated local strains when a deletion card needs them.
            f.back=f.back+Vec<T>{de.x,T(.5)*de.y,T(.5)*de.z};
            const double tr=(1.-2.*mat.nu)*f.stress.x/mat.E;
            const double lateral=.5*(tr-f.back.x);
            const double eps[]={double(f.back.x),lateral,lateral,double(f.back.y),0.,double(f.back.z)};
            const T sig[]={f.stress.x,T(0),T(0),f.stress.y,T(0),f.stress.z};
            erosion(h,sig,eps);
        }
        if (failed(k)) f.stress={};
        f.epsp=h[0];
    }

    template<class Point,class Mat>
    FHY_HD void shell(int k,Point& p,const Mat& mat,Vec<T> d,Vec<T> shear,double dt) const {
        auto h=history.ip(k);
        const double g=mat.shear(), b=.5*mat.E/(1.-mat.nu);
        const double mean=.5*(double(p.stress[0])+p.stress[1])+b*(double(d.x)+d.y);
        const double dev=.5*(double(p.stress[0])-p.stress[1])+g*(double(d.x)-d.y);
        const double xy=p.stress[3]+g*d.z,yz=p.stress[4]+g*shear.y,zx=p.stress[5]+g*shear.x;
        const auto r=project(*law,h[0],h[2],dt,mean*mean,3*(dev*dev+xy*xy+yz*yz+zx*zx),b,3*g);
        const double old_trace=(1.-2.*mat.nu)*(double(p.stress[0])+p.stress[1])/mat.E;
        p.stress[0]=T(mean*r.first+dev*r.second);
        p.stress[1]=T(mean*r.first-dev*r.second);
        p.stress[2]=0;
        p.stress[3]=T(xy*r.second); p.stress[4]=T(yz*r.second); p.stress[5]=T(zx*r.second);
        commit(*law,h,mat.rho,dt,r,-2*mean*r.first/3.);
        if (law->erosion.active()) {
            // The plane-stress trace follows from elastic compressibility.
            // Store the trace-free part in the existing five dynain slots.
            const double tr=(1.-2.*mat.nu)*(double(p.stress[0])+p.stress[1])/mat.E;
            p.back[0]+=T(d.x-(tr-old_trace)/3.);
            p.back[1]+=T(d.y-(tr-old_trace)/3.);
            p.back[2]=-(p.back[0]+p.back[1]);
            p.back[3]+=T(.5)*d.z; p.back[4]+=T(.5)*shear.y; p.back[5]+=T(.5)*shear.x;
            double eps[6]{};
            for (int i=0;i<6;++i) eps[i]=p.back[i]+(i<3 ? tr/3. : 0.);
            erosion(h,p.stress,eps);
        }
        if (failed(k)) for (int i=0;i<6;++i) p.stress[i]=0;
        p.epsp=h[0];
    }
};

} // namespace jc_detail
} // namespace fhy
