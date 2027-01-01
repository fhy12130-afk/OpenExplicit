#pragma once

#include "common/hex8.hpp"
#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace fhy::metal_detail {

// Plain 32-bit words, including two 16-bit quadrature counts in one word.
// Don't send C++ bools, pointers, doubles or the host State layout to Metal.
// Stringify the declarations as a prefix to the embedded source so shader
// and checkpoint packing cannot acquire different field offsets.
#define OE_METAL_MATERIAL_LAYOUT(...) __VA_ARGS__ inline constexpr char material_source[] = #__VA_ARGS__
OE_METAL_MATERIAL_LAYOUT(
struct MetalKC {
    float rho, nu, fc, ft;
    float a0, a1, a2, a0y, a1y, a2y, a0f, a1f, a2f;
    float b1, b2, b3, omega, wc, post_stretch;
    float lam_base[13], eta_base[13], eos_ev[10], eos_p[10], eos_Ku[10];
};

struct MetalCSCM {
    float irate, erode, pred, recov, itract, incre;
    float G, K, alpha, theta, lambda, beta, NH, CH;
    float alpha1, theta1, lambda1, beta1, alpha2, theta2, lambda2, beta2;
    float R, X0, W, D1, D2;
    float B, Gfc, D, Gft, Gfs, pwrc, pwrt, pmod;
    float eta0c, nc, eta0t, nt, overc, overt, sratio, repow;
    float E, k0, tip, tip_shear, fc, ductile, brittle, integral;
};

struct MetalCSCMState {
    float V0, kappa, evp, dt, dc, damage, rt, rc, at, ac;
    float vp[6], strain[6], back[6];
};

struct MetalErosion {
    float mxpres, mneps, effeps, voleps, mnpres, sigp1, sigvm, mxeps, epssh, failtm, time_low;
    int ncs;
    short required, required2;
    int strains;
};

struct MetalMat {
    float lambda, shear, rho, cp, q1, q2, qm, sigy, H, beta;
    int model;
    float fs_fail, voleps, mxeps;
    int enable_erosion;
    float src, srp;
    int hard_begin, hard_end, rate_begin, rate_end;
    MetalKC kc;
    MetalErosion erosion;
};

struct MetalPoint {
    float stress[6], back[6], epsp;
    float lam, ev_min, ev_p, V0, visc_p, V_prev, eta_slope;
    float ie, ie_lo, failed;
};
)
// Port of hex8.hpp::advance_point, tensor.hpp, dynamic_strength.hpp,
// j2.hpp, kc_concrete.hpp and cscm.hpp. Keep FP32 operation order on the
// elastic/J2 path. The compiler must preserve sums and compensation terms.
R"MSL(
#ifndef OE_METAL_CSCM
#define OE_METAL_CSCM 1
#endif

// Knuth TwoSum with a running residual, normalized for checkpoint export.
inline void accumulate_work(thread float& hi, thread float& lo, float value) {
    float sum=hi+value, z=sum-hi;
    float tail=((hi-(sum-z))+(value-z))+lo;
    hi=sum+tail;
    lo=(sum-hi)+tail;
}

// The CPU multiplies FP32 power and weight by the FP64 time step in double.
// Recover both product residuals and include the low part of the host clock.
inline void add_energy(thread float& hi,thread float& lo,float power,float weight,
                       float dt,float dt_low) {
    float weighted=power*weight, work=weighted*dt;
    float tail=fma(power,weight,-weighted)*dt+fma(weighted,dt,-work)+weighted*dt_low;
    accumulate_work(hi,lo,work);
    accumulate_work(hi,lo,tail);
    // A sparse hi/lo pair can span more than the checkpoint's 53 bits.
    // Round only such small residuals to the spacing of double(hi).
    float bias=as_type<float>(as_type<uint>(hi)&0x7f800000u)*(1.f/536870912.f);
    if (fabs(lo)<bias) {
        float rounded=(fabs(lo)+bias)-bias;
        lo=lo<0 ? -rounded : rounded;
    }
}

inline float mat_dot(float3 a,float3 b) {
    return a.x*b.x+a.y*b.y+a.z*b.z;
}

inline float3 mat_cross(float3 a,float3 b) {
    return float3{a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};
}

inline float mat_norm2(thread const float* s) {
    return s[0]*s[0]+s[1]*s[1]+s[2]*s[2]+2.f*(s[3]*s[3]+s[4]*s[4]+s[5]*s[5]);
}

inline float mat_det(thread const float* s) {
    return s[0]*s[1]*s[2]+2.f*s[3]*s[4]*s[5]-s[0]*s[4]*s[4]
         -s[1]*s[5]*s[5]-s[2]*s[3]*s[3];
}

inline void mat_project(thread float* back) {
    float mean=(back[0]+back[1]+back[2])/3.f;
    back[0]-=mean;
    back[1]-=mean;
    back[2]=-(back[0]+back[1]);
}

inline void mat_rotate(thread float* s,float3 x,float3 y,float3 z) {
    float3 sx{s[0],s[3],s[5]},sy{s[3],s[1],s[4]},sz{s[5],s[4],s[2]};
    float3 rx{mat_dot(x,sx),mat_dot(x,sy),mat_dot(x,sz)};
    float3 ry{mat_dot(y,sx),mat_dot(y,sy),mat_dot(y,sz)};
    float3 rz{mat_dot(z,sx),mat_dot(z,sy),mat_dot(z,sz)};
    s[0]=mat_dot(rx,x); s[1]=mat_dot(ry,y); s[2]=mat_dot(rz,z);
    s[3]=mat_dot(rx,y); s[4]=mat_dot(ry,z); s[5]=mat_dot(rz,x);
}

inline void mat_spin(thread MetalPoint& s,float dt,float a,float b,float c,float w2,bool rotate_back) {
    float w=sqrt(w2), sn=sin(dt*w), cs=cos(dt*w), d=1.f-cs;
    float i=-b/w, j=-c/w, k=-a/w;
    float3 x{cs+d*i*i,d*i*j-sn*k,d*i*k+sn*j};
    float3 y{d*j*i+sn*k,cs+d*j*j,d*j*k-sn*i};
    float3 z{d*k*i-sn*j,d*k*j+sn*i,cs+d*k*k};
    mat_rotate(s.stress,x,y,z);
    if (rotate_back) {
        mat_rotate(s.back,x,y,z);
        mat_project(s.back);
    }
}

inline int mat_segment(device const float2* pts,int begin,int end,float v) {
    int i=begin,j=end-1;
    while (i+1<j) {
        int k=i+(j-i)/2;
        if (pts[k].x<=v) i=k;
        else j=k;
    }
    return i;
}

inline float mat_factor(device const MetalMat& m,device const float2* pts,
                        float3 x,float3 y,float3 z) {
    int begin=m.rate_begin, end=m.rate_end;
    if (begin==end && (m.model==2 || !(m.src>0 && m.srp>0))) return 1.f;
    float xy=x.y+y.x, yz=y.z+z.y, zx=z.x+x.z;
    float normal=x.x*x.x+y.y*y.y+z.z*z.z;
    float r=sqrt((2.f*normal+xy*xy+yz*yz+zx*zx)/3.f);
    if (begin==end) return r>0 ? 1.f+pow(r/m.src,1.f/m.srp) : 1.f;
    if (m.model==2 && x.x+y.y+z.z>0 && pts[begin].x<0) r=-r;
    float f;
    if (r<=pts[begin].x) f=pts[begin].y;
    else if (r>=pts[end-1].x) f=pts[end-1].y;
    else {
        int i=mat_segment(pts,begin,end,r);
        float2 a=pts[i], b=pts[i+1];
        f=a.y+(r-a.x)/(b.x-a.x)*(b.y-a.y);
    }
    return m.model==2 ? fmax(1.f,f) : f;
}

// MAT_024. Stop on the first intersected branch, extrapolate the last
// segment and clamp a descending tail to zero strength.
inline float j2_increment(device const MetalMat& m,device const float2* pts,
                          float p,float q,float factor) {
    float three_g=3.f*m.shear;
    int start=mat_segment(pts,m.hard_begin,m.hard_end,p);
    float2 first=pts[start], next=pts[start+1];
    float flow=fmax(0.f,first.y+(p-first.x)*((next.y-first.y)/(next.x-first.x)));
    float dp=0.f, excess=q-factor*flow;
    if (excess<=0) return 0.f;
    for (int i=start;i+1<m.hard_end;++i) {
        float2 a=pts[i], b=pts[i+1];
        float stop=b.x-p, residual=q-three_g*stop-factor*b.y;
        if (i+2==m.hard_end || residual<=0) {
            float slope=three_g+factor*(b.y-a.y)/(b.x-a.x);
            return slope>0 ? fmin(q/three_g,dp+excess/slope) : q/three_g;
        }
        dp=stop;
        excess=residual;
    }
    return excess/three_g;
}

inline void j2_return(thread MetalPoint& s,device const MetalMat& m,device const float2* pts,
                      float h,float a,float b,float c,float factor) {
    if (h==0) return;
    thread float* back=s.back;
    float xx=back[0],yy=back[1],zz=back[2],xy=back[3],yz=back[4],zx=back[5];
    back[0]+=h*2.f*(a*xy-c*zx);
    back[1]+=h*2.f*(b*yz-a*xy);
    back[2]+=h*2.f*(c*zx-b*yz);
    back[3]+=h*(a*(yy-xx)-c*yz+b*zx);
    back[4]+=h*(b*(zz-yy)-a*zx+c*xy);
    back[5]+=h*(c*(xx-zz)-b*xy+a*yz);
    mat_project(back);

    float mean=(s.stress[0]+s.stress[1]+s.stress[2])/3.f;
    float eta[6];
    for (int i=0;i<6;++i) eta[i]=(s.stress[i]-(i<3 ? mean : 0.f))-factor*back[i];
    float eq=sqrt(1.5f*mat_norm2(eta));
    float yield=factor*(m.sigy+m.beta*m.H*s.epsp);
    bool tabulated=m.hard_begin!=m.hard_end;
    float dp=tabulated ? j2_increment(m,pts,s.epsp,eq,factor)
                       : (eq-yield)/(3.f*m.shear+factor*m.H);
    if (dp>0 && eq>0) {
        float scale_s=3.f*m.shear*dp/eq;
        float scale_a=tabulated ? 0.f : (1.f-m.beta)*m.H*dp/eq;
        for (int i=0;i<6;++i) {
            s.stress[i]-=scale_s*eta[i];
            back[i]+=scale_a*eta[i];
        }
        mat_project(back);
        s.epsp+=dp;
    }
}

// MAT_072R3. The pressure EOS sees total log volume. Near unity evaluate
// 2 atanh((V-V0)/(V+V0)) to avoid rounding away small compressions.
inline float kc_log_volume(float v,float v0) {
    float x=(v-v0)/(v+v0);
    if (fabs(x)>.05f) return log(v/v0);
    float x2=x*x;
    return 2.f*x*(1.f+x2*(1.f/3.f+x2*(.2f+x2/7.f)));
}

struct MetalEOS { float p,Ku; };

inline MetalEOS kc_eos(device const MetalKC& k,float ev_eff,float ev_min) {
    float x=fmin(ev_min,ev_eff);
    int i=0;
    while (i<8 && x<k.eos_ev[i+1]) ++i;
    float t=(x-k.eos_ev[i])/(k.eos_ev[i+1]-k.eos_ev[i]);
    float p=k.eos_p[i]+t*(k.eos_p[i+1]-k.eos_p[i]);
    float Ku=k.eos_Ku[i]+fmin(t,1.f)*(k.eos_Ku[i+1]-k.eos_Ku[i]);
    return {p-Ku*(ev_eff-x),Ku};
}

struct MetalDamage { float eta,slope; };

inline MetalDamage kc_damage(device const MetalKC& k,float lam,float stretch) {
    float peak=k.lam_base[4];
    float scale=lam>peak ? stretch : 1.f;
    float x=lam>peak ? peak+(lam-peak)/scale : lam;
    int i=lam>peak ? 4 : 0;
    while (i<12 && x>k.lam_base[i+1]) ++i;
    if (i==12) return {k.eta_base[i],0.f};
    float slope=(k.eta_base[i+1]-k.eta_base[i])/(k.lam_base[i+1]-k.lam_base[i]);
    return {k.eta_base[i]+slope*(x-k.lam_base[i]),slope/scale};
}

inline float kc_cutoff(device const MetalKC& k,float lam,float eta) {
    return lam>k.lam_base[4] ? -eta*k.ft : -k.ft;
}

inline float kc_radius(device const MetalKC& k,float ct,float p) {
    float x=p/k.fc, psi1=.5f+1.5f*k.ft/k.fc;
    if (x>=4.76f) return 1.f;
    float psi=x<=0 ? .5f :
        x<=1.f/3.f ? .5f+3.f*x*(psi1-.5f) :
        x<=2.f ? psi1+(x-1.f/3.f)*(.753f-psi1)/(2.f-1.f/3.f) :
                     .753f+(x-2.f)*(1.f-.753f)/2.76f;
    float a=1.f-psi*psi,b=2.f*psi-1.f,d=4.f*a*ct*ct;
    return (2.f*a*ct+b*sqrt(fmax(0.f,d+5.f*psi*psi-4.f*psi)))/(d+b*b);
}

inline float kc_surface(device const MetalKC& k,float pressure,float lam,float eta,
                        float ct,float dif) {
    float p=pressure/dif;
    bool pre=lam<=k.lam_base[4];
    float cut=kc_cutoff(k,lam,eta);
    if (p<=cut) return 0.f;
    float strength;
    if (p>=0) {
        float ym=k.a0+p/(k.a1+k.a2*p);
        float yr=k.a0f+p/(k.a1f+k.a2f*p);
        float raw=k.a0y+p/(k.a1y+k.a2y*p);
        float yy=p>=k.fc/3.f ? raw : fmin(raw,.45f*ym);
        strength=pre ? yy+eta*(ym-yy) : yr+eta*(ym-yr);
    } else {
        float y0=k.a0*(pre ? .45f+.55f*eta : eta);
        float yt=pre ? 3.f*(p+k.ft)*(.45f+.55f*eta) : 3.f*(p-cut);
        strength=fmin(y0,yt);
    }
    return dif*(kc_radius(k,ct,p)*fmax(0.f,strength));
}

struct MetalTrial { float p0,q0,Ku,G,lam0,stretch,ct,dif; };
struct MetalReturn { float dg,p,lam,residual; };

inline MetalReturn kc_evaluate(device const MetalKC& k,MetalTrial t,float dg) {
    float p=t.p0,lam=t.lam0;
    for (int i=0;i<3;++i) {
        float dp=fmax(100.f,1.e-4f*(fabs(p)+t.dif*k.ft));
        float eta=kc_damage(k,lam,t.stretch).eta;
        float yp=(kc_surface(k,p+dp,lam,eta,t.ct,t.dif)-
                  kc_surface(k,p-dp,lam,eta,t.ct,t.dif))/(2.f*dp);
        p=t.p0+t.Ku*(k.omega*yp*dg);
        lam=t.lam0+dg/pow(fmax(.05f,1.f+p/(t.dif*k.ft)),p>=0 ? k.b1 : k.b2);
    }
    float eta=kc_damage(k,lam,t.stretch).eta;
    float cut=t.dif*kc_cutoff(k,lam,eta);
    float y=0.f;
    if (p<cut) {
        lam+=k.b3*(cut-p)/t.Ku;
        p=cut;
    } else {
        y=kc_surface(k,p,lam,eta,t.ct,t.dif);
    }
    return {dg,p,lam,fmax(0.f,t.q0-3.f*t.G*dg)-y};
}

inline MetalReturn kc_solve(device const MetalKC& k,MetalTrial t,float over) {
    MetalReturn lo{0.f,t.p0,t.lam0,over},hi=kc_evaluate(k,t,t.q0/(3.f*t.G));
    hi.residual=fmin(0.f,hi.residual);
    float rtol=1.e-7f*(t.q0+k.ft)+1.e-7f;
    for (int i=0;i<18;++i) {
        float width=hi.dg-lo.dg;
        float r=lo.residual/(lo.residual-hi.residual);
        float dg=lo.dg+width*(((r>.05f && r<.95f) || i==0) ? r : .5f);
        MetalReturn point=kc_evaluate(k,t,dg);
        if (fabs(point.residual)<=rtol) return point;
        if (point.residual>0) lo=point;
        else hi=point;
    }
    return lo.residual < -hi.residual ? lo : hi;
}

inline float kc_advance(device const MetalKC& k,thread MetalPoint& s,float volume,float dt,
                        float3 x,float3 y,float3 z,float dif,float a,float b,float c,
                        float spin2,bool pure_spin) {
    if (s.V0==0) s.V0=volume;
    float ev=kc_log_volume(volume,s.V0);
    MetalEOS trial=kc_eos(k,ev-s.ev_p,s.ev_min);
    float G=1.5f*trial.Ku*(1.f-2.f*k.nu)/(1.f+k.nu);
    float speed=sqrt((trial.Ku+4.f*G/3.f)/k.rho);
    if (dt==0) return speed;
    s.V_prev=volume;
    if (spin2>0) {
        mat_spin(s,dt,a,b,c,spin2,false);
        if (pure_spin) return speed;
    }
    float mean=(s.stress[0]+s.stress[1]+s.stress[2])/3.f;
    float tr3=(x.x+y.y+z.z)/3.f, gh=G*dt;
    float dev[6]={s.stress[0]-mean+2.f*gh*(x.x-tr3),
                  s.stress[1]-mean+2.f*gh*(y.y-tr3),
                  s.stress[2]-mean+2.f*gh*(z.z-tr3),
                  s.stress[3]+gh*(x.y+y.x),
                  s.stress[4]+gh*(y.z+z.y),
                  s.stress[5]+gh*(z.x+x.z)};
    float q=sqrt(1.5f*mat_norm2(dev));
    // For negative cos(3 theta), use the half angle. With T = dev/q,
    // cos^2(3 theta/2) = (27/8) ||(T-I/3)(T+2I/3)||^2. The factors
    // vanish along the respective principal axes under axial compression,
    // avoiding loss of resolution from acos(-1+tiny) in FP32.
    float ct=.5f;
    if (q>1.e-3f) {
        float det=mat_det(dev);
        if (det<0) {
            float xx=dev[0]/q, yy=dev[1]/q, zz=dev[2]/q;
            float xy=dev[3]/q, yz=dev[4]/q, zx=dev[5]/q;
            float d[6]={(xx-1.f/3.f)*(xx+2.f/3.f)+xy*xy+zx*zx,
                        (yy-1.f/3.f)*(yy+2.f/3.f)+xy*xy+yz*yz,
                        (zz-1.f/3.f)*(zz+2.f/3.f)+yz*yz+zx*zx,
                        xy*(1.f/3.f-zz)+yz*zx, yz*(1.f/3.f-xx)+zx*xy, zx*(1.f/3.f-yy)+xy*yz};
            ct=cos((2.f/3.f)*acos(fmin(1.f,sqrt(3.375f*mat_norm2(d)))));
        } else {
            ct=cos(acos(fmin(1.f,13.5f*det/(q*q*q)))/3.f);
        }
    }
    float lam=s.lam,p=trial.p,scale=1.f;
    float stretch=k.post_stretch/fmax(1.f,pow(s.V0,1.f/3.f)/k.wc);
    float eta=kc_damage(k,lam,stretch).eta;
    float cut=dif*kc_cutoff(k,lam,eta);
    if (p<cut && q<=1.e-6f) {
        lam+=k.b3*(cut-p)/trial.Ku;
        p=dif*kc_cutoff(k,lam,kc_damage(k,lam,stretch).eta);
        scale=0.f;
    } else {
        float over=q-kc_surface(k,p,lam,eta,ct,dif);
        if (over>0) {
            MetalTrial t{p,q,trial.Ku,G,lam,stretch,ct,dif};
            MetalReturn r=kc_solve(k,t,over);
            scale=fmax(0.f,q-3.f*G*r.dg)/q;
            lam=r.lam;
            p=r.p;
        }
    }
    s.lam=lam;
    s.eta_slope=kc_damage(k,lam,stretch).slope;
    s.ev_p+=(p-trial.p)/trial.Ku;
    s.ev_min=fmin(s.ev_min,ev-s.ev_p);
    for (int i=0;i<6;++i) s.stress[i]=scale*dev[i]-(i<3 ? p : 0.f);
    return speed;
}

// MAT_159. Only the immutable data above are prepared on the host.
// History is separate from MetalPoint so a non-CSCM solve never streams it.
inline void average_cscm(thread MetalCSCMState& s,device const MetalCSCMState& p,float w) {
    s.V0+=w*p.V0; s.kappa+=w*p.kappa; s.evp+=w*p.evp;
    s.dt+=w*p.dt; s.dc+=w*p.dc; s.damage+=w*p.damage;
    s.rt+=w*p.rt; s.rc+=w*p.rc; s.at+=w*p.at; s.ac+=w*p.ac;
    for (int j=0;j<6;++j) {
        s.vp[j]+=w*p.vp[j];
        s.strain[j]+=w*p.strain[j];
        s.back[j]+=w*p.back[j];
    }
}

inline float cap_trace(thread const float* a) { return a[0]+a[1]+a[2]; }

inline float cap_shear(device const MetalCSCM& p,float I) {
    return p.alpha-p.lambda*exp(-p.beta*I)+p.theta*I;
}

struct Cap { float X,k; };
struct CapPoint { float I,q; };
struct CapLode { float sn,cs; };
struct Rubin { float a,b,q2,da,db; };

inline Cap cap_surface(device const MetalCSCM& p,float evp) {
    if (evp<=0) return {p.X0,p.k0};
    // -log1p(-evp/W). Preserve small compactions and the CPU saturation
    // value -log(1 - (1 - 1e-14)) even though 1-1e-14 rounds to 1 here.
    float t=evp/p.W;
    float u=t/(2.f-t);
    float y=t>=1.f ? 32.2369909f : t<.05f ? 2.f*u*(1.f+u*u*(1.f/3.f+.2f*u*u)) : -log(1.f-t);
    float X=p.X0+2.f*y/(p.D1+sqrt(p.D1*p.D1+4.f*p.D2*y));
    float a=1.f/p.R, k=0.f;
    if (p.alpha-p.lambda>a*X && p.beta>0 && p.lambda>0)
        k=fmax((p.lambda+a*X-p.alpha)/(p.theta+a+p.beta*p.lambda),log(p.lambda/p.alpha)/p.beta);
    for (int i=0;i<16;++i) {
        float l=p.lambda*exp(-p.beta*k);
        float dx=(p.alpha-l+(p.theta+a)*k-a*X)/(p.theta+a+p.beta*l);
        k-=dx;
        if (fabs(dx)<1.2e-7f*p.X0) break;
    }
    return {X,k};
}

// Differentiate Rubin's quadratic implicitly. A difference of two FP32
// radii only 2e-6 X0 apart loses most of the slope used in the return map.
inline Rubin cap_rubin(device const MetalCSCM& p,float I) {
    const float root3=1.7320508075688773f;
    if (I<=0) return {1.f/root3,0.f,.5f,0.f,0.f};
    float b2=p.lambda2*exp(-p.beta2*I), b1=p.lambda1*exp(-p.beta1*I);
    float q2=fmin(1.f,fmax(.5f,p.alpha2-b2+p.theta2*I));
    float dq2=q2>.5f && q2<1.f ? p.theta2+p.beta2*b2 : 0.f;
    float lower=root3*q2/(1.f+q2);
    float q1=fmin(1.f,fmax(lower,p.alpha1-b1+p.theta1*I));
    float dq1=q1>=1.f ? 0.f : q1>lower ? p.theta1+p.beta1*b1 : root3*dq2/((1.f+q2)*(1.f+q2));
    float a1=root3*q2+2.f*q1*(q2-1.f), a0=2.f*q1*q1*(q2-1.f);
    float a=(-a1+sqrt(a1*a1-4.f*q2*a0))/(2.f*q2);
    float da1=(root3+2.f*q1)*dq2+2.f*dq1*(q2-1.f);
    float da0=4.f*q1*dq1*(q2-1.f)+2.f*q1*q1*dq2;
    float da=-(dq2*a*a+da1*a+da0)/(2.f*q2*a+a1);
    float z=2.f*q1+a, b=fmax(0.f,z*z-3.f);
    return {a,b,q2,da,b>0 ? 2.f*z*(2.f*dq1+da) : 0.f};
}

inline float2 cap_factor(Rubin arc,CapLode l) {
    float a=arc.a,b=arc.b,z=l.cs-a*l.sn;
    float b1=a*z, b2=z*z+b*l.sn*l.sn, b0=-(3.f+b-a*a)*.25f;
    float root=sqrt(fmax(0.f,b1*b1-4.f*b2*b0));
    float value=(-2.f*b0)/(b1+root);
    float db1=arc.da*(z-a*l.sn), db2=l.sn*(arc.db*l.sn-2.f*z*arc.da);
    float db0=(2.f*a*arc.da-arc.db)*.25f;
    return float2{value,-((db2*value+db1)*value+db0)/root};
}

inline CapLode cap_closest(Rubin arc,CapLode trial,float q) {
    if (fabs(trial.sn)>=.5f-2.4e-7f || q<=cap_factor(arc,trial).x) return trial;
    float a=arc.a,b=arc.b,u=q*trial.sn,v=q*trial.cs,c=.25f*(3.f+b);
    float lo=-.5f*arc.q2,hi=.5f,x=fmin(hi,fmax(lo,u));
    for (int j=0;j<12;++j) {
        float z=sqrt(c-b*x*x), y=a*(x-.5f)+z;
        float slope=a-b*x/z;
        float r=x-u+(y-v)*slope;
        if (fabs(r)<1.e-7f || (x==lo && r>0) || (x==hi && r<0)) break;
        if (r>0) hi=x;
        else lo=x;
        x-=r/(1.f+slope*slope-(y-v)*b*c/(z*z*z));
        if (!(x>=lo && x<=hi)) x=.5f*(lo+hi);
    }
    float y=a*(x-.5f)+sqrt(c-b*x*x);
    float inv=1.f/sqrt(x*x+y*y);
    return {x*inv,y*inv};
}

inline float cap_meridian(device const MetalCSCM& p,Cap c,float I) {
    // Preserve the sign of the host Newton residual at the tensile apex.
    // Evaluating the root again with FP32 parameters can switch the first
    // iteration between the initial Lode angle and a projected corner.
    float shear=I==p.tip ? p.tip_shear : cap_shear(p,I);
    float x=fmax(0.f,I-c.k)/(c.X-c.k);
    return 1.7320508075688773f*p.NH*shear*sqrt(fmax(0.f,(1.f-x)*(1.f+x)));
}

inline float cap_radius(device const MetalCSCM& p,Cap c,CapLode l,float I) {
    return cap_meridian(p,c,I)*cap_factor(cap_rubin(p,I),l).x;
}

inline float cap_slope(device const MetalCSCM& p,Cap c,CapLode l,float I,float2 factor,float y) {
    float h=1.e-6f*p.X0;
    // Retain the centered stencil across the triangular-section switch
    // and the singular cap endpoint, where no two-sided derivative exists.
    if (fabs(I)<=h || I+h>=c.X)
        return (cap_radius(p,c,l,I+h)-cap_radius(p,c,l,I-h))/(2.f*h);
    float x=fmax(0.f,I-c.k)/(c.X-c.k);
    float fc=sqrt(fmax(0.f,(1.f-x)*(1.f+x)));
    float derivative=p.theta+p.beta*p.lambda*exp(-p.beta*I);
    float dy=1.7320508075688773f*p.NH*(derivative*fc-cap_shear(p,I)*x/((c.X-c.k)*fc));
    return dy*factor.x+y*factor.y;
}

inline CapPoint cap_project(device const MetalCSCM& p,CapPoint trial,thread CapLode& l,Cap c,float evp) {
    float K3=3.f*p.K;
    if (trial.I>=c.X && trial.q<1.e-12f*p.X0) {
        float X=c.X;
        for (int j=0;j<16;++j) {
            float d=X-p.X0, m=p.W*exp(-d*(p.D1+p.D2*d));
            float r=X+K3*(p.W-m-evp)-trial.I;
            X-=r/(1.f+K3*m*(p.D1+2.f*p.D2*d));
            if (fabs(r)<1.2e-7f*p.X0) break;
        }
        return {X,0.f};
    }
    float lo=p.tip, hi=fmax(c.X,trial.I), I=fmax(lo,fmin(trial.I,c.X));
    CapLode initial=l;
    float lastI=I, lastR=0;
    for (int j=0;j<52;++j) {
        float e=fmax(p.itract>0 ? 0.f : evp,evp+(trial.I-I)/K3);
        Cap cur=c;
        if (e!=evp) cur=cap_surface(p,e);
        if (I>=cur.X && I>lo) {
            hi=I;
            I=.5f*(lo+hi);
            if (I==hi) break;
            continue;
        }
        float y=fmax(0.f,cap_meridian(p,cur,I));
        Rubin arc=cap_rubin(p,I);
        l=initial;
        if (y>0) l=cap_closest(arc,initial,trial.q/y);
        float2 factor=cap_factor(arc,l);
        float q=y*factor.x;
        float slope=cap_slope(p,cur,l,I,factor,y);
        float r=I-trial.I-K3/p.G*fmax(0.f,trial.q*(l.sn*initial.sn+l.cs*initial.cs)-q)*slope;
        if (fabs(r)<1.2e-7f*p.X0 || hi-lo<6.e-8f*p.X0 || (I==lo && r>=0))
            return {I,fmin(q,trial.q)};
        if (r<0) lo=I;
        else hi=I;
        float d=(I-lastI)*(r-lastR)>0 ? (r-lastR)/(I-lastI) : 1.f+K3/p.G*slope*slope;
        lastI=I;
        lastR=r;
        I-=r/d;
        if (!(I>lo && I<hi) || j>15) I=.5f*(lo+hi);
        if (I==hi || I==lo) break;
    }
    float e=fmax(p.itract>0 ? 0.f : evp,evp+(trial.I-lo)/K3);
    float y=fmax(0.f,cap_meridian(p,cap_surface(p,e),lo));
    Rubin arc=cap_rubin(p,lo);
    l=initial;
    if (y>0) l=cap_closest(arc,initial,trial.q/y);
    return {lo,fmin(trial.q,y*cap_factor(arc,l).x)};
}

inline float cap_transition(device const MetalCSCM& p,CapPoint s) {
    float t=s.q>0 ? fmin(1.f,fabs(s.I)/s.q) : 1.f;
    return pow(t,s.I<0 ? p.pwrt : p.pwrc);
}

inline float cap_fluidity(device const MetalCSCM& p,CapPoint s,float rate) {
    if (p.irate==0 || rate<=0) return 0.f;
    float et=p.eta0t/pow(rate,p.nt), es=p.sratio*et;
    float eta=es+cap_transition(p,s)*((s.I<0 ? et : p.eta0c/pow(rate,p.nc))-es);
    float overstress=s.I<0 ? p.overt : p.overc;
    return overstress>0 ? fmin(eta,overstress/(p.E*rate)) : eta;
}

inline float cap_max_principal(thread const float* a) {
    float m=cap_trace(a)/3.f;
    float d[6]={a[0]-m,a[1]-m,a[2]-m,a[3],a[4],a[5]};
    float r=sqrt(mat_norm2(d)/6.f);
    if (r==0) return m;
    for (int j=0;j<6;++j) d[j]/=r;
    return m+2.f*r*cos(acos(fmin(1.f,fmax(-1.f,mat_det(d)*.5f)))/3.f);
}

inline void cap_soften(device const MetalCSCM& p,thread MetalCSCMState& h,thread const float* ep,
                       CapPoint s,float excess) {
    bool tensile=s.I<0;
    float tau=0, rootE=sqrt(p.E);
    if (tensile) tau=rootE*cap_max_principal(h.strain);
    else {
        float work=0;
        for (int j=0;j<6;++j) work+=(j<3 ? 1.f : 2.f)*h.strain[j]*ep[j];
        tau=sqrt(fmax(0.f,work));
    }
    if (tau<=0) return;
    thread float& r=tensile ? h.rt : h.rc;
    thread float& a=tensile ? h.at : h.ac;
    thread float& damage=tensile ? h.dt : h.dc;
    float shape=tensile ? p.D : p.B;
    if (r==0) {
        float onset=tensile ? tau : fmax(tau,p.fc/rootE);
        float factor=1.f+excess/(rootE*onset);
        float gf=p.Gfs+cap_transition(p,s)*((tensile ? p.Gft : p.Gfc)-p.Gfs);
        float w=pow(h.V0,1.f/3.f)/(gf*pow(factor,p.repow));
        r=onset*factor;
        float b=r*w*(tensile ? p.brittle : p.ductile);
        a=tensile ? b : b+sqrt(b*b+w*p.integral);
    }
    if (tau<=r) return;
    float dmax=.999f;
    if (!tensile && s.I>s.q)
        dmax=fmin(dmax,pow((s.q/s.I)*(1.f+excess/(rootE*r)),1.5f));
    float x=exp(-a*pow(dmax+.001f,p.pmod)*(tau-r));
    float d=dmax*(1.f-x)/(1.f+shape*x);
    damage=fmax(damage,fmin(damage+.1f,d));
}

inline CapLode cap_angle(thread const float* s,float q,thread float& sin3,thread float& cos3) {
    if (q==0) { sin3=0; cos3=1; return {0.f,1.f}; }
    float t[6];
    for (int i=0;i<6;++i) t[i]=s[i]/q;
    sin3=-13.5f*mat_det(t);
    float angle;
    if (fabs(sin3)>.9f) {
        // Resolve the distance to either triaxial corner with the same
        // half-angle identity as K&C. asin(1-eps) alone can spuriously
        // rotate a uniaxial stress by sqrt(eps) every subincrement.
        float sign3=sin3>0 ? 1.f : -1.f;
        for (int i=0;i<6;++i) t[i]*=sign3;
        float xx=t[0],yy=t[1],zz=t[2],xy=t[3],yz=t[4],zx=t[5];
        float d[6]={(xx-1.f/3.f)*(xx+2.f/3.f)+xy*xy+zx*zx,
                    (yy-1.f/3.f)*(yy+2.f/3.f)+xy*xy+yz*yz,
                    (zz-1.f/3.f)*(zz+2.f/3.f)+yz*yz+zx*zx,
                    xy*(1.f/3.f-zz)+yz*zx,yz*(1.f/3.f-xx)+zx*xy,zx*(1.f/3.f-yy)+xy*yz};
        float u=sqrt(3.375f*mat_norm2(d));
        sin3=sign3*(1.f-2.f*u*u);
        cos3=2.f*u*sqrt(fmax(0.f,1.f-u*u));
        angle=sign3*(.5235987755982989f-(2.f/3.f)*asin(u));
    } else {
        angle=asin(sin3)/3.f;
        cos3=sqrt(1.f-sin3*sin3);
    }
    return {sin(angle),cos(angle)};
}

inline void cap_turn(thread float* s,float q,float sin3,float cos3,float sn,float cs) {
    if (fabs(sn)<1.e-14f || cos3<=0 || q==0) return;
    float xx=s[0],yy=s[1],zz=s[2],xy=s[3],yz=s[4],zx=s[5];
    float m=2.f*q*q/9.f;
    float sq[6]={xx*xx+xy*xy+zx*zx-m,yy*yy+xy*xy+yz*yz-m,zz*zz+yz*yz+zx*zx-m,
                 (xx+yy)*xy+yz*zx,(yy+zz)*yz+zx*xy,(zz+xx)*zx+xy*yz};
    float k=sn/cos3;
    for (int j=0;j<6;++j) s[j]=cs*s[j]-k*(3.f*sq[j]/q+sin3*s[j]);
}

inline void cap_advance(device const MetalCSCM& p,thread MetalCSCMState& h,thread MetalPoint& s,
                        float volume,float dt,float3 x,float3 y,float3 z,float a,float b,float c,float spin2) {
    if (h.V0==0) {
        h.V0=volume;
        h.kappa=p.k0;
        h.damage=h.dc=h.dt=p.pred;
        for (int j=0;j<6;++j) h.vp[j]=s.stress[j]/(1.f-p.pred);
    }
    if (dt==0) return;
    if (spin2>0) {
        float w=sqrt(spin2), sn=sin(dt*w), cs=cos(dt*w), d=1.f-cs;
        float i=-b/w, j=-c/w, k=-a/w;
        float3 u{cs+d*i*i,d*i*j-sn*k,d*i*k+sn*j};
        float3 v{d*j*i+sn*k,cs+d*j*j,d*j*k-sn*i};
        float3 t{d*k*i-sn*j,d*k*j+sn*i,cs+d*k*k};
        mat_rotate(h.strain,u,v,t);
        mat_rotate(h.vp,u,v,t);
        if (p.NH<1) mat_rotate(h.back,u,v,t);
    }
    float d[6]={x.x,y.y,z.z,.5f*(x.y+y.x),.5f*(y.z+z.y),.5f*(z.x+x.z)};
    float tr=cap_trace(d);
    float dev_rate[6]={d[0]-tr/3.f,d[1]-tr/3.f,d[2]-tr/3.f,d[3],d[4],d[5]};
    float rate=sqrt((2.f/3.f)*mat_norm2(dev_rate));
    float max_inc=p.incre>0 ? p.incre : (p.alpha-p.lambda)/(4.f*p.G);
    int n=int(fmin(256.f,fmax(1.f,ceil(dt*sqrt(mat_norm2(d))/max_inc))));
    float step=dt/float(n), initial_dt=h.dt, initial_dc=h.dc;
    for (int k=0;k<n;++k) {
        float dev[6];
        for (int j=0;j<6;++j) {
            h.strain[j]+=step*d[j];
            h.vp[j]+=step*(2.f*p.G*d[j]+(j<3 ? (p.K-2.f*p.G/3.f)*tr : 0.f));
            dev[j]=h.vp[j]-h.back[j];
        }
        float I=-cap_trace(dev);
        // Keep the deviator exactly traceless even at high confinement.
        float xz=dev[0]-dev[2],yz=dev[1]-dev[2];
        dev[0]=(2.f*xz-yz)/3.f;
        dev[1]=(2.f*yz-xz)/3.f;
        dev[2]=-(dev[0]+dev[1]);
        float q=sqrt(1.5f*mat_norm2(dev));
        float sin3,cos3;
        CapLode l=cap_angle(dev,q,sin3,cos3);
        Cap start{h.kappa+p.R*cap_shear(p,h.kappa),h.kappa};
        if (I<start.X && q<=cap_radius(p,start,l,I)) continue;
        CapLode initial=l;
        CapPoint r=cap_project(p,{I,q},l,start,h.evp);
        float eta=cap_fluidity(p,r,rate), gamma=step/(step+eta);
        float de=gamma*(I-r.I)/(3.f*p.K);
        if (de>0 || (p.itract>0 && h.evp>0)) {
            h.evp=fmin(p.W,fmax(0.f,h.evp+de));
            h.kappa=cap_surface(p,h.evp).k;
        }
        float sn=l.sn*initial.cs-l.cs*initial.sn, cs=l.sn*initial.sn+l.cs*initial.cs;
        float dr=q-r.q, dq=sqrt(dr*dr+2.f*q*r.q*sn*sn/(1.f+cs));
        s.epsp+=gamma*dq/(3.f*p.G);
        cap_turn(dev,q,sin3,cos3,sn,cs);
        float scale=q>0 ? r.q/q : 0.f;
        float ep[6];
        for (int j=0;j<6;++j) ep[j]=scale*dev[j]-(j<3 ? r.I/3.f : 0.f)+h.back[j];
        if (p.NH<1 && p.CH>0) {
            float full=cap_radius(p,start,l,-cap_trace(ep))/p.NH;
            float trans=r.I<=0 ? 0.f : cap_transition(p,r);
            float q2=0;
            for (int j=0;j<6;++j) {
                float sj=ep[j]-(j<3 ? cap_trace(ep)/3.f : 0.f);
                q2+=(j<3 ? 1.5f : 3.f)*sj*sj;
            }
            float gap=full*full-r.q*r.q;
            float used=gap>0 ? (q2-r.q*r.q)/gap : 1.f;
            float g=fmax(0.f,1.f-used*used);
            float f=fmin((1.f/p.NH-1.f)*g,(10.f-9.f*trans)*p.CH*rate*step*g);
            for (int j=0;j<6;++j) {
                float shift=f*(ep[j]-h.back[j]);
                h.back[j]+=gamma*shift;
                ep[j]+=shift;
            }
        }
        for (int j=0;j<6;++j) h.vp[j]+=gamma*(ep[j]-h.vp[j]);
        if (r.I<0 || (de<=0 && r.q>0)) cap_soften(p,h,ep,r,p.E*rate*eta);
    }
    h.dt=fmin(h.dt,initial_dt+.1f);
    h.dc=fmin(h.dc,initial_dc+.1f);
    bool closed=cap_trace(h.vp)<0 && (p.recov<10 || cap_trace(h.strain)<0);
    float recover=p.recov>=10 ? p.recov-10.f : p.recov;
    h.damage=fmax(h.dc,h.dt*(closed ? recover : 1.f));
    for (int j=0;j<6;++j) s.stress[j]=(1.f-h.damage)*h.vp[j];
}

inline float advance_point(float3 lx,float3 ly,float3 lz,float volume,float length,float weight,
                           device const MetalMat& m,device const float2* curves,float dt,float dt_low,
                           thread MetalPoint& s,thread float& q,bool exact_spin,
                           device const MetalCSCM* cscm,int material,device MetalCSCMState* history,int point) {
    float tr=lx.x+ly.y+lz.z;
    float xy=lx.y+ly.x, yz=ly.z+lz.y, zx=lz.x+lx.z;
    float xx0=s.stress[0], yy0=s.stress[1], zz0=s.stress[2];
    float xy0=s.stress[3], yz0=s.stress[4], zx0=s.stress[5];
    float a=(lx.y-ly.x)*.5f, b=(ly.z-lz.y)*.5f, c=(lz.x-lx.z)*.5f;
    float spin2=a*a+b*b+c*c;
    float strain2=lx.x*lx.x+ly.y*ly.y+lz.z*lz.z+xy*xy+yz*yz+zx*zx;
    float tol=32.f*1.1920928955078125e-7f;
    bool pure_spin=spin2>0 && strain2<=tol*tol*spin2;
    float speed=m.cp;
    if (m.model==2) {
        speed=kc_advance(m.kc,s,volume,dt,lx,ly,lz,mat_factor(m,curves,lx,ly,lz),
                         a,b,c,spin2,pure_spin);
    } else if (OE_METAL_CSCM && m.model==3) {
        MetalCSCMState h=history[point];
        cap_advance(cscm[material],h,s,volume,dt,lx,ly,lz,a,b,c,spin2);
        history[point]=h;
    } else if ((m.model==1 || exact_spin) && pure_spin) {
        mat_spin(s,dt,a,b,c,spin2,true);
    } else {
        float G=m.shear, p=m.lambda*tr;
        s.stress[0]=xx0+dt*(p+2.f*(G*lx.x+a*xy0-c*zx0));
        s.stress[1]=yy0+dt*(p+2.f*(G*ly.y+b*yz0-a*xy0));
        s.stress[2]=zz0+dt*(p+2.f*(G*lz.z+c*zx0-b*yz0));
        s.stress[3]=xy0+dt*(G*xy+a*(yy0-xx0)-c*yz0+b*zx0);
        s.stress[4]=yz0+dt*(G*yz+b*(zz0-yy0)-a*zx0+c*xy0);
        s.stress[5]=zx0+dt*(G*zx+c*(xx0-zz0)-b*xy0+a*yz0);
        if (m.model==1)
            j2_return(s,m,curves,dt,a,b,c,mat_factor(m,curves,lx,ly,lz));
    }
    q=m.rho*length*tr*((tr<0 ? m.q1*length*tr : 0.f)-m.q2*speed);
    if (m.model==2 || (OE_METAL_CSCM && m.model==3)) {
        if (dt==0) q=s.visc_p;
        else s.visc_p=q;
    }
    float power2=(xx0+s.stress[0]-2.f*q)*lx.x+(yy0+s.stress[1]-2.f*q)*ly.y
                +(zz0+s.stress[2]-2.f*q)*lz.z+(xy0+s.stress[3])*xy
                +(yz0+s.stress[4])*yz+(zx0+s.stress[5])*zx;
    add_energy(s.ie,s.ie_lo,.5f*power2,weight,dt,dt_low);
    return speed;
}

struct MetalCenter { float3 u,v,w; };

inline MetalCenter kc_center(thread const float3* x,int n) {
    if (n==4) return {x[1]-x[0],x[2]-x[0],x[3]-x[0]};
    if (n==6) return {(x[1]-x[0])+(x[4]-x[3]),(x[2]-x[0])+(x[5]-x[3]),
                     (x[3]-x[0])+(x[4]-x[1])+(x[5]-x[2])};
    MetalCenter j{};
    for (int i=0;i<8;++i) {
        j.u+=x[i]*((0x66>>i&1) ? 1.f : -1.f);
        j.v+=x[i]*((0xcc>>i&1) ? 1.f : -1.f);
        j.w+=x[i]*(i>=4 ? 1.f : -1.f);
    }
    return j;
}

// Form the deformation gradient at the parent center. The largest
// eigenvalue of F^T F controls the logarithmic principal strain cutoff.
inline bool kc_erodes(thread const float3* x,thread const float3* ref,
                      float volume,float V0,device const MetalMat& m,int n) {
    if (volume<=0) return true;
    float lower=1.f+m.voleps*(1.f+.5f*m.voleps);
    if (volume>=V0*lower && kc_log_volume(volume,V0)>=m.voleps) return true;
    MetalCenter j=kc_center(x,n), j0=kc_center(ref,n);
    float3 vw=mat_cross(j0.v,j0.w);
    float inv=1.f/mat_dot(j0.u,vw);
    float3 u=vw*inv, v=mat_cross(j0.w,j0.u)*inv, w=mat_cross(j0.u,j0.v)*inv;
    float3 a=j.u*u.x+j.v*v.x+j.w*w.x;
    float3 b=j.u*u.y+j.v*v.y+j.w*w.y;
    float3 c=j.u*u.z+j.v*v.z+j.w*w.z;
    float tr=mat_dot(a,a)+mat_dot(b,b)+mat_dot(c,c);
    float s=2.f*m.mxeps;
    if (tr<1.f+s*(1.f+s*(.5f+s/6.f))) return false;
    float tr3=tr/3.f;
    float d[6]={mat_dot(a,a)-tr3,mat_dot(b,b)-tr3,mat_dot(c,c)-tr3,
                mat_dot(a,b),mat_dot(b,c),mat_dot(c,a)};
    float r=sqrt(mat_norm2(d)/6.f);
    float angle=r>0 ? acos(fmin(1.f,fmax(-1.f,mat_det(d)/(2.f*r*r*r))))/3.f : 0.f;
    return .5f*log(tr3+2.f*r*cos(angle))>=m.mxeps;
}
)MSL";
#undef OE_METAL_MATERIAL_LAYOUT

static_assert(sizeof(MetalMat) == 110*4 && sizeof(MetalPoint) == 23*4);
static_assert(sizeof(MetalCSCM)==51*4 && sizeof(MetalCSCMState)==28*4);
static_assert(sizeof(std::array<float,2>) == 8);
static_assert(int(MaterialModel::Elastic) == 0 && int(MaterialModel::J2Plastic) == 1 &&
              int(MaterialModel::KCConcrete) == 2 && int(MaterialModel::CSCM)==3);

inline float material_scalar(double value) {
    if (!std::isfinite(value) || std::abs(value)>std::numeric_limits<float>::max() ||
        (value!=0. && float(value)==0.f))
        throw std::invalid_argument("Metal material parameter outside FP32 range");
    return float(value);
}

// Generate the fixed intersections, strength floor and fracture integrals
// just once per material, from the same FHWA fit or explicit card as the CPU.
inline MetalCSCM pack_cscm_material(const SolverConfig& c) {
    if (c.material!=MaterialModel::CSCM) return {};
    const auto& p=c.cscm;
    const auto f=material_scalar;
    const double tip=cscm_detail::intersection(p,0.,true);
    return {f(p.irate),f(p.erode),f(p.pred),f(p.recov),f(p.itract),f(p.incre),
            f(p.G),f(p.K),f(p.alpha),f(p.theta),f(p.lambda),f(p.beta),f(p.NH),f(p.CH),
            f(p.alpha1),f(p.theta1),f(p.lambda1),f(p.beta1),
            f(p.alpha2),f(p.theta2),f(p.lambda2),f(p.beta2),
            f(p.R),f(p.X0),f(p.W),f(p.D1),f(p.D2),
            f(p.B),f(p.Gfc),f(p.D),f(p.Gft),f(p.Gfs),f(p.pwrc),f(p.pwrt),f(p.pmod),
            f(p.eta0c),f(p.nc),f(p.eta0t),f(p.nt),f(p.overc),f(p.overt),f(p.sratio),f(p.repow),
            f(p.young()),f(cscm_detail::intersection(p,p.X0)),f(tip),f(cscm_detail::shear(p,tip)),
            f(cscm_detail::unconfined_strength(p)),f((1.+p.B)*std::log1p(p.B)/p.B),
            f((1.+p.D)*std::log1p(p.D)/p.D),f(2.*(1.+p.B)*cscm_detail::dilog(p.B))};
}

inline MetalCSCMState pack_cscm(const State<float>& s) {
    const auto& h=s.cscm;
    MetalCSCMState p{h.V0,h.kappa,h.evp,h.dt,h.dc,h.damage,h.rt,h.rc,h.at,h.ac,{},{},{}};
    std::copy_n(h.vp,6,p.vp);
    std::copy_n(h.strain,6,p.strain);
    std::copy_n(h.back,6,p.back);
    return p;
}

inline void unpack_cscm(const MetalCSCMState& p,State<float>& s) {
    auto& h=s.cscm;
    h={p.V0,p.kappa,p.evp,p.dt,p.dc,p.damage,p.rt,p.rc,p.at,p.ac,{},{},{}};
    std::copy_n(p.vp,6,h.vp);
    std::copy_n(p.strain,6,h.strain);
    std::copy_n(p.back,6,h.back);
}

inline MetalMat pack_material(const SolverConfig& c, std::vector<std::array<float,2>>& curves) {
    const Material<float> m(c);
    const auto scalar=material_scalar;
    const auto append = [&](const TimeCurve& curve) {
        if (curves.size()+curve.size()>INT_MAX) throw std::length_error("Too many Metal curve points");
        const auto begin=curves.size();
        for (const auto& p:curve) {
            const auto x=scalar(p.time);
            if (curves.size()!=begin && x<=curves.back()[0])
                throw std::invalid_argument("Metal curve abscissae coincide at FP32 precision");
            curves.push_back({x,scalar(p.value)});
        }
        return int(curves.size());
    };
    MetalMat out{scalar(m.lambda),scalar(m.shear),scalar(m.rho),scalar(m.cp),
                 scalar(m.q1),scalar(m.q2),scalar(m.qm),m.sigy,m.H,m.beta,int(m.model),
                 scalar(m.fs_fail),scalar(m.voleps),scalar(m.mxeps),int(m.enable_erosion),
                 scalar(c.src),scalar(c.srp),int(curves.size()),0,0,0,{},{}};
    const auto& e=c.erosion;
    out.erosion={scalar(e.mxpres),scalar(e.mneps),scalar(e.effeps),scalar(e.voleps),scalar(e.mnpres),
                 scalar(e.sigp1),scalar(e.sigvm),scalar(e.mxeps),scalar(e.epssh),scalar(e.failtm),
                 float(e.failtm-double(float(e.failtm))),e.active() ? int(e.ncs) : 0,
                 short(e.required(8)),short(e.required(2)),int(e.strains())};
    out.hard_end=append(c.hardening);
    out.rate_begin=out.hard_end;
    out.rate_end=append(c.rate);
    if (m.kc) {
        const auto& k=*m.kc;
        auto& p=out.kc;
        p={scalar(k.rho),scalar(k.nu),scalar(k.fc),scalar(k.ft),
           scalar(k.a0),scalar(k.a1),scalar(k.a2),scalar(k.a0y),scalar(k.a1y),scalar(k.a2y),
           scalar(k.a0f),scalar(k.a1f),scalar(k.a2f),
           scalar(k.b1),scalar(k.b2),scalar(k.b3),scalar(k.omega),scalar(k.wc),scalar(k.post_stretch),
           {},{},{},{},{}};
        for (int i=0;i<13;++i) {
            p.lam_base[i]=scalar(k.lam_base[i]);
            p.eta_base[i]=scalar(k.eta_base[i]);
            if (i && p.lam_base[i]<=p.lam_base[i-1])
                throw std::invalid_argument("Metal damage knots coincide at FP32 precision");
        }
        for (int i=0;i<10;++i) {
            p.eos_ev[i]=scalar(k.eos_ev[i]);
            p.eos_p[i]=scalar(k.eos_p[i]);
            p.eos_Ku[i]=scalar(k.eos_Ku[i]);
            if (i && p.eos_ev[i]>=p.eos_ev[i-1])
                throw std::invalid_argument("Metal compaction knots coincide at FP32 precision");
        }
    }
    return out;
}

inline MetalPoint pack_point(const State<float>& s) {
    const auto& h=s.kc;
    MetalPoint p{{},{},s.epsp,h.lam,h.ev_min,h.ev_p,h.V0,h.visc_p,h.V_prev,h.eta_slope,
                 float(s.ie),float(s.ie-double(float(s.ie))),float(s.failed)};
    std::copy_n(s.stress,6,p.stress);
    std::copy_n(s.back,6,p.back);
    return p;
}

inline void unpack_point(const MetalPoint& p, State<float>& s) {
    std::copy_n(p.stress,6,s.stress);
    std::copy_n(p.back,6,s.back);
    s.epsp=p.epsp;
    s.kc={p.lam,p.ev_min,p.ev_p,p.V0,p.visc_p,p.V_prev,p.eta_slope};
    s.ie=double(p.ie)+p.ie_lo;
    s.failed=p.failed;
}

} // namespace fhy::metal_detail
