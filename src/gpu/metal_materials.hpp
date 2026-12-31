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

// Plain 32-bit fields only. In particular, don't send C++ bools, pointers,
// double-valued tables, or the host State layout to Metal.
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

struct MetalErosion {
    float mxpres, mneps, effeps, voleps, mnpres, sigp1, sigvm, mxeps, epssh, failtm, time_low;
    int ncs, required, strains;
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
// j2.hpp and kc_concrete.hpp. Keep order of FP32 operations on the common
// elastic/J2 path. The compiler must preserve sums and compensation terms.
R"MSL(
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

inline float advance_point(float3 lx,float3 ly,float3 lz,float volume,float length,float weight,
                           device const MetalMat& m,device const float2* curves,float dt,float dt_low,
                           thread MetalPoint& s,thread float& q,bool exact_spin) {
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
    if (m.model==2) {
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

inline MetalCenter kc_center(thread const float3* x) {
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
                      float volume,float V0,device const MetalMat& m) {
    if (volume<=0) return true;
    float lower=1.f+m.voleps*(1.f+.5f*m.voleps);
    if (volume>=V0*lower && kc_log_volume(volume,V0)>=m.voleps) return true;
    MetalCenter j=kc_center(x), j0=kc_center(ref);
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
static_assert(sizeof(std::array<float,2>) == 8);
static_assert(int(MaterialModel::Elastic) == 0 && int(MaterialModel::J2Plastic) == 1 &&
              int(MaterialModel::KCConcrete) == 2);

inline MetalMat pack_material(const SolverConfig& c, std::vector<std::array<float,2>>& curves) {
    const Material<float> m(c);
    const auto scalar = [](double value) {
        if (!std::isfinite(value) || std::abs(value)>std::numeric_limits<float>::max() ||
            (value!=0. && float(value)==0.f))
            throw std::invalid_argument("Metal material parameter outside FP32 range");
        return float(value);
    };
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
                 e.required(8),int(e.strains())};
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
