#pragma once

#include "metal_materials.hpp"
#include "metal_loads.hpp"
#include <string>

namespace fhy::metal_detail {

inline constexpr int buffer_slots=31;
enum class Kernel { Solid, Nodes, Project, Finish, Loads, Count };

// Keep the host and MSL layouts in one place. Use scalar triples in buffers
// (12 bytes), reserving MSL's 16-byte float3 for thread-local arithmetic.
#define OE_METAL_LAYOUT(...) inline constexpr char layout_source[] = #__VA_ARGS__; __VA_ARGS__
OE_METAL_LAYOUT(
struct Triple { float x,y,z; };
struct Node {
    Triple x, load;
    float mass, physical;
    int mask, motion;
};
struct Motion { Triple u, v; };
struct Diagnostic { Triple prior, reaction, acceleration; float work, low; };
struct Modes { Triple q[4]; float hg, low; };
struct Cell {
    int mat, ip;
    short live;
    char invalid;
    unsigned char form;
    float length, speed, mass, scale;
};
struct Params {
    int ne, scatter, corners, database;
    int structural, second, motion_base;
    float dt, impulse, decay, damping, prescribed_u, prescribed_v, floor_dt;
    float time_hi, time_low, dt_low, decay_change, impulse_change;
    Triple gravity;
    int applied, nn;
    float load_hi, load_low;
};
)
#undef OE_METAL_LAYOUT
static_assert(int(SolidForm::Hex8_1Pt)==1 && int(SolidForm::Hex8_8Pt)==2 &&
              int(SolidForm::Tet4_1Pt)==10 && int(SolidForm::Tet4_NodalPressure)==13 &&
              int(SolidForm::Wedge6_2Pt)==15);
static_assert(sizeof(Triple)==12 && sizeof(Node)==40 && sizeof(Cell)==28 &&
              sizeof(Params)==104 && sizeof(Modes)==56 && sizeof(Diagnostic)==44);

inline constexpr char kernel_source[] = R"MSL(
#ifndef OE_METAL_MIXED
#define OE_METAL_MIXED 1
#endif
inline Triple store3(float3 x) { return {x.x,x.y,x.z}; }
inline float3 load3(Triple a) { return float3{a.x,a.y,a.z}; }
struct Geo { float3 grad[8]; float volume, h; };

inline int corner_count(int form) {
    return OE_METAL_MIXED ? (form==15 ? 6 : form==10 || form==13 ? 4 : 8) : 8;
}

// The caller has translated the element to corner zero. The shortest
// altitude of a linear tetrahedron is min_i (1 / |grad N_i|).
inline Geo tetra(thread const float3* x) {
    Geo g{};
    float3 bc=mat_cross(x[2],x[3]);
    float det=mat_dot(x[1],bc);
    g.volume=det/6.f;
    if (!(det>0)) return g;
    float inv=1.f/det;
    g.grad[1]=bc*inv;
    g.grad[2]=mat_cross(x[3],x[1])*inv;
    g.grad[3]=mat_cross(x[1],x[2])*inv;
    g.grad[0]=-(g.grad[1]+g.grad[2]+g.grad[3]);
    float largest=0;
    for (int i=0;i<4;++i) largest=fmax(largest,mat_dot(g.grad[i],g.grad[i]));
    g.h=1.f/sqrt(largest);
    return g;
}

inline void face(thread const float3* x,thread Geo& g,int a,int j,int k,int m) {
    float3 p=x[j]-x[a], q=x[m]-x[a], w=(x[k]-x[m])-p;
    float3 area=mat_cross(x[k]-x[a],x[m]-x[j])*0.5f;
    g.h=fmax(g.h,mat_dot(area,area));
    float3 avg=area*0.25f, du=mat_cross(p,w)*(1.f/24.f), dv=mat_cross(w,q)*(1.f/24.f);
    g.grad[a]+=avg-du-dv;
    g.grad[j]+=avg+du-dv;
    g.grad[k]+=avg+du+dv;
    g.grad[m]+=avg-du+dv;
}

inline Geo geometry(thread const float3* x) {
    Geo g{};
    face(x,g,0,3,2,1); face(x,g,4,5,6,7);
    face(x,g,0,1,5,4); face(x,g,3,7,6,2);
    face(x,g,0,4,7,3); face(x,g,1,2,6,5);
    for (int i=0;i<8;++i) g.volume+=mat_dot(x[i],g.grad[i]);
    g.volume/=3.f;
    if (g.volume>0 && g.h>0) {
        float inv=1.f/g.volume;
        for (int i=0;i<8;++i) g.grad[i]*=inv;
        g.h=g.volume/sqrt(g.h);
    } else g.h=0;
    return g;
}

template<int N>
inline void transform_gradients(thread const float3* x,thread Geo& g,float weight) {
    float3 a{}, b{}, c{};
    for (int i=1;i<N;++i) {
        float3 grad=g.grad[i];
        a+=x[i]*grad.x; b+=x[i]*grad.y; c+=x[i]*grad.z;
    }
    float3 bc=mat_cross(b,c);
    float det=mat_dot(a,bc);
    g.volume=weight*det;
    if (det>0) {
        float inv=1.f/det;
        float3 A=bc*inv, B=mat_cross(c,a)*inv, C=mat_cross(a,b)*inv;
        for (int i=0;i<N;++i) {
            float3 v=g.grad[i];
            g.grad[i]=A*v.x+B*v.y+C*v.z;
        }
    }
}

inline Geo quadrature(thread const float3* x,int p) {
    Geo g{};
    float d=p<0 ? 0.f : 0.5773502691896258f;
    float r=(p&1) ? d : -d, s=(p&2) ? d : -d, t=(p&4) ? d : -d;
    for (int i=0;i<8;++i) {
        float u=((0x66>>i)&1) ? 1.f : -1.f, v=((0xcc>>i)&1) ? 1.f : -1.f;
        float w=i>=4 ? 1.f : -1.f;
        float l=1.f+r*u, m=1.f+s*v, n=1.f+t*w;
        g.grad[i]=float3{u*m*n,v*l*n,w*l*m}*.125f;
    }
    transform_gradients<8>(x,g,1.f);
    return g;
}

inline Geo prism_point(thread const float3* x,int p) {
    Geo g{};
    float z=p ? .5773502691896258f : -.5773502691896258f;
    for (int i=0;i<6;i+=3) {
        float sign=i ? 1.f : -1.f;
        float w=(1.f+sign*z)*.5f;
        g.grad[i]=float3{-w,-w,sign/6.f};
        g.grad[i+1]=float3{w,0.f,sign/6.f};
        g.grad[i+2]=float3{0.f,w,sign/6.f};
    }
    transform_gradients<6>(x,g,.5f);
    return g;
}

// The two through-thickness Gauss points share the volume-weighted
// dilatation. Each retains its own deviatoric stress and work.
inline Geo prism(thread const float3* x) {
    Geo g=prism_point(x,0), h=prism_point(x,1);
    if (!(g.volume>0 && h.volume>0)) return Geo{};
    float vol=g.volume+h.volume;
    float inv=1.f/vol;
    for (int i=0;i<6;++i) g.grad[i]=(g.grad[i]*g.volume+h.grad[i]*h.volume)*inv;
    g.volume=vol;
    float largest=0;
    for (int i=0;i<5;++i) {
        int a=i<3 ? i : (i-3)*3, b=(a+1)%3;
        float3 twice=i<3 ? mat_cross(x[b+3]-x[a],x[a+3]-x[b])
                         : mat_cross(x[a+1]-x[a],x[a+2]-x[a]);
        largest=fmax(largest,mat_dot(twice,twice));
    }
    if (largest>0) g.h=2.f*vol/sqrt(largest);
    return g;
}

inline float mode_sign(int mode,int i) {
    int bits=mode==0 ? 0xc3 : mode==1 ? 0x69 : mode==2 ? 0x55 : 0x5a;
    return ((bits>>i)&1) ? 1.f : -1.f;
}

inline void hourglass(thread const float3* x,thread const float3* dv,thread const Geo& g,
                      device const MetalMat& mat,float dt,float dt_low,thread Modes& h,thread float3* force,
                      float previous,float remaining) {
    float grad2=0;
    for (int i=0;i<8;++i) grad2+=mat_dot(g.grad[i],g.grad[i]);
    float k=4.f*mat.qm*(mat.lambda+2.f*mat.shear)*g.volume*grad2;
    float retained=1.f;
    if (OE_METAL_CSCM && mat.model==3 && dt>0) {
        if (remaining<previous) retained=remaining/previous;
        k*=remaining;
    }
    for (int mode=0;mode<4;++mode) {
        float3 projection{}, rate{};
        for (int i=0;i<8;++i) projection+=x[i]*mode_sign(mode,i);
        float gamma[8];
        for (int i=0;i<8;++i) {
            gamma[i]=(mode_sign(mode,i)-mat_dot(projection,g.grad[i]))*.125f;
            rate+=dv[i]*gamma[i];
        }
        float3 old=load3(h.q[mode]), updated=old*retained+rate*(k*dt);
        h.q[mode]=store3(updated);
        add_energy(h.hg,h.low,.5f*mat_dot(old+updated,rate),1.f,dt,dt_low);
        for (int i=0;i<8;++i) force[i]+=updated*gamma[i];
    }
}

// Principal values in descending order. Normalize the deviator before
// its determinant so stress cubed need not be representable in FP32.
inline float3 principal(thread const float* a) {
    float mean=(a[0]+a[1]+a[2])/3.f;
    float d[6]={a[0]-mean,a[1]-mean,a[2]-mean,a[3],a[4],a[5]};
    float r=sqrt(mat_norm2(d)/6.f);
    if (r==0) return float3{mean,mean,mean};
    for (int i=0;i<6;++i) d[i]/=r;
    float angle=acos(fmin(1.f,fmax(-1.f,mat_det(d)*.5f)))/3.f;
    float hi=2.f*r*cos(angle), lo=2.f*r*cos(angle+2.09439510239f);
    return float3{mean+hi,mean-hi-lo,mean+lo};
}

// Same per-point NCS test as common/erosion.hpp. Use the reference
// gradients for the log strain, independently of the B-bar projection.
inline bool fails(device const MetalMat& mat,thread const MetalPoint& s,constant Params& p,
                  thread const float3* x,thread const float3* ref,int ip,int n,float erode) {
    if (s.failed || (mat.fs_fail>0 && s.epsp>=mat.fs_fail)) return true;
    device const MetalErosion& e=mat.erosion;
    if (!e.ncs && erode<1.f) return false;
    int hits=e.failtm>0 && (p.time_hi>e.failtm || (p.time_hi==e.failtm && p.time_low>=e.time_low));
    thread const float* a=s.stress;
    float pressure=-(a[0]+a[1]+a[2])/3.f;
    hits+=e.mxpres!=0 && pressure>e.mxpres;
    hits+=e.mnpres!=0 && pressure<e.mnpres;
    hits+=e.sigp1!=0 && principal(a).x>=e.sigp1;
    if (e.sigvm!=0) {
        float d[6]={a[0]+pressure,a[1]+pressure,a[2]+pressure,a[3],a[4],a[5]};
        hits+=sqrt(1.5f*mat_norm2(d))>=e.sigvm;
    }
    if (e.strains || erode>=1.f) {
        Geo g=n==4 ? tetra(ref) : n==6 ? prism_point(ref,ip) :
              ip<0 ? geometry(ref) : quadrature(ref,ip);
        float3 u{},v{},w{};
        for (int i=1;i<n;++i) {
            u+=x[i]*g.grad[i].x;
            v+=x[i]*g.grad[i].y;
            w+=x[i]*g.grad[i].z;
        }
        float C[6]={mat_dot(u,u),mat_dot(v,v),mat_dot(w,w),mat_dot(u,v),mat_dot(v,w),mat_dot(w,u)};
        float3 strain=principal(C);
        for (int j=0;j<3;++j) strain[j]=.5f*log(fmax(1.17549435e-38f,strain[j]));
        if (erode>=1.f && (erode==1.f || strain.x>=erode-1.f)) return true;
        float tr=strain.x+strain.y+strain.z;
        hits+=e.voleps>0 ? tr>=e.voleps : e.voleps<0 && tr<=e.voleps;
        hits+=e.mxeps!=0 && strain.x>=e.mxeps;
        hits+=e.mneps!=0 && strain.z<=e.mneps;
        hits+=e.epssh!=0 && strain.x-strain.z>=e.epssh;
        float3 dev=strain-tr/3.f;
        hits+=e.effeps!=0 && (mat.model==1 || mat.model==3 ? s.epsp : sqrt(2.f*mat_dot(dev,dev)/3.f))>=e.effeps;
    }
    return e.ncs && hits>=e.ncs;
}

// ip<0 denotes the one-point Hex8. All other forms use the B-bar force
// split; for the four-node tetrahedron both gradients are identical.
inline float integrate(thread const float3* dv,thread const Geo& g,thread const Geo& point,
                       thread const Geo& bulk,float trace,int ip,device const MetalMat& mat,
                       device const float2* curves,constant Params& p,thread MetalPoint& s,thread float3* f,
                       thread const float3* x,thread const float3* ref,int n,device const MetalCSCM* cscm,
                       int material,device MetalCSCMState* history,int index) {
    bool full=ip>=0;
    float3 lx{}, ly{}, lz{};
    for (int i=1;i<n;++i) {
        lx+=point.grad[i]*dv[i].x;
        ly+=point.grad[i]*dv[i].y;
        lz+=point.grad[i]*dv[i].z;
    }
    if (full) {
        float delta=(trace-(lx.x+ly.y+lz.z))/3.f;
        lx.x+=delta; ly.y+=delta; lz.z+=delta;
    }
    float q;
    float speed=advance_point(lx,ly,lz,g.volume,g.h,point.volume,mat,curves,p.dt,p.dt_low,s,q,full,
                              cscm,material,history,index);
    float erode=0.f;
    if (OE_METAL_CSCM && mat.model==3 && history[index].damage>=.99f) erode=cscm[material].erode;
    if (fails(mat,s,p,x,ref,ip,n,erode)) {
        s.failed=1;
        s.visc_p=0;
        for (int j=0;j<6;++j) s.stress[j]=0;
        return speed;
    }
    thread const float* a=s.stress;
    float mean=full ? (a[0]+a[1]+a[2])/3.f : q;
    float3 xx{a[0]-mean,a[3],a[5]}, yy{a[3],a[1]-mean,a[4]}, zz{a[5],a[4],a[2]-mean};
    for (int i=0;i<n;++i) {
        float3 b=point.grad[i];
        if (!full) b*=point.volume;
        float3 dev{mat_dot(xx,b),mat_dot(yy,b),mat_dot(zz,b)};
        f[i]+=full ? (dev+bulk.grad[i]*(mean-q))*point.volume : dev;
    }
    return speed;
}

inline void average_point(thread MetalPoint& s,thread const MetalPoint& p,float w) {
    for (int i=0;i<6;++i) {
        s.stress[i]+=w*p.stress[i]; s.back[i]+=w*p.back[i];
    }
    s.epsp+=w*p.epsp;
    s.lam+=w*p.lam; s.ev_min+=w*p.ev_min; s.ev_p+=w*p.ev_p;
    s.visc_p+=w*p.visc_p; s.V_prev+=w*p.V_prev; s.eta_slope+=w*p.eta_slope;
    accumulate_work(s.ie,s.ie_lo,p.ie);
    accumulate_work(s.ie,s.ie_lo,p.ie_lo);
}

inline void scatter_add(device atomic_uint* dst,float value) {
    uint before=atomic_load_explicit(dst,memory_order_relaxed);
    while (!atomic_compare_exchange_weak_explicit(dst,&before,as_type<uint>(as_type<float>(before)+value),
                                                  memory_order_relaxed,memory_order_relaxed)) {}
}

// PressureWorkspace maps each active Tet4 corner to a node/material DOF.
// In Gather, scratch is per tet. In Atomic, it is per DOF and is cleared
// by the finishing thread before the next projection in the same batch.
kernel void pressure_project(constant Params& p [[buffer(0)]],
                             device const Node* nodes [[buffer(1)]],
                             device const Triple* u [[buffer(2)]],
                             device const Triple* v [[buffer(3)]],
                             device const int* conn [[buffer(6)]],
                             device const Cell* cells [[buffer(9)]],
                             device const int* tet [[buffer(18)]],
                             device const int* dof [[buffer(19)]],
                             device const float* reference [[buffer(22)]],
                             device Triple* scratch [[buffer(23)]],
                             uint id [[thread_position_in_grid]]) {
    int e=tet[id], r=conn[e];
    Triple value{};
    if (cells[e].live) {
        float3 x[4]{};
        for (int j=1;j<4;++j) {
            int i=conn[j*p.ne+e];
            x[j]=(load3(nodes[i].x)-load3(nodes[r].x))+(load3(u[i])-load3(u[r]));
        }
        Geo g=tetra(x);
        float rate=0;
        for (int j=1;j<4;++j) rate+=mat_dot(g.grad[j],load3(v[conn[j*p.ne+e]])-load3(v[r]));
        value={.25f*g.volume,.25f*reference[id],.25f*g.volume*rate};
    }
    if (p.scatter) {
        for (int j=0;j<4;++j) {
            device atomic_uint* a=reinterpret_cast<device atomic_uint*>(scratch+dof[j*p.ne+e]);
            // Accumulate the volume change so different CAS orders for
            // V and V0 cannot create K&C pressure at zero displacement.
            scatter_add(a,value.x-value.y);
            scatter_add(a+1,value.y);
            scatter_add(a+2,value.z);
        }
    } else scratch[id]=value;
}

kernel void pressure_finish(constant Params& p [[buffer(0)]],
                            device const int* ptr [[buffer(20)]],
                            device const int* idx [[buffer(21)]],
                            device Triple* scratch [[buffer(23)]],
                            device Triple* nodal [[buffer(24)]],
                            uint id [[thread_position_in_grid]]) {
    float3 sum{};
    if (p.scatter) {
        sum=load3(scratch[id]);
        sum.x+=sum.y;
        scratch[id]=Triple{};
    } else {
        for (int k=ptr[id];k<ptr[id+1];++k) sum+=load3(scratch[idx[k]]);
    }
    nodal[id]=sum.x>0 && sum.y>0 ? Triple{sum.z/sum.x,kc_log_volume(sum.x,sum.y),0.f} : Triple{};
}

kernel void hex8(constant Params& p [[buffer(0)]],
                 device const Node* nodes [[buffer(1)]],
                 device const Triple* u [[buffer(2)]],
                 device const Triple* v [[buffer(3)]],
                 device atomic_uint* forces [[buffer(4)]],
                 device Triple* corner [[buffer(5)]],
                 device const int* conn [[buffer(6)]],
                 device Cell* cells [[buffer(9)]],
                 device MetalPoint* points [[buffer(10)]],
                 device Modes* modes [[buffer(11)]],
                 device const MetalMat* materials [[buffer(12)]],
                 device const float2* curves [[buffer(13)]],
                 device MetalCSCMState* history [[buffer(16)]],
                 device const MetalCSCM* cscm [[buffer(17)]],
                 device const int* dof [[buffer(19)]],
                 device const Triple* nodal [[buffer(24)]],
                 uint id [[thread_position_in_grid]]) {
    int e=int(id);
    Cell c=cells[e];
    int count=corner_count(c.form);
    float3 f[8]{};
    if (c.live && !c.invalid) {
        device const MetalMat& mat=materials[c.mat];
        float3 x[8], ref[8], dv[8];
        int r=conn[e];
        for (int i=0;i<count;++i) {
            int n=conn[i*p.ne+e];
            ref[i]=load3(nodes[n].x)-load3(nodes[r].x);
            x[i]=ref[i]+(load3(u[n])-load3(u[r]));
            dv[i]=load3(v[n])-load3(v[r]);
        }
        Geo g=count==4 ? tetra(x) : count==6 ? prism(x) : geometry(x);
        MetalPoint s=points[e];
        c.length=g.h;
        if (mat.enable_erosion && kc_erodes(x,ref,g.volume,s.V0,mat,count)) {
            c.live=0;
        } else if (!(g.h>0 && isfinite(g.h))) {
            c.invalid=1;
        } else if (count==4) {
            Geo eos=g;
            float trace=0;
            if (c.form==13) {
                float3 projected{};
                for (int i=0;i<4;++i) projected+=load3(nodal[dof[i*p.ne+e]]);
                trace=projected.x*.25f;
                // Only K&C reads projected log volume. The work integral
                // still uses the physical volume carried by g.
                if (mat.model==2) {
                    if (s.V0==0) s.V0=g.volume;
                    eos.volume=s.V0*exp(projected.y*.25f);
                }
            } else {
                for (int i=1;i<4;++i) trace+=mat_dot(dv[i],g.grad[i]);
            }
            c.speed=integrate(dv,eos,g,g,trace,0,mat,curves,p,s,f,x,ref,4,cscm,c.mat,history,e);
            if (s.failed) c.live=0;
        } else if (c.ip<0) {
            float previous=1.f, remaining=1.f;
            if (OE_METAL_CSCM && mat.model==3) previous-=fmax(history[e].dt,history[e].dc);
            c.speed=integrate(dv,g,g,g,0,-1,mat,curves,p,s,f,x,ref,8,cscm,c.mat,history,e);
            if (OE_METAL_CSCM && mat.model==3) remaining-=fmax(history[e].dt,history[e].dc);
            Modes h=modes[e];
            hourglass(x,dv,g,mat,p.dt,p.dt_low,h,f,previous,remaining);
            modes[e]=h;
            if (s.failed) c.live=0;
        } else {
            Geo bulk=g;
            if (count!=6) bulk=quadrature(x,-1);
            if (!(bulk.volume>0)) c.invalid=1;
            float trace=0;
            for (int i=1;i<count;++i) trace+=mat_dot(dv[i],bulk.grad[i]);
            s=MetalPoint{};
            s.V0=points[c.ip].V0;
            MetalCSCMState average{};
            c.speed=0;
            int failed=0;
            int nip=count==6 ? 2 : 8;
            for (int k=0;k<nip;++k) {
                MetalPoint ip=points[c.ip+k];
                if (ip.failed) {
                    ++failed;
                    average_point(s,ip,0);
                    continue;
                }
                Geo pt=count==6 ? prism_point(x,k) : quadrature(x,k);
                if (!(pt.volume>0)) { c.invalid=1; break; }
                float speed=integrate(dv,g,pt,bulk,trace,k,mat,curves,p,ip,f,x,ref,count,
                                      cscm,c.mat,history,c.ip+k);
                if (ip.failed) ++failed;
                c.speed=fmax(c.speed,speed);
                points[c.ip+k]=ip;
                average_point(s,ip,pt.volume/g.volume);
                if (OE_METAL_CSCM && mat.model==3) average_cscm(average,history[c.ip+k],pt.volume/g.volume);
            }
            if (OE_METAL_CSCM && mat.model==3) history[e]=average;
            int required=count==6 ? mat.erosion.required2 : mat.erosion.required;
            if (failed>=required) { c.live=0; s.failed=1; }
        }
        if (!c.live) {
            for (int j=0;j<6;++j) s.stress[j]=0;
            s.visc_p=0;
            for (int i=0;i<8;++i) f[i]=float3{};
        } else if (!(c.speed>0 && isfinite(c.speed) && isfinite(s.ie))) c.invalid=1;
        if (c.live && p.floor_dt>0) {
            float ratio=p.floor_dt*c.speed/c.length;
            c.scale=fmax(c.scale,ratio*ratio);
        }
        cells[e]=c;
        points[e]=s;
    }
    for (int i=0;i<count;++i) {
        int slot=i*p.ne+e;
        if (p.corners) corner[slot]=store3(f[i]);
        if (p.scatter) {
            uint base=3u*uint(conn[slot]);
            scatter_add(forces+base,f[i].x);
            scatter_add(forces+base+1,f[i].y);
            scatter_add(forces+base+2,f[i].z);
        }
    }
}

kernel void advance_nodes(constant Params& p [[buffer(0)]],
                          device Node* nodes [[buffer(1)]],
                          device Triple* u [[buffer(2)]],
                          device Triple* v [[buffer(3)]],
                          device Triple* forces [[buffer(4)]],
                          device const Triple* corner [[buffer(5)]],
                          device const int* ptr [[buffer(7)]],
                          device const int* idx [[buffer(8)]],
                          device const Cell* cells [[buffer(9)]],
                          device const Motion* motions [[buffer(14)]],
                          device Diagnostic* db [[buffer(15)]],
                          device const Triple* applied_force [[buffer(30)]],
                          uint i [[thread_position_in_grid]]) {
    Node n=nodes[i];
    // Structural kicks straddle the stress update. The first consumes the
    // assembled force saved by the preceding second kick (also on restart).
    bool gather=!p.scatter && (!p.structural || p.second);
    bool scale=p.second && p.floor_dt>0;
    float3 resistance=gather ? float3{} : load3(forces[i]);
    if (gather || scale) {
        float mass=0;
        for (int j=ptr[i];j<ptr[i+1];++j) {
            int slot=idx[j];
            if (gather) resistance+=load3(corner[slot]);
            if (scale) {
                Cell cell=cells[slot%p.ne];
                mass+=(cell.mass/float(corner_count(cell.form)))*cell.scale;
            }
        }
        if (scale) {
            n.mass=mass;
            nodes[i].mass=mass;
        }
    }
    if (p.second) forces[i]=store3(resistance);
    else if (p.scatter) forces[i]=Triple{};
    if (p.second==2) return; // assemble the initial or prestressed state
    float3 load=load3(n.load), net=load-resistance;
    float3 old=load3(v[i]), vel=old, disp=load3(u[i]);
    if (!p.structural) {
        vel+=(net*(1.f/n.mass)-vel*p.damping)*p.impulse;
        disp+=vel*p.dt;
        if (n.mask&4) disp.x=vel.x=0;
        if (n.mask&8) disp.z=vel.z=0;
        if (n.mask&1) disp.y=vel.y=0;
        if (n.mask&2) { disp.y=p.prescribed_u; vel.y=p.prescribed_v; }
        if (p.database) {
            Diagnostic d=db[i];
            float3 power=(load-old*(n.mass*p.damping))*(old+vel);
            float free_power=((n.mask&4) ? 0.f : power.x)+((n.mask&3) ? 0.f : power.y)
                            +((n.mask&8) ? 0.f : power.z);
            accumulate_work(d.work,d.low,.5f*p.impulse*free_power);
            db[i]=d;
        }
    } else {
        Motion m{};
        if (n.motion>=0) m=motions[p.motion_base+n.motion];
        float3 extra=p.applied ? load3(applied_force[i]) : float3{};
        net+=extra;
        float3 gravity{p.gravity.x,p.gravity.y,p.gravity.z};
        net+=gravity*n.physical;
        if (n.mass>0) vel=old*p.decay+net*(p.impulse/n.mass);
        float3 target=load3(m.v), position=load3(m.u);
        for (int j=0;j<3;++j)
            if (n.mask&(1<<j)) vel[j]=target[j];
        if (!p.second) {
            disp+=vel*p.dt;
            for (int j=0;j<3;++j)
                if (n.mask&(1<<j)) disp[j]=position[j];
        }
        if (p.database) {
            Diagnostic d=db[i];
            if (p.second) d.acceleration=store3((vel-load3(d.prior))*(1.f/p.dt));
            else d.prior=store3(old);
            float3 reaction{}, speed=p.second ? old : vel;
            // Combine load and resistance analytically on free axes to
            // avoid subtracting nearly equal impulses in single precision.
            for (int j=0;j<3;++j) {
                float work;
                if (n.mask&(1<<j)) {
                    reaction[j]=-net[j];
                    work=.5f*(p.dt*resistance[j]*speed[j]+n.mass*(vel[j]-old[j])*(vel[j]+old[j]));
                } else {
                    float applied=load[j]+extra[j]+gravity[j]*n.physical;
                    work=(p.decay_change*n.mass*old[j]+p.impulse*applied+
                          p.impulse_change*resistance[j])*speed[j];
                }
                accumulate_work(d.work,d.low,work);
            }
            d.reaction=store3(reaction);
            db[i]=d;
        }
    }
    v[i]=store3(vel);
    u[i]=store3(disp);
}
)MSL";

inline std::string shader_source(bool cscm=true,bool mixed=true) {
    return std::string("#include <metal_stdlib>\nusing namespace metal;\n#pragma STDC FP_CONTRACT OFF\n")+
           (cscm ? "" : "#define OE_METAL_CSCM 0\n")+
           (mixed ? "" : "#define OE_METAL_MIXED 0\n")+
           layout_source+"\n"+material_source+kernel_source+load_source;
}

} // namespace fhy::metal_detail
