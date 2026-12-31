#pragma once

#include "beam_hl.hpp"
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>

namespace fhy {

// Shell layers and beam fibers share the constitutive cards but only a
// beam needs to carry its integration section into the device kernel.
template<class T>
struct ShellMaterial {
    T E=T(200.e9), nu=T(.3), rho=T(7850), sigy=std::numeric_limits<T>::max();
    T etan{}, beta=T(1), fs_fail{};
    DynamicStrength dynamic{};

    ShellMaterial& operator=(const BeamMaterial<T>& m) {
        E=m.E; nu=m.nu; rho=m.rho; sigy=m.sigy; etan=m.etan;
        beta=m.beta; fs_fail=m.fs_fail; dynamic=m.dynamic;
        return *this;
    }

    FHY_HD T shear() const { return E/(T(2)*(T(1)+nu)); }
    FHY_HD T hardening() const { return E*(etan/(E-etan)); }
    FHY_HD bool failed(T epsp) const { return fs_fail>0 && epsp>=fs_fail; }

    void validate() const {
        if (!(E>0 && nu>-1 && nu<T(.5) && rho>0 && sigy>0 && etan>=0 && etan<E &&
              beta>=0 && beta<=1 && fs_fail>=0 && std::isfinite(sigy) && std::isfinite(rho) &&
              std::isfinite(fs_fail) && std::isfinite(shear()) && std::isfinite(hardening()) &&
              std::isfinite(dynamic.src) && std::isfinite(dynamic.srp)))
            throw std::invalid_argument("Invalid shell material");
    }
};

template<class T>
struct ShellElement {
    int node[4]{}, count=4, nip=5;
    T h{}, shrf=T(5./6.), qh=T(.10);
    int ihq=4;
    ShellMaterial<T> mat{};
    bool lobatto=false;
};

template<class T>
struct ShellPoint {
    T stress[6]{}, back[6]{}, epsp{};
};

template<class T>
struct ShellState {
    T area{};
    ShellPoint<T> ip[9]{};
    Vec<T> hg{}, bend{}; // in-plane modes (x,y), transverse edge modes (z)
    T drill[4]{};
};

template<class T>
struct ShellForces {
    Vec<T> force[4]{}, moment[4]{};
};

namespace shell_detail {

// Symmetric Gauss and Lobatto rules. Store one half of each rule, starting
// with the outermost point, so no device-side table pointer is required.
struct Gauss { double z, w; };

FHY_HD inline Gauss layer(int n, int i, bool lobatto) {
    const int k=i<n/2 ? i : n-i-1;
    Gauss q{};
    // NIP=2 must integrate z^2 exactly even when INTGRD=1.
    const int key=n*(n-1)/2-1+k;
    if (lobatto && n>=3) {
        if (k==0) q={1.,2./(n*(n-1))};
        else switch (key) {
            case  3: q={0.,4./3.}; break;
            case  6: q={.4472135954999579,5./6.}; break;
            case 10: q={.6546536707079771,49./90.}; break;
            case 11: q={0.,32./45.}; break;
            case 15: q={.7650553239294647,.3784749562978470}; break;
            case 16: q={.2852315164806451,.5548583770354864}; break;
            case 21: q={.8302238962785670,.2768260473615659}; break;
            case 22: q={.4688487934707142,.4317453812098626}; break;
            case 23: q={0.,.4876190476190476}; break;
            case 28: q={.8717401485096066,.2107042271435060}; break;
            case 29: q={.5917001814331423,.3411226924835044}; break;
            case 30: q={.2092992179024789,.4124587946587039}; break;
            case 36: q={.8997579954114602,.1654953615608055}; break;
            case 37: q={.6771862795107377,.2745387125001617}; break;
            case 38: q={.3631174638261782,.3464285109730463}; break;
            case 39: q={0.,.3715192743764172}; break;
        }
    } else switch (key) {
        case  0: q={.5773502691896257,1.}; break;
        case  2: q={.7745966692414834,5./9.}; break;
        case  3: q={0.,8./9.}; break;
        case  5: q={.8611363115940526,.3478548451374539}; break;
        case  6: q={.3399810435848563,.6521451548625461}; break;
        case  9: q={.9061798459386640,.2369268850561891}; break;
        case 10: q={.5384693101056831,.4786286704993665}; break;
        case 11: q={0.,128./225.}; break;
        case 14: q={.9324695142031521,.1713244923791703}; break;
        case 15: q={.6612093864662645,.3607615730481386}; break;
        case 16: q={.2386191860831969,.4679139345726910}; break;
        case 20: q={.9491079123427585,.1294849661688697}; break;
        case 21: q={.7415311855993945,.2797053914892766}; break;
        case 22: q={.4058451513773972,.3818300505051189}; break;
        case 23: q={0.,.4179591836734694}; break;
        case 27: q={.9602898564975362,.1012285362903763}; break;
        case 28: q={.7966664774136267,.2223810344533745}; break;
        case 29: q={.5255324099163290,.3137066458778873}; break;
        case 30: q={.1834346424956498,.3626837833783620}; break;
        case 35: q={.9681602395076261,.0812743883615744}; break;
        case 36: q={.8360311073266358,.1806481606948574}; break;
        case 37: q={.6133714327005904,.2606106964029354}; break;
        case 38: q={.3242534234038089,.3123470770400028}; break;
        case 39: q={0.,.3302393550012598}; break;
    }
    if (i<n/2) q.z=-q.z;
    return q;
}

// Eliminate the unknown normal strain from the 3-D J2 return. Each Newton
// trial starts from the same history, including on tabulated branches.
// The first iterate is the exact elastic plane-stress solution.
template<class T>
FHY_HD inline void plane_stress(ShellPoint<T>& p, const ShellMaterial<T>& m,
                                Vec<T> d, Vec<T> shear, double dt, const TimePoint* pts) {
    const T G=m.shear(), H=m.hardening(), g3=T(3)*G;
    const T lam=T(2)*G*m.nu/(T(1)-T(2)*m.nu);
    const T c33=lam+T(2)*G;
    const T dz=-(d.x+d.y)*m.nu/(T(1)-m.nu);
    const double rate=m.dynamic.rate_sensitive() ?
        sqrt((2.*(double(d.x)*d.x+double(d.y)*d.y+double(dz)*dz)
              +double(d.z)*d.z+double(shear.x)*shear.x+double(shear.y)*shear.y)/3.)/dt : 0.;
    const T scale=T(m.dynamic.factor(pts,rate));
    const bool tab=m.dynamic.tabulated();
    const T yield=scale*(tab ? T(m.dynamic.flow(pts,p.epsp)) : m.sigy+m.beta*H*p.epsp);
    const T sx=p.stress[0]+T(2)*G*(d.x-dz);
    const T sy=p.stress[1]+T(2)*G*(d.y-dz);
    T trial[6]={sx,sy,0,p.stress[3]+G*d.z,p.stress[4]+G*shear.y,p.stress[5]+G*shear.x};
    T eta[6], corr=0, dp=0, ratio=0;
    for (int it=0; it<5; ++it) {
        trial[0]=sx+lam*corr;
        trial[1]=sy+lam*corr;
        trial[2]=c33*corr;
        const T mean=(trial[0]+trial[1]+trial[2])/T(3);
        T norm=0;
        for (int j=0; j<6; ++j) {
            eta[j]=trial[j]-(j<3 ? mean : T(0))-scale*p.back[j];
            norm+=(j<3 ? T(1) : T(2))*eta[j]*eta[j];
        }
        const T q=root(T(1.5)*norm);
        if (q<=yield) { dp=ratio=0; break; }
        dp=tab ? T(m.dynamic.increment(pts,p.epsp,q,g3,scale)) : (q-yield)/(g3+scale*H);
        ratio=dp/q;
        const T residual=trial[2]-g3*ratio*eta[2];
        if (it==4 || fabs(double(residual))<=8.*std::numeric_limits<T>::epsilon()*q) break;
        T tangent=H;
        if (tab) {
            const int j=m.dynamic.segment(pts,double(p.epsp)+dp);
            tangent=j+1<m.dynamic.hardening.end ?
                T((pts[j+1].value-pts[j].value)/(pts[j+1].time-pts[j].time)) : T(0);
        }
        const T dq=g3*eta[2]/q;
        const T denom=g3+scale*tangent;
        const T ddp=denom>0 ? T(1)/denom : T(1)/g3;
        const T c=c33-T(4)*G*G*ratio-dq*dq*(ddp-ratio);
        corr+=-residual/(c>0 ? c : c33);
    }
    p.epsp+=dp;
    for (int j=0; j<6; ++j) {
        p.stress[j]=m.failed(p.epsp) ? T(0) : trial[j]-g3*ratio*eta[j];
        if (!tab) p.back[j]+=(T(1)-m.beta)*H*ratio*eta[j];
    }
    p.stress[2]=0;
    project_back(p.back);
}

// The tangents are the center derivatives, scaled by the parent side
// length. In the tangent plane both elements share the same area-gradient
// expression, with opposite-node differences for a quadrilateral.
template<class T>
struct Geometry {
    BeamFrame<T> frame{};
    Vec<T> pos[4]{}, grad[4]{};
    T area{}, length{};

    template<int N>
    FHY_HD void init(const Vec<T>* x) {
        Vec<T> a=x[1]-x[0], b=x[2]-x[0];
        if constexpr (N==4) {
            a=(a+(x[2]-x[3]))*T(.5);
            b=(b+(x[3]-x[1]))*T(.5);
        }
        const auto normal=cross(a,b);
        area=root(dot(normal,normal))*(N==4 ? T(1) : T(.5));
        if (!(area>0)) return;
        frame=beam_detail::triad(beam_detail::unit(a),b);
        Vec<T> center{};
        T longest=0;
        for (int i=0; i<N; ++i) {
            center=center+x[i];
            const auto edge=x[(i+1)%N]-x[i];
            const T l=dot(edge,edge);
            if (l>longest) longest=l;
        }
        center=center*(T(1)/T(N));
        length=area/root(longest);
        for (int i=0; i<N; ++i) pos[i]=frame.local(x[i]-center);
        for (int i=0; i<N; ++i) {
            const auto d=pos[(i+1)%N]-pos[(i+N-1)%N];
            grad[i]=Vec<T>{d.y,-d.x,0}*(T(.5)/area);
        }
    }

    FHY_HD Geometry(const Vec<T>* x, int n) {
        if (n==4) init<4>(x);
        else init<3>(x);
    }
};

// Upper bound on the largest eigenvalue of M^-1/2 K M^-1/2. Keep membrane
// and transverse DOFs separate. A signed offset z couples their velocity
// norms with coefficient |z|/sqrt(I/m). Trace bounds suffice for the small
// shear and hourglass blocks. This guards long thin triangles and twisted
// quads without using the plate thickness as the characteristic length.
template<int N, class T>
FHY_HD inline double stable_step(const ShellElement<T>& e, const Geometry<T>& g,
                                 const Vec<T>* edge, const Vec<T>* op, T grad2, T gamma2,
                                 T area0, T radius2) {
    T gxx=0, gxy=0, gyy=0, warp2=0, rotation=0, residual=0;
    for (int i=0; i<N; ++i) {
        const int j=(i+N-1)%N;
        const auto b=g.grad[i];
        gxx+=b.x*b.x; gxy+=b.x*b.y; gyy+=b.y*b.y;
        const T z2=g.pos[i].z*g.pos[i].z;
        if (z2>warp2) warp2=z2;
        const auto ax=(edge[i]*op[i].x+edge[j]*op[j].x)*T(.5);
        const auto ay=(edge[i]*op[i].y+edge[j]*op[j].y)*T(.5);
        rotation+=dot(ax,ax)+dot(ay,ay);
        if constexpr (N==3) {
            const auto a=(edge[i]+edge[j])*T(.5);
            residual+=dot(a,a)/radius2;
        } else {
            for (int k=0; k<2; ++k) {
                const auto sum=edge[k]+edge[k+2];
                const T p=(i%2==k ? T(-1) : T(1))-dot(sum,b);
                const auto a=edge[i%2==k ? i : j]*T(.5)-ax*sum.x-ay*sum.y;
                residual+=p*p+dot(a,a)/radius2;
            }
        }
    }
    const auto& m=e.mat;
    const double nu=m.nu, G=m.shear(), modulus=m.E/(1.-nu*nu);
    const double gm=.5*(grad2+root((gxx-gyy)*(gxx-gyy)+T(4)*gxy*gxy));
    const double hg=.125*e.qh*m.E*grad2*gamma2;
    const double plane=(1.+fabs(nu))*modulus*gm;
    const double membrane=plane+hg;
    const double bending=(plane+.5*hg)*e.h*e.h/(12.*radius2);
    const double shear=G*e.shrf*(grad2+rotation/radius2+residual/(12.*g.area));
    const double coupling=warp2/radius2;
    const double transverse=bending+shear+coupling*membrane;
    const double diff=membrane-transverse;
    const double drill=.01*G*(1./(N*radius2)+.25*(1.+coupling)*grad2);
    const double bound=drill+.5*(membrane+transverse+sqrt(diff*diff+4.*coupling*membrane*membrane));
    return fmin(g.length*sqrt(m.rho/modulus),2.*sqrt(m.rho*double(area0)/(N*g.area*bound)));
}

} // namespace shell_detail

template<class T>
ShellState<T> make_shell_state(const ShellElement<T>& e, const Vec<T>* x) {
    if ((e.count!=3 && e.count!=4) || e.nip<2 || e.nip>9 ||
        !(e.h>0 && e.shrf>0 && e.qh>=0 && std::isfinite(e.h) &&
          std::isfinite(e.shrf) && std::isfinite(e.qh)))
        throw std::invalid_argument("Invalid shell geometry, shear factor or integration rule");
    e.mat.validate();
    const shell_detail::Geometry<T> g(x,e.count);
    if (!(g.length>0 && std::isfinite(g.area)))
        throw std::invalid_argument("Degenerate shell");
    ShellState<T> s{};
    s.area=g.area;
    return s;
}

template<class T>
FHY_HD inline T shell_gyration2(const ShellElement<T>& e, const ShellState<T>& s) {
    return (s.area>e.h*e.h ? s.area : e.h*e.h)/T(12);
}

namespace shell_detail {

template<int N, class T>
FHY_HD inline double advance_shell_n(const ShellElement<T>& e, const Vec<T>* x,
                                     const Vec<T>* v, const Vec<T>* omega, double dt,
                                     ShellState<T>& s, unsigned char& alive, ShellForces<T>& out,
                                     const TimePoint* points, double* hg_work,jc_detail::Section<T> jc) {
    Geometry<T> g(x,N);
    if (!(g.length>0)) return 0;
    const T d=T(dt), area=g.area;
    const auto& m=e.mat;
    Vec<T> u[4]{}, w[4]{}, ux{}, uy{}, wx{}, wy{}, warp{};
    T grad2=0;
    for (int i=0; i<N; ++i) {
        w[i]=g.frame.local(omega[i]);
        u[i]=g.frame.local(v[i]-v[0]);
        // Transfer the corner velocity to the center tangent plane
        // through its signed warp arm. Apply the transpose below to
        // preserve virtual work and moment balance on twisted panels.
        u[i].x-=g.pos[i].z*w[i].y;
        u[i].y+=g.pos[i].z*w[i].x;
        const auto b=g.grad[i];
        ux=ux+u[i]*b.x; uy=uy+u[i]*b.y;
        wx=wx+w[i]*b.x; wy=wy+w[i]*b.y;
        grad2+=dot(b,b);
        warp=warp+g.pos[i]*(i%2 ? T(-1) : T(1));
    }
    // Interpolate tangential shear at edge midpoints. Projecting the
    // integrated gaps onto a constant field gives KBL shear for a triangle
    // and the assumed natural shear at the bilinear center for a quad.
    Vec<T> edge[4]{}, op[4]{}, shear{};
    T gap[4]{};
    for (int i=0; i<N; ++i) {
        const int j=(i+1)%N;
        edge[i]=g.pos[j]-g.pos[i];
        edge[i].z=0;
        const auto rot=(w[i]+w[j])*T(.5);
        gap[i]=u[j].z-u[i].z+rot.y*edge[i].x-rot.x*edge[i].y;
        op[i]=(g.grad[j]-g.grad[i])*(N==3 ? T(1./3.) : T(.5));
        shear=shear+op[i]*gap[i];
    }
    const Vec<T> membrane{ux.x,uy.y,ux.y+uy.x}, kappa{wx.y,-wy.x,wy.y-wx.x};
    Vec<T> NF{}, M{}, Q{};
    int active=0;
    const T sh=root(e.shrf);
    for (int k=0; k<e.nip; ++k) {
        auto& ip=s.ip[k];
        if (m.failed(ip.epsp) || jc.failed(k)) continue;
        const auto q=layer(e.nip,k,e.lobatto);
        const T z=e.h*T(.5*q.z), weight=e.h*T(.5*q.w)*area;
        if (dt>0) {
            if (jc.law) jc.shell(k,ip,m,(membrane+kappa*z)*d,shear*(sh*d),dt);
            else plane_stress(ip,m,(membrane+kappa*z)*d,shear*(sh*d),dt,points);
        }
        if (m.failed(ip.epsp) || jc.failed(k)) continue;
        ++active;
        const Vec<T> stress{ip.stress[0],ip.stress[1],ip.stress[3]};
        NF=NF+stress*weight;
        M=M+stress*(weight*z);
        Q=Q+Vec<T>{ip.stress[5],ip.stress[4],0}*(weight*sh);
    }
    if (jc.removed(active,e.nip)) { alive=0; return DBL_MAX; }

    // Projected Belytschko-Tsay hourglass modes are orthogonal to affine
    // velocity and angular velocity fields, also on non-parallelograms.
    T gamma[4]{}, gamma2=0;
    if constexpr (N==4) for (int i=0; i<4; ++i) {
        gamma[i]=(i%2 ? T(-1) : T(1))-dot(g.grad[i],warp);
        gamma2+=gamma[i]*gamma[i];
    }
    const double cfl=stable_step<N>(e,g,edge,op,grad2,gamma2,s.area,shell_gyration2(e,s));
    if constexpr (N==4) {
        const T km=e.qh*m.E*e.h*area*grad2/T(8);
        const T kb=km*e.h*e.h/T(24);
        const bool viscous=e.ihq<4;
        // In the viscous form Q = c*qdot. Keep the physical edge shear
        // histories in z, which are elastic for either control.
        const T step=viscous ? T(.5*cfl) : d;
        const auto old_hg=s.hg, old_bend=s.bend;
        if (viscous) s.hg.x=s.hg.y=s.bend.x=s.bend.y=0;
        for (int i=0; i<4; ++i) {
            const T a=gamma[i]*step;
            s.hg.x+=km*a*u[i].x;
            s.hg.y+=km*a*u[i].y;
            s.bend.x+=kb*a*w[i].x;
            s.bend.y+=kb*a*w[i].y;
        }
        if (hg_work) for (int i=0; i<4; ++i) {
            const auto f=old_hg+s.hg, moment=old_bend+s.bend;
            *hg_work+=.5*dt*gamma[i]*(f.x*u[i].x+f.y*u[i].y+
                                           moment.x*w[i].x+moment.y*w[i].y);
        }
    }
    // The edge space has n-2 additional modes. Integrate the linear
    // variation of shear on opposite edges, or the triangle circulation.
    // Pure constant curvature has zero gap on every edge.
    T extra[4]{};
    const T gs=e.shrf*m.shear()*e.h;
    if constexpr (N==4) {
        for (int i=0; i<2; ++i) {
            const Vec<T> sum=edge[i]+edge[i+2];
            const T rate=gap[i]+gap[i+2]-dot(shear,sum);
            auto& h=i==0 ? s.hg.z : s.bend.z;
            h+=rate*d;
            extra[i]=extra[i+2]=h*gs/T(12);
            Q=Q-sum*extra[i];
        }
    } else {
        s.hg.z+=(gap[0]+gap[1]+gap[2])*d;
        extra[0]=extra[1]=extra[2]=s.hg.z*gs/T(12);
    }

    const T spin=(ux.y-uy.x)*T(.5), kd=T(.01)*m.shear()*e.h*area/T(N);
    T drill=0;
    for (int i=0; i<N; ++i) {
        s.drill[i]+=(w[i].z-spin)*d;
        drill+=s.drill[i]*kd;
    }
    Vec<T> f[4]{}, torque[4]{};
    for (int i=0; i<N; ++i) {
        const int j=(i+1)%N;
        const T r=dot(Q,op[i])+extra[i];
        f[i].z-=r;
        f[j].z+=r;
        const Vec<T> t=Vec<T>{-edge[i].y,edge[i].x,0}*(T(.5)*r);
        torque[i]=torque[i]+t;
        torque[j]=torque[j]+t;
    }
    for (int i=0; i<N; ++i) {
        const auto b=g.grad[i];
        f[i].x=NF.x*b.x+(NF.z+T(.5)*drill)*b.y+gamma[i]*s.hg.x;
        f[i].y=NF.y*b.y+(NF.z-T(.5)*drill)*b.x+gamma[i]*s.hg.y;
        torque[i].x+=-M.y*b.y-M.z*b.x+gamma[i]*s.bend.x+g.pos[i].z*f[i].y;
        torque[i].y+= M.x*b.x+M.z*b.y+gamma[i]*s.bend.y-g.pos[i].z*f[i].x;
        torque[i].z=s.drill[i]*kd;
        out.force[i]=g.frame.global(f[i]);
        out.moment[i]=g.frame.global(torque[i]);
    }
    return cfl;
}

} // namespace shell_detail

template<class T>
FHY_HD inline double advance_shell(const ShellElement<T>& e, const Vec<T>* x,
                                   const Vec<T>* v, const Vec<T>* omega, double dt,
                                   ShellState<T>& s, unsigned char& alive, ShellForces<T>& out,
                                   const TimePoint* points=nullptr, double* hg_work=nullptr, jc_detail::Section<T> jc={}) {
    out={};
    if (!alive) return DBL_MAX;
    return e.count==4
        ? shell_detail::advance_shell_n<4>(e,x,v,omega,dt,s,alive,out,points,hg_work,jc)
        : shell_detail::advance_shell_n<3>(e,x,v,omega,dt,s,alive,out,points,hg_work,jc);
}

} // namespace fhy
