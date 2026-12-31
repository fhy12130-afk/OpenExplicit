#pragma once

#include "tensor.hpp"
#include <cstdint>
#include <limits>

namespace fhy {
namespace contact3d {

template<class T>
struct Projection {
    Vec<T> x{}, normal{};
    T w[4]{};
    T xi{}, eta{}, d2{}, tangent2{}, gap{};
    bool valid = false;
};

namespace projection_detail {

template<class T>
FHY_HD T clamp01(T s) {
    return s < 0 ? T(0) : s > 1 ? T(1) : s;
}

template<class T>
FHY_HD T edge(Vec<T> q, Vec<T> e) {
    const T ee=dot(e,e);
    return ee>0 ? clamp01(dot(q,e)/ee) : T(0);
}

// Work relative to the first vertex even for the final gap calculation.
// Subtracting squared normal distance from d2 would lose a small edge miss.
template<class T>
FHY_HD void finish(Projection<T>& out, Vec<T> origin, Vec<T> foot, Vec<T> q, Vec<T> n) {
    const T nn=dot(n,n);
    if (!(nn>0)) return;
    out.x=origin+foot;
    out.normal=n*(T(1)/root(nn));
    const auto r=q-foot;
    out.gap=dot(r,out.normal);
    const auto t=r-out.normal*out.gap;
    out.d2=dot(r,r);
    out.tangent2=dot(t,t);
    out.valid=true;
}

template<class T>
FHY_HD Projection<T> triangle(Vec<T> x0, Vec<T> x1, Vec<T> x2, Vec<T> p) {
    Projection<T> out{};
    const auto a=x1-x0, b=x2-x0, n=cross(a,b), q=p-x0;
    const T nn=dot(n,n);
    if (!(nn>0)) return out;
    T u=dot(cross(q,b),n)/nn, v=dot(cross(a,q),n)/nn;
    if (u<0 || v<0 || u+v>1) {
        // A constrained minimum outside the planar footprint is on an
        // edge. Clamping both barycentric coordinates is wrong on skew faces.
        const T ab=edge(q,a), ac=edge(q,b), bc=edge(q-a,b-a);
        const auto r0=q-a*ab, r1=q-b*ac, r2=(q-a)-(b-a)*bc;
        const T d0=dot(r0,r0), d1=dot(r1,r1), d2=dot(r2,r2);
        if (d0<=d1 && d0<=d2) { u=ab; v=0; }
        else if (d1<=d2) { u=0; v=ac; }
        else { u=1-bc; v=bc; }
    }
    out.w[0]=1-(u+v);
    out.w[1]=out.xi=u;
    out.w[2]=out.eta=v;
    finish(out,x0,a*u+b*v,q,n);
    return out;
}

// A collapsed corner or folded parameterization has no unique smooth
// outward normal. Keep the weights on the selected triangle in Quad4 order.
template<class T>
FHY_HD Projection<T> split(const Vec<T>* x, Vec<T> p) {
    auto a=triangle(x[0],x[1],x[2],p);
    const auto b=triangle(x[0],x[2],x[3],p);
    if (b.valid && (!a.valid || b.d2<a.d2)) {
        a=b;
        a.w[3]=b.w[2];
        a.w[2]=b.w[1];
        a.w[1]=0;
    }
    a.xi=2*(a.w[1]+a.w[2])-1;
    a.eta=2*(a.w[2]+a.w[3])-1;
    return a;
}

template<class T>
struct Patch {
    Vec<T> a,b,g,q;
    T u{},v{},best=std::numeric_limits<T>::max();

    FHY_HD Vec<T> position(T s, T t) const { return a*s+b*t+g*(s*t); }

    FHY_HD void consider(T s, T t) {
        const auto r=q-position(s,t);
        const T d=dot(r,r);
        if (d<best) { best=d; u=s; v=t; }
    }

    // Newton on half the squared distance. The residual term in the
    // mixed derivative matters for warped faces with finite gaps.
    FHY_HD bool stationary(T s, T t) {
        constexpr T tol=8*std::numeric_limits<T>::epsilon();
        for (int k=0; k<12; ++k) {
            const auto r=q-position(s,t), ds=a+g*t, dt=b+g*s;
            const T aa=dot(ds,ds), bb=dot(dt,dt), ab=dot(ds,dt)-dot(g,r);
            const T det=aa*bb-ab*ab;
            if (!(det>0)) return false;
            const T rs=dot(ds,r), rt=dot(dt,r);
            const T du=(bb*rs-ab*rt)/det, dv=(aa*rt-ab*rs)/det;
            s+=du; t+=dv;
            if (!(s>=T(-.5) && t>=T(-.5) && s<=T(1.5) && t<=T(1.5))) return false;
            if (du*du+dv*dv<=tol*tol) {
                if (!(s>=-tol && t>=-tol && s<=1+tol && t<=1+tol)) return false;
                consider(clamp01(s),clamp01(t));
                return true;
            }
        }
        return false;
    }

    FHY_HD void boundary(T radius2=std::numeric_limits<T>::max()) {
        const T ab=edge(q,a), bc=edge(q-a,b+g), dc=edge(q-b,a+g), ad=edge(q,b);
        consider(ab,0); consider(1,bc); consider(dc,1); consider(0,ad);
        if (best>=radius2) {
            stationary(ab,0); stationary(1,bc); stationary(dc,1); stationary(0,ad);
        }
    }
};

} // namespace projection_detail

// Quad4 natural coordinates range from -1 to 1. Tri3 uses barycentric
// coordinates at vertices 1 and 2. Weights always refer to the input order.
template<class T>
FHY_HD Projection<T> project(const Vec<T>* x, int count, Vec<T> p) {
    if (count==3) return projection_detail::triangle(x[0],x[1],x[2],p);
    if (count!=4) return {};
    const auto a=x[1]-x[0], b=x[3]-x[0], g=(x[2]-x[3])-a, q=p-x[0];
    projection_detail::Patch<T> h{a,b,g,q};
    const auto ds=a+g*T(.5), dt=b+g*T(.5), n=cross(ds,dt);
    const T nn=dot(n,n), ss=dot(ds,ds)+dot(dt,dt), gg=dot(g,g);
    if (!(nn>0)) return projection_detail::split(x,p);
    if (gg==0) {
        // Planar parallelogram. This also avoids cancellation in the
        // determinant of the normal equations on thin, skew patches.
        const T u=dot(cross(q,b),n)/nn, v=dot(cross(a,q),n)/nn;
        if (u>=0 && u<=1 && v>=0 && v<=1) { h.u=u; h.v=v; }
        else h.boundary();
    } else {
        // The oriented Jacobian is affine over the square. Bound the
        // change from its center value, checking the corners if needed.
        const T lower=nn/(8*ss);
        const bool warped=gg>lower;
        if (warped && !(dot(cross(a,b),n)>0 && dot(cross(a+g,b),n)>0 &&
                        dot(cross(a,b+g),n)>0 && dot(cross(a+g,b+g),n)>0))
            return projection_detail::split(x,p);
        const bool interior=h.stationary(T(.5),T(.5));
        // On a mildly warped face, the tangent Gram matrix has minimum
        // eigenvalue at least nn/(8*ss). When |r.g| is smaller, a
        // stationary minimum is global by the exact bilinear remainder.
        // Otherwise compare four edge minima and restart Newton from each.
        const T radius2=warped ? T(0) : (lower/gg)*lower;
        if (!interior || h.best>=radius2) h.boundary(radius2);
    }
    Projection<T> out{};
    const T u=h.u, v=h.v;
    out.xi=2*u-1;
    out.eta=2*v-1;
    out.w[0]=(1-u)*(1-v); out.w[1]=u*(1-v);
    out.w[2]=u*v; out.w[3]=(1-u)*v;
    projection_detail::finish(out,x[0],h.position(u,v),q,cross(a+g*v,b+g*u));
    return out;
}

} // namespace contact3d
} // namespace fhy
