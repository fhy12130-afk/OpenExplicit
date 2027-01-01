#pragma once

#include "erosion.hpp"
#include <cmath>
#include <cstdint>

namespace fhy {

// Single-point elements keep their entire history in the cell state.
FHY_HD inline int solid_extra_ips(SolidForm form) {
    return form==SolidForm::Hex8_8Pt ? 8 : form==SolidForm::Wedge6_2Pt ? 2 : 0;
}

namespace solid_detail {

template<class T>
FHY_HD inline Geometry<T> tet(const Vec<T>* x) {
    const auto a = x[1]-x[0], b = x[2]-x[0], c = x[3]-x[0];
    const auto bc = cross(b,c);
    const T det = dot(a,bc);
    Geometry<T> g{};
    g.volume = det/T(6);
    if (!(det>0)) return g;
    const T inv = T(1)/det;
    g.grad[1] = bc*inv;
    g.grad[2] = cross(c,a)*inv;
    g.grad[3] = cross(a,b)*inv;
    g.grad[0] = (g.grad[1]+g.grad[2]+g.grad[3])*T(-1);
    // |grad N_i| = A_i/(3 V), so the shortest altitude controls CFL.
    T largest = 0;
    for (int i=0; i<4; ++i) {
        const T norm2 = dot(g.grad[i],g.grad[i]);
        if (norm2>largest) largest = norm2;
    }
    g.length = T(1)/root(largest);
    return g;
}

// Convert parent derivatives in place to spatial gradients using J^{-T}.
// For a Gauss point g.volume is the weighted Jacobian, not the cell volume.
template<int N, class T>
FHY_HD inline void transform(const Vec<T>* x, Geometry<T>& g, T weight) {
    Vec<T> a{}, b{}, c{};
    for (int i=1; i<N; ++i) {
        const auto p = x[i]-x[0];
        a = a+p*g.grad[i].x;
        b = b+p*g.grad[i].y;
        c = c+p*g.grad[i].z;
    }
    const auto bc = cross(b,c);
    const T det = dot(a,bc);
    g.volume = weight*det;
    if (!(det>0)) return;
    const T inv = T(1)/det;
    const auto r = bc*inv, s = cross(c,a)*inv, t = cross(a,b)*inv;
    for (int i=0; i<N; ++i) {
        const auto d = g.grad[i];
        g.grad[i] = r*d.x+s*d.y+t*d.z;
    }
}

template<class T>
FHY_HD inline Geometry<T> hex_point(const Vec<T>* x, int p) {
    Geometry<T> g{};
    const T gauss = p<0 ? T(0) : T(0.57735026918962576451);
    const T r = (p&1) ? gauss : -gauss, s = (p&2) ? gauss : -gauss;
    const T t = (p&4) ? gauss : -gauss;
    for (int i=0; i<8; ++i) {
        const T u = ((0x66>>i)&1) ? T(1) : T(-1);
        const T v = ((0xcc>>i)&1) ? T(1) : T(-1);
        const T w = i>=4 ? T(1) : T(-1);
        const T a = T(1)+r*u, b = T(1)+s*v, c = T(1)+t*w;
        g.grad[i] = Vec<T>{u*b*c,v*a*c,w*a*b}*T(.125);
    }
    transform<8>(x,g,T(1));
    return g;
}

template<class T>
FHY_HD inline Geometry<T> wedge_point(const Vec<T>* x, int p) {
    Geometry<T> g{};
    const T gauss = T(0.57735026918962576451);
    const T z = p ? gauss : -gauss;
    for (int i=0; i<6; i+=3) {
        const T sign = i ? T(1) : T(-1);
        const T w = (T(1)+sign*z)*T(.5);
        g.grad[i] = {-w,-w,sign/T(6)};
        g.grad[i+1] = {w,0,sign/T(6)};
        g.grad[i+2] = {0,w,sign/T(6)};
    }
    transform<6>(x,g,T(.5));
    return g;
}

template<class T>
FHY_HD inline Geometry<T> wedge(const Vec<T>* x) {
    auto g = wedge_point(x,0);
    const auto h = wedge_point(x,1);
    if (!(g.volume>0 && h.volume>0)) return {};
    const T volume = g.volume+h.volume;
    const T inv = T(1)/volume;
    for (int i=0; i<6; ++i)
        g.grad[i] = (g.grad[i]*g.volume+h.grad[i]*h.volume)*inv;
    g.volume = volume;
    T largest = 0;
    for (int i=0; i<5; ++i) {
        const int a = i<3 ? i : (i-3)*3;
        const int b = (a+1)%3;
        const auto twice_area = i<3 ? cross(x[b+3]-x[a],x[a+3]-x[b])
                                    : cross(x[a+1]-x[a],x[a+2]-x[a]);
        const T norm2 = dot(twice_area,twice_area);
        if (norm2>largest) largest = norm2;
    }
    if (largest>0) g.length = T(2)*volume/root(largest);
    return g;
}

template<class T>
FHY_HD inline kc_detail::CenterJacobian center(SolidForm form, const Vec<T>* x) {
    // The same omitted scale factors cancel in J J_ref^{-1}.
    Vec<double> y[6]{};
    const int n = form==SolidForm::Wedge6_2Pt ? 6 : 4;
    for (int i=0; i<n; ++i) y[i] = {double(x[i].x),double(x[i].y),double(x[i].z)};
    if (n==4) return {y[1]-y[0],y[2]-y[0],y[3]-y[0]};
    return {(y[1]-y[0])+(y[4]-y[3]),(y[2]-y[0])+(y[5]-y[3]),
            (y[3]-y[0])+(y[4]-y[1])+(y[5]-y[2])};
}

template<class T>
FHY_HD inline T trace(int n, const Vec<T>* v, const Geometry<T>& g) {
    T tr = 0;
    for (int i=1; i<n; ++i) tr += dot(v[i]-v[0],g.grad[i]);
    return tr;
}

// A B-bar update. Use the projected trace only in the spherical strain.
// For selective quadrature the matching hydrostatic force uses the same
// common gradients. The deviatoric contribution uses the point gradients.
template<class T,bool Extended=true>
FHY_HD inline double integrate(int n, const Vec<T>* v, const Geometry<T>& point,
                                const Geometry<T>& bulk, T trace_value, T volume, T length,
                                const Material<T>& m, double dt, State<T>& s, Vec<T>* f, SolidHistory<T> ext,double viscosity=0) {
    Vec<T> lx{}, ly{}, lz{};
    for (int i=1; i<n; ++i) {
        const auto dv = v[i]-v[0], b = point.grad[i];
        lx = lx+b*dv.x;
        ly = ly+b*dv.y;
        lz = lz+b*dv.z;
    }
    const T delta = finite_solid(m.model) ? T(0) : (trace_value-(lx.x+ly.y+lz.z))/T(3);
    lx.x += delta;
    ly.y += delta;
    lz.z += delta;
    T q;
    const double speed = (m.kc || m.cscm)
        ? advance_point<false,true,true,T,Extended>(lx,ly,lz,volume,length,point.volume,m,dt,s,q,ext)
        : m.model==MaterialModel::J2Plastic
          ? advance_point<true,false,true,T,Extended>(lx,ly,lz,volume,length,point.volume,m,dt,s,q,ext)
          : advance_point<false,false,true,T,Extended>(lx,ly,lz,volume,length,point.volume,m,dt,s,q,ext);
    const T* a = s.stress;
    T total[6]{};
    if (viscosity) {
        for (int i=0;i<6;++i) total[i]=a[i];
        viscous_stress(total,m,viscosity,lx,ly,lz);
        a=total;
    }
    const T mean = (a[0]+a[1]+a[2])/T(3);
    const Vec<T> xx{a[0]-mean,a[3],a[5]}, yy{a[3],a[1]-mean,a[4]}, zz{a[5],a[4],a[2]-mean};
    for (int i=0; i<n; ++i) {
        const auto b = point.grad[i];
        const Vec<T> dev{dot(xx,b),dot(yy,b),dot(zz,b)};
        f[i] = f[i]+(dev+(finite_solid(m.model) ? b : bulk.grad[i])*(mean-q))*point.volume;
    }
    return speed;
}

template<class T>
FHY_HD inline void accumulate(State<T>& cell, const State<T>& ip, T fraction) {
    for (int i=0; i<6; ++i) {
        cell.stress[i] += fraction*ip.stress[i];
        cell.back[i] += fraction*ip.back[i];
    }
    cell.epsp += fraction*ip.epsp;
    if (ip.cscm.V0>0) accumulate_cscm(cell.cscm,ip.cscm,fraction);
    cell.ie += ip.ie; // already integrated over the weighted Jacobian
    cell.kc.lam += fraction*ip.kc.lam;
    cell.kc.ev_min += fraction*ip.kc.ev_min;
    cell.kc.ev_p += fraction*ip.kc.ev_p;
    cell.kc.visc_p += fraction*ip.kc.visc_p;
    cell.kc.V_prev += fraction*ip.kc.V_prev;
    cell.kc.eta_slope += fraction*ip.kc.eta_slope;
}

} // namespace solid_detail

template<class T>
FHY_HD inline Geometry<T> solid_geometry(SolidForm form, const Vec<T>* x) {
    if (solid_corners(form)==4) return solid_detail::tet(x);
    if (form==SolidForm::Wedge6_2Pt) return solid_detail::wedge(x);
    return geometry(x);
}

template<class T>
FHY_HD inline bool solid_erodes(SolidForm form, const Vec<T>* x, const Vec<T>* ref,
                                double volume, double V0, double voleps, double mxeps) {
    if (solid_corners(form)==8) return kc_detail::erodes(x,ref,volume,V0,voleps,mxeps);
    return kc_detail::erodes_impl(solid_detail::center(form,x),solid_detail::center(form,ref),
                                  volume,V0,voleps,mxeps);
}

// Form I+grad_X(u) from the actual reference interpolation at this
// quadrature point, independent of step size or the projected B-bar rate.
template<class T>
FHY_HD inline void deformation_gradient(double* f,int n,const Vec<T>* x,
                                         const Vec<T>* ref,const Geometry<T>& original) {
    f[0]=f[4]=f[8]=1.;
    for (int a=1;a<n;++a) {
        const auto du=(x[a]-x[0])-(ref[a]-ref[0]);
        const auto b=original.grad[a];
        const double grad[]={double(b.x),double(b.y),double(b.z)};
        for (int k=0;k<3;++k) {
            f[k]+=du.x*grad[k];
            f[k+3]+=du.y*grad[k];
            f[k+6]+=du.z*grad[k];
        }
    }
}

namespace solid_detail {
template<bool Active> struct DefGradBuf {
    double data[9]{};
    FHY_HD double* ptr() { return data; }
};
template<> struct DefGradBuf<false> {
    FHY_HD double* ptr() { return nullptr; }
};
} // namespace solid_detail

template<class T,bool Extended=true>
FHY_HD inline double advance_solid(SolidForm form, const Vec<T>* x, const Vec<T>* v,
                                   const Geometry<T>& g, const Material<T>& m, double dt,
                                   State<T>& s, Vec<T>* force, State<T>* ips,
                                   double nodal_rate=0., double nodal_ev=0.,
                                   const Vec<T>* ref=nullptr, double time=0., SolidHistory<T> ext={},double viscosity=0) {
    bool total=false;
    solid_detail::DefGradBuf<Extended> f;
    if constexpr (Extended) {
        if (ext.law && !(ext.volume_ratio>0))
            ext.volume_ratio=form==SolidForm::Tet4_NodalPressure ? exp(nodal_ev) : double(g.volume)/s.kc.V0;
        total=ext.law && finite_solid(m.model) && ref && !ext.law->updated_reference && dt>0.;
        if (total && !solid_extra_ips(form)) {
            deformation_gradient(f.ptr(),solid_corners(form),x,ref,solid_geometry(form,ref));
            ext.deformation=f.ptr();
        }
    } else {
        ext.deformation=f.ptr();
    }
    if (form==SolidForm::Hex8_1Pt) {
        return (m.kc || m.cscm)
            ? advance_element<false,true,T,Extended>(x,v,g,m,dt,s,force,ext,viscosity)
            : m.model==MaterialModel::J2Plastic
              ? advance_element<true,false,T,Extended>(x,v,g,m,dt,s,force,ext,viscosity)
              : advance_element<false,false,T,Extended>(x,v,g,m,dt,s,force,ext,viscosity);
    }
    const int n = solid_corners(form);
    for (int i=0; i<n; ++i) force[i] = {};
    if (n==4) {
        const bool smooth = form==SolidForm::Tet4_NodalPressure;
        const T tr = smooth ? T(nodal_rate) : solid_detail::trace(n,v,g);
        // K&C uses total log volume strain for the EOS. Keep V0 physical
        // for the damage length, and the work weight equal to the true V.
        if (smooth && m.kc && s.kc.V0==0) s.kc.V0 = g.volume;
        const T volume = smooth && m.kc ? T(double(s.kc.V0)*exp(nodal_ev)) : g.volume;
        return solid_detail::integrate<T,Extended>(n,v,g,g,tr,volume,g.length,m,dt,s,force,ext,viscosity);
    }
    const auto bulk = n==8 ? solid_detail::hex_point(x,-1) : g;
    if (!(bulk.volume>0)) return 0;
    const T tr = solid_detail::trace(n,v,bulk);
    double speed = 0;
    s = {};
    int failed=0;
    const int count=solid_extra_ips(form);
    for (int p=0; p<count; ++p) {
        if (ips[p].failed) {
            ++failed;
            s.ie+=ips[p].ie;
            continue;
        }
        const auto point = n==8 ? solid_detail::hex_point(x,p) : solid_detail::wedge_point(x,p);
        if (!(point.volume>0)) return 0;
        Vec<T> local[8]{};
        const bool check=ref && m.check_failure();
        auto history=ext.ip(p);
        double fp[9]{};
        if (total) {
            const auto g0=n==8 ? solid_detail::hex_point(ref,p) : solid_detail::wedge_point(ref,p);
            if (!(g0.volume>0)) return 0.;
            deformation_gradient(fp,n,x,ref,g0);
            history.deformation=fp;
        }
        const double cp=solid_detail::integrate<T,Extended>(n,v,point,bulk,tr,g.volume,g.length,m,dt,ips[p],
                                                 check ? local : force,history,viscosity);
        if (!(cp>0)) return 0;
        if (check) {
            const auto g0=n==8 ? solid_detail::hex_point(ref,p) : solid_detail::wedge_point(ref,p);
            if (erosion_detail::fails(m,ips[p],time,x,g0,n)) {
                erosion_detail::remove(ips[p]);
                ++failed;
            } else {
                for (int a=0; a<n; ++a) force[a]=force[a]+local[a];
            }
        }
        if (cp>speed) speed = cp;
        solid_detail::accumulate(s,ips[p],point.volume/g.volume);
    }
    s.kc.V0 = ips[0].kc.V0;
    if (failed>=m.erosion.required(count)) erosion_detail::remove(s);
    return speed;
}

} // namespace fhy
