#pragma once

#include "material_dispatch.hpp"
#include <cstdint>
#include <cmath>

namespace fhy {

template<class T>
struct Geometry {
    Vec<T> grad[8];
    T volume, length;
};

// Integrate N_i n dA on an outward-oriented bilinear face. For the unit
// square map a + p*u + q*v + w*u*v the oriented area density is affine:
// p x q + (p x w)*u + (w x q)*v. The four weights have integral 1/4
// and first moments about the center of +/-1/24, even on warped faces.
template<class T>
FHY_HD inline void quad_face(const Vec<T>* x, Vec<T>* b, int a, int j, int k,
                             int m, T& max_area2) {
    const Vec<T> p = x[j] - x[a];
    const Vec<T> q = x[m] - x[a];
    const Vec<T> w = (x[k] - x[m]) - p;
    const Vec<T> area = cross(x[k] - x[a], x[m] - x[j]) * T(0.5);
    const T area2 = dot(area, area);
    max_area2 = area2 > max_area2 ? area2 : max_area2;
    const Vec<T> mean = area * T(0.25);
    const Vec<T> du = cross(p, w) * (T(1)/T(24));
    const Vec<T> dv = cross(w, q) * (T(1)/T(24));
    b[a] = b[a] + (mean - du - dv);
    b[j] = b[j] + (mean + du - dv);
    b[k] = b[k] + (mean + du + dv);
    b[m] = b[m] + (mean - du + dv);
}

template<class T>
FHY_HD inline Geometry<T> geometry(const Vec<T>* x) {
    Geometry<T> g{};
    T a2 = 0;
    quad_face(x, g.grad, 0,3,2,1, a2);
    quad_face(x, g.grad, 4,5,6,7, a2);
    quad_face(x, g.grad, 0,1,5,4, a2);
    quad_face(x, g.grad, 3,7,6,2, a2);
    quad_face(x, g.grad, 0,4,7,3, a2);
    quad_face(x, g.grad, 1,2,6,5, a2);
    T trace = 0;
    for (int i = 0; i < 8; ++i) trace += dot(x[i], g.grad[i]);
    g.volume = trace / T(3);
    if (g.volume > 0 && a2 > 0) {
        const T inv = T(1) / g.volume;
        for (int i = 0; i < 8; ++i) g.grad[i] = g.grad[i] * inv;
        g.length = g.volume / root(a2);
    }
    return g;
}

template<class T>
struct State {
    T stress[6]; // xx, yy, zz, xy, yz, zx. No viscosity in the stored stress.
    Vec<T> Q[4];
    double ie, hg;
    T epsp, back[6];
    KCState<T> kc;
    CSCMState<T> cscm;
    double failed; // latched per integration point until the element is removed
};

template<class T>
FHY_HD inline T mode_sign(int mode, int corner) {
    // Bit i encodes the positive entries of Gamma[mode].
    const int mask = mode == 0 ? 0xc3 : mode == 1 ? 0x69 : mode == 2 ? 0x55 : 0x5a;
    return ((mask >> corner) & 1) ? T(1) : T(-1);
}

template<class T>
FHY_HD inline double advance_kc(State<T>& s, const KCParams& k, T volume, double dt,
                                Vec<T> x, Vec<T> y, Vec<T> z, double dif=1.,
                                CoupledSolid* thermal=nullptr,double weight=0.) {
    auto& h = s.kc;
    if (h.V0 == 0) h.V0 = volume; // Direct point tests may start at reference.
    // The EOS uses total log volume. Remove the integrated free expansion
    // since the reference state, keeping the physical V0 for crack length.
    const double ev = log(double(volume)/h.V0*(thermal ? thermal->volume_factor : 1.));
    auto trial = kc_detail::eos(k,ev-h.ev_p,h.ev_min);
    if (thermal) {
        trial.Ku*=thermal->modulus;
        trial.p*=thermal->modulus;
        dif*=thermal->yield;
    }
    const double speed = k.speed(trial.Ku);
    if (dt == 0) return speed; // Reassemble a dynain state without integrating it.
    h.V_prev = volume;
    const double a = .5*(double(x.y)-y.x), b = .5*(double(y.z)-z.y), c = .5*(double(z.x)-x.z);
    const double xy = double(x.y)+y.x, yz = double(y.z)+z.y, zx = double(z.x)+x.z;
    const double spin2 = a*a+b*b+c*c;
    double dev[6]{};
    for (int i = 0; i < 6; ++i) dev[i] = s.stress[i];
    if (spin2 > 0) {
        rigid_spin<double>(dev,nullptr,dt,a,b,c,spin2);
        constexpr double tol = 32*(sizeof(T) == 4 ? FLT_EPSILON : DBL_EPSILON);
        const double strain2 = double(x.x)*x.x+double(y.y)*y.y+double(z.z)*z.z+xy*xy+yz*yz+zx*zx;
        if (strain2 <= tol*tol*spin2) {
            for (int i = 0; i < 6; ++i) s.stress[i] = T(dev[i]);
            return speed;
        }
    }
    const double mean = (dev[0]+dev[1]+dev[2])/3;
    const double tr3 = (double(x.x)+y.y+z.z)/3;
    const double gh = k.shear(trial.Ku)*dt;
    dev[0] = dev[0]-mean + 2*gh*(x.x-tr3);
    dev[1] = dev[1]-mean + 2*gh*(y.y-tr3);
    dev[2] = dev[2]-mean + 2*gh*(z.z-tr3);
    dev[3] += gh*xy;
    dev[4] += gh*yz;
    dev[5] += gh*zx;
    kc_detail::correct(k,h,dev,ev,trial,s.stress,dif,thermal ? &thermal->work : nullptr,weight);
    return speed;
}

// Apply modulus and strength reductions separately. Rescale stress-valued
// parameters and inverse-stress slopes together so the pressure-sensitive
// failure surface retains its shape in normalized stress coordinates.
FHY_HD inline CSCMParams thermal_cscm(CSCMParams p,const CoupledSolid& t) {
    const double y=t.yield;
    p.K*=t.modulus; p.G*=t.modulus;
    p.alpha*=y; p.lambda*=y; p.X0*=y;
    p.beta/=y; p.theta1/=y; p.theta2/=y; p.beta1/=y; p.beta2/=y;
    p.overc*=y; p.overt*=y;
    p.D1/=y; p.D2/=y*y;
    return p;
}

// Point constitutive update shared by the reduced and mixed formulations.
// volume drives the EOS and characteristic damage length; weight is det(J)
// times the quadrature weight used for the work integral.
template<bool Plastic, bool Concrete, bool ExactSpin, class T, bool Extended=true>
FHY_HD inline double advance_point(Vec<T> lx, Vec<T> ly, Vec<T> lz,
                                    T volume, T length, T weight, const Material<T>& m,
                                    double dt, State<T>& s, T& q, SolidHistory<T> ext={}) {
    auto* thermal=Extended ? ext.thermal : nullptr;
    const T physical_trace=lx.x+ly.y+lz.z;
    if (thermal && dt>0) {
        lx.x-=T(thermal->strain[0]/dt);
        ly.y-=T(thermal->strain[1]/dt);
        lz.z-=T(thermal->strain[2]/dt);
    }
    const T tr = lx.x + ly.y + lz.z;
    const T xy = lx.y + ly.x, yz = ly.z + lz.y, zx = lz.x + lx.z;
    const T xx0 = s.stress[0], yy0 = s.stress[1], zz0 = s.stress[2];
    const T xy0 = s.stress[3], yz0 = s.stress[4], zx0 = s.stress[5];

    double speed = m.cp;
    if constexpr (Concrete) {
        if (m.cscm) {
            if (thermal)
                advance_cscm(thermal_cscm(*m.cscm,*thermal),s.cscm,s.stress,s.epsp,volume,dt,lx,ly,lz,
                             &thermal->work,weight);
            else advance_cscm(*m.cscm,s.cscm,s.stress,s.epsp,volume,dt,lx,ly,lz);
        }
        else {
            const double dif=m.dynamic.rate_sensitive()
                ? m.dynamic.dif(m.points,effective_rate(lx,ly,lz),tr>0) : 1.;
            speed = advance_kc(s,*m.kc,volume,dt,lx,ly,lz,dif,thermal,weight);
        }
    } else if (m.model<MaterialModel::JohnsonCook) {
        const T h = T(dt), G = m.shear;
        const T a = (lx.y - ly.x) * T(0.5);
        const T b = (ly.z - lz.y) * T(0.5);
        const T c = (lz.x - lx.z) * T(0.5);
        const T p = m.lambda * tr;
        // W*sigma + sigma*W^T with (Wxy, Wyz, Wzx) = (a, b, c).
        s.stress[0] = xx0 + h*(p + T(2)*(G*lx.x + a*xy0 - c*zx0));
        s.stress[1] = yy0 + h*(p + T(2)*(G*ly.y + b*yz0 - a*xy0));
        s.stress[2] = zz0 + h*(p + T(2)*(G*lz.z + c*zx0 - b*yz0));
        s.stress[3] = xy0 + h*(G*xy + a*(yy0-xx0) - c*yz0 + b*zx0);
        s.stress[4] = yz0 + h*(G*yz + b*(zz0-yy0) - a*zx0 + c*xy0);
        s.stress[5] = zx0 + h*(G*zx + c*(xx0-zz0) - b*xy0 + a*yz0);

        if constexpr (Plastic || ExactSpin) {
            const T spin2 = a*a + b*b + c*c;
            const T strain2 = lx.x*lx.x + ly.y*ly.y + lz.z*lz.z + xy*xy + yz*yz + zx*zx;
            constexpr T tol = T(32) * (sizeof(T) == 4 ? T(FLT_EPSILON) : T(DBL_EPSILON));
            if (spin2 > 0 && strain2 <= tol*tol*spin2) {
                s.stress[0] = xx0; s.stress[1] = yy0; s.stress[2] = zz0;
                s.stress[3] = xy0; s.stress[4] = yz0; s.stress[5] = zx0;
                rigid_spin(s.stress,s.back,h,a,b,c,spin2);
            } else if constexpr (Plastic) {
                radial_return(s.stress,s.back,s.epsp,m,h,a,b,c,
                              m.dynamic.rate_sensitive() ? effective_rate(lx,ly,lz) : 0.,
                              thermal ? thermal->yield : 1.,thermal ? &thermal->work : nullptr,weight);
            }
        }
    }
    if constexpr (Extended) {
        if (ext.law) {
            const T old[]={xx0,yy0,zz0,xy0,yz0,zx0};
            speed=dispatch_detail::advance(m,s,ext,old,lx,ly,lz,dt,weight);
        }
    }
    const T xx1 = s.stress[0], yy1 = s.stress[1], zz1 = s.stress[2];
    const T xy1 = s.stress[3], yz1 = s.stress[4], zx1 = s.stress[5];

    // Artificial bulk viscosity responds to actual volume change only.
    // Heating a fixed body creates stress but no shock dissipation.
    q = m.rho * length * physical_trace *
        ((physical_trace < 0 ? m.q1 * length * physical_trace : T(0)) - m.q2 * T(speed));
    if constexpr (Concrete) {
        if (dt == 0) q = s.kc.visc_p;
        else s.kc.visc_p = q;
    }
    const T power2 = (xx0 + xx1 - T(2)*q)*lx.x + (yy0 + yy1 - T(2)*q)*ly.y
                   + (zz0 + zz1 - T(2)*q)*lz.z + (xy0 + xy1)*xy
                   + (yz0 + yz1)*yz + (zx0 + zx1)*zx;
    // Exact reference work already includes the MAT_057 hysteresis loop.
    if (rubber_model(m.model) || dispatch_detail::potential_foam(m,ext.law))
        s.ie-=double(q)*physical_trace*weight*dt;
    else {
        s.ie += 0.5 * double(power2) * double(weight) * dt;
        if (thermal) s.ie-=double(q)*(physical_trace-tr)*weight*dt;
    }
    return speed;
}

// Add beta C_el : sym(grad v) only to the force quadrature. Neither
// the constitutive update nor the history/energy record sees this stress.
template<class T>
FHY_HD inline void viscous_stress(T* s,const Material<T>& m,double beta,
                                   Vec<T> x,Vec<T> y,Vec<T> z) {
    const T g=T(beta*m.shear),p=T(beta*m.lambda)*(x.x+y.y+z.z);
    s[0]+=p+T(2)*g*x.x; s[1]+=p+T(2)*g*y.y; s[2]+=p+T(2)*g*z.z;
    s[3]+=g*(x.y+y.x); s[4]+=g*(y.z+z.y); s[5]+=g*(x.z+z.x);
}

// x is always relative to corner zero. The output is the resisting force
// on the left of M*a + f = f_external. Both paths use the same local law.
template<bool Plastic, bool Concrete = false, class T, bool Extended=true>
FHY_HD inline double advance_element(const Vec<T>* x, const Vec<T>* v,
                                    const Geometry<T>& g, const Material<T>& m,
                                    double dt, State<T>& s, Vec<T>* force, SolidHistory<T> ext={},double viscosity=0) {
    Vec<T> lx{}, ly{}, lz{};
    T grad2 = 0;
    for (int i = 0; i < 8; ++i) {
        const Vec<T> dv = v[i] - v[0];
        const Vec<T> b = g.grad[i];
        lx = lx + b * dv.x;
        ly = ly + b * dv.y;
        lz = lz + b * dv.z;
        grad2 += dot(b, b);
    }

    // Keep the irreversible damage envelope for the numerical modes.
    // Closing a crack may recover physical compressive strength, but must
    // not reload a previously released hourglass spring.
    T previous=T(1);
    if constexpr (Concrete) {
        if (m.cscm) previous-=T(fmax(s.cscm.dt,s.cscm.dc));
    }
    T q;
    const double speed = advance_point<Plastic,Concrete,false,T,Extended>(
        lx,ly,lz,g.volume,g.length,g.volume,m,dt,s,q,ext);
    const T xx1 = s.stress[0], yy1 = s.stress[1], zz1 = s.stress[2];
    const T xy1 = s.stress[3], yz1 = s.stress[4], zx1 = s.stress[5];
    T a[6]={xx1-q,yy1-q,zz1-q,xy1,yz1,zx1};
    if (viscosity) viscous_stress(a,m,viscosity,lx,ly,lz);
    const Vec<T> sx{a[0],a[3],a[5]},sy{a[3],a[1],a[4]},sz{a[5],a[4],a[2]};
    for (int i = 0; i < 8; ++i) {
        const Vec<T> bi = g.grad[i] * g.volume;
        force[i] = {dot(sx, bi), dot(sy, bi), dot(sz, bi)};
    }

    // Gamma/8 is dual to the unscaled velocity mode. A cube of edge h
    // has modal stiffness 6*QM*(lambda+2G)*h, nodal stiffness k/8.
    const T G = m.shear, h = T(dt);
    T k = T(4) * m.qm * (m.lambda + T(2)*G) * g.volume * grad2;
    T retained=T(1);
    if constexpr (Concrete) {
        if (m.cscm && dt>0) {
            const T remaining=T(1)-T(fmax(s.cscm.dt,s.cscm.dc));
            // Q stores the actual modal force, also in dynain/restarts.
            // Degrade both stored force and tangent, exactly once.
            if (remaining<previous) retained=remaining/previous;
            k*=remaining;
        }
    } else {
        retained=previous;
    }
    for (int mode = 0; mode < 4; ++mode) {
        Vec<T> projection{};
        for (int i = 0; i < 8; ++i)
            projection = projection + x[i] * mode_sign<T>(mode, i);
        T gamma[8]{};
        Vec<T> rate{};
        for (int i = 0; i < 8; ++i) {
            gamma[i] = (mode_sign<T>(mode, i) - dot(projection, g.grad[i])) * T(0.125);
            rate = rate + (v[i] - v[0]) * gamma[i];
        }
        const Vec<T> old = s.Q[mode];
        const Vec<T> updated = old * retained + rate * (k*h);
        s.Q[mode] = updated;
        s.hg += 0.5 * double(dot(old + updated, rate)) * dt;
        for (int i = 0; i < 8; ++i) force[i] = force[i] + updated * gamma[i];
    }
    return speed;
}

// Direct single-element API. Solvers dispatch once, outside the hot loop.
template<class T>
FHY_HD inline void advance_element(const Vec<T>* x, const Vec<T>* v,
                                    const Geometry<T>& g, const Material<T>& m,
                                    double dt, State<T>& s, Vec<T>* force) {
    if (m.model == MaterialModel::J2Plastic) advance_element<true>(x,v,g,m,dt,s,force);
    else if (m.kc || m.cscm) advance_element<false,true>(x,v,g,m,dt,s,force);
    else advance_element<false>(x,v,g,m,dt,s,force);
}

} // namespace fhy
