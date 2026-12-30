#pragma once

#include "j2.hpp"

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
FHY_HD inline void face(const Vec<T>* x, Vec<T>* b, int a, int j, int k,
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
    face(x, g.grad, 0,3,2,1, a2);
    face(x, g.grad, 4,5,6,7, a2);
    face(x, g.grad, 0,1,5,4, a2);
    face(x, g.grad, 3,7,6,2, a2);
    face(x, g.grad, 0,4,7,3, a2);
    face(x, g.grad, 1,2,6,5, a2);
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
};

template<class T>
FHY_HD inline T mode_sign(int mode, int corner) {
    // Bit i encodes the positive entries of Gamma[mode].
    const int mask = mode == 0 ? 0xc3 : mode == 1 ? 0x69 : mode == 2 ? 0x55 : 0x5a;
    return ((mask >> corner) & 1) ? T(1) : T(-1);
}

// x is always relative to corner zero. The output is the resisting force
// on the left of M*a + f = f_external. Both paths use the same local law.
template<bool Plastic, class T>
FHY_HD inline void advance_element(const Vec<T>* x, const Vec<T>* v,
                                    const Geometry<T>& g, const Material<T>& m,
                                    double dt, State<T>& s, Vec<T>* force) {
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

    const T tr = lx.x + ly.y + lz.z;
    const T xy = lx.y + ly.x, yz = ly.z + lz.y, zx = lz.x + lx.z;
    const T a = (lx.y - ly.x) * T(0.5);
    const T b = (ly.z - lz.y) * T(0.5);
    const T c = (lz.x - lx.z) * T(0.5);
    const T h = T(dt);
    const T p = m.lambda * tr;
    const T G = m.shear;
    const T xx0 = s.stress[0], yy0 = s.stress[1], zz0 = s.stress[2];
    const T xy0 = s.stress[3], yz0 = s.stress[4], zx0 = s.stress[5];

    // W*sigma + sigma*W^T with (Wxy, Wyz, Wzx) = (a, b, c).
    s.stress[0] = xx0 + h*(p + T(2)*(G*lx.x + a*xy0 - c*zx0));
    s.stress[1] = yy0 + h*(p + T(2)*(G*ly.y + b*yz0 - a*xy0));
    s.stress[2] = zz0 + h*(p + T(2)*(G*lz.z + c*zx0 - b*yz0));
    s.stress[3] = xy0 + h*(G*xy + a*(yy0-xx0) - c*yz0 + b*zx0);
    s.stress[4] = yz0 + h*(G*yz + b*(zz0-yy0) - a*zx0 + c*xy0);
    s.stress[5] = zx0 + h*(G*zx + c*(xx0-zz0) - b*xy0 + a*yz0);

    if constexpr (Plastic) {
        const T spin2 = a*a + b*b + c*c;
        const T strain2 = lx.x*lx.x + ly.y*ly.y + lz.z*lz.z + xy*xy + yz*yz + zx*zx;
        constexpr T tol = T(32) * (sizeof(T) == 4 ? T(FLT_EPSILON) : T(DBL_EPSILON));
        if (spin2 > 0 && strain2 <= tol*tol*spin2) {
            s.stress[0] = xx0; s.stress[1] = yy0; s.stress[2] = zz0;
            s.stress[3] = xy0; s.stress[4] = yz0; s.stress[5] = zx0;
            rigid_spin(s.stress,s.back,h,a,b,c,spin2);
        } else {
            radial_return(s.stress,s.back,s.epsp,m,h,a,b,c);
        }
    }
    const T xx1 = s.stress[0], yy1 = s.stress[1], zz1 = s.stress[2];
    const T xy1 = s.stress[3], yz1 = s.stress[4], zx1 = s.stress[5];

    const T q = m.rho * g.length * tr *
        ((tr < 0 ? m.q1 * g.length * tr : T(0)) - m.q2 * m.cp);
    const T power2 = (xx0 + xx1 - T(2)*q)*lx.x + (yy0 + yy1 - T(2)*q)*ly.y
                   + (zz0 + zz1 - T(2)*q)*lz.z + (xy0 + xy1)*xy
                   + (yz0 + yz1)*yz + (zx0 + zx1)*zx;
    s.ie += 0.5 * double(power2) * double(g.volume) * dt;
    const Vec<T> sx{xx1-q, xy1, zx1}, sy{xy1, yy1-q, yz1}, sz{zx1, yz1, zz1-q};
    for (int i = 0; i < 8; ++i) {
        const Vec<T> bi = g.grad[i] * g.volume;
        force[i] = {dot(sx, bi), dot(sy, bi), dot(sz, bi)};
    }

    // Gamma/8 is dual to the unscaled velocity mode. A cube of edge h
    // has modal stiffness 6*QM*(lambda+2G)*h, nodal stiffness k/8.
    const T k = T(4) * m.qm * (m.lambda + T(2)*G) * g.volume * grad2;
    for (int mode = 0; mode < 4; ++mode) {
        Vec<T> projection{};
        for (int i = 0; i < 8; ++i)
            projection = projection + x[i] * mode_sign<T>(mode, i);
        T gamma[8];
        Vec<T> rate{};
        for (int i = 0; i < 8; ++i) {
            gamma[i] = (mode_sign<T>(mode, i) - dot(projection, g.grad[i])) * T(0.125);
            rate = rate + (v[i] - v[0]) * gamma[i];
        }
        const Vec<T> old = s.Q[mode];
        const Vec<T> updated = old + rate * (k*h);
        s.Q[mode] = updated;
        s.hg += 0.5 * double(dot(old + updated, rate)) * dt;
        for (int i = 0; i < 8; ++i) force[i] = force[i] + updated * gamma[i];
    }
}

// Direct single-element API. Solvers dispatch once, outside the hot loop.
template<class T>
FHY_HD inline void advance_element(const Vec<T>* x, const Vec<T>* v,
                                    const Geometry<T>& g, const Material<T>& m,
                                    double dt, State<T>& s, Vec<T>* force) {
    if (m.model == MaterialModel::J2Plastic) advance_element<true>(x,v,g,m,dt,s,force);
    else advance_element<false>(x,v,g,m,dt,s,force);
}

} // namespace fhy
