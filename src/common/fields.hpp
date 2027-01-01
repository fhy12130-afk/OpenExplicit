#pragma once

#include "mesh.hpp"
#include "erosion.hpp"
#include "structural_atomic.hpp"
#include <cstdint>

namespace fhy {

// Trivially copyable views. Each field/component occupies a contiguous
// plane. Only the eight-corner scratch data of one thread are local.
template<class T>
struct Axes {
    T *x, *y, *z;
    FHY_HD Vec<T> get(int i) const { return {x[i], y[i], z[i]}; }
    FHY_HD void set(int i, Vec<T> a) const { x[i]=a.x; y[i]=a.y; z[i]=a.z; }
};

template<class T>
Axes<T> planes(T* base, int count) {
    return {base, base + count, base + 2ULL*count};
}

template<class T>
struct Fields {
    int nn, ne;
    const int *nodes, *ptr, *idx;
    const unsigned char* bc;
    const T *X0, *Y0, *Z0, *mass, *load_x, *load_y, *load_z;
    Axes<T> u, v, f, corner;
    T *stress, *Q;
    double *ie, *hg;
    T *epsp, *back;
    unsigned char* alive;
    T *kc_lam, *kc_ev_min, *kc_ev_p, *kc_V0, *kc_visc_p, *kc_V_prev, *kc_eta_slope;
    CSCMState<T>* cscm;

    // The first explicit drift already changes the geometry. Initialize
    // the crack-band length and PRED from the undeformed reference cell.
    FHY_HD void initialize_cap(int e, const CSCMParams& p, T volume) const {
        T zero[6]{};
        advance_cscm(p,cscm[e],zero,epsp[e],volume,0.,{},{},{});
    }

    FHY_HD Vec<T> gather(int n) const {
        Vec<T> sum{};
        for (int j = ptr[n]; j < ptr[n+1]; ++j) sum = sum + corner.get(idx[j]);
        return sum;
    }

    FHY_HD Vec<T> local_position(int n, int r) const {
        return {(X0[n]-X0[r]) + (u.x[n]-u.x[r]),
                (Y0[n]-Y0[r]) + (u.y[n]-u.y[r]),
                (Z0[n]-Z0[r]) + (u.z[n]-u.z[r])};
    }

    FHY_HD void move(int n, Vec<T> resistance, const Step& step, T damping) const {
        const T inv = T(1)/mass[n];
        const Vec<T> load{load_x ? load_x[n] : T(0), load_y ? load_y[n] : T(0),
                          load_z ? load_z[n] : T(0)};
        Vec<T> vel = v.get(n);
        const Vec<T> acc = (load - resistance)*inv - vel*damping;
        vel = vel + acc*T(step.kick);
        Vec<T> disp = u.get(n) + vel*T(step.dt);
        const auto mask = bc[n];
        if (mask & LockX) disp.x = vel.x = 0;
        if (mask & LockZ) disp.z = vel.z = 0;
        if (mask & Bottom) disp.y = vel.y = 0;
        if (mask & Top) {
            disp.y = T(step.prescribed_u);
            vel.y = T(step.prescribed_v);
        }
        u.set(n,disp);
        v.set(n,vel);
    }

    FHY_HD void assemble(int e, const Vec<T>* force, bool use_gather) const {
        for (int i = 0; i < 8; ++i) {
            const int slot = i*ne + e;
            if (use_gather) corner.set(slot,force[i]);
            else {
                const int n = nodes[slot];
                structural_add(f.x+n,force[i].x);
                structural_add(f.y+n,force[i].y);
                structural_add(f.z+n,force[i].z);
            }
        }
    }

    FHY_HD double erode(int e, Vec<T>* force) const {
        alive[e] = 0;
        for (int i = 0; i < 6; ++i) stress[i*ne+e] = 0;
        for (int i = 0; i < 8; ++i) force[i] = {};
        if (kc_visc_p) kc_visc_p[e] = 0;
        return DBL_MAX; // Preserve stored energy, remove from the CFL minimum.
    }

    template<bool Plastic, bool Concrete = false>
    FHY_HD double evaluate(int e, const Material<T>& mat, double dt, Vec<T>* force,
                           double time=0.) const {
        if (alive && !alive[e]) return erode(e,force);
        const int r = nodes[e];
        Vec<T> x[8], vel[8];
        for (int a = 0; a < 8; ++a) {
            const int n = nodes[a*ne+e];
            x[a] = local_position(n,r);
            vel[a] = v.get(n);
        }
        const auto g = geometry(x);
        State<T> s{};
        Vec<T> ref[8];
        const bool check = mat.check_failure();
        if (check || mat.enable_erosion) {
            for (int i = 0; i < 8; ++i) {
                const int n = nodes[i*ne+e];
                ref[i] = {X0[n]-X0[r],Y0[n]-Y0[r],Z0[n]-Z0[r]};
            }
        }
        if constexpr (Concrete) {
            if (mat.cscm) {
                s.cscm = cscm[e];
                s.epsp = epsp[e];
            } else {
                if (mat.enable_erosion && kc_detail::erodes(x,ref,g.volume,kc_V0[e],
                                                           mat.voleps,mat.mxeps))
                    return erode(e,force);
                s.kc = {kc_lam[e],kc_ev_min[e],kc_ev_p[e],kc_V0[e],
                        kc_visc_p[e],kc_V_prev[e],kc_eta_slope[e]};
            }
        }
        if (!(g.length > 0)) return 0.;
        for (int j = 0; j < 6; ++j) s.stress[j] = stress[j*ne+e];
        for (int j = 0; j < 4; ++j) {
            const std::size_t offset = 3ULL*j*ne + e;
            s.Q[j] = {Q[offset], Q[offset+ne], Q[offset+2*ne]};
        }
        s.ie = ie[e]; s.hg = hg[e];
        if constexpr (Plastic) {
            s.epsp = epsp[e];
            for (int j = 0; j < 6; ++j) s.back[j] = back[j*ne+e];
        }
        const double speed = advance_element<Plastic,Concrete,T,false>(x,vel,g,mat,dt,s,force,{},mat.rayleigh_beta);
        if constexpr (Concrete) {
            if (mat.cscm) {
                cscm[e] = s.cscm;
                epsp[e] = s.epsp;
            } else {
                kc_lam[e] = s.kc.lam;
                kc_ev_min[e] = s.kc.ev_min;
                kc_ev_p[e] = s.kc.ev_p;
                kc_visc_p[e] = s.kc.visc_p;
                kc_V_prev[e] = s.kc.V_prev;
                kc_eta_slope[e] = s.kc.eta_slope;
            }
        } else if constexpr (Plastic) {
            epsp[e] = s.epsp;
            for (int j = 0; j < 6; ++j) back[j*ne+e] = s.back[j];
        }
        for (int j = 0; j < 6; ++j) stress[j*ne+e] = s.stress[j];
        for (int j = 0; j < 4; ++j) {
            const std::size_t offset = 3ULL*j*ne + e;
            Q[offset] = s.Q[j].x;
            Q[offset+ne] = s.Q[j].y;
            Q[offset+2*ne] = s.Q[j].z;
        }
        ie[e] = s.ie; hg[e] = s.hg;
        if (check && erosion_detail::fails(mat,s,time,x,geometry(ref),8)) return erode(e,force);
        if constexpr (Concrete) return double(g.length)*(double(mat.cp)/speed);
        else return g.length;
    }

    FHY_HD double evaluate(int e, const Material<T>& mat, double dt, Vec<T>* force,
                           double time=0.) const {
        if (mat.kc || mat.cscm) return evaluate<false,true>(e,mat,dt,force,time);
        return mat.model == MaterialModel::J2Plastic ? evaluate<true>(e,mat,dt,force,time)
                                                    : evaluate<false>(e,mat,dt,force,time);
    }
};

struct Totals {
    double top, bottom, ke, ie, hg;

    FHY_HD void add(const Totals& other) {
        top += other.top; bottom += other.bottom;
        ke += other.ke; ie += other.ie; hg += other.hg;
    }

    template<class T>
    FHY_HD void element(const Fields<T>& a, int e) {
        ie += a.ie[e];
        hg += a.hg[e];
    }

    template<class T>
    FHY_HD void node(const Fields<T>& a, int n, bool gather) {
        const double vx = a.v.x[n], vy = a.v.y[n], vz = a.v.z[n];
        ke += 0.5 * double(a.mass[n]) * (vx*vx + vy*vy + vz*vz);
        if (a.bc[n] & (Top | Bottom)) {
            // Physical internal force is minus the assembled resistance.
            const double fy = -double(gather ? a.gather(n).y : a.f.y[n]);
            if (a.bc[n] & Top) top += fy;
            if (a.bc[n] & Bottom) bottom -= fy;
        }
    }

    template<class T>
    FHY_HD Sample sample(const Step& step, const Fields<T>& a, Probes p) const {
        return {step.step, step.time, step.dt, top, bottom,
                double(a.u.y[p.top]), double(a.u.y[p.middle]), double(a.u.y[p.bottom]),
                double(a.u.x[p.right]) - double(a.u.x[p.left]), ie, ke, hg};
    }
};

struct PlasticTotals : Totals {
    double peak, sum;

    FHY_HD void add(const PlasticTotals& other) {
        Totals::add(other);
        if (other.peak > peak) peak = other.peak;
        sum += other.sum;
    }

    template<class T>
    FHY_HD void element(const Fields<T>& a, int e) {
        Totals::element(a,e);
        const double ep = a.epsp[e];
        if (ep > peak) peak = ep;
        sum += ep;
    }

    template<class T>
    FHY_HD Sample sample(const Step& step, const Fields<T>& a, Probes p) const {
        Sample s = Totals::sample(step,a,p);
        s.max_epsp = peak;
        s.mean_epsp = sum/a.ne;
        return s;
    }
};

} // namespace fhy
