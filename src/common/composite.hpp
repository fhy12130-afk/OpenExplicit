#pragma once

#include "history_pool.hpp"
#include <cmath>
#include <cstdint>
#include <stdexcept>

namespace fhy {

// PRBA is the minor Poisson's ratio, nu_ab = nu_ba E_a/E_b.
// All shear moduli multiply engineering shear strains.
struct PlyConfig {
    bool tsai_wu=false;
    double rho=0, ea=0, eb=0, prba=0, gab=0, gbc=0, gca=0;
    double xt=0, xc=0, yt=0, yc=0, sc=0, beta=0;
    double tfail=0, dfailt=0, dfailc=0, dfailm=0, dfails=0;

    void validate() const {
        const double values[]={rho,ea,eb,prba,gab,gbc,gca,xt,xc,yt,yc,sc,beta,
                               tfail,dfailt,dfailc,dfailm,dfails};
        for (double x:values) if (!std::isfinite(x))
            throw std::invalid_argument("Nonfinite composite material");
        if (!(rho>0 && ea>0 && eb>0 && gab>0 && gbc>0 && gca>0 && prba*prba*ea<eb &&
              xt>0 && xc>0 && yt>0 && yc>0 && sc>0 && beta>=0 &&
              tfail>=0 && dfailt>=0 && dfailm>=0 && dfails>=0))
            throw std::invalid_argument("Invalid composite moduli, strengths or deletion criteria");
    }
};

struct Ply {
    PlyConfig mat{};
    int mid=0;
    double thickness=0, degrees=0, c=1, s=0, center=0; // center from bottom face
};

struct Laminate {
    static constexpr int capacity=16, slots=17;
    int count=0;
    double thickness=0;
    Ply layers[capacity]{};

    void add(int mid,double h,double degrees,const PlyConfig& cfg) {
        cfg.validate();
        if (count>=capacity || mid<=0 || !(h>0 && std::isfinite(thickness+h) && std::isfinite(degrees)))
            throw std::invalid_argument("Invalid laminate ply or too many plies");
        const double angle=degrees*(3.14159265358979323846/180.);
        layers[count++]={cfg,mid,h,degrees,std::cos(angle),std::sin(angle),thickness+.5*h};
        thickness+=h;
    }

    FHY_HD double zeta(int k) const { return 2.*layers[k].center/thickness-1.; }
    FHY_HD double weight(int k) const { return 2.*layers[k].thickness/thickness; }
};

namespace ply_detail {

// SoA columns per ply. Stress is stored in shell axes for output. The
// strain and curvature are in material axes, from which membrane and
// bending resultants can be recomputed even after partial failure.
enum Field : int {
    ef_t, ef_c, em_t, em_c, eps_a, eps_b, gamma_ab, shear_failed,
    sxx, syy, sxy, syz, szx, dead, k_a, k_b, k_ab
};
static_assert(k_ab+1==Laminate::slots,"Composite history layout");

template<class T>
FHY_HD inline Vec<double> local(const Ply& p,Vec<T> e) {
    const double cc=p.c*p.c, ss=p.s*p.s, cs=p.c*p.s;
    return {cc*e.x+ss*e.y+cs*e.z,ss*e.x+cc*e.y-cs*e.z,
            2.*cs*(double(e.y)-e.x)+(cc-ss)*e.z};
}

FHY_HD inline Vec<double> global(const Ply& p,Vec<double> a) {
    const double cc=p.c*p.c, ss=p.s*p.s, cs=p.c*p.s;
    return {cc*a.x+ss*a.y-2.*cs*a.z,ss*a.x+cc*a.y+2.*cs*a.z,
            cs*(a.x-a.y)+(cc-ss)*a.z};
}

FHY_HD inline Vec<double> elastic(const PlyConfig& m,Vec<double> e,bool matrix_failed) {
    if (matrix_failed) return {m.ea*e.x,0.,0.};
    const double d=1.-m.prba*m.prba*m.ea/m.eb;
    return {m.ea*(e.x+m.prba*e.y)/d,(m.eb*e.y+m.prba*m.ea*e.x)/d,m.gab*e.z};
}

FHY_HD inline double square(double v) { return v*v; }

// Both laws use separate tensile and compressive fiber modes. MAT_055
// replaces the Chang-Chang matrix surfaces by the Tsai-Wu interaction.
template<class T>
FHY_HD inline void failure(const PlyConfig& m,HistoryPoint<T> h,Vec<double> e,
                           bool matrix_failed,double stable) {
    const auto a=elastic(m,e,matrix_failed);
    const double shear=square(a.z/m.sc);
    const bool tension=a.x>0 && square(a.x/m.xt)+m.beta*shear>=1.;
    const bool compression=a.x<=-m.xc;
    if (tension || (m.dfailt>0 && e.x>=m.dfailt)) h[ef_t]=1;
    if (compression || (m.dfailc!=0 && e.x<=-fabs(m.dfailc))) h[ef_c]=1;
    const bool matrix_strain=m.dfailm>0 && fabs(e.y)>=m.dfailm;
    const bool shear_strain=m.dfails>0 && .5*fabs(e.z)>=m.dfails;
    if (shear>=1. || shear_strain) h[shear_failed]=1;
    const double matrix=m.tsai_wu ? a.y*(a.y+m.yc-m.yt)/(m.yc*m.yt) :
        a.y>=0 ? square(a.y/m.yt) :
        square(a.y/(2.*m.sc))+(square(m.yc/(2.*m.sc))-1.)*a.y/m.yc;
    if ((!matrix_failed && matrix+shear>=1.) || matrix_strain)
        h[(matrix_strain ? e.y : a.y)>=0 ? em_t : em_c]=1;
    if (h[ef_t] || h[ef_c] || matrix_strain || shear_strain || (m.tfail>0 && stable<=m.tfail))
        h[dead]=1;
}

template<class T>
FHY_HD inline bool degraded(HistoryPoint<T> h) { return h[em_t] || h[em_c] || h[shear_failed]; }

// A linear strain distribution has extrema at the two faces. Test both
// from the same damage state. Integrating the remaining stiffness exactly
// gives the intrinsic t^3/12 moment, including for a one-ply section.
template<class T>
FHY_HD inline void update(const Ply& p,HistoryPoint<T> h,Vec<T> de,Vec<T> dk,Vec<T> transverse,
                          double stable,bool tangent) {
    const auto& m=p.mat;
    const auto d=local(p,de), b=local(p,dk);
    h[eps_a]+=T(d.x); h[eps_b]+=T(d.y); h[gamma_ab]+=T(d.z);
    h[k_a]+=T(b.x); h[k_b]+=T(b.y); h[k_ab]+=T(b.z);
    const Vec<double> strain{h[eps_a],h[eps_b],h[gamma_ab]};
    if (!tangent) {
        const bool broken=degraded(h);
        const auto half=Vec<double>{h[k_a],h[k_b],h[k_ab]}*(.5*p.thickness);
        failure(m,h,strain-half,broken,stable);
        failure(m,h,strain+half,broken,stable);
    }
    if (h[dead]) {
        for (int j=sxx;j<=szx;++j) h[j]=0;
        return;
    }
    const auto a=global(p,elastic(m,strain,degraded(h)));
    h[sxx]=T(a.x); h[syy]=T(a.y); h[sxy]=T(a.z);
    const double az=m.gca*(p.c*transverse.x+p.s*transverse.y);
    const double bz=m.gbc*(p.c*transverse.y-p.s*transverse.x);
    h[szx]+=T(p.c*az-p.s*bz);
    h[syz]+=T(p.s*az+p.c*bz);
}

template<class T>
FHY_HD inline Vec<double> intrinsic(const Ply& p,HistoryPoint<T> h) {
    if (h[dead]) return {};
    return global(p,elastic(p.mat,{h[k_a],h[k_b],h[k_ab]},degraded(h)))*
           (p.thickness*p.thickness/12.);
}

} // namespace ply_detail
} // namespace fhy
