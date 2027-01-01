#pragma once

#include "geotech.hpp"
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <stdexcept>

namespace fhy {

// Row-major F and symmetric matrices. Stress order is xx, yy, zz, xy, yz, zx.
// n=0 selects the invariant law. Ogden coefficients multiply lambda^alpha
// in Kirchhoff stress (the energy coefficient is mu/alpha).
struct RubberConfig {
    double a=0,b=0,bulk=0,mu[8]{},alpha[8]{};
    int n=0;
    std::uint32_t reserved=0;
    // Optional Abaqus Ogden terms of order four and six in J-1.
    double inv_d2=0,inv_d3=0;

    FHY_HD double volume_stress(double j) const {
        const double x=j-1.,q=x*x;
        return x*(bulk+q*(4.*inv_d2+q*6.*inv_d3));
    }
    FHY_HD double volume_slope(double j) const {
        const double q=(j-1.)*(j-1.);
        return bulk+q*(12.*inv_d2+q*30.*inv_d3);
    }

    FHY_HD double shear() const {
        if (!n) return 2.*(a+b);
        double g=0.;
        for (int i=0;i<n && i<8;++i) g+=.5*mu[i]*alpha[i];
        return g;
    }
    void validate() const {
        if (n<0 || n>8 || !(bulk>0 && std::isfinite(bulk) && shear()>0 && std::isfinite(shear())))
            throw std::invalid_argument("Rubber requires positive finite shear and bulk moduli");
        if (!(inv_d2>=0 && inv_d3>=0 && std::isfinite(inv_d2) && std::isfinite(inv_d3)))
            throw std::invalid_argument("Invalid higher-order Ogden compressibility");
        for (int i=0;i<n;++i)
            if (!std::isfinite(mu[i]) || !std::isfinite(alpha[i]) || alpha[i]==0.)
                throw std::invalid_argument("Invalid Ogden coefficient or zero exponent");
    }
};

// Reuse the orthogonal Jacobi rotations of the frictional return. Sort
// ascending here and return the eigenvectors as columns, including ties.
FHY_HD inline void spectral3(const double* a,double* values,double* vectors) {
    const double voigt[]={a[0],a[4],a[8],a[1],a[5],a[6]};
    double v[3][3]{};
    const auto p=geotech_detail::principal(voigt,v);
    values[0]=p.lo; values[1]=p.mid; values[2]=p.hi;
    for (int i=0;i<3;++i) for (int j=0;j<3;++j) vectors[3*i+j]=v[i][2-j];
}

namespace rubber_detail {

FHY_HD inline double determinant(const double* a) {
    return a[0]*(a[4]*a[8]-a[5]*a[7])+a[1]*(a[5]*a[6]-a[3]*a[8])+a[2]*(a[3]*a[7]-a[4]*a[6]);
}

FHY_HD inline void left_bar(const double* f,double j,double* b) {
    const double scale=pow(j,-2./3.);
    for (int i=0;i<3;++i) for (int k=0;k<=i;++k) {
        double x=0.;
        for (int r=0;r<3;++r) x+=f[3*i+r]*f[3*k+r];
        b[3*i+k]=b[3*k+i]=scale*x;
    }
}

// Principal isochoric stresses before deviatoric projection, and their
// log-stretch derivatives. det(Bbar)=1, so I2=trace(inv(Bbar)).
FHY_HD inline double principal(const RubberConfig& law,double b,double& slope) {
    if (!law.n) {
        slope=4.*(law.a*b+law.b/b);
        return 2.*(law.a*b-law.b/b);
    }
    double value=0.;
    slope=0.;
    for (int i=0;i<law.n;++i) {
        const double term=law.mu[i]*pow(b,.5*law.alpha[i]);
        value+=term;
        slope+=term*law.alpha[i];
    }
    return value;
}

FHY_HD inline int row(int a) { return a<3 ? a : a-3; }
FHY_HD inline int col(int a) { return a<3 ? a : (a-2)%3; }

} // namespace rubber_detail

// Cauchy stress = dev(2 A Bbar - 2 B inv(Bbar))/J + K(J-1)I for MR.
// The polynomial form of inv(Bbar) avoids diagonalization for this law.
FHY_HD inline bool rubber_stress(const RubberConfig& law,const double* f,double* s) {
    using namespace rubber_detail;
    const double j=determinant(f);
    if (!(j>0. && j<DBL_MAX)) return false;
    double b[9]{};
    left_bar(f,j,b);
    if (!law.n) {
        const double tr=b[0]+b[4]+b[8];
        for (int a=0;a<6;++a) {
            const int i=row(a),k=col(a);
            double b2=0.;
            for (int r=0;r<3;++r) b2+=b[3*i+r]*b[3*r+k];
            s[a]=2.*(law.a*b[3*i+k]+law.b*(tr*b[3*i+k]-b2));
        }
    } else {
        double v[9]{},d[3]{},tau[3]{};
        spectral3(b,d,v);
        for (int i=0;i<3;++i) {
            if (!(d[i]>0)) return false;
            double slope=0.;
            tau[i]=principal(law,d[i],slope);
        }
        for (int a=0;a<6;++a) {
            s[a]=0.;
            for (int k=0;k<3;++k) s[a]+=v[3*row(a)+k]*tau[k]*v[3*col(a)+k];
        }
    }
    const double mean=(s[0]+s[1]+s[2])/3.;
    for (int a=0;a<6;++a) {
        s[a]=a<3 ? (s[a]-mean)/j+law.volume_stress(j) : s[a]/j;
        if (!(fabs(s[a])<=DBL_MAX)) return false;
    }
    return true;
}

// Specific energy per unit reference volume. Use the same isochoric
// invariants as the stress, including under a superposed rigid motion.
FHY_HD inline double rubber_energy(const RubberConfig& law,const double* f) {
    const double j=rubber_detail::determinant(f);
    double b[9]{};
    rubber_detail::left_bar(f,j,b);
    const double q=(j-1.)*(j-1.);
    double w=.5*law.bulk*(j-1.)*(j-1.)+q*q*(law.inv_d2+q*law.inv_d3);
    if (!law.n) {
        const double i1=b[0]+b[4]+b[8];
        const double i2=b[0]*b[4]+b[4]*b[8]+b[8]*b[0]-b[1]*b[1]-b[5]*b[5]-b[6]*b[6];
        return w+law.a*(i1-3.)+law.b*(i2-3.);
    }
    double d[3]{},v[9]{};
    spectral3(b,d,v);
    for (int p=0;p<law.n;++p) {
        double sum=0.;
        for (double stretch2:d) sum+=pow(stretch2,.5*law.alpha[p])-1.;
        w+=sum*law.mu[p]/law.alpha[p];
    }
    return w;
}

// Spatial push-forward of dS/dE, engineering shear columns. The M12
// geometric matrix separately adds grad(N) . sigma . grad(N). Subtract
// D*tau + tau*D here to avoid counting that prestress twice.
inline bool rubber_tangent(const RubberConfig& law,const double* f,double (&c)[6][6]) {
    using namespace rubber_detail;
    const double j=determinant(f);
    if (!(j>0.)) return false;
    double b[9]{},v[9]{},d[3]{},t[3]{},g[3]{};
    left_bar(f,j,b);
    spectral3(b,d,v);
    for (int i=0;i<3;++i) {
        if (!(d[i]>0.)) return false;
        t[i]=principal(law,d[i],g[i]);
    }
    const double pressure=law.volume_stress(j);
    const double shift=j*pressure-(t[0]+t[1]+t[2])/3.;
    const double volumetric=j*(pressure+j*law.volume_slope(j));
    for (int a=0;a<6;++a) {
        // Symmetric perturbation in the current principal frame.
        double h[3][3]{},dtau[3][3]{};
        for (int i=0;i<3;++i) for (int k=0;k<3;++k)
            h[i][k]=.5*(v[3*row(a)+i]*v[3*col(a)+k]+v[3*row(a)+k]*v[3*col(a)+i]);
        const double tr=a<3 ? 1. : 0.;
        double mean=0.;
        for (int i=0;i<3;++i) {
            dtau[i][i]=g[i]*(h[i][i]-tr/3.);
            mean+=dtau[i][i]/3.;
        }
        for (int i=0;i<3;++i) {
            dtau[i][i]+=volumetric*tr-mean-2.*(t[i]+shift)*h[i][i];
            for (int k=0;k<i;++k) {
                // Repeated stretches use the analytic divided-difference limit.
                const double gap=d[i]-d[k], sum=d[i]+d[k];
                const double divided=gap>sqrt(DBL_EPSILON)*sum ?
                    (t[i]-t[k])*sum/gap : .5*(g[i]+g[k]);
                dtau[k][i]=dtau[i][k]=(divided-t[i]-t[k]-2.*shift)*h[i][k];
            }
        }
        for (int q=0;q<6;++q) {
            double value=0.;
            for (int i=0;i<3;++i) for (int k=0;k<3;++k)
                value+=v[3*row(q)+i]*dtau[i][k]*v[3*col(q)+k];
            c[q][a]=value/j;
        }
    }
    return true;
}

} // namespace fhy
