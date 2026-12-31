#pragma once

#include "solver_config.hpp"
#include "tensor.hpp"

namespace fhy {

// The trial Cauchy stress already contains the Jaumann and elastic increments.
template<class T>
FHY_HD inline void radial_return(T* stress, T* back, T& epsp, const Material<T>& m,
                                 T h, T a, T b, T c, double rate=0.,
                                 double strength=1.,double* work=nullptr,double volume=0.) {
    if (h == 0) return; // A restart or initial assembly only reconstructs forces.
    const T xx = back[0], yy = back[1], zz = back[2];
    const T xy = back[3], yz = back[4], zx = back[5];
    back[0] += h*T(2)*(a*xy - c*zx);
    back[1] += h*T(2)*(b*yz - a*xy);
    back[2] += h*T(2)*(c*zx - b*yz);
    back[3] += h*(a*(yy-xx) - c*yz + b*zx);
    back[4] += h*(b*(zz-yy) - a*zx + c*xy);
    back[5] += h*(c*(xx-zz) - b*xy + a*yz);
    project_back(back);

    // Store the reference backstress. Scale the translated surface and
    // its radius together so a rate change does not accumulate in history.
    const T factor = T(strength*m.dynamic.factor(m.points,rate));
    const T mean = (stress[0] + stress[1] + stress[2])/T(3);
    T eta[6];
    for (int i = 0; i < 6; ++i)
        eta[i] = (stress[i] - (i < 3 ? mean : T(0))) - factor*back[i];
    const T eq = root(T(1.5)*(eta[0]*eta[0] + eta[1]*eta[1] + eta[2]*eta[2] +
                     T(2)*(eta[3]*eta[3] + eta[4]*eta[4] + eta[5]*eta[5])));
    const T yield = factor*(m.sigy + m.beta*m.H*epsp);
    const T dp = m.dynamic.tabulated()
        ? T(m.dynamic.increment(m.flow_points(),epsp,eq,3.*m.shear,factor))
        : (eq-yield)/(T(3)*m.shear + factor*m.H);
    if (dp > 0 && eq > 0) {
        const T scale_s = (T(3)*m.shear*dp)/eq;
        const T scale_a = m.dynamic.tabulated() ? T(0) : ((T(1)-m.beta)*m.H*dp)/eq;
        for (int i = 0; i < 6; ++i) {
            // Subtract only the deviatoric correction, retaining the mean.
            stress[i] -= scale_s*eta[i];
            back[i] += scale_a*eta[i];
        }
        project_back(back);
        epsp += dp;
        if (work) {
            // Associated flow dEp = (3/2) dp eta / q. Contract with the
            // returned stress, including translation of a kinematic surface.
            double power=0.;
            for (int i=0;i<6;++i)
                power+=(i<3 ? 1. : 2.)*(double(stress[i])-(i<3 ? mean : 0.))*eta[i];
            *work+=volume*1.5*dp*fmax(0.,power)/eq;
        }
    }
}

} // namespace fhy
