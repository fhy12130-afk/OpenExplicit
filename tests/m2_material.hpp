#pragma once

#include "common/hex8.hpp"
#include <iostream>
#include <limits>

namespace m2_material {
using namespace fhy;

inline void near(double actual, double expected, double tolerance, const char* name) {
    if (!(std::abs(actual - expected) <= tolerance)) {
        std::cerr << name << " got " << actual << " expected " << expected
                  << " tolerance " << tolerance << '\n';
        throw std::runtime_error(name);
    }
}

inline void parameters() {
    SolverConfig c;
    c.sigy = c.etan = c.beta = -1;
    c.validate(); // Elastic does not consult the plastic parameters.
    c = SolverConfig{};
    c.material = MaterialModel::J2Plastic;
    const auto reject = [&](double SolverConfig::* member, double value) {
        auto bad = c;
        bad.*member = value;
        try { bad.validate(); }
        catch (const std::invalid_argument&) { return; }
        throw std::runtime_error("Invalid J2 parameter accepted");
    };
    reject(&SolverConfig::sigy, 0);
    reject(&SolverConfig::etan, -1);
    reject(&SolverConfig::etan, c.young);
    reject(&SolverConfig::beta, -0.1);
    reject(&SolverConfig::beta, 1.1);
    reject(&SolverConfig::beta, std::numeric_limits<double>::quiet_NaN());

    // At quarter time the unit quintic has value 53/512.
    c.delta = 1;
    constexpr double q = 53./512;
    near(ramp_value(c.ramp/4, c), -q, 1e-14, "monotonic quintic");
    c.profile = LoadProfile::Cyclic;
    constexpr double knot[] = {0, -1, 1, -1};
    for (int i = 0; i < 3; ++i) {
        near(ramp_value(c.ramp*i/3, c), knot[i], 1e-14, "cyclic knot");
        near(ramp_value(c.ramp*(i+0.25)/3, c), knot[i] + (knot[i+1]-knot[i])*q,
             1e-14, "cyclic quintic");
    }
    near(ramp_value(c.ramp, c), -1, 0, "cyclic endpoint");
    near(ramp_value(2*c.ramp, c), -1, 0, "cyclic hold");
}

// Probe one material point through the production Hex8 velocity gradient.
template<class T, class Velocity>
void increment(State<T>& s, const SolverConfig& c, Velocity velocity, double dt = 1) {
    constexpr Vec<T> x[] = {{0,0,0},{1,0,0},{1,1,0},{0,1,0},
                            {0,0,1},{1,0,1},{1,1,1},{0,1,1}};
    Vec<T> v[8], force[8];
    for (int i = 0; i < 8; ++i) v[i] = velocity(x[i]);
    advance_element(x, v, geometry(x), Material<T>(c), dt, s, force);
}

template<class T>
void axial(State<T>& s, const SolverConfig& c, double strain, double signed_plastic) {
    // Free lateral faces: elastic Poisson strains plus isochoric plastic flow.
    const T lateral = T(-c.poisson*(strain-signed_plastic) - 0.5*signed_plastic);
    increment(s, c, [=](Vec<T> x) { return Vec<T>{T(strain)*x.x, lateral*x.y, lateral*x.z}; });
}

template<class T>
void rotation(State<T> s, const SolverConfig& c) {
    const double sigma = s.stress[0], alpha = s.back[0]-s.back[1], p = s.epsp;
    const double tol = sizeof(T) == 4 ? 1e-4 : 1e-10;
    // An affine pure spin around (1,1,0) carries e_x into e_y. Check the
    // intermediate orientation too, which detects a wrong sign of W.
    constexpr int n = 256;
    const double dt = std::acos(-1.) / (std::sqrt(2.)*n);
    for (int k = 1; k <= n; ++k) {
        increment(s, c, [](Vec<T> x) { return cross(Vec<T>{1,1,0}, x); }, dt);
        near(s.epsp, p, 0, "plastic growth during pure spin");
        if (k != n/2 && k != n) continue;
        const double r = -0.5/std::sqrt(2.);
        const double dyad[] = {0.25,0.25,0.5,0.25,r,r}; // R*e_x (x) R*e_x at 90 deg
        for (int j = 0; j < 6; ++j) {
            const double d = k == n/2 ? dyad[j] : double(j == 1);
            near(s.stress[j], sigma*d, tol*std::abs(sigma), "rotated Cauchy stress");
            near(s.back[j], alpha*(d - (j < 3 ? 1./3 : 0)), tol*std::abs(alpha),
                 "rotated backstress");
        }
    }
}

template<class T>
void cycle(const SolverConfig& c, double direction) {
    const double tol = sizeof(T) == 4 ? 1e-5 : 1e-12;
    const double H = c.young*c.etan/(c.young-c.etan);
    State<T> s{};
    double u = 0, p = 0, signed_p = 0;
    for (int i = 1; i <= 3; ++i) {
        const double target = direction*ramp_value(i*c.ramp/3, c);
        const double sign = target > u ? 1 : -1;
        const double width = (i == 1 ? 1 : 2)*(c.sigy + c.beta*H*p);
        const double previous = s.stress[0];
        axial(s, c, sign*width/c.young, 0);
        const double onset = s.stress[0];
        near(sign*(onset-previous), width, tol*width,
             i == 1 ? "initial yield" : "reverse elastic width");
        near(s.epsp, p, tol*c.delta, "plastic strain before re-yield");

        const double beyond = std::abs(target-u) - width/c.young;
        const double dp = beyond*(1-c.etan/c.young);
        axial(s, c, sign*beyond, sign*dp);
        p += dp;
        signed_p += sign*dp;
        near(sign*(s.stress[0]-onset)/beyond, c.etan, tol*c.young, "uniaxial tangent");
        near(s.stress[1], 0, tol*c.sigy, "transverse yy");
        near(s.stress[2], 0, tol*c.sigy, "transverse zz");
        near(s.epsp, p, tol*p, "accumulated plastic strain");
        near(s.back[0], (2./3)*(1-c.beta)*H*signed_p, tol*c.sigy, "axial backstress");
        near(s.back[0]+s.back[1]+s.back[2], 0, tol*c.sigy, "backstress trace");
        if (i == 1 && direction < 0 && c.beta == 0.5 && c.etan > 0) rotation(s, c);
        u = target;
    }
}

inline void shear(const SolverConfig& c) {
    // Equal-magnitude shears give a trial von Mises stress of 3*G*gamma.
    // A large hydrostatic stress superposed on the shear must survive return.
    State<double> s{};
    const double G = c.young/(2*(1+c.poisson)), H = c.young*c.etan/(c.young-c.etan);
    const double a = c.sigy/(3*G), e = 0.001, p = c.sigy/(3*G+H);
    increment(s, c, [=](Vec<double> x) {
        return Vec<double>{e*x.x + a*(x.y+x.z), e*x.y + a*(x.x-x.z), e*x.z + a*(x.x-x.y)};
    });
    near(s.epsp, p, 1e-15, "3D shear yield");
    for (int i = 0; i < 3; ++i) {
        const double sign = i == 1 ? -1 : 1;
        near(s.stress[i], e*c.young/(1-2*c.poisson), 1e-6, "mean stress preservation");
        near(s.stress[i+3], sign*(c.sigy+H*p)/3, 1e-6, "returned shear");
        near(s.back[i+3], sign*(1-c.beta)*H*p/3, 1e-6, "shear backstress");
    }

    // Simultaneously unload the shear and spin about z. This checks the
    // Jaumann terms in the general trial state as well as the pure-spin case.
    const double w = 0.02, b = -a/4;
    const double pressure = s.stress[0], tau = s.stress[3], alpha = s.back[3];
    increment(s, c, [=](Vec<double> x) {
        return Vec<double>{b*(x.y+x.z)-w*x.y, b*(x.x-x.z)+w*x.x, b*(x.x-x.y)};
    });
    near(s.epsp, p, 1e-15, "elastic unloading with spin");
    near(s.stress[0], pressure-2*w*tau, 1e-5, "Jaumann stress xx");
    near(s.stress[4], (w-1)*tau-2*G*b, 1e-5, "Jaumann stress yz");
    near(s.back[0], -2*w*alpha, 1e-6, "Jaumann backstress xx");
    near(s.back[4], (w-1)*alpha, 1e-6, "Jaumann backstress yz");
}
} // namespace m2_material

inline void test_m2_material() {
    m2_material::parameters();
    fhy::SolverConfig c;
    c.material = fhy::MaterialModel::J2Plastic;
    c.profile = fhy::LoadProfile::Cyclic;
    c.delta = 0.002;
    c.q1 = c.q2 = 0;
    m2_material::shear(c);
    for (double b : {0., 0.5, 1.}) {
        c.beta = b;
        for (double direction : {-1., 1.}) {
            m2_material::cycle<double>(c, direction);
            m2_material::cycle<float>(c, direction);
        }
    }
    c.etan = 0;
    c.validate();
    m2_material::cycle<double>(c, 1);
    std::cout << "J2 FP64/FP32 yield, tangent, cyclic reversals, 180 deg spin passed\n";
}
