#pragma once

#include "common/time_curve.hpp"
#include <map>

namespace fhy {

inline double scalar_value(const TimeCurve& c,double t,double fallback=0) {
    return structural_detail::Curve{0,int(c.size())}.value(c.data(),t,fallback);
}

// Abscissae for alpha and reduction factors are absolute temperatures.
// An empty reduction curve leaves the reference property unchanged.
struct ThermalMaterial {
    double rho=0, cp=0, k=0;
    TimeCurve alpha[3]{}, modulus{}, yield{}, generation{};
    double t[4]{};
};

struct Permeability {
    double perm[3]{}, porosity=0, biot=1, visc=1.e-3, ks=0;
};

// All external IDs and curve multipliers have already been resolved.
// Constant data use a single point. Node indices are in solid mesh order.
struct ScalarNode {
    int node=0;
    TimeCurve value{};
    int loc=0;
};

struct ThermalFace {
    int node[4]{}, count=0;
    bool radiation=false;
    TimeCurve coefficient{}, ambient{};
    int type=0;
};

struct MultiphysicsConfig {
    int soln=0, atype=0, ptype=0, solver=0, gpt=0, ts=0;
    double cgtol=1.e-10, eqheat=1, fwork=.9, tip=1, its=0, tmin=0, tmax=0, dtemp=0, tscp=0;
    TimeCurve lcts{};
    bool pore=false;
    int pore_atype=0, wtype=0;
    double rho_w=1000, k_w=2.2e9, grav=9.81, sigv0=0;

    std::map<int,ThermalMaterial> thermal_material; // keyed by solid PID
    std::map<int,Permeability> permeability;
    std::vector<ScalarNode> initial_temp, temp_bc, heat, initial_pore, pore_bc;
    std::vector<ThermalFace> surfaces;

    bool thermal() const { return soln!=0; }
};

// Fluid compressibility plus the finite grain correction. KS=0 denotes
// incompressible grains (the limiting case 1/KS=0).
inline double pore_storage(const MultiphysicsConfig& c,const Permeability& p) {
    return p.porosity/c.k_w+(p.ks>0 ? (p.biot-p.porosity)/p.ks : 0.);
}

} // namespace fhy
