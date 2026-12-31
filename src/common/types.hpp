#pragma once

#ifndef NOMINMAX
#define NOMINMAX
#endif

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#if defined(__CUDACC__)
#define FHY_HD __host__ __device__
#else
#define FHY_HD
#endif

namespace fhy {

template<class T>
struct Vec {
    T x, y, z;
};

template<class T>
FHY_HD inline Vec<T> operator+(Vec<T> a, Vec<T> b) {
    return {a.x + b.x, a.y + b.y, a.z + b.z};
}

template<class T>
FHY_HD inline Vec<T> operator-(Vec<T> a, Vec<T> b) {
    return {a.x - b.x, a.y - b.y, a.z - b.z};
}

template<class T>
FHY_HD inline Vec<T> operator*(Vec<T> a, T b) {
    return {a.x * b, a.y * b, a.z * b};
}

template<class T>
FHY_HD inline T dot(Vec<T> a, Vec<T> b) {
    return a.x*b.x + a.y*b.y + a.z*b.z;
}

template<class T>
FHY_HD inline Vec<T> cross(Vec<T> a, Vec<T> b) {
    return {a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x};
}

enum class AssemblyMode { Gather, Atomic };
enum class SolidForm : unsigned char {
    Hex8_1Pt=1, Hex8_8Pt=2, Tet4_1Pt=10, Tet4_NodalPressure=13, Wedge6_2Pt=15
};

FHY_HD inline int solid_corners(SolidForm form) {
    return form==SolidForm::Tet4_1Pt || form==SolidForm::Tet4_NodalPressure ? 4 :
           form==SolidForm::Wedge6_2Pt ? 6 :
           form==SolidForm::Hex8_1Pt || form==SolidForm::Hex8_8Pt ? 8 : 0;
}
enum class MaterialModel { Elastic, J2Plastic, KCConcrete, CSCM, JohnsonCook, SoilFoam, MohrCoulomb, DruckerPrager, GeologicCap,
                           MooneyRivlin, Ogden, CrushableFoam, LowDensityFoam, BrittleDamage };

FHY_HD inline bool rubber_model(MaterialModel m) {
    return m==MaterialModel::MooneyRivlin || m==MaterialModel::Ogden;
}
FHY_HD inline bool foam_model(MaterialModel m) {
    return m==MaterialModel::CrushableFoam || m==MaterialModel::LowDensityFoam;
}
FHY_HD inline bool finite_solid(MaterialModel m) {
    return rubber_model(m) || foam_model(m) || m==MaterialModel::BrittleDamage;
}
enum class LoadProfile { Monotonic, Cyclic };

// All quantities use SI units. Reactions are positive in compression.
struct Sample {
    double step, time, dt;
    double top_force, bottom_force, top_uy, mid_uy, bottom_uy, expansion;
    double ie, ke, hg;
    double max_epsp = 0, mean_epsp = 0;
};

struct Result {
    std::vector<Sample> samples;
    double loop_seconds = 0;
    double wall_seconds = 0;
    std::size_t device_bytes = 0;
    double executed_steps = 0;
};

} // namespace fhy

namespace openexplicit = fhy;
