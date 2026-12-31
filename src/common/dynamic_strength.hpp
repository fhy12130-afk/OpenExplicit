#pragma once

#include "time_curve.hpp"
#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace fhy {

// VP=0 uses the total symmetric velocity gradient. The off-diagonal
// entries below are engineering shear rates (twice the tensor entries).
template<class T>
FHY_HD inline double effective_rate(Vec<T> x, Vec<T> y, Vec<T> z) {
    const double xy = double(x.y)+y.x, yz = double(y.z)+z.y, zx = double(z.x)+x.z;
    const double normal = double(x.x)*x.x+double(y.y)*y.y+double(z.z)*z.z;
    return sqrt((2*normal + xy*xy+yz*yz+zx*zx)/3.);
}

// Solver views index one packed array on host and device. Direct material
// point calls can instead pass the two original arrays independently.
struct DynamicStrength {
    double src = 0, srp = 0;
    structural_detail::Curve hardening{}, rate{};

    FHY_HD bool tabulated() const { return hardening.begin != hardening.end; }
    FHY_HD bool rate_sensitive() const { return rate.begin != rate.end || (src > 0 && srp > 0); }

    void validate(std::size_t n) const {
        const structural_detail::Curve spans[] = {hardening,rate};
        for (auto c : spans)
            if (c.begin < 0 || c.end < c.begin || std::size_t(c.end) > n)
                throw std::invalid_argument("Invalid material curve interval");
    }

    FHY_HD double factor(const TimePoint* points, double r) const {
        if (rate.begin != rate.end) return rate.value(points,r);
        return src > 0 && srp > 0 && r > 0 ? 1. + pow(r/src,1./srp) : 1.;
    }

    FHY_HD double dif(const TimePoint* points, double r, bool tension=false) const {
        // K&C tables can supply a distinct tensile branch at negative rates.
        if (tension && rate.begin != rate.end && points[rate.begin].time < 0) r = -r;
        return fmax(1.,rate.value(points,r,1.));
    }

    // The flow curve continues with its final slope. Limit a descending
    // tail to zero strength. Rate curves instead hold their end values.
    FHY_HD int segment(const TimePoint* points, double p) const {
        int i = hardening.begin, j = hardening.end-1;
        while (i+1 < j) {
            const int k = i+(j-i)/2;
            if (points[k].time <= p) i = k;
            else j = k;
        }
        return i;
    }

    FHY_HD double flow_at(const TimePoint* points, int i, double p) const {
        const auto a = points[i];
        if (i+1 == hardening.end) return a.value;
        const auto b = points[i+1];
        return fmax(0.,a.value+(p-a.time)*((b.value-a.value)/(b.time-a.time)));
    }

    FHY_HD double flow(const TimePoint* points, double p) const {
        return flow_at(points,segment(points,p),p);
    }

    // Solve q_trial - 3 G dp = scale * yield(p + dp) on the first
    // intersected branch, including steps crossing multiple breakpoints.
    FHY_HD double increment(const TimePoint* points, double p, double q,
                            double three_g, double scale) const {
        const int start = segment(points,p);
        double dp = 0, excess = q-scale*flow_at(points,start,p);
        if (excess <= 0) return 0;
        for (int i = start; i+1 < hardening.end; ++i) {
            const auto a = points[i], b = points[i+1];
            const double stop = b.time-p;
            const double residual = q-three_g*stop-scale*b.value;
            if (i+2 == hardening.end || residual <= 0) {
                const double slope = three_g + scale*(b.value-a.value)/(b.time-a.time);
                return slope > 0 ? fmin(q/three_g,dp+excess/slope) : q/three_g;
            }
            dp = stop;
            excess = residual;
        }
        return excess/three_g;
    }
};

} // namespace fhy
