#pragma once

#include "types.hpp"
#include <climits>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace fhy {

struct TimePoint { double time, value; };
using TimeCurve = std::vector<TimePoint>;

namespace structural_detail {

struct Curve {
    int begin = 0, end = 0;

    FHY_HD double value(const TimePoint* p, double t, double fallback=0) const {
        if (begin == end) return fallback;
        if (t <= p[begin].time) return p[begin].value;
        if (t >= p[end-1].time) return p[end-1].value;
        int a = begin, b = end-1;
        while (a+1 < b) {
            const int k = a+(b-a)/2;
            if (t < p[k].time) b = k;
            else a = k;
        }
        const double r = (t-p[a].time)/(p[b].time-p[a].time);
        return p[a].value + r*(p[b].value-p[a].value);
    }

    double initial_rate(const TimePoint* p) const {
        for (int i=begin+1; i<end; ++i)
            if (p[i-1].time<=0 && p[i].time>0)
                return (p[i].value-p[i-1].value)/(p[i].time-p[i-1].time);
        return 0;
    }

    FHY_HD double integral(const TimePoint* p, double a, double b, double fallback=0) const {
        if (begin == end) return (b-a)*fallback;
        double sum = 0, v = value(p,a);
        for (int i = begin; i < end && p[i].time < b; ++i) {
            if (p[i].time <= a) continue;
            sum += .5*(p[i].time-a)*(v+p[i].value);
            v = p[i].value;
            a = p[i].time;
        }
        return sum + .5*(b-a)*(v+value(p,b));
    }
};

inline Curve append(std::vector<TimePoint>& data, const TimeCurve& c, bool positive=false) {
    if (data.size()+c.size() > INT_MAX) throw std::length_error("Too many curve points");
    const int begin = int(data.size());
    for (auto p : c) {
        if (!(std::isfinite(p.time) && std::isfinite(p.value)) || (positive && p.value<0) ||
            (int(data.size())>begin && p.time<=data.back().time))
            throw std::invalid_argument("Invalid time curve");
        data.push_back(p);
    }
    return {begin,int(data.size())};
}

} // namespace structural_detail
} // namespace fhy
