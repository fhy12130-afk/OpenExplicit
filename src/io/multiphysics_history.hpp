#pragma once

#include "multiphysics/initial_fields.hpp"
#include "multiphysics/thermal_solver.hpp"
#include <algorithm>
#include <numeric>

namespace fhy {
namespace database_detail {

struct ScalarStatistics {
    double low=0, high=0, sum=0;
    std::size_t count=0;

    void add(double x) {
        low=count ? std::min(low,x) : x;
        high=count ? std::max(high,x) : x;
        sum+=x;
        ++count;
    }
    double mean() const { return count ? sum/double(count) : 0.; }
};

struct ThermalHistory {
    ScalarStatistics temperature;
    double energy=0, plastic_heat=0;

    template<class T>
    ThermalHistory(const StructuralModel<T>& model,const StructuralState<T>& s) {
        // Use the solver's quadrature and physical heat capacity. Inertial
        // mass scaling must never change the measured thermal energy.
        const auto capacity=thermal_capacity(model,s);
        for (std::size_t i=0;i<capacity.size();++i) if (capacity[i]>0) {
            const double t=s.node_temp.at(i);
            temperature.add(t);
            energy+=capacity[i]*t;
        }
        plastic_heat=std::accumulate(s.plastic_heat.begin(),s.plastic_heat.end(),0.);
    }
};

struct PoreHistory {
    ScalarStatistics pressure, effective_ratio, ru;

    template<class T>
    PoreHistory(const StructuralModel<T>& model,const StructuralState<T>& s) {
        for (int i=0;i<model.solid.node_count();++i) {
            const auto stress=vertical_effective_stress(model,s,i);
            if (!stress) continue;
            const double p=s.node_pore_pressure.at(i);
            pressure.add(p);
            const double reference=s.vertical_effective_reference.at(i);
            if (reference>0) {
                // Under a transient load sigma'_v / sigma'_{v0} need not
                // equal 1 - ru. Use the actual effective skeleton stress.
                effective_ratio.add(*stress/reference);
                ru.add(p/reference);
            }
        }
    }
};

} // namespace database_detail
} // namespace fhy
