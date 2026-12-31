#pragma once

#include <array>
#include <vector>

namespace fhy {

// The free-DOF shape has unit generalized mass for vibration and unit
// elastic energy norm for buckling. Frequencies are in cycles per unit time.
struct EigenMode {
    double eigenvalue=0, radians=0, frequency=0, period=0;
    std::vector<double> shape;
    std::array<double,6> participation{}, effective_mass{}, total_mass{};
};

} // namespace fhy
