#pragma once

#include "rigid_body.hpp"
#include "types.hpp"
#include <cstdint>
#include <vector>

namespace fhy {

// Diagnostics belong to the current output interval. They never feed back
// into the integrator and do not change the binary restart format.
struct DatabaseNode {
    double work=0;
    Vec<double> reaction{}, moment{}, acceleration{};
};

// Start-of-step rigid velocities and orientation suffice to recover each
// point acceleration, including rotation, without storing per-point history.
struct DatabaseRigid {
    Vec<double> velocity{}, omega{};
    double q[4]={1,0,0,0}, dt=0;

    Vec<double> acceleration(Vec<double> arm,Vec<double> current) const {
        if (!(dt>0)) return {};
        const auto old=velocity+cross(omega,structural_detail::rigid_detail::rotate(q,arm));
        return (current-old)*(1/dt);
    }
};

struct DatabaseView {
    DatabaseNode* nodes;
    double *rigid, *lines, *shells, *hg, *contact, *plate;
    Vec<double>* normal;
    DatabaseRigid* previous;
};

struct DatabaseState {
    std::vector<DatabaseNode> nodes;
    std::vector<double> rigid, lines, shells, hg, contact, plate;
    std::vector<Vec<double>> normal;
    std::vector<DatabaseRigid> previous;

    template<class Map>
    DatabaseView view(Map& map) {
        return {map(nodes),map(rigid),map(lines),map(shells),map(hg),
                map(contact),map(plate),map(normal),map(previous)};
    }

    template<class Copy>
    void download(const DatabaseView& v, Copy copy) {
        copy(nodes,v.nodes); copy(rigid,v.rigid); copy(lines,v.lines);
        copy(shells,v.shells); copy(hg,v.hg); copy(contact,v.contact);
        copy(plate,v.plate); copy(normal,v.normal); copy(previous,v.previous);
    }
};

} // namespace fhy
