#pragma once

#include "types.hpp"
#include <cstdint>
#include <vector>

namespace fhy {

// Diagnostics belong to the current output interval. They never feed back
// into the integrator and do not change the binary restart format.
struct DatabaseNode {
    double work=0;
    Vec<double> reaction{}, moment{};
};

struct DatabaseView {
    DatabaseNode* nodes;
    double *rigid, *lines, *shells, *hg, *contact, *plate;
    Vec<double>* normal;
};

struct DatabaseState {
    std::vector<DatabaseNode> nodes;
    std::vector<double> rigid, lines, shells, hg, contact, plate;
    std::vector<Vec<double>> normal;

    template<class Map>
    DatabaseView view(Map& map) {
        return {map(nodes),map(rigid),map(lines),map(shells),map(hg),
                map(contact),map(plate),map(normal)};
    }

    template<class Copy>
    void download(const DatabaseView& v, Copy copy) {
        copy(nodes,v.nodes); copy(rigid,v.rigid); copy(lines,v.lines);
        copy(shells,v.shells); copy(hg,v.hg); copy(contact,v.contact);
        copy(plate,v.plate); copy(normal,v.normal);
    }
};

} // namespace fhy
