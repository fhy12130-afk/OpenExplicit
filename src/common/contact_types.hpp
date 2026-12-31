#pragma once
#include "types.hpp"
#include <cfloat>
#include <cstdint>

namespace fhy {

enum class ContactKind { Surface, Nodes, Single, TiedSurface, TiedNodes, TiedEdge };

// Outward winding for compact Hex8, Wedge6 and Tet4 connectivity.
// Triangles repeat their third corner in the fourth slot.
inline const int (*contact_faces(int corners))[4] {
    static constexpr int hex[6][4]={{0,3,2,1},{4,5,6,7},{0,1,5,4},
                                    {3,7,6,2},{0,4,7,3},{1,2,6,5}};
    static constexpr int prism[5][4]={{0,2,1,1},{3,4,5,5},{0,1,4,3},{1,2,5,4},{2,0,3,5}};
    static constexpr int tet[4][4]={{0,2,1,1},{0,1,3,3},{0,3,2,2},{1,2,3,3}};
    return corners==8 ? hex : corners==6 ? prism : tet;
}

// Domain-local indices. Rigid points are indexed in RigidBodySpec::points.
struct ContactPoint {
    int node = -1;
    int body = -1; // -1 solid, -2 six-DOF node, otherwise rigid body
};

struct ContactFace {
    ContactPoint p[4]{};
    int count = 4;
    double thickness = 0;
    int shell = -1;
    double bulk = 0;
    double volume = 0; // owner volume for a rigid solid face
};

struct ContactSpec {
    ContactKind kind = ContactKind::Surface;
    bool automatic = false, eroding = false;
    int id = 0, ssid = 0, msid = 0, sstyp = 0, mstyp = 0;
    int sboxid = 0, mboxid = 0, spr = 0, mpr = 0;
    double fs = 0, fd = 0, dc = 0, vc = 0, vdc = 0, penchk = 0, bt = 0, dt = DBL_MAX;
    double sfs = 1, sfm = 1, sst = 0, mst = 0, sfst = 1, sfmt = 1, fsf = 1, vsf = 1;
    int isym = 0, erosop = 0, iadj = 0, soft = -1;
    double sofscl = .1;
    bool explicit_slave = false, explicit_master = false;
    std::vector<ContactPoint> slave_nodes, master_nodes;
    std::vector<ContactFace> slave_faces, master_faces;
};

template<class T>
struct ContactSpring {
    Vec<T> slip{};
    int face = -1, side = 0;
};

struct ContactWrench {
    Vec<double> force{}, torque{};
};

} // namespace fhy
