#pragma once

#include "mixed_solid.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace fhy {

struct Grid {
    int nx = 10, ny = 50, nz = 10;
    double y_offset = 0;
    double width = 0.20, height = 1.0, depth = 0.20;
};

enum Boundary : unsigned char { Bottom = 1, Top = 2, LockX = 4, LockZ = 8 };

struct Probes {
    int bottom, middle, top, left, right;
};

template<class T>
struct Mesh {
    // Global Y = origin_y + Y0. Factor out the common translation BEFORE
    // rounding the lattice to T, including for non-binary spacings like .02.
    double origin_y = 0;
    std::vector<T> X0, Y0, Z0;
    std::vector<unsigned char> bc;
    std::vector<int> nodes; // corner * num_elements + element
    std::vector<int> node_corner_ptr, node_corner_idx;
    Probes probes{};
    // Optional time-independent nodal loads, empty for displacement control.
    std::vector<T> load_x, load_y, load_z;
    std::vector<SolidForm> forms; // Empty is the legacy one-point Hex8 mesh.

    SolidForm form(int e) const { return forms.empty() ? SolidForm::Hex8_1Pt : forms[e]; }
    int corners(int e) const { return solid_corners(form(e)); }

    int node_count() const { return int(X0.size()); }
    int element_count() const { return int(nodes.size()/8); }

    // Invert corner-major connectivity in element order. The per-node
    // order also fixes the floating-point reduction order in Gather.
    void build_adjacency() {
        constexpr auto max_index = std::numeric_limits<int>::max();
        if (X0.size()>=max_index || nodes.size()>max_index || nodes.size()%8 ||
            (!forms.empty() && forms.size()!=nodes.size()/8))
            throw std::invalid_argument("Invalid solid connectivity size");
        const int nn=node_count(), ne=element_count();
        node_corner_ptr.assign(X0.size()+1,0);
        for (int e=0; e<ne; ++e) {
            const int count=corners(e);
            if (!count) throw std::invalid_argument("Unknown solid formulation");
            for (int a=0; a<count; ++a) {
                const int n=nodes[a*ne+e];
                if (n<0 || n>=nn) throw std::invalid_argument("Invalid solid node index");
                ++node_corner_ptr[n+1];
            }
            for (int a=count; a<8; ++a) nodes[a*ne+e]=-1;
        }
        for (int n=0; n<nn; ++n) node_corner_ptr[n+1] += node_corner_ptr[n];
        auto cursor = node_corner_ptr;
        node_corner_idx.resize(node_corner_ptr.back());
        for (int e=0; e<ne; ++e) {
            for (int a=0; a<corners(e); ++a) {
                const int slot = a*ne+e;
                node_corner_idx[cursor[nodes[slot]]++] = slot;
            }
        }
    }

    void require_one_point_hex() const {
        for (auto f : forms)
            if (f!=SolidForm::Hex8_1Pt)
                throw std::invalid_argument("Mixed solids require the structural solver");
    }

    void validate() const {
        const auto nn = X0.size();
        if (!nn || Y0.size() != nn || Z0.size() != nn || bc.size() != nn ||
            nodes.empty() || nodes.size()%8 || node_corner_ptr.size() != nn+1 ||
            (!forms.empty() && forms.size()!=nodes.size()/8) ||
            (!load_x.empty() && load_x.size() != nn) ||
            (!load_y.empty() && load_y.size() != nn) ||
            (!load_z.empty() && load_z.size() != nn))
            throw std::invalid_argument("Empty mesh or inconsistent field sizes");
        std::size_t active=nodes.size();
        if (!forms.empty()) {
            active=0;
            for (auto f : forms) {
                if (!solid_corners(f)) throw std::invalid_argument("Unknown solid formulation");
                active+=solid_corners(f);
            }
        }
        if (node_corner_idx.size()!=active)
            throw std::invalid_argument("Incorrect active solid corner count");
    }
};

template<class T>
Mesh<T> make_bar(const Grid& grid) {
    const int nx = grid.nx, ny = grid.ny, nz = grid.nz;
    if (nx < 1 || ny < 1 || nz < 1 || double(nx)*ny*nz > std::numeric_limits<int>::max()/8 ||
        !std::isfinite(grid.y_offset) || !(grid.width > 0 && grid.height > 0 && grid.depth > 0))
        throw std::invalid_argument("Invalid bar size or mesh exceeds 32-bit CSR capacity");
    const int nn = (nx+1)*(nz+1)*(ny+1), ne = nx*ny*nz;
    const auto id = [nx,nz](int i, int j, int k) {
        return i + (nx+1)*(k + (nz+1)*j);
    };
    Mesh<T> m{};
    m.origin_y = grid.y_offset;
    m.X0.resize(nn); m.Y0.resize(nn); m.Z0.resize(nn);
    m.bc.resize(nn);
    m.nodes.resize(8*ne);

    // Odd subdivisions use the lower of the two nearest grid lines.
    const int cx = nx/2, cy = ny/2, cz = nz/2;
    m.probes = {id(cx,0,cz), id(cx,cy,cz), id(cx,ny,cz), id(0,cy,cz), id(nx,cy,cz)};
    for (int j = 0; j <= ny; ++j) {
        for (int k = 0; k <= nz; ++k) {
            for (int i = 0; i <= nx; ++i) {
                const int n = id(i,j,k);
                m.X0[n] = T(grid.width * (double(i)/nx - 0.5));
                m.Y0[n] = T(grid.height * (double(j)/ny));
                m.Z0[n] = T(grid.depth * (double(k)/nz - 0.5));
                if (j == ny) m.bc[n] = Top;
                if (j == 0) {
                    m.bc[n] = Bottom;
                    if (i == cx) m.bc[n] |= LockX;
                    if (k == cz) m.bc[n] |= LockZ;
                }
            }
        }
    }

    const int offset[8] = {0, id(1,0,0), id(1,1,0), id(0,1,0),
                           id(0,0,1), id(1,0,1), id(1,1,1), id(0,1,1)};
    for (int j = 0; j < ny; ++j) {
        for (int k = 0; k < nz; ++k) {
            for (int i = 0; i < nx; ++i) {
                const int e = i + nx*(k+nz*j);
                for (int a = 0; a < 8; ++a) {
                    const int n = id(i,j,k) + offset[a];
                    m.nodes[a*ne + e] = n;
                }
            }
        }
    }
    m.build_adjacency();
    return m;
}

// Shared reference preprocessing, outside the marching loop.
template<class T>
std::vector<T> lump_mass(const Mesh<T>& m, const Material<T>& mat, double& stable_dt,
                         T* reference_volumes = nullptr) {
    const int nn = m.node_count(), ne = m.element_count();
    m.validate();
    std::vector<T> mass(nn, T(0));
    stable_dt = std::numeric_limits<double>::max();
    for (int e = 0; e < ne; ++e) {
        Vec<T> x[8];
        const int r = m.nodes[e], count = m.corners(e);
        for (int a = 0; a < count; ++a) {
            const int n = m.nodes[a*ne + e];
            x[a] = {m.X0[n] - m.X0[r], m.Y0[n] - m.Y0[r], m.Z0[n] - m.Z0[r]};
        }
        const auto g = solid_geometry(m.form(e),x);
        if (reference_volumes) reference_volumes[e] = g.volume;
        const T part = mat.rho * g.volume / T(count);
        if (!(part > 0 && g.length > 0 && mat.cp > 0) ||
            !std::isfinite(part) || !std::isfinite(g.length) || !std::isfinite(mat.cp))
            throw std::runtime_error("Invalid initial element geometry or material");
        for (int a = 0; a < count; ++a) mass[m.nodes[a*ne + e]] += part;
        stable_dt = std::min(stable_dt, double(g.length)/double(mat.cp));
    }
    return mass;
}

} // namespace fhy
