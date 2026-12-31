#pragma once

#include "beam_hl.hpp"
#include "mesh.hpp"
#include "structural_atomic.hpp"
#include <algorithm>
#include <array>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <limits>
#include <unordered_map>

namespace fhy {

template<class T>
struct CBISPoint {
    int host_eid = -1, nodes[8]{};
    int a, b;
    T s, mass, N[8]{};
    int corners = 8;
};

// A point at a junction is shared. Deleting one incident beam removes
// precisely its tributary mass, even if the other incident beams survive.
template<class T>
struct CBISShare {
    int beam;
    T mass;
};

template<class T>
struct CBISView {
    int nq;
    const CBISPoint<T>* points;
    const int *share_ptr, *solid_ptr, *solid_idx, *beam_ptr, *beam_idx;
    const CBISShare<T>* shares;
    T *active_mass, *solid_added;
    Vec<T> *work, *solid_momentum, *beam_impulse;

    // These are scratch accumulators for scatter only. No mass is ever
    // written back to the model. Serial CPU scatter has the same semantics.
    FHY_HD void begin_solid(int i) const {
        solid_added[i] = 0;
        solid_momentum[i] = {};
    }
    FHY_HD void begin_beam(int n) const { beam_impulse[n] = {}; }

    FHY_HD void predict(int q, const unsigned char* solid_alive, const unsigned char* beam_alive,
                        const Vec<T>* beam_v, const Vec<T>* solid_v, bool atomic) const {
        const auto& p = points[q];
        T m = 0;
        if (p.host_eid >= 0 && solid_alive[p.host_eid]) {
            for (int k = share_ptr[q]; k < share_ptr[q+1]; ++k)
                if (beam_alive[shares[k].beam]) m += shares[k].mass;
        }
        active_mass[q] = m;
        work[q] = {};
        if (!m) return;
        // Couple the slip at the material point. Averaging the beam
        // velocity into each corner separately damps even rigid rotation
        // and compatible linear velocity fields on every time step.
        Vec<T> host{};
        for (int j = 0; j < p.corners; ++j) host = host + solid_v[p.nodes[j]]*p.N[j];
        work[q] = beam_v[p.a]*(1-p.s) + beam_v[p.b]*p.s - host;
        if (atomic) {
            for (int j = 0; j < p.corners; ++j) {
                const T w = p.N[j]*m;
                structural_add(solid_added+p.nodes[j], w);
                structural_add(solid_momentum+p.nodes[j], work[q]*w);
            }
        }
    }

    // Lump the added mass only in the solve for the velocity correction.
    // Enforce solid constraints before interpolating the response.
    FHY_HD void project_solid(int i, const T* mass, Vec<T>* v, bool atomic) const {
        T dm = 0;
        Vec<T> dp{};
        if (atomic) {
            dm = solid_added[i];
            dp = solid_momentum[i];
        } else {
            for (int k = solid_ptr[i]; k < solid_ptr[i+1]; ++k) {
                const int slot = solid_idx[k], q = slot/8;
                const T w = points[q].N[slot%8]*active_mass[q];
                dm += w;
                dp = dp + work[q]*w;
            }
        }
        if (dm > 0) v[i] = v[i] + dp*(T(1)/(mass[i]+dm));
    }

    // Use the corrected host velocity. Summed over points, this removes
    // exactly the momentum transferred to the unconstrained solid.
    FHY_HD void impulse(int q, const Vec<T>* solid_v, const Vec<T>* beam_v, bool atomic) const {
        if (!active_mass[q]) return;
        const auto& p = points[q];
        Vec<T> v{};
        for (int j = 0; j < p.corners; ++j) v = v + solid_v[p.nodes[j]]*p.N[j];
        const Vec<T> dp = (v - (beam_v[p.a]*(1-p.s) + beam_v[p.b]*p.s))*active_mass[q];
        work[q] = dp;
        if (atomic) {
            structural_add(beam_impulse+p.a, dp*(1-p.s));
            if (p.a != p.b) structural_add(beam_impulse+p.b, dp*p.s);
        }
    }

    FHY_HD void project_beam(int n, const T* mass, Vec<T>* v, bool atomic) const {
        Vec<T> dp{};
        if (atomic) {
            dp = beam_impulse[n];
        } else {
            for (int k = beam_ptr[n]; k < beam_ptr[n+1]; ++k) {
                const int slot = beam_idx[k], q = slot/2;
                const T s = points[q].s;
                dp = dp + work[q]*(slot%2 ? s : 1-s);
            }
        }
        if (mass[n] > 0) v[n] = v[n] + dp*(T(1)/mass[n]);
    }
};

template<class T>
struct CBIS {
    std::vector<CBISPoint<T>> points;
    std::vector<int> share_ptr, solid_ptr, solid_idx, beam_ptr, beam_idx;
    std::vector<CBISShare<T>> shares;
    std::vector<T> active_mass, solid_added;
    std::vector<Vec<T>> work, solid_momentum, beam_impulse;

    template<class Mirror>
    CBISView<T> view(Mirror&& mirror) {
        return {int(points.size()), mirror(points), mirror(share_ptr),
                mirror(solid_ptr), mirror(solid_idx), mirror(beam_ptr), mirror(beam_idx),
                mirror(shares), mirror(active_mass), mirror(solid_added),
                mirror(work), mirror(solid_momentum), mirror(beam_impulse)};
    }
    CBISView<T> view() { return view([](auto& a) { return a.data(); }); }
};

namespace cbis_detail {

inline Vec<double> shape(int j, Vec<double> r, double& N, int count=8) {
    if (count==4) {
        N = j==0 ? 1-r.x-r.y-r.z : j==1 ? r.x : j==2 ? r.y : r.z;
        if (j==0) return {-1,-1,-1};
        return {double(j==1),double(j==2),double(j==3)};
    }
    if (count==6) {
        const int i = j%3;
        const double h = j<3 ? -.5 : .5, axial = .5+h*r.z;
        const double bary = i==0 ? 1-r.x-r.y : i==1 ? r.x : r.y;
        N = bary*axial;
        return {i==0 ? -axial : i==1 ? axial : 0.,
                i==0 ? -axial : i==2 ? axial : 0.,h*bary};
    }
    const double x = (j == 1 || j == 2 || j == 5 || j == 6) ? 1 : -1;
    const double y = (j & 2) ? 1 : -1, z = (j & 4) ? 1 : -1;
    const double u = 1+x*r.x, v = 1+y*r.y, w = 1+z*r.z;
    N = .125*u*v*w;
    return {.125*x*v*w, .125*u*y*w, .125*u*v*z};
}

template<class T>
bool bind(const Mesh<T>& mesh, int e, Vec<double> target, CBISPoint<T>& p) {
    // Solve in double precision relative to the first corner to keep a
    // common translation from degrading the Newton residual or Jacobian.
    Vec<double> x[8];
    const int count = mesh.corners(e);
    for (int j = 0; j < count; ++j) {
        const int n = mesh.nodes[j*mesh.element_count()+e];
        x[j] = {mesh.X0[n], mesh.Y0[n], mesh.Z0[n]};
    }
    target = target - x[0];
    for (int j = 1; j < count; ++j) x[j] = x[j] - x[0];
    Vec<double> r{};
    if (count==6) r = {1./3,1./3,0};
    for (int iter = 0; iter < 24; ++iter) {
        Vec<double> res = target, dx{}, dy{}, dz{};
        for (int j = 1; j < count; ++j) {
            double N;
            const auto d = shape(j,r,N,count);
            res = res - x[j]*N;
            dx = dx + x[j]*d.x;
            dy = dy + x[j]*d.y;
            dz = dz + x[j]*d.z;
        }
        const double det = dot(dx,cross(dy,dz));
        if (!(det > 0)) return false;
        const Vec<double> dr{dot(res,cross(dy,dz))/det, dot(res,cross(dz,dx))/det,
                             dot(res,cross(dx,dy))/det};
        r = r + dr;
        if (dot(dr,dr) > 1e-28) continue;
        const double eps = 32*std::numeric_limits<T>::epsilon(), tol = 1+eps;
        if (count==8) {
            if (!(std::abs(r.x) <= tol && std::abs(r.y) <= tol && std::abs(r.z) <= tol))
                return false;
            r = {std::clamp(r.x,-1.,1.),std::clamp(r.y,-1.,1.),std::clamp(r.z,-1.,1.)};
        } else {
            // Check the simplex, not just its bounding box. Project only
            // round-off excursions on shared edges back onto the simplex.
            if (!(r.x>=-eps && r.y>=-eps && (count==4 ? r.z>=-eps : std::abs(r.z)<=tol) &&
                  r.x+r.y+(count==4 ? r.z : 0.)<=tol)) return false;
            r = {std::max(0.,r.x),std::max(0.,r.y),std::clamp(r.z,count==4 ? 0. : -1.,1.)};
            const double sum = r.x+r.y+(count==4 ? r.z : 0.);
            if (sum>1) {
                r.x /= sum;
                r.y /= sum;
                if (count==4) r.z /= sum;
            }
        }
        p.host_eid = e;
        p.corners = count;
        for (int j = 0; j < count; ++j) {
            double N;
            shape(j,r,N,count);
            p.N[j] = T(std::max(0.,N));
            p.nodes[j] = mesh.nodes[j*mesh.element_count()+e];
        }
        for (int j=count; j<8; ++j) { p.nodes[j]=0; p.N[j]=0; }
        return true;
    }
    return false;
}

// Uniform, sparsely stored reference buckets. Cell widths bound the
// respective element spans, so long thin solids need no dense 3-D array.
template<class T>
void bind_points(const Mesh<T>& mesh, const std::vector<Vec<T>>& x,
                 std::vector<CBISPoint<T>>& points) {
    using Key = std::array<int,3>;
    using Coord = std::array<double,3>;
    struct Box { Coord lo, hi; };
    std::vector<Box> boxes(mesh.element_count());
    Coord origin{DBL_MAX,DBL_MAX,DBL_MAX}, h{};
    for (int e = 0; e < mesh.element_count(); ++e) {
        auto& b = boxes[e];
        for (int j = 0; j < mesh.corners(e); ++j) {
            const int n = mesh.nodes[j*mesh.element_count()+e];
            if (n < 0 || n >= mesh.node_count()) throw std::invalid_argument("CBIS solid index");
            const Coord a{mesh.X0[n],mesh.Y0[n],mesh.Z0[n]};
            for (int d = 0; d < 3; ++d) {
                if (!std::isfinite(a[d])) throw std::invalid_argument("CBIS solid coordinate");
                b.lo[d] = j ? std::min(b.lo[d],a[d]) : a[d];
                b.hi[d] = j ? std::max(b.hi[d],a[d]) : a[d];
                origin[d] = std::min(origin[d],a[d]);
                h[d] = std::max(h[d],b.hi[d]-b.lo[d]);
            }
        }
    }
    for (double width : h)
        if (!(width > 0 && std::isfinite(width))) throw std::invalid_argument("Degenerate CBIS grid");
    auto key = [&](Coord a, double pad) {
        Key k;
        for (int d = 0; d < 3; ++d) {
            // Shift by half a cell so padded boxes on a Cartesian mesh
            // visit two buckets per axis, including shared boundaries.
            const double u = (a[d]-origin[d])/h[d] + .5 + pad;
            k[d] = int(std::clamp(std::floor(u), -1., double(std::numeric_limits<int>::max()-1)));
        }
        return k;
    };
    struct KeyHash {
        std::size_t operator()(const Key& k) const noexcept {
            const auto a = static_cast<std::uint64_t>(static_cast<std::uint32_t>(k[0]));
            const auto b = static_cast<std::uint64_t>(static_cast<std::uint32_t>(k[1]));
            const auto c = static_cast<std::uint64_t>(static_cast<std::uint32_t>(k[2]));
            return static_cast<std::size_t>((a * 73856093ULL) ^ (b * 19349663ULL) ^ (c * 83492791ULL));
        }
    };
    std::unordered_map<Key,std::vector<int>,KeyHash> bins;
    bins.reserve(std::size_t(mesh.element_count()/8 + 64));
    const double pad = 32*std::numeric_limits<T>::epsilon();
    for (int e = 0; e < mesh.element_count(); ++e) {
        const auto a = key(boxes[e].lo,-pad), b = key(boxes[e].hi,pad);
        for (int i = a[0]; i <= b[0]; ++i)
            for (int j = a[1]; j <= b[1]; ++j)
                for (int k = a[2]; k <= b[2]; ++k) bins[{i,j,k}].push_back(e);
    }
    for (auto& p : points) {
        const Vec<double> a{x[p.a].x,x[p.a].y,x[p.a].z}, b{x[p.b].x,x[p.b].y,x[p.b].z};
        const Vec<double> q = a + (b-a)*double(p.s);
        const Coord pos{q.x,q.y,q.z};
        const auto it = bins.find(key(pos,0));
        if (it == bins.end()) continue;
        // A point exactly on a shared boundary belongs to the lowest EID.
        // No step ever searches the grid again, including after erosion.
        for (int e : it->second) {
            const auto& box = boxes[e];
            bool inside = true;
            for (int d = 0; d < 3; ++d)
                if (pos[d] < box.lo[d]-pad*h[d] || pos[d] > box.hi[d]+pad*h[d]) inside = false;
            if (inside && bind(mesh,e,q,p)) break;
        }
    }
}

template<class Node>
void csr(int nn, int slots, Node node, std::vector<int>& ptr, std::vector<int>& idx) {
    ptr.assign(nn+1,0);
    for (int s = 0; s < slots; ++s) if (node(s) >= 0) ++ptr[node(s)+1];
    for (int n = 0; n < nn; ++n) ptr[n+1] += ptr[n];
    idx.resize(ptr.back());
    auto cursor = ptr;
    for (int s = 0; s < slots; ++s) {
        const int n = node(s);
        if (n >= 0) idx[cursor[n]++] = s;
    }
}

} // namespace cbis_detail

template<class T>
CBIS<T> make_cbis(const Mesh<T>& mesh, const std::vector<Vec<T>>& x,
                  const std::vector<BeamElement<T>>& beams,
                  const std::vector<T>& beam_phys, int ncoup = 2) {
    mesh.validate();
    constexpr auto max_index = std::numeric_limits<int>::max();
    if (ncoup < 0 || x.empty() || beams.empty() || beams.size() != beam_phys.size() ||
        x.size() >= max_index || mesh.X0.size() >= max_index || mesh.nodes.size() > max_index ||
        beams.size() > (max_index/8)/(2ULL+ncoup))
        throw std::invalid_argument("Invalid CBIS model or 32-bit CSR capacity exceeded");
    for (auto a : x)
        if (!std::isfinite(a.x) || !std::isfinite(a.y) || !std::isfinite(a.z))
            throw std::invalid_argument("Invalid CBIS beam coordinate");
    // Trapezoidal tributaries on ncoup+1 equally spaced segments recover
    // each beam's physical mass AND both endpoint first moments.
    std::vector<std::vector<CBISShare<T>>> at_node(x.size());
    for (int e = 0; e < int(beams.size()); ++e) {
        const auto& b = beams[e];
        if (b.a < 0 || b.a >= int(x.size()) || b.b < 0 || b.b >= int(x.size()) || b.a == b.b ||
            !(beam_phys[e] > 0 && std::isfinite(beam_phys[e])))
            throw std::invalid_argument("Invalid CBIS beam index or mass");
        const T end = beam_phys[e]/T(2*(ncoup+1));
        at_node[b.a].push_back({e,end});
        at_node[b.b].push_back({e,end});
    }
    CBIS<T> c;
    c.share_ptr.push_back(0);
    for (int n = 0; n < int(x.size()); ++n) {
        if (at_node[n].empty()) continue;
        T mass = 0;
        for (const auto& part : at_node[n]) {
            c.shares.push_back(part);
            mass += part.mass;
        }
        c.points.push_back({-1,{},n,n,0,mass});
        c.share_ptr.push_back(int(c.shares.size()));
    }
    for (int e = 0; e < int(beams.size()); ++e) {
        const T mass = beam_phys[e]/T(ncoup+1);
        for (int k = 1; k <= ncoup; ++k) {
            c.points.push_back({-1,{},beams[e].a,beams[e].b,T(k)/T(ncoup+1),mass});
            c.shares.push_back({e,mass});
            c.share_ptr.push_back(int(c.shares.size()));
        }
    }
    cbis_detail::bind_points(mesh,x,c.points);
    const int nq = int(c.points.size());
    cbis_detail::csr(mesh.node_count(),8*nq,[&](int s) {
        const auto& p = c.points[s/8];
        return p.host_eid < 0 || s%8>=p.corners ? -1 : p.nodes[s%8];
    },c.solid_ptr,c.solid_idx);
    cbis_detail::csr(int(x.size()),2*nq,[&](int s) {
        const auto& p = c.points[s/2];
        return p.host_eid < 0 || (s%2 && p.a == p.b) ? -1 : (s%2 ? p.b : p.a);
    },c.beam_ptr,c.beam_idx);
    c.active_mass.resize(nq);
    c.work.resize(nq);
    c.solid_added.resize(mesh.node_count());
    c.solid_momentum.resize(mesh.node_count());
    c.beam_impulse.resize(x.size());
    return c;
}

} // namespace fhy
