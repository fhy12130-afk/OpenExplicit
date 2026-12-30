#pragma once

#include "mesh.hpp"
#include "structural_atomic.hpp"
#include <climits>

namespace fhy {

// Coordinates use the same datum as X0,Y0,Z0. nx,nz count intervals, so
// (nx+1)*(nz+1) bottom samples include all four edges and corners.
template<class T>
struct RigidPlate {
    Vec<T> center{}, half{};
    T mass = 1, Izz = 1;
    bool free_rz = true;
    T sofscl = T(.1), mu = T(.3), vdc = 20;
    int nx = 4, nz = 4;

    void validate() const {
        const T vals[] = {center.x,center.y,center.z,half.x,half.y,half.z,mass,Izz,sofscl,mu,vdc};
        for (T x : vals)
            if (!std::isfinite(x)) throw std::invalid_argument("Nonfinite plate input");
        if (!(half.x > 0 && half.y > 0 && half.z > 0 && mass > 0 && Izz > 0 &&
              sofscl > 0 && mu >= 0 && vdc >= 0 && nx > 0 && nz > 0 &&
              (1LL+nx)*(1LL+nz) <= INT_MAX))
            throw std::invalid_argument("Invalid rigid plate or contact parameters");
    }
};

template<class T>
struct PlateState {
    T uy{}, vy{}, theta_z{}, omega_z{};
    Vec<T> force{}; // Applied to the plate, in world coordinates
    T moment_z{};
    T normal_force{};
    Vec<T> friction_force{}; // world components of the tangential force alone
};

// Spring displacement is stored in the rotating tangent plane. Thus a
// sticking contact retains its shear traction during common rigid motion.
template<class T> struct FrictionState { T x{}, z{}; };
template<class T>
struct ContactHistory {
    std::vector<FrictionState<T>> friction;
    std::vector<int> reverse_host;
    PlateState<T> plate;
};

namespace contact_detail {

struct Quad {
    int e, n[4], above = -1;
    FHY_HD bool exposed(const unsigned char* alive) const {
        return alive[e] && (above < 0 || !alive[above]);
    }
};
struct Range { int x0, x1, z0, z1; };
struct Bucket {
    // Large overlaps fall back to exact search, never discard a candidate.
    static constexpr int capacity = 64;
    int count, ids[capacity];
    FHY_HD void push(int q) {
        const int slot = structural_increment(&count);
        if (slot < capacity) ids[slot] = q;
    }
};

template<class T> struct Resultant { Vec<T> force{}; T moment{}; };

template<class T> struct Hit {
    Vec<T> force{}; // plate force
    T moment{}, w[4]{};
    int quad = -1;
};

template<class T> struct Frame {
    T c, s;
    FHY_HD explicit Frame(T theta) : c(T(cos(double(theta)))), s(T(sin(double(theta)))) {}
    FHY_HD Vec<T> local(Vec<T> p) const { return {c*p.x+s*p.y,c*p.y-s*p.x,p.z}; }
    FHY_HD Vec<T> global(Vec<T> p) const { return {c*p.x-s*p.y,c*p.y+s*p.x,p.z}; }
};

// The projected bilinear quad is generally not a parallelogram. Solve for
// (u,v) in [0,1]^2 along the plate normal. Reject back-facing and folded
// patches at the candidate, and retain partition of unity on shared edges.
template<class T>
FHY_HD bool project(const Vec<T>* p, Vec<T> sample, T* w, T& area) {
    const Vec<T> a = p[1]-p[0], b = p[3]-p[0], g = (p[2]-p[3])-a;
    T u = T(.5), v = T(.5);
    constexpr T tol = T(32)*std::numeric_limits<T>::epsilon();
    for (int k = 0; k < 15; ++k) {
        const auto r = (sample-p[0]) - (a*u+b*v+g*(u*v));
        const auto du = a+g*v, dv = b+g*u;
        area = du.z*dv.x-du.x*dv.z;
        if (!(area > 0)) return false;
        const T dx = (r.z*dv.x-r.x*dv.z)/area, dz = (du.z*r.x-du.x*r.z)/area;
        u += dx; v += dz;
        if (dx >= -tol && dx <= tol && dz >= -tol && dz <= tol) {
            if (!(u >= -tol && u <= 1+tol && v >= -tol && v <= 1+tol)) return false;
            u = u < 0 ? 0 : (u > 1 ? 1 : u);
            v = v < 0 ? 0 : (v > 1 ? 1 : v);
            w[0]=(1-u)*(1-v); w[1]=u*(1-v); w[2]=u*v; w[3]=(1-u)*v;
            return true;
        }
    }
    return false;
}

} // namespace contact_detail

// Each method operates on one work item. CPU loops and CUDA launches use
// the same sequence: clear, bin, evaluate, gather/scatter, resultant.
template<class T>
struct ContactView {
    int npoint{}, nforward{}, nquad{}, nbucket{};
    RigidPlate<T> config;
    PlateState<T>* plate{};
    FrictionState<T>* friction{};
    const contact_detail::Quad* quad{};
    const int *node{}, *ptr{}, *corner{};
    contact_detail::Range* range{};
    contact_detail::Bucket* buckets{};
    contact_detail::Hit<T>* hits{};
    int* reverse_host{};
    int npartial{};
    contact_detail::Resultant<T>* partial{};

    FHY_HD Vec<T> local(int n, const Vec<T>* X, const Vec<T>* u,
                        contact_detail::Frame<T> f) const {
        Vec<T> r = (X[n]-config.center)+u[n];
        r.y -= plate->uy;
        return f.local(r);
    }

    FHY_HD void clear_bucket(int i) const { buckets[i].count = 0; }

    FHY_HD void bin(int q, const Vec<T>* X, const Vec<T>* u, const unsigned char* alive) const {
        range[q] = {0,-1,0,-1};
        if (!quad[q].exposed(alive)) return;
        const contact_detail::Frame<T> f(plate->theta_z);
        const auto h = config.half;
        const auto first = local(quad[q].n[0],X,u,f);
        T x0 = first.x, x1 = first.x, y0 = first.y, y1 = first.y, z0 = first.z, z1 = first.z;
        for (int a = 1; a < 4; ++a) {
            const auto p = local(quad[q].n[a],X,u,f);
            if (p.x < x0) x0=p.x;
            if (p.x > x1) x1=p.x;
            if (p.y < y0) y0=p.y;
            if (p.y > y1) y1=p.y;
            if (p.z < z0) z0=p.z;
            if (p.z > z1) z1=p.z;
        }
        // Bilinear interpolation stays inside [y0, y1], so faces strictly
        // below the bottom plane or above the top plane cannot penetrate.
        if (!(y1 > -h.y && y0 <= h.y)) return;
        if (x0 < -h.x) x0 = -h.x;
        if (z0 < -h.z) z0 = -h.z;
        if (x1 > h.x) x1 = h.x;
        if (z1 > h.z) z1 = h.z;
        if (!(x0 <= x1 && z0 <= z1)) return;
        // Conservative rounding on both ends prevents missing edge samples.
        auto& r = range[q];
        r.x0 = int((x0+h.x)/(2*h.x)*config.nx);
        r.z0 = int((z0+h.z)/(2*h.z)*config.nz);
        r.x1 = int((x1+h.x)/(2*h.x)*config.nx)+1;
        r.z1 = int((z1+h.z)/(2*h.z)*config.nz)+1;
        if (r.x1 > config.nx) r.x1 = config.nx;
        if (r.z1 > config.nz) r.z1 = config.nz;
        for (int j = r.z0; j <= r.z1; ++j)
            for (int i = r.x0; i <= r.x1; ++i)
                buckets[j*(config.nx+1)+i].push(q);
    }

    // SOFT=1 mass-based penalty. The inverse normal mass includes the
    // eccentric rotational compliance. Share stiffness and dashpot equally
    // between passes, with a tributary area correction for refined sampling.
    FHY_HD void penalty(int i, contact_detail::Frame<T> f, Vec<T> r, T gap,
                        Vec<T> vel, T inverse_mass, T fraction, T dt, T slip_dt) const {
        const T rot = config.free_rz ? plate->omega_z : T(0);
        const Vec<T> rate = f.local(vel-Vec<T>{0,plate->vy,0}) +
                            Vec<T>{rot*r.y,-rot*r.x,0};
        inverse_mass += T(1)/config.mass;
        if (config.free_rz) inverse_mass += r.x*r.x/config.Izz;
        const T m = T(.5)*fraction/inverse_mass;
        const T k = config.sofscl*m/(dt*dt);
        const T fn = k*gap + T(.02)*config.vdc*root(k*m)*rate.y;
        auto& stick = friction[i];
        if (!(fn > 0)) { stick = {}; return; }
        stick.x += rate.x*slip_dt;
        stick.z += rate.z*slip_dt;
        const T radius = config.mu*fn/k;
        const T norm = root(stick.x*stick.x+stick.z*stick.z);
        if (norm > radius) {
            const T shrink = radius/norm;
            stick.x *= shrink; stick.z *= shrink;
        }
        const Vec<T> force{k*stick.x,fn,k*stick.z};
        hits[i].force = f.global(force);
        hits[i].moment = r.x*fn-r.y*force.x;
    }

    FHY_HD void evaluate(int i, const Vec<T>* X, const Vec<T>* u, const Vec<T>* v,
                         const T* mass, const unsigned char* alive,
                         double dt, double slip_dt) const {
        auto& hit = hits[i];
        hit = {};
        const contact_detail::Frame<T> f(plate->theta_z);
        const Vec<T> h = config.half;
        if (i < nforward) {
            const int n = node[i];
            const auto p = local(n,X,u,f);
            if (p.x >= -h.x && p.x <= h.x && p.z >= -h.z && p.z <= h.z &&
                p.y > -h.y && p.y <= h.y) {
                for (int j = ptr[i]; j < ptr[i+1]; ++j) {
                    if (!quad[corner[j]/4].exposed(alive)) continue;
                    penalty(i,f,p,p.y+h.y,v[n],T(1)/mass[n],T(1),T(dt),T(slip_dt));
                    return;
                }
            }
            friction[i] = {};
            return;
        }

        const int b = i-nforward, ix = b%(config.nx+1), iz = b/(config.nx+1);
        const Vec<T> p{h.x*(T(2)*ix/config.nx-1),-h.y,h.z*(T(2)*iz/config.nz-1)};
        const auto& bucket = buckets[b];
        const bool overflow = bucket.count > contact_detail::Bucket::capacity;
        T gap = 0, area = 0;
        for (int j = 0; j < (overflow ? nquad : bucket.count); ++j) {
            const int q = overflow ? j : bucket.ids[j];
            if (overflow) {
                const auto r = range[q];
                if (ix<r.x0 || ix>r.x1 || iz<r.z0 || iz>r.z1) continue;
            }
            if (!quad[q].exposed(alive)) continue;
            Vec<T> x[4];
            for (int a = 0; a < 4; ++a) x[a] = local(quad[q].n[a],X,u,f);
            T w[4], jac;
            if (!contact_detail::project(x,p,w,jac)) continue;
            T y = 0;
            for (int a = 0; a < 4; ++a) y += w[a]*x[a].y;
            const T d = y+h.y;
            // A sample belongs to exactly one quad. Ties use the face index
            // irrespective of the order of concurrent bucket insertions.
            if (!(d > 0 && y <= h.y) || d < gap || (d == gap && q >= hit.quad)) continue;
            gap = d; area = jac;
            hit.quad = q;
            for (int a = 0; a < 4; ++a) hit.w[a] = w[a];
        }
        // A reverse sample may cross an edge while sticking. Retain the
        // shear spring across live faces, but release it on host erosion.
        int& old = reverse_host[b];
        if (hit.quad < 0) { friction[i] = {}; old = -1; return; }
        if (old >= 0 && !alive[old]) friction[i] = {};
        old = quad[hit.quad].e;
        Vec<T> vel{};
        T inv = 0, w2 = 0;
        for (int a = 0; a < 4; ++a) {
            const int n = quad[hit.quad].n[a];
            vel = vel+v[n]*hit.w[a];
            inv += hit.w[a]*hit.w[a]/mass[n];
            w2 += hit.w[a]*hit.w[a];
        }
        const T dx = (ix == 0 || ix == config.nx ? h.x : 2*h.x)/config.nx;
        const T dz = (iz == 0 || iz == config.nz ? h.z : 2*h.z)/config.nz;
        const T fraction = dx*dz*w2/area;
        // Use a common application point for action and reaction. Using
        // the undeformed sample lever for friction would leave a gap*Ft
        // couple and a spurious tangential slip during common rigid spin.
        const Vec<T> r{p.x,p.y+gap,p.z};
        penalty(i,f,r,gap,vel,inv,fraction < 1 ? fraction : 1,T(dt),T(slip_dt));
    }

    FHY_HD int gather_node(int i) const { return node[i]; }
    FHY_HD Vec<T> gather(int i) const {
        Vec<T> total = hits[i].force;
        for (int j = ptr[i]; j < ptr[i+1]; ++j) {
            const int q = corner[j]/4, a = corner[j]%4;
            const auto r = range[q];
            for (int iz = r.z0; iz <= r.z1; ++iz) {
                for (int ix = r.x0; ix <= r.x1; ++ix) {
                    const auto& h = hits[nforward+iz*(config.nx+1)+ix];
                    if (h.quad == q) total = total+h.force*h.w[a];
                }
            }
        }
        return total*T(-1);
    }
    FHY_HD void scatter(int i, Vec<T>* applied) const {
        const auto& h = hits[i];
        if (i < nforward) structural_add(applied+node[i],h.force*T(-1));
        else if (h.quad >= 0)
            for (int a = 0; a < 4; ++a)
                structural_add(applied+quad[h.quad].n[a],h.force*(-h.w[a]));
    }
    // Fixed ordering on both backends. Even the potential interior faces
    // of a large eroding mesh can be reduced in parallel.
    FHY_HD void sum_hits(int k) const {
        contact_detail::Resultant<T> r{};
        for (int i=k; i<npoint; i+=npartial) {
            r.force = r.force+hits[i].force;
            r.moment += hits[i].moment;
        }
        partial[k] = r;
    }
    FHY_HD void finish_resultant() const {
        plate->force = {};
        plate->moment_z = 0;
        for (int k=0; k<npartial; ++k) {
            plate->force = plate->force+partial[k].force;
            plate->moment_z += partial[k].moment;
        }
        const contact_detail::Frame<T> frame(plate->theta_z);
        const Vec<T> local_force = frame.local(plate->force);
        plate->normal_force = local_force.y;
        plate->friction_force = frame.global({local_force.x,0,local_force.z});
    }
    void resultant() const {
        for (int k=0; k<npartial; ++k) sum_hits(k);
        finish_resultant();
    }
    FHY_HD void advance(double kick, double dt, double uy, double vy, double decay=1) const {
        if (config.free_rz) {
            plate->omega_z = T(decay)*plate->omega_z + T(kick)*plate->moment_z/config.Izz;
            plate->theta_z += T(dt)*plate->omega_z;
        } else plate->omega_z = 0;
        plate->uy = T(uy);
        plate->vy = T(vy);
    }
};

template<class T>
struct ContactData {
    RigidPlate<T> config;
    std::vector<contact_detail::Quad> quad;
    std::vector<int> node, ptr, corner;
    std::vector<contact_detail::Range> range;
    std::vector<contact_detail::Bucket> buckets;
    std::vector<contact_detail::Hit<T>> hits;
    std::vector<contact_detail::Resultant<T>> partial;

    void init(ContactHistory<T>& history) const {
        if (history.friction.empty()) history.friction.resize(hits.size());
        if (history.reverse_host.empty()) history.reverse_host.resize(buckets.size(),-1);
        if (history.friction.size() != hits.size() || history.reverse_host.size() != buckets.size())
            throw std::invalid_argument("Incompatible contact history");
    }
    template<class Map>
    ContactView<T> view(ContactHistory<T>& history, Map& map) {
        return {int(hits.size()),int(node.size()),int(quad.size()),int(buckets.size()),
                config,map.scalar(history.plate),map(history.friction),map(quad),
                map(node),map(ptr),map(corner),map(range),map(buckets),map(hits),
                map(history.reverse_host),int(partial.size()),map(partial)};
    }
};

// Retain the upper neighbor on potential erosion surfaces. Both search
// directions use the same live adjacency, including newly exposed faces.
template<class T>
ContactData<T> make_contact(const Mesh<T>& mesh, const RigidPlate<T>& config,
                            bool erosion = true) {
    config.validate();
    mesh.validate();
    const int ne = mesh.element_count(), nn = mesh.node_count();
    const int faces[6][4] = {{0,3,2,1},{4,5,6,7},{0,1,5,4},
                             {3,7,6,2},{0,4,7,3},{1,2,6,5}};
    ContactData<T> d;
    d.config = config;
    std::vector<int> degree(nn);
    auto position = [&](int n) { return Vec<T>{mesh.X0[n],mesh.Y0[n],mesh.Z0[n]}; };
    for (int e = 0; e < ne; ++e) {
        for (const auto& face : faces) {
            contact_detail::Quad q{e,{}};
            for (int a = 0; a < 4; ++a) q.n[a] = mesh.nodes[face[a]*ne+e];
            const auto a = position(q.n[2])-position(q.n[0]);
            const auto b = position(q.n[3])-position(q.n[1]);
            if (cross(a,b).y <= 0) continue;
            const int n = q.n[0];
            for (int j = mesh.node_corner_ptr[n]; j < mesh.node_corner_ptr[n+1]; ++j) {
                const int other = mesh.node_corner_idx[j]%ne;
                if (other == e) continue;
                int count = 0;
                for (int k = 0; k < 8; ++k) {
                    const int m = mesh.nodes[k*ne+other];
                    if (m == q.n[1] || m == q.n[2] || m == q.n[3]) ++count;
                }
                if (count == 3) { q.above = other; break; }
            }
            if (q.above < 0 || erosion) {
                if (d.quad.size() >= INT_MAX/4) throw std::length_error("Too many contact faces");
                d.quad.push_back(q);
                for (int m : q.n) ++degree[m];
            }
        }
    }
    d.ptr.push_back(0);
    for (int n = 0; n < nn; ++n) if (degree[n]) {
        d.node.push_back(n);
        d.ptr.push_back(d.ptr.back()+degree[n]);
        degree[n] = d.ptr[d.ptr.size()-2];
    }
    d.corner.resize(d.ptr.back());
    for (int q = 0; q < int(d.quad.size()); ++q)
        for (int a = 0; a < 4; ++a)
            d.corner[degree[d.quad[q].n[a]]++] = 4*q+a;
    const int nb = (config.nx+1)*(config.nz+1);
    if (d.node.size()+nb > INT_MAX) throw std::length_error("Too many contact points");
    d.buckets.resize(nb);
    d.hits.resize(nb+d.node.size());
    d.range.resize(d.quad.size());
    d.partial.resize((d.hits.size()+127)/128);
    return d;
}

} // namespace fhy
