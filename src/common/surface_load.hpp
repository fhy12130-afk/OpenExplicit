#pragma once

#include "conwep_blast.hpp"
#include "mesh.hpp"
#include "shell.hpp"
#include <cstdint>
#include "rigid_body.hpp"
#include <climits>
#include <cmath>
#include <stdexcept>

namespace fhy {

// Node numbers are local. The combined node space puts beam nodes after
// solid nodes. The fourth index of a triangle repeats the third.
struct SurfaceLoad {
    enum class Kind { Pressure, BlastWave, Impedance };
    Kind kind=Kind::Pressure;
    int node[4]{};
    int history=-1; // curve or charge
    int body=-1; // nonnegative indexes a rigid body and its local mass points
    double scale=1, start=0;
    bool normal=true, shear=true;
};
struct NodeLoad {
    int node, axis, history;
    double scale;
};
struct AppliedLoads {
    std::vector<TimeCurve> curves;
    std::vector<Blast> blasts;
    std::vector<SurfaceLoad> faces;
    std::vector<NodeLoad> nodes;
};

namespace structural_detail {

struct PressureLaw {
    Curve curve{};
    int pulse=-1;
    double scale=1, start=0;
    FHY_HD double value(const BlastPulse* waves, const TimePoint* data, double t) const {
        if (pulse>=0) return scale*waves[pulse].pressure(t);
        return t<start ? 0. : scale*curve.value(data,t-start);
    }
};
struct Surface {
    int node[4], count, first, end;
    PressureLaw pressure;
    double zp=0, zs=0;
    bool shell=false;
};
struct RigidSurface {
    Vec<double> center, area;
    PressureLaw pressure;
    int body;
};
struct LoadEntry {
    int face=-1, axis=0;
    Curve curve{};
    double scale=1;
};

template<class T>
FHY_HD inline Vec<double> area_vector(const int* a, const Vec<T>* x, const Vec<T>* u) {
    const auto diff=[&](int i, int j) {
        auto v=x[a[i]]-x[a[j]];
        if (u) v=v+(u[a[i]]-u[a[j]]);
        return Vec<double>{double(v.x),double(v.y),double(v.z)};
    };
    // Sum of the oriented areas of triangles 124 and 234.
    return cross(diff(2,0),diff(3,1))*.5;
}

struct LoadResult { Vec<double> force{}, torque{}; };

struct LoadView {
    const Surface* faces;
    const BlastPulse* pulses;
    const int *owners, *ptr, *active;
    const LoadEntry* entries;
    LoadResult* loads;
    int count;
    const RigidSurface* rigid;
    const int* rigid_ptr;

    FHY_HD LoadResult on_body(int i, const double* q, Vec<double> center,
                              const TimePoint* data, double t) const {
        LoadResult out{};
        if (rigid_ptr) for (int j=rigid_ptr[i]; j<rigid_ptr[i+1]; ++j) {
            const auto& a=rigid[j];
            const auto force=rigid_detail::rotate(q,a.area)*(-a.pressure.value(pulses,data,t));
            out.force=out.force+force;
            out.torque=out.torque+cross(rigid_detail::rotate(q,a.center-center),force);
        }
        return out;
    }

    // One work item owns all loads on its node, in deck order. Re-evaluate
    // impedance before each half-kick using the velocity at that instant.
    template<class T>
    FHY_HD void evaluate(int k, const Vec<T>* x, const Vec<T>* u, const Vec<T>* v,
                         const unsigned char* alive, const Vec<T>* bx, const Vec<T>* bu,
                         const unsigned char* shell_alive, const TimePoint* data, double t) const {
        const int i=active[k];
        LoadResult out{};
        for (int j=ptr[i]; j<ptr[i+1]; ++j) {
            const auto& entry=entries[j];
            if (entry.face<0) {
                auto& r=entry.axis<3 ? out.force : out.torque;
                const int axis=entry.axis%3;
                (axis==0 ? r.x : axis==1 ? r.y : r.z)+=entry.scale*entry.curve.value(data,t);
                continue;
            }
            const auto& face=faces[entry.face];
            bool live=face.first==face.end;
            const auto* flags=face.shell ? shell_alive : alive;
            for (int a=face.first; a<face.end && !live; ++a) live=flags[owners[a]]!=0;
            if (!live) continue;
            const auto area=face.shell ? area_vector(face.node,bx,bu) : area_vector(face.node,x,u);
            if (face.zp || face.zs) {
                const double A=sqrt(dot(area,area));
                if (!(A>0)) continue;
                const auto n=area*(1/A);
                const Vec<double> vel{double(v[i].x),double(v[i].y),double(v[i].z)};
                const auto normal=n*dot(vel,n);
                out.force=out.force-(normal*face.zp+(vel-normal)*face.zs)*(A/face.count);
            } else {
                out.force=out.force-area*(face.pressure.value(pulses,data,t)/face.count);
            }
        }
        loads[i]=out;
    }
};

// Local face tests avoid building a map of every face in a large mesh.
// A triangular load may also cover half of a quadrilateral.
inline bool is_face(int count, int mask) {
    if (count==4) return true;
    const int hex[]={15,240,51,204,153,102};
    const int wedge[]={7,56,27,54,45};
    const auto* f=count==8 ? hex : wedge;
    for (int i=0; i<(count==8 ? 6 : 5); ++i)
        if ((f[i]&mask)==mask) return true;
    return false;
}

struct LoadWorkspace {
    std::vector<Surface> faces;
    std::vector<int> owners, ptr, active;
    std::vector<LoadEntry> entries;
    std::vector<LoadResult> loads;
    std::vector<RigidSurface> rigid;
    std::vector<int> rigid_ptr;

    template<class T>
    void setup(const AppliedLoads& a, const Mesh<T>& mesh, const std::vector<Vec<T>>& bx,
               const std::vector<ShellElement<T>>& shells, const std::vector<int>& shell_ptr,
               const std::vector<int>& shell_idx, const std::vector<Vec<T>>& x,
               const std::vector<Material<T>>& materials, const std::vector<int>& ids,
               const std::vector<RigidBodySpec>& bodies, std::vector<TimePoint>& data, std::vector<BlastPulse>& pulses, bool restart) {
        int next_pulse=0;
        if (a.faces.empty() && a.nodes.empty()) return;
        const int ns=mesh.node_count(), es=mesh.element_count(), nn=ns+int(bx.size());
        if (a.nodes.size()>INT_MAX || a.faces.size()>(INT_MAX-a.nodes.size())/4)
            throw std::length_error("Too many loads");
        std::vector<Curve> curves;
        for (const auto& f : a.curves) {
            if (f.empty()) throw std::invalid_argument("Empty load curve");
            curves.push_back(append(data,f));
        }
        loads.resize(nn);
        ptr.resize(std::size_t(nn)+1);
        for (const auto& l : a.nodes) {
            if (l.node<0 || l.node>=nn || l.axis<0 || l.axis>=(l.node<ns ? 3 : 6))
                throw std::invalid_argument("Invalid load node or axis");
            ++ptr[l.node+1];
        }
        for (const auto& p : a.faces) {
            Surface f{};
            f.shell=p.body<0 && p.node[0]>=ns;
            f.count=p.node[3]==p.node[2] ? 3 : 4;
            f.pressure.scale=p.scale; f.pressure.start=p.start;
            std::copy_n(p.node,4,f.node);
            Vec<double> center{}, coord[4];
            for (int j=0; j<f.count; ++j) {
                const int n=f.node[j];
                if (n<0 || std::find(f.node,f.node+j,n)!=f.node+j)
                    throw std::invalid_argument("Invalid segment connectivity");
                if (p.body>=0) coord[j]=bodies.at(p.body).points.at(n).x;
                else {
                    if (n>=nn || (n>=ns)!=f.shell) throw std::invalid_argument("Invalid segment node");
                    ++ptr[n+1];
                    coord[j]=rigid_detail::fp64(f.shell ? bx[n-ns] : x[n]);
                }
                center=center+coord[j];
            }
            center=center*(1./f.count);
            const auto area=cross(coord[2]-coord[0],coord[f.count-1]-coord[1])*.5;
            if (!(dot(area,area)>0)) throw std::invalid_argument("Zero segment area");
            if (p.kind==SurfaceLoad::Kind::BlastWave) {
                f.pressure.pulse=next_pulse++;
                if (!restart) pulses[f.pressure.pulse]=make_blast_pulse(a.blasts.at(p.history),center,area);
            } else if (p.kind==SurfaceLoad::Kind::Pressure) f.pressure.curve=curves.at(p.history);
            if (p.body>=0) {
                if (p.kind==SurfaceLoad::Kind::Impedance)
                    throw std::invalid_argument("NRB requires deformable solid nodes");
                rigid.push_back({center,area,f.pressure,p.body});
                continue;
            }
            f.first=int(owners.size());
            if (f.shell) {
                if (p.kind==SurfaceLoad::Kind::Impedance)
                    throw std::invalid_argument("NRB requires deformable solid nodes");
                for (int& n : f.node) n-=ns;
                const int n=f.node[0];
                for (int j=shell_ptr[n]; j<shell_ptr[n+1]; ++j) {
                    const int e=shell_idx[j]/4;
                    const auto& shell=shells[e];
                    int found=0;
                    for (int k=0; k<shell.count; ++k)
                        for (int b=0; b<f.count; ++b) found+=shell.node[k]==f.node[b];
                    if (found==f.count) owners.push_back(e);
                }
                if (owners.size()==std::size_t(f.first))
                    throw std::invalid_argument("Segment has no shell face");
            }
            const int n=f.node[0];
            if (!f.shell) for (int j=mesh.node_corner_ptr[n]; j<mesh.node_corner_ptr[n+1]; ++j) {
                const int e=mesh.node_corner_idx[j]%es;
                int mask=0, found=0;
                for (int k=0; k<mesh.corners(e); ++k) {
                    const int id=mesh.nodes[k*es+e];
                    for (int b=0; b<f.count; ++b)
                        if (id==f.node[b]) { mask|=1<<k; ++found; }
                }
                if (found==f.count && is_face(mesh.corners(e),mask)) owners.push_back(e);
            }
            if (owners.size()>INT_MAX) throw std::length_error("Too many segment owners");
            f.end=int(owners.size());
            if (p.kind==SurfaceLoad::Kind::Impedance) {
                if (f.end-f.first!=1) throw std::invalid_argument("NRB requires an exterior solid face");
                const auto& m=materials[ids.empty()?0:ids[owners[f.first]]];
                if (p.normal) f.zp=double(m.rho)*m.cp;
                if (p.shear) f.zs=std::sqrt(double(m.rho)*m.shear);
            }
            faces.push_back(f);
        }
        if (!rigid.empty()) {
            std::stable_sort(rigid.begin(),rigid.end(),[](const RigidSurface& l,const RigidSurface& r) {
                return l.body<r.body;
            });
            rigid_ptr.resize(bodies.size()+1);
            for (const auto& face : rigid) ++rigid_ptr[face.body+1];
            for (std::size_t i=1; i<rigid_ptr.size(); ++i) rigid_ptr[i]+=rigid_ptr[i-1];
        }
        for (int i=0; i<nn; ++i) {
            if (ptr[i+1]) active.push_back(i);
            ptr[i+1]+=ptr[i];
        }
        entries.resize(ptr.back());
        auto cursor=ptr;
        for (const auto& l : a.nodes)
            entries[cursor[l.node]++]={-1,l.axis,curves.at(l.history),l.scale};
        for (int i=0; i<int(faces.size()); ++i)
            for (int j=0; j<faces[i].count; ++j)
                entries[cursor[faces[i].node[j]+(faces[i].shell ? ns : 0)]++].face=i;
    }

    template<class Map>
    LoadView view(Map& map, const std::vector<BlastPulse>& pulses) {
        return {map(faces),map(pulses),map(owners),map(ptr),map(active),map(entries),map(loads),
                int(active.size()),map(rigid),map(rigid_ptr)};
    }
};

} // namespace structural_detail
} // namespace fhy
