#pragma once

#include "d3plot_reader.hpp"
#include "database_writer.hpp"
#include <algorithm>
#include <array>
#include <cstdint>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace fhy {
namespace d3plot_detail {

// All offsets and record lengths are in words. Keep each completed frame
// readable, replacing its EOF and padding only when another frame is due.
class Output {
    std::ofstream file;
    unsigned width;

    template<class U> void put(U x) {
        file.write(reinterpret_cast<const char*>(&x),sizeof(x));
    }

public:
    explicit Output(bool dp) : width(dp ? 8 : 4) {
        check_host();
        file.exceptions(std::ios::badbit|std::ios::failbit);
    }
    void open(const std::string& path) { file.open(path,std::ios::binary|std::ios::trunc); }
    void close() { if (file.is_open()) file.close(); }
    void integer(std::int64_t x) {
        if (width==8) put(x);
        else {
            if (x<std::numeric_limits<std::int32_t>::min() || x>std::numeric_limits<std::int32_t>::max())
                throw std::length_error("d3plot integer exceeds I4");
            put(std::int32_t(x));
        }
    }
    void real(double x) {
        if (width==8) put(x);
        else put(float(x));
    }
    void xyz(Vec<double> v) { real(v.x); real(v.y); real(v.z); }
    void zeros(int count) {
        for (int i=0; i<count; ++i) real(0);
    }
    void text(std::string value,unsigned bytes) {
        value.resize(bytes,' ');
        file.write(value.data(),bytes);
    }
    void words(const std::string& value,unsigned count) { text(value,count*width); }
    std::uint64_t position() { return std::uint64_t(std::streamoff(file.tellp()))/width; }
    std::uint64_t padded(std::uint64_t words_before_eof) const {
        return ((words_before_eof/512)+1)*512*width;
    }
    void finish() {
        const auto pos=position();
        real(-999999.);
        const char padding[4096]{};
        file.write(padding,std::streamsize(padded(pos)-(pos+1)*width));
        file.flush();
        file.seekp(std::streamoff(pos*width));
    }
};

struct Node {
    int id, domain; // -1 solid, -2 beam/shell, -3 plate, -4 unused, >=0 body
    std::size_t index;
    Vec<double> x;
};

struct Cell {
    int id, pid, index; // index=-1 for rigid cells
    std::array<int,8> n{};
};

inline Cell solid(int id,int pid,int index,const int* nodes,int count) {
    Cell cell{id,pid,index};
    if (count==6)
        cell.n={nodes[0],nodes[1],nodes[2],nodes[2],nodes[3],nodes[4],nodes[5],nodes[5]};
    else {
        if (count!=4 && count!=8) throw std::invalid_argument("Invalid d3plot solid");
        for (int j=0; j<8; ++j) cell.n[j]=nodes[std::min(j,count-1)];
    }
    return cell;
}

inline Cell shell(int id,int pid,int index,const int* nodes,int count) {
    if (count!=3 && count!=4) throw std::invalid_argument("Invalid d3plot shell");
    return {id,pid,index,{nodes[0],nodes[1],nodes[2],nodes[count-1]}};
}

} // namespace d3plot_detail

template<class T>
class D3plotWriter {
    using V=Vec<double>;
    using Cell=d3plot_detail::Cell;
    using Node=d3plot_detail::Node;
    const StructuralModel<T>& m;
    database_detail::Samples<T> samples;
    std::string base;
    d3plot_detail::Output out;
    std::uint64_t max_bytes, stride=0;
    std::size_t volume=0, previous_volumes=0;
    std::vector<Node> nodes;
    std::vector<int> temperature_index;
    std::vector<Cell> solids, beams, shells;
    std::map<int,int> parts;
    std::vector<V> last_velocity;
    int layers=3, nv2d=0;
    double last_time=0;
    bool closed=false;

    void topology() {
        using database_detail::id;
        using database_detail::fp64;
        const auto& mesh=m.solid;
        const int ns=mesh.node_count(), es=mesh.element_count();
        std::unordered_map<int,std::size_t> lookup;
        auto node=[&](int nid,int domain,std::size_t i,V x) {
            const auto entry=lookup.emplace(nid,nodes.size());
            if (entry.second) nodes.push_back({nid,domain,i,x});
            else if (domain>=0) nodes[entry.first->second]={nid,domain,i,x}; // attached point
            else throw std::invalid_argument("Duplicate d3plot node ID");
        };
        auto sid=[&](int i) { return id(m.solid_node_ids,i); };
        for (int i=0; i<ns; ++i) node(sid(i),-1,i,{mesh.X0[i],mesh.Y0[i],mesh.Z0[i]});
        std::vector<int> bid(m.beam_x.size());
        for (auto pair : m.shared_nodes) bid.at(pair.beam)=sid(pair.solid);
        for (std::size_t i=0; i<bid.size(); ++i) {
            if (bid[i]) {
                // The six-DOF node integrates a shared NID and owns its
                // acceleration even before the first drift.
                auto& shared=nodes[lookup.at(bid[i])];
                shared.domain=-2;
                shared.index=i;
                continue;
            }
            bid[i]=id(m.beam_node_ids,i,ns+1);
            node(bid[i],-2,i,fp64(m.beam_x[i]));
        }
        for (const auto& extra : m.extra_nodes) node(extra.first,-4,0,extra.second);
        for (int e=0; e<es; ++e) {
            int n[8]{};
            for (int j=0; j<mesh.corners(e); ++j) n[j]=sid(mesh.nodes[j*es+e]);
            const int pid=m.solid_part_id.empty() ? 1 : m.solid_part_id.at(e);
            solids.push_back(d3plot_detail::solid(id(m.solid_ids,e),pid,e,n,mesh.corners(e)));
        }
        for (std::size_t e=0; e<m.beams.size(); ++e) {
            const auto& b=m.beams[e];
            const int pid=m.beam_part_id.empty() ? 2 : m.beam_part_id.at(e);
            const int guide=m.beam_guide_ids.empty() ? 0 : m.beam_guide_ids.at(e);
            beams.push_back({id(m.beam_ids,e),pid,int(e),{bid.at(b.a),bid.at(b.b),guide>0 ? guide : 0}});
        }
        for (std::size_t e=0; e<m.discrete.size(); ++e) {
            const auto& b=m.discrete[e];
            const int pid=m.discrete_part_id.empty() ? 4 : m.discrete_part_id.at(e);
            beams.push_back({id(m.discrete_ids,e,int(m.beams.size())+1),pid,int(m.beams.size()+e),
                             {bid.at(b.a),bid.at(b.b)}});
        }
        for (std::size_t e=0; e<m.shells.size(); ++e) {
            const auto& h=m.shells[e];
            int n[4]{};
            for (int j=0; j<h.count; ++j) n[j]=bid.at(h.node[j]);
            const int pid=m.shell_part_id.empty() ? 3 : m.shell_part_id.at(e);
            shells.push_back(d3plot_detail::shell(id(m.shell_ids,e),pid,int(e),n,h.count));
            layers=std::max(layers,h.nip);
        }
        const auto rigid_cells=[&](const RigidMesh& r) {
            for (const auto& c : r.cells) {
                int n[8]{};
                if (c.nodes.size()>8) throw std::invalid_argument("Invalid d3plot rigid cell");
                for (std::size_t j=0; j<c.nodes.size(); ++j) n[j]=r.node_ids.at(c.nodes[j]);
                const int count=int(c.nodes.size());
                if (c.vtk_type==3) beams.push_back({c.eid,c.pid,-1,{n[0],n[1]}});
                else if (c.vtk_type==5 || c.vtk_type==9)
                    shells.push_back(d3plot_detail::shell(c.eid,c.pid,-1,n,count));
                else solids.push_back(d3plot_detail::solid(c.eid,c.pid,-1,n,count));
            }
        };
        int next=ns+int(bid.size());
        for (std::size_t i=0; i<m.rigid_bodies.size(); ++i) {
            const auto& b=m.rigid_bodies[i];
            const RigidMesh empty;
            const auto& r=m.rigid_meshes.empty() ? empty : m.rigid_meshes.at(i);
            for (std::size_t j=0; j<b.points.size(); ++j) {
                const int nid=id(r.node_ids,j,next+1);
                if (nid>0) node(nid,int(i),j,b.points[j].x);
            }
            next+=int(b.points.size());
            rigid_cells(r);
        }
        const auto& plate=m.plate_mesh;
        for (std::size_t j=0; j<plate.points.size(); ++j)
            node(id(plate.node_ids,j,next+1),-3,j,plate.points[j]);
        rigid_cells(plate);

        // Use one shared sorted node table for all three element families.
        const auto by_id=[](const auto& a,const auto& b) { return a.id<b.id; };
        std::sort(nodes.begin(),nodes.end(),by_id);
        for (std::size_t j=0; j<nodes.size(); ++j) lookup.at(nodes[j].id)=j+1;
        // Mechanical ownership may change at a shared beam or rigid node.
        // Temperature always follows its original solid NID.
        if (m.multiphysics.thermal()) {
            temperature_index.assign(nodes.size(),-1);
            for (int i=0; i<ns; ++i) temperature_index[lookup.at(sid(i))-1]=i;
        }
        // Only emitted cells own material slots. In particular, an unassigned
        // point mass (PID 0) must not shift all IX material indices by one:
        // vtkLSDynaReader sizes the table from NUMMAT8 + NUMMAT2 + NUMMAT4.
        // Energy from nodal masses and cell-free bodies remains in en.all.
        auto number=[&](auto& cells) {
            std::sort(cells.begin(),cells.end(),by_id);
            std::set<int> pids;
            for (auto& cell : cells) {
                parts[cell.pid]=0;
                pids.insert(cell.pid);
                for (auto& n : cell.n) if (n) n=int(lookup.at(n));
            }
            return int(pids.size());
        };
        const auto np8=number(solids), np2=number(beams), np4=number(shells);
        int order=0;
        for (auto& part : parts) part.second=++order;
        geometry(np8,np2,np4);
    }

    void geometry(int np8,int np2,int np4) {
        const std::int64_t nn=std::int64_t(nodes.size()), ns=std::int64_t(solids.size());
        const std::int64_t nb=std::int64_t(beams.size()), nq=std::int64_t(shells.size());
        const auto np=std::int64_t(parts.size()), n=nn+ns+nb+nq, global=6+7*np;
        auto title=m.title.empty() ? std::string("OpenExplicit 1.9.0") : m.title;
        for (char& c : title) if (c<32 || static_cast<unsigned char>(c)>126) c='?';
        nv2d=7*layers+12; // no shell strain block (ISTRN=0)
        const int it=m.multiphysics.thermal() ? 1 : 0;
        stride=std::uint64_t(1+global+(9+it)*nn+7*ns+6*nb+nv2d*nq+ns+nb+nq);
        out.open(base);
        out.words(title.substr(0,40),10);
        out.integer(std::time(nullptr)); out.integer(1);
        out.integer(-971000190); out.words(" R12",1); out.real(960.);
        std::int64_t h[64]{};
        h[15]=4; h[16]=nn; h[17]=6; h[18]=global; h[19]=it;
        h[20]=h[21]=h[22]=1;
        h[23]=ns; h[24]=np8; h[27]=7;
        h[28]=nb; h[29]=np2; h[30]=6;
        h[31]=nq; h[32]=np4; h[33]=nv2d;
        h[36]=-10000-layers; h[39]=16+n+3*np; h[42]=7*layers+1;
        h[43]=h[44]=h[45]=h[46]=1000;
        h[51]=np; h[53]=1;
        for (int j=15; j<64; ++j) out.integer(h[j]);
        for (auto point : nodes) {
            point.x.y+=m.solid.origin_y;
            out.xyz(point.x);
        }
        auto cells=[&](const auto& table,int count) {
            for (const auto& c : table) {
                for (int j=0; j<count; ++j) out.integer(c.n[j]);
                out.integer(parts.at(c.pid));
            }
        };
        cells(solids,8); cells(beams,5); cells(shells,4);

        // Negative NSORT selects the 16-word arbitrary-numbering header.
        // NORDER and NSRMU coincide because our internal PIDs are sorted.
        const std::int64_t narbs[]={-1,1+nn,1+nn+ns,1+nn+ns+nb,1+n,
                                    nn,ns,nb,nq,0,1+n,1+n+np,1+n+2*np,np,0,np};
        for (auto v : narbs) out.integer(v);
        const auto ids=[&](const auto& table) { for (const auto& item : table) out.integer(item.id); };
        ids(nodes); ids(solids); ids(beams); ids(shells);
        for (int j=0; j<2; ++j) for (auto part : parts) out.integer(part.first);
        for (auto part : parts) out.integer(part.second);
        out.real(-999999.);
        out.integer(90001); out.integer(np);
        for (auto part : parts) {
            out.integer(part.first);
            out.text("Part "+std::to_string(part.first),72);
        }
        out.integer(90000); out.text(title,72);
        out.finish();
        out.close();
    }

    void global(const StructuralState<T>& s) {
        auto en=samples.energy(s);
        out.real(en.all.ke); out.real(en.all.ie); out.real(en.total);
        out.xyz(en.all.velocity());
        for (auto p : parts) out.real(en.parts[p.first].ie);
        for (auto p : parts) out.real(en.parts[p.first].ke);
        for (auto p : parts) out.xyz(en.parts[p.first].velocity());
        for (auto p : parts) out.real(en.parts[p.first].mass);
        for (auto p : parts) out.real(en.parts[p.first].hg);
    }

    void nodal(const StructuralState<T>& s,bool eigenmode) {
        using database_detail::fp64;
        const auto& db=s.dynamics;
        std::vector<V> v(nodes.size()), a(nodes.size());
        for (std::size_t j=0; j<nodes.size(); ++j) {
            const auto& n=nodes[j];
            const auto i=n.index;
            PointMotion motion{};
            if (n.domain==-1 || n.domain==-2) {
                const bool solid=n.domain==-1;
                motion=solid ? PointMotion{fp64(s.solid_u[i]),fp64(s.solid_v[i])}
                             : PointMotion{fp64(s.beam_u[i]),fp64(s.beam_v[i])};
                if (eigenmode) motion.v={};
                else if (m.database.enabled && !db.nodes.empty())
                    a[j]=db.nodes.at(i+(solid ? 0 : m.solid.X0.size())).acceleration;
                else if (!last_velocity.empty() && s.step.time>last_time)
                    a[j]=(motion.v-last_velocity[j])*(1./(s.step.time-last_time));
            } else if (n.domain==-3) {
                if (eigenmode) {
                    const auto& p=s.contact.plate;
                    motion.u=V{0,p.uy,0}+cross(V{0,0,p.theta_z},n.x-fp64(m.plate.center));
                } else motion=plate_point_motion(m,s,n.x);
                if (!eigenmode && !db.previous.empty()) a[j]=db.previous.at(m.rigid_bodies.size()).acceleration(
                    n.x-fp64(m.plate.center),motion.v);
            } else if (n.domain>=0) {
                const auto body=std::size_t(n.domain);
                if (eigenmode) {
                    // A mode is a linear displacement field, including on
                    // the slave points of a rotating rigid body.
                    const auto& b=s.rigid_bodies.at(body);
                    const auto arm=structural_detail::rigid_detail::rotate(b.q,n.x-s.rigid_centers.at(body));
                    motion.u=b.u_cm+cross(b.angle,arm);
                } else motion=rigid_point_motion(m,s,body,n.x);
                if (!eigenmode && !db.previous.empty())
                    a[j]=db.previous.at(body).acceleration(n.x-s.rigid_centers.at(body),motion.v);
            }
            auto x=n.x+motion.u;
            x.y+=m.solid.origin_y;
            out.xyz(x);
            v[j]=motion.v;
        }
        // On disk IU precedes IT despite their reverse header order.
        for (int i:temperature_index) out.real(eigenmode || i<0 ? 0. : double(s.node_temp[i]));
        for (auto speed : v) out.xyz(speed);
        for (auto accel : a) out.xyz(accel);
        if (!eigenmode && (!m.database.enabled || db.nodes.empty())) last_velocity=std::move(v);
    }

    void shell_state(const StructuralState<T>& s,int i) {
        if (i<0 || !s.shell_alive[i]) { out.zeros(nv2d); return; }
        const auto& e=m.shells[i];
        const auto& h=s.shell_state[i];
        Vec<T> x[4]{};
        for (int j=0; j<e.count; ++j) x[j]=m.beam_x[e.node[j]]+s.beam_u[e.node[j]];
        const shell_detail::Geometry<T> g(x,e.count);
        // Global stresses: mid, inner, outer, then remaining section points.
        // NIP=2 has no middle station, so use its symmetric mean.
        const int mid=e.nip/2;
        const auto law=m.shell_jc.find(i);
        const auto scalar=[&](int k) {
            if (law!=m.shell_jc.end() && law->second.deletable())
                return s.ext_value(m.solid.element_count()+int(m.beams.size())+i,k,1);
            return shell_point(m,s,i,k).epsp;
        };
        const auto write_layer=[&](int k,bool average=false) {
            auto p=shell_point(m,s,i,k);
            p.epsp=scalar(k);
            if (average) {
                for (int j=0; j<6; ++j) p.stress[j]=T(.5)*(p.stress[j]+shell_point(m,s,i,0).stress[j]);
                p.epsp=T(.5)*(p.epsp+scalar(0));
            }
            const auto& r=g.frame;
            rotate_tensor(p.stress,{r.x.x,r.y.x,r.z.x},{r.x.y,r.y.y,r.z.y},{r.x.z,r.y.z,r.z.z});
            for (T value : p.stress) out.real(value);
            out.real(p.epsp);
        };
        write_layer(mid,e.nip==2); write_layer(0); write_layer(e.nip-1);
        for (int j=1; j<e.nip-1; ++j) if (j!=mid) write_layer(j);
        out.zeros(7*(layers-std::max(e.nip,3)));

        const auto laminate=m.laminates.find(i);
        const int global=m.solid.element_count()+int(m.beams.size())+i;
        const bool rubber=m.shell_rubber.count(i)!=0;
        double current_thickness=0.;
        V bending{}, shear{}, membrane{};
        for (int k=0; k<e.nip; ++k) {
            const auto q=shell_rule(m,i,k);
            const double thickness=rubber ? e.h*double(s.ext_value(global,k,8)) : double(e.h);
            current_thickness+=.5*thickness*q.w;
            const auto point=shell_point(m,s,i,k);
            if (e.mat.failed(point.epsp)) continue;
            const auto& p=point.stress;
            const double w=.5*thickness*q.w;
            const auto f=V{p[0],p[1],p[3]}*w;
            bending=bending+f*(.5*thickness*q.z);
            if (laminate!=m.laminates.end()) {
                const auto history=s.point(global,Laminate::slots).ip(k);
                bending=bending+ply_detail::intrinsic(laminate->second.layers[k],history)*w;
            }
            membrane=membrane+f;
            shear=shear+V{p[5],p[4],0}*(w*std::sqrt(e.shrf));
        }
        out.xyz(bending); out.real(shear.x); out.real(shear.y); out.xyz(membrane);
        out.real(rubber ? current_thickness : e.h); out.zeros(2);
        const auto& d=s.dynamics;
        const double work=d.shells.empty() ? 0. : d.shells.at(i)-(d.hg.empty() ? 0. : d.hg.at(i));
        out.real(h.area>0 ? work/(h.area*e.h) : 0.);
    }

    void elements(const StructuralState<T>& s,bool eigenmode) {
        for (const auto& cell : solids) {
            const int i=cell.index;
            if (eigenmode || i<0) { out.zeros(7); continue; }
            const auto& h=s.solid_state[i];
            const auto& cfg=m.material(i);
            for (T v : h.stress) out.real(v);
            out.real(cfg.material==MaterialModel::KCConcrete ? kc_delta(cfg.kc,h.kc.lam) :
                     cfg.material==MaterialModel::CSCM ? h.cscm.damage : solid_scalar(m,s,i));
        }
        for (const auto& cell : beams) {
            const int i=cell.index;
            if (eigenmode || i<0) out.zeros(6);
            else if (std::size_t(i)<m.beams.size()) {
                // OpenExplicit local beam order: N, S_s, S_t, M_r, M_s, M_t.
                for (double v : samples.beam_resultants(s,i)) out.real(v);
            } else {
                out.real(s.discrete_state[std::size_t(i)-m.beams.size()].force);
                out.zeros(5);
            }
        }
        for (const auto& cell : shells) shell_state(s,eigenmode ? -1 : cell.index);
        // The deletion order differs from the stress order: shell before beam.
        const auto flags=[&](const auto& table,const auto& alive) {
            for (const auto& cell : table) {
                const auto i=cell.index;
                out.real(i<0 || std::size_t(i)>=alive.size() || alive[i] ? 1. : 0.);
            }
        };
        flags(solids,s.solid_alive); flags(shells,s.shell_alive); flags(beams,s.beam_alive);
    }

public:
    explicit D3plotWriter(const std::string& path,const StructuralModel<T>& model,
                          bool dp=false,std::uint64_t max_volume_bytes=1073741824)
        : m(model),samples(model),base(path),out(dp),max_bytes(max_volume_bytes) {
        if (!max_bytes || path.empty()) throw std::invalid_argument("Invalid d3plot path or volume size");
        const auto dir=std::filesystem::path(base).parent_path();
        if (!dir.empty()) std::filesystem::create_directories(dir);
        // A numbered sibling might be a deck or an unrelated result. Only
        // reuse a complete family with recognizable state records and EOFs.
        if (std::filesystem::exists(d3plot_detail::volume(base,1))) {
            previous_volumes=D3plotReader(base).last_volume();
            for (std::size_t i=1; i<=previous_volumes; ++i) {
                const auto file=d3plot_detail::volume(base,i);
                if (std::filesystem::is_symlink(file) || !std::filesystem::is_regular_file(file))
                    throw std::invalid_argument("Not a regular d3plot volume: "+file);
            }
        }
        topology();
    }

    // A d3eigv family can contain independent modes at the same frequency.
    // Only coordinates and deletion flags represent modal data. Leave the
    // transient fields zero instead of reporting the preload in every mode.
    void write(const StructuralState<T>& s,bool eigenmode=false) {
        if (closed || !std::isfinite(s.step.time) || (volume && s.step.time<last_time))
            throw std::invalid_argument("Invalid d3plot frame time or closed writer");
        if (!eigenmode && volume && s.step.time==last_time) return; // sw2 on a scheduled frame
        if (s.solid_state.size()!=m.solid.nodes.size()/8 || s.solid_alive.size()!=s.solid_state.size() ||
            (!eigenmode && s.node_temp.size()!=(m.multiphysics.thermal() ? m.solid.X0.size() : 0)) ||
            s.solid_u.size()!=m.solid.X0.size() || s.solid_v.size()!=m.solid.X0.size() ||
            s.beam_u.size()!=m.beam_x.size() || s.beam_v.size()!=m.beam_x.size() ||
            s.beam_omega.size()!=m.beam_x.size() || s.beam_state.size()!=m.beams.size() ||
            s.beam_alive.size()!=m.beams.size() || s.shell_state.size()!=m.shells.size() ||
            s.shell_alive.size()!=m.shells.size() || s.discrete_state.size()!=m.discrete.size() ||
            s.rigid_bodies.size()!=m.rigid_bodies.size())
            throw std::invalid_argument("Inconsistent structural fields for d3plot");
        if (!volume || out.padded(out.position()+stride)>max_bytes) {
            out.close();
            const auto file=d3plot_detail::volume(base,++volume);
            if (volume>previous_volumes && std::filesystem::exists(file))
                throw std::invalid_argument("Existing file in d3plot family: "+file);
            out.open(file);
        }
        const auto start=out.position();
        out.real(s.step.time);
        if (eigenmode) out.zeros(6+7*int(parts.size()));
        else global(s);
        nodal(s,eigenmode); elements(s,eigenmode);
        if (out.position()!=start+stride) throw std::logic_error("Incorrect d3plot state length");
        out.finish();
        last_time=s.step.time;
    }

    void close() {
        if (closed) return;
        out.close();
        // Never mix a shorter rerun with old trailing frames. Preserve
        // surplus files under non-family names without overwriting backups.
        for (auto i=volume+1; i<=previous_volumes; ++i) {
            const auto file=d3plot_detail::volume(base,i);
            auto backup=file+".previous";
            while (std::filesystem::exists(backup)) backup+=".previous";
            std::filesystem::rename(file,backup);
        }
        closed=true;
    }
};

} // namespace fhy
