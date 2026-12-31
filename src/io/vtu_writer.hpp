#pragma once

#include "vtk_writer.hpp"
#include "common/mesh_quality.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace fhy {
namespace vtu_detail {

enum ElementKind : std::int32_t {
    Solid=1, Shell=2, Beam=3, Cable=4, Discrete=5, Rigid=6
};

inline std::int32_t index32(std::size_t n) {
    if (n>std::size_t(std::numeric_limits<std::int32_t>::max()))
        throw std::length_error("VTU connectivity exceeds Int32");
    return static_cast<std::int32_t>(n);
}

inline int external_id(const std::vector<int>& ids,std::size_t i) {
    return ids.empty() ? index32(i+1) : ids.at(i);
}

// One contiguous block per array. Offsets are byte positions relative to
// the first byte AFTER the underscore and include all previous size words.
struct Block {
    const void* data;
    std::uint64_t bytes;
};

template<class T>
struct GridData {
    using V=Vec<double>;
    std::vector<double> points, cfl_dt, jacobian, aspect;
    std::vector<T> displacement, velocity, pressure, mises, damage, axial;
    std::vector<std::int32_t> connectivity, offsets, part, eid, kind;
    std::vector<std::uint8_t> types, alive;
    double origin_y;

    explicit GridData(const Mesh<T>& m,std::size_t additional=0) : origin_y(m.origin_y) {
        if (!m.X0.empty() || !m.nodes.empty()) m.validate();
        const auto n=3*(m.X0.size()+additional);
        points.reserve(n);
        displacement.reserve(n);
        velocity.reserve(n);
        connectivity.reserve(m.node_corner_idx.size());
    }

    std::int32_t add_point(V x,V u,V v) {
        const auto i=index32(points.size()/3);
        // Preserve a large translated Y datum even on FP32 solves. There is
        // deliberately no deformation display factor anywhere in this API.
        points.push_back(x.x+u.x);
        points.push_back(origin_y+x.y+u.y);
        points.push_back(x.z+u.z);
        displacement.push_back(T(u.x)); displacement.push_back(T(u.y)); displacement.push_back(T(u.z));
        velocity.push_back(T(v.x)); velocity.push_back(T(v.y)); velocity.push_back(T(v.z));
        return i;
    }

    void finish_cell(int type,int id,ElementKind domain,const vtk_detail::Cell& data,double force=0) {
        offsets.push_back(index32(connectivity.size()));
        types.push_back(static_cast<std::uint8_t>(type));
        part.push_back(data.part);
        eid.push_back(id);
        kind.push_back(domain);
        alive.push_back(static_cast<std::uint8_t>(data.alive));
        pressure.push_back(T(data.pressure));
        mises.push_back(T(data.mises));
        damage.push_back(T(data.damage));
        axial.push_back(data.alive ? T(force) : T(0));
    }

    void add_solid(const Mesh<T>& m,int e,int id,const vtk_detail::Cell& data) {
        const int count=m.corners(e);
        for (int a=0; a<count; ++a) connectivity.push_back(m.nodes[a*m.element_count()+e]);
        finish_cell(count==8 ? 12 : count==6 ? 13 : 10,id,Solid,data);
    }

    void write(const std::string& path,const StructuralState<T>* state=nullptr) const {
        static_assert(sizeof(double)==8 && sizeof(float)==4,"VTU requires Float64 and Float32");
        const std::uint16_t word=1;
        if (*reinterpret_cast<const unsigned char*>(&word)!=1)
            throw std::runtime_error("Raw VTU output requires a little-endian host");
        std::ofstream out(path,std::ios::binary);
        if (!out) throw std::runtime_error("Cannot create VTU file "+path);
        out.imbue(std::locale::classic());
        std::uint64_t offset=0;
        std::vector<Block> blocks;
        auto array=[&](const char* name,const char* type,const auto& values,int components=1,bool field=false) {
            const auto bytes=std::uint64_t(values.size())*sizeof(values[0]);
            out << "        <DataArray type=\"" << type << "\" Name=\"" << name
                << "\" NumberOfComponents=\"" << components << "\"";
            if (field) out << " NumberOfTuples=\"1\"";
            out << " format=\"appended\" offset=\"" << offset << "\"/>\n";
            blocks.push_back({values.data(),bytes});
            offset+=sizeof(bytes)+bytes;
        };
        const char* real=sizeof(T)==4 ? "Float32" : "Float64";
        const std::vector<double> scale{1.0};
        out << "<?xml version=\"1.0\"?>\n"
               "<VTKFile type=\"UnstructuredGrid\" version=\"1.0\" byte_order=\"LittleEndian\" header_type=\"UInt64\">\n"
               "  <UnstructuredGrid>\n"
               "    <FieldData>\n"
               "      <!-- deformation_scale = 1.0 -->\n";
        array("deformation_scale","Float64",scale,1,true);
        out << "    </FieldData>\n"
               "    <Piece NumberOfPoints=\"" << points.size()/3 << "\" NumberOfCells=\"" << types.size() << "\">\n"
               "      <PointData>\n";
        array("displacement",real,displacement,3);
        array("velocity",real,velocity,3);
        // Solid nodes form the first contiguous point range. A shared NID
        // keeps its value, points solely in other domains have zero scalar.
        std::vector<T> temp, pore;
        const auto scalar=[&](const char* name,const std::vector<T>& values,std::vector<T>& padded) {
            if (values.empty()) return;
            if (values.size()==points.size()/3) array(name,real,values);
            else {
                padded=values;
                padded.resize(points.size()/3);
                array(name,real,padded);
            }
        };
        if (state) {
            scalar("temperature_k",state->node_temp,temp);
            scalar("pore_pressure_pa",state->node_pore_pressure,pore);
        }
        out << "      </PointData>\n      <CellData>\n";
        array("part_id","Int32",part);
        array("element_id","Int32",eid);
        array("element_kind","Int32",kind);
        array("alive","UInt8",alive);
        array("pressure_pa",real,pressure);
        array("von_mises_pa",real,mises);
        array("damage_or_epsp",real,damage);
        array("axial_force_n",real,axial);
        if (!cfl_dt.empty()) {
            array("cfl_dt_s","Float64",cfl_dt);
            array("min_jacobian","Float64",jacobian);
            array("aspect_ratio","Float64",aspect);
        }
        out << "      </CellData>\n      <Points>\n";
        array("Points","Float64",points,3);
        out << "      </Points>\n      <Cells>\n";
        array("connectivity","Int32",connectivity);
        array("offsets","Int32",offsets);
        array("types","UInt8",types);
        out << "      </Cells>\n    </Piece>\n  </UnstructuredGrid>\n  <AppendedData encoding=\"raw\">_";
        for (const auto& block : blocks) {
            out.write(reinterpret_cast<const char*>(&block.bytes),sizeof(block.bytes));
            if (block.bytes) out.write(static_cast<const char*>(block.data),std::streamsize(block.bytes));
        }
        out << "\n  </AppendedData>\n</VTKFile>\n";
        out.close();
        if (!out) throw std::runtime_error("VTU write failed "+path);
    }
};

inline std::string xml_attribute(const std::string& s) {
    std::string out;
    for (char c : s) {
        if (c=='&') out+="&amp;";
        else if (c=='<') out+="&lt;";
        else if (c=='>') out+="&gt;";
        else if (c=='"') out+="&quot;";
        else if (static_cast<unsigned char>(c)<32) throw std::invalid_argument("Control character in PVD path");
        else out+=c;
    }
    return out;
}

} // namespace vtu_detail

template<class T>
void write_vtu(const std::string& path,const Mesh<T>& m,const SolverConfig& cfg,const Checkpoint<T>& s) {
    const auto nn=m.X0.size(), ne=m.nodes.size()/8;
    s.validate(nn,ne,true);
    if (s.material!=cfg.material) throw std::invalid_argument("VTU material mismatch");
    vtu_detail::GridData<T> grid(m);
    for (std::size_t i=0; i<nn; ++i) {
        grid.add_point({m.X0[i],m.Y0[i],m.Z0[i]},
                       {s.u[i],s.u[nn+i],s.u[2*nn+i]},{s.v[i],s.v[nn+i],s.v[2*nn+i]});
    }
    for (int e=0; e<m.element_count(); ++e) {
        T stress[6];
        for (int a=0; a<6; ++a) stress[a]=s.stress[a*ne+e];
        grid.add_solid(m,e,e+1,vtk_detail::hex(cfg,1,s.alive.empty() || s.alive[e],stress,
            s.kc_lam.empty() ? T(0) : s.kc_lam[e],s.epsp.empty() ? T(0) : s.epsp[e],
            s.cscm.empty() ? T(0) : s.cscm[e].damage));
    }
    grid.write(path);
}

template<class T>
void write_structural_vtu(const std::string& path,const StructuralModel<T>& m,const StructuralState<T>& s,
                          const MeshQuality* initial) {
    using structural_detail::rigid_detail::fp64;
    using vtu_detail::external_id;
    const auto& mesh=m.solid;
    const auto ns=mesh.X0.size(), nb=m.beam_x.size(), es=mesh.nodes.size()/8, eb=m.beams.size();
    if (!initial && (s.solid_u.size()!=ns || s.solid_v.size()!=ns || s.beam_u.size()!=nb || s.beam_v.size()!=nb ||
        s.node_temp.size()!=(m.multiphysics.thermal() ? ns : 0) ||
        s.node_pore_pressure.size()!=(m.multiphysics.pore ? ns : 0) ||
        s.solid_state.size()!=es || s.solid_alive.size()!=es ||
        s.beam_state.size()!=eb || s.beam_alive.size()!=eb ||
        s.shell_state.size()!=m.shells.size() || s.shell_alive.size()!=m.shells.size() ||
        s.discrete_state.size()!=m.discrete.size() || s.rigid_bodies.size()!=m.rigid_bodies.size()))
        throw std::invalid_argument("Inconsistent structural fields for VTU");
    vtu_detail::GridData<T> grid(mesh,nb);
    const auto field=[&](const auto& values,std::size_t i) {
        return initial ? Vec<double>{} : fp64(values[i]);
    };
    for (std::size_t i=0; i<ns; ++i)
        grid.add_point({mesh.X0[i],mesh.Y0[i],mesh.Z0[i]},field(s.solid_u,i),field(s.solid_v,i));
    std::vector<int> beam_index(nb,-1);
    for (const auto n : m.shared_nodes) beam_index.at(n.beam)=n.solid;
    for (std::size_t i=0; i<nb; ++i)
        if (beam_index[i]<0)
            beam_index[i]=grid.add_point(fp64(m.beam_x[i]),field(s.beam_u,i),field(s.beam_v,i));

    for (int e=0; e<mesh.element_count(); ++e) {
        const int pid=m.solid_part_id.empty() ? 1 : m.solid_part_id.at(e);
        if (initial) {
            grid.add_solid(mesh,e,external_id(m.solid_ids,e),{pid,1,0,0,0});
            continue;
        }
        const auto& h=s.solid_state[e];
        grid.add_solid(mesh,e,external_id(m.solid_ids,e),vtk_detail::hex(m.material(e),pid,
                       s.solid_alive[e]!=0,h.stress,h.kc.lam,solid_scalar(m,s,e),h.cscm.damage));
    }
    for (std::size_t e=0; e<eb; ++e) {
        const auto& b=m.beams[e];
        const auto& mat=b.mat;
        const int pid=m.beam_part_id.empty() ? 2 : m.beam_part_id.at(e);
        grid.connectivity.push_back(beam_index.at(b.a));
        grid.connectivity.push_back(beam_index.at(b.b));
        const auto kind=mat.elform==6 ? vtu_detail::Cable : vtu_detail::Beam;
        if (initial) {
            grid.finish_cell(3,external_id(m.beam_ids,e),kind,{pid,1,0,0,0});
            continue;
        }
        const auto& h=s.beam_state[e];
        double axial=0;
        for (int j=0; j<mat.fiber_count(); ++j) {
            const double area=mat.nfiber ? mat.fibers[j].x : double(mat.area())/mat.fiber_count();
            axial+=area*h.point(j).stress.x;
        }
        grid.finish_cell(3,external_id(m.beam_ids,e),kind,
                         vtk_detail::line(pid,s.beam_alive[e]!=0,h,mat),axial);
        const auto law=m.beam_jc.find(int(e));
        if (law!=m.beam_jc.end() && law->second.deletable())
            grid.damage.back()=jc_peak(s,int(es+e),mat.fiber_count());
    }
    for (std::size_t e=0; e<m.discrete.size(); ++e) {
        const int pid=m.discrete_part_id.empty() ? 4 : m.discrete_part_id.at(e);
        grid.connectivity.push_back(beam_index.at(m.discrete[e].a));
        grid.connectivity.push_back(beam_index.at(m.discrete[e].b));
        grid.finish_cell(3,external_id(m.discrete_ids,e),vtu_detail::Discrete,
                         {pid,1,0,0,0},initial ? 0 : s.discrete_state[e].force);
    }
    for (std::size_t e=0; e<m.shells.size(); ++e) {
        const auto& h=m.shells[e];
        const int pid=m.shell_part_id.empty() ? 3 : m.shell_part_id.at(e);
        for (int j=0; j<h.count; ++j) grid.connectivity.push_back(beam_index.at(h.node[j]));
        grid.finish_cell(h.count==3 ? 5 : 9,external_id(m.shell_ids,e),vtu_detail::Shell,
                         initial ? vtk_detail::Cell{pid,1,0,0,0} : vtk_detail::shell(pid,m,s,int(e)));
        if (initial) continue;
        const auto law=m.shell_jc.find(int(e));
        if (law!=m.shell_jc.end() && law->second.deletable())
            grid.damage.back()=jc_peak(s,int(es+eb+e),h.nip);
    }
    for (std::size_t e=0; e<m.point_masses.size(); ++e) {
        const auto& p=m.point_masses[e];
        grid.connectivity.push_back(beam_index.at(p.node));
        grid.finish_cell(1,external_id(m.point_mass_ids,e),vtu_detail::Discrete,{p.pid,1,0,0,0});
    }

    // Reuse the global node of an attached deformable corner. Body-local
    // connectivity is independent of both solver index spaces.
    auto add_rigid_cells=[&](const RigidMesh& r,const std::vector<int>& index,int pid) {
        std::vector<unsigned char> used(index.size());
        for (const auto& c : r.cells) {
            for (int j : c.nodes) {
                grid.connectivity.push_back(index.at(j));
                used[j]=1;
            }
            grid.finish_cell(c.vtk_type,c.eid,vtu_detail::Rigid,{c.pid,1,0,0,0});
        }
        for (std::size_t j=0; j<index.size(); ++j) {
            if (used[j]) continue;
            grid.connectivity.push_back(index[j]);
            grid.finish_cell(1,external_id(r.node_ids,j),vtu_detail::Rigid,{pid,1,0,0,0});
        }
    };
    for (std::size_t i=0; i<m.rigid_bodies.size(); ++i) {
        const auto& body=m.rigid_bodies[i];
        const RigidMesh empty;
        const auto& r=m.rigid_meshes.empty() ? empty : m.rigid_meshes.at(i);
        std::unordered_map<int,int> attached;
        if (!r.node_ids.empty()) {
            for (int n : body.solid_nodes) attached.emplace(m.solid_node_ids.at(n),n);
            for (int n : body.beam_nodes) attached.emplace(m.beam_node_ids.at(n),beam_index.at(n));
        }
        std::vector<int> index;
        index.reserve(body.points.size());
        for (std::size_t j=0; j<body.points.size(); ++j) {
            const auto it=attached.find(external_id(r.node_ids,j));
            if (it!=attached.end()) {
                index.push_back(it->second);
                continue;
            }
            const auto x=body.points[j].x;
            if (initial) {
                index.push_back(grid.add_point(x,{},{}));
                continue;
            }
            const auto motion=rigid_point_motion(m,s,i,x);
            index.push_back(grid.add_point(x,motion.u,motion.v));
        }
        add_rigid_cells(r,index,body.pid);
    }
    if (m.plate_mesh.pid>0) {
        std::vector<int> index;
        for (const auto x : m.plate_mesh.points) {
            if (initial) {
                index.push_back(grid.add_point(x,{},{}));
                continue;
            }
            const auto motion=plate_point_motion(m,s,x);
            index.push_back(grid.add_point(x,motion.u,motion.v));
        }
        add_rigid_cells(m.plate_mesh,index,m.plate_mesh.pid);
    }
    if (initial) {
        // Raw point groups need no fictitious stiffness or inertia. Preserve
        // unattached Gmsh anchors as VTK vertices, even in a point-only mesh.
        if (m.reference_steel) for (const auto& node:m.extra_nodes) {
            grid.connectivity.push_back(grid.add_point(node.second,{},{}));
            grid.finish_cell(1,0,vtu_detail::Discrete,{0,1,0,0,0});
        }
        // Index by domain order, since external EIDs can overlap between domains.
        grid.cfl_dt.resize(grid.kind.size());
        grid.jacobian.resize(grid.kind.size());
        grid.aspect.resize(grid.kind.size());
        std::size_t next=0;
        for (std::size_t i=0;i<grid.kind.size();++i) {
            if (grid.kind[i]==vtu_detail::Discrete || grid.kind[i]==vtu_detail::Rigid) continue;
            const auto& e=initial->elements.at(next++);
            if (grid.eid[i]!=e.eid || grid.part[i]!=e.part_id)
                throw std::invalid_argument("Initial VTU quality order mismatch");
            grid.cfl_dt[i]=e.dt_cfl_s;
            grid.jacobian[i]=e.min_jacobian;
            grid.aspect[i]=e.aspect_ratio;
        }
        if (next!=initial->elements.size()) throw std::invalid_argument("Initial VTU quality count mismatch");
    }
    grid.write(path,initial ? nullptr : &s);
}

template<class T>
void write_vtu(const std::string& path,const StructuralModel<T>& m,const StructuralState<T>& s) {
    write_structural_vtu(path,m,s,nullptr);
}

inline void write_initial_vtu(const std::string& path,const StructuralModel<double>& m,const MeshQuality& q) {
    write_structural_vtu(path,m,StructuralState<double>{},&q);
}

// Keep a readable collection after every complete frame, including during
// long runs. Only the short closing suffix is overwritten at each append.
class PvdWriter {
    std::filesystem::path directory;
    std::string relative;
    std::ofstream index;
    std::streampos tail{};
    std::uint64_t count=0;
    double last=0;

    void close_collection() {
        tail=index.tellp();
        index << "  </Collection>\n</VTKFile>\n";
        index.flush();
        if (!index) throw std::runtime_error("PVD index write failed");
    }

    template<class... Args>
    void frame(double time,const Args&... args) {
        if (!std::isfinite(time) || (count && time<=last))
            throw std::invalid_argument("PVD frame times must be finite and increasing");
        std::ostringstream name;
        name.imbue(std::locale::classic());
        name << "frame_" << std::setfill('0') << std::setw(5) << count << ".vtu";
        write_vtu((directory/name.str()).string(),args...);
        index.seekp(tail);
        index << "    <DataSet timestep=\"" << time << "\" part=\"0\" file=\""
              << relative << '/' << name.str() << "\"/>\n";
        close_collection();
        ++count;
        last=time;
    }

public:
    explicit PvdWriter(const std::string& path) {
        const std::filesystem::path file(path);
        directory=file.parent_path()/(file.stem().string()+"_frames");
        relative=vtu_detail::xml_attribute(directory.filename().generic_u8string());
        std::filesystem::create_directories(directory);
        index.open(file,std::ios::binary);
        if (!index) throw std::runtime_error("Cannot create PVD file "+path);
        index.imbue(std::locale::classic());
        index << std::setprecision(std::numeric_limits<double>::max_digits10)
              << "<?xml version=\"1.0\"?>\n"
                 "<VTKFile type=\"Collection\" version=\"1.0\" byte_order=\"LittleEndian\">\n"
                 "  <Collection>\n";
        close_collection();
    }

    template<class T>
    void append(const StructuralModel<T>& m,const StructuralState<T>& s) {
        frame(s.step.time,m,s);
    }

    template<class T>
    void append(const Mesh<T>& mesh,const SolverConfig& cfg,const Checkpoint<T>& s) {
        frame(s.step.time,mesh,cfg,s);
    }
};

} // namespace fhy
