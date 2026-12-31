#pragma once

#include "io/vtu_writer.hpp"
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace m9_vtu {
using namespace fhy;
using Path=std::filesystem::path;
using V=Vec<double>;
using Array=std::vector<double>;
using Data=std::map<std::string,Array>;

inline void check(bool ok,const char* message) {
    if (!ok) throw std::runtime_error(message);
}

inline std::string read(const Path& path) {
    std::ifstream in(path,std::ios::binary);
    check(bool(in),"Missing VTK output");
    return std::string(std::istreambuf_iterator<char>(in),{});
}

inline std::string attribute(const std::string& tag,const std::string& key) {
    const auto p=tag.find(" "+key+"=\"");
    check(p!=std::string::npos,"Missing XML attribute");
    const auto begin=p+key.size()+3, end=tag.find('"',begin);
    check(end!=std::string::npos,"Unclosed XML attribute");
    return tag.substr(begin,end-begin);
}

// Read unaligned arrays independently of the writer. The byte following an
// odd number of UInt8 flags need not be aligned for the next UInt64 header.
template<class T>
T binary(const std::string& file,std::size_t p) {
    T value{};
    check(p<=file.size() && sizeof(T)<=file.size()-p,"Truncated VTU");
    std::memcpy(&value,file.data()+p,sizeof(T));
    return value;
}

inline Data parse(const Path& path,bool thermal=false,bool pore=false) {
    const auto file=read(path);
    const std::string raw="<AppendedData encoding=\"raw\">_";
    const auto start=file.find(raw);
    check(start!=std::string::npos,"Missing raw appended data");
    const auto xml=file.substr(0,start);
    check(attribute(xml,"type")=="UnstructuredGrid" && xml.find("version=\"1.0\"")!=std::string::npos &&
          attribute(xml,"byte_order")=="LittleEndian" && attribute(xml,"header_type")=="UInt64",
          "Incorrect VTU header");
    const auto points=std::stoull(attribute(xml,"NumberOfPoints"));
    const auto cells=std::stoull(attribute(xml,"NumberOfCells"));
    const std::map<std::string,int> widths{{"Float64",8},{"Float32",4},{"Int32",4},{"UInt8",1}};
    Data data;
    std::size_t pos=0, cursor=start+raw.size();
    while ((pos=xml.find("<DataArray ",pos))!=std::string::npos) {
        const auto end=xml.find("/>",pos);
        check(end!=std::string::npos,"Malformed VTU array");
        const auto tag=xml.substr(pos,end-pos), name=attribute(tag,"Name"), type=attribute(tag,"type");
        pos=end+2;
        check(attribute(tag,"format")=="appended" &&
              std::stoull(attribute(tag,"offset"))==cursor-start-raw.size(),"Wrong raw array offset");
        const auto bytes=binary<std::uint64_t>(file,cursor);
        cursor+=8;
        const auto width=std::size_t(widths.at(type));
        check(bytes%width==0 && bytes<=file.size()-cursor,"Bad UInt64 byte count");
        const bool xyz=name=="Points" || name=="displacement" || name=="velocity";
        const auto count=bytes/width;
        check(std::stoi(attribute(tag,"NumberOfComponents"))==(xyz ? 3 : 1),"VTU vector width");
        const bool scalar=(thermal && name=="temperature_k") || (pore && name=="pore_pressure_pa");
        if (scalar) check(end<xml.find("</PointData>"),"VTU nodal scalar location");
        if (name!="connectivity") check(count==(xyz ? 3*points : scalar ? points : name=="deformation_scale" ? 1 : cells),
                                         "VTU tuple count");
        check(!data.count(name),"Duplicate VTU array");
        auto& values=data[name];
        for (std::size_t i=0; i<count; ++i,cursor+=width) {
            const double x=type=="Float64" ? binary<double>(file,cursor) :
                           type=="Float32" ? double(binary<float>(file,cursor)) :
                           type=="Int32" ? double(binary<std::int32_t>(file,cursor)) :
                                           double(binary<std::uint8_t>(file,cursor));
            check(std::isfinite(x),"Nonfinite VTU field");
            values.push_back(x);
        }
    }
    check(file.substr(cursor)=="\n  </AppendedData>\n</VTKFile>\n","Unexpected bytes following VTU blocks");
    check(data.at("deformation_scale")==Array{1.} && data.size()==15u+thermal+pore &&
          data.count("temperature_k")==std::size_t(thermal) &&
          data.count("pore_pressure_pa")==std::size_t(pore),"VTU field data");
    const char* required[]={"part_id","element_id","element_kind","alive","pressure_pa","von_mises_pa",
                            "damage_or_epsp","axial_force_n","velocity","displacement","Points"};
    for (const auto name : required) check(data.count(name)==1,"Missing VTU field");
    const std::map<double,int> arity{{1,1},{3,2},{5,3},{9,4},{10,4},{12,8},{13,6}};
    std::size_t total=0;
    for (std::size_t e=0; e<cells; ++e) {
        total+=arity.at(data.at("types")[e]);
        check(data.at("offsets")[e]==double(total),"VTU topology offsets");
    }
    check(data.at("connectivity").size()==total,"VTU topology length");
    for (double a : data.at("connectivity"))
        check(a>=0 && a<double(points) && a==std::floor(a),"Invalid VTU point index");
    return data;
}

template<class T>
Data verify(const Path& path,const StructuralModel<T>& m,const StructuralState<T>* state) {
    const auto d=parse(path,m.multiphysics.thermal(),m.multiphysics.pore);
    const auto& u=d.at("displacement");
    const auto& v=d.at("velocity");
    const auto& x=d.at("Points");
    const double tol=sizeof(T)==4 ? 1.e-6 : 1.e-12;
    std::size_t k=0;
    auto point=[&](V ref,PointMotion motion) {
        ref.y+=m.solid.origin_y;
        const double x0[]={ref.x,ref.y,ref.z};
        const double du[]={motion.u.x,motion.u.y,motion.u.z}, dv[]={motion.v.x,motion.v.y,motion.v.z};
        for (int j=0; j<3; ++j,++k) {
            check(std::abs(x.at(k)-(x0[j]+u.at(k)))<tol,"VTU must use X0 + u");
            if (state) check(u[k]==double(T(du[j])) && v.at(k)==double(T(dv[j])),"VTU state mismatch");
        }
    };
    using structural_detail::rigid_detail::fp64;
    std::set<int> ids;
    for (std::size_t j=0; j<m.solid.X0.size(); ++j) {
        if (!m.solid_node_ids.empty()) ids.insert(m.solid_node_ids[j]);
        point({m.solid.X0[j],m.solid.Y0[j],m.solid.Z0[j]},
              state ? PointMotion{fp64(state->solid_u[j]),fp64(state->solid_v[j])} : PointMotion{});
    }
    std::set<int> aliases;
    for (auto n : m.shared_nodes) aliases.insert(n.beam);
    for (std::size_t j=0; j<m.beam_x.size(); ++j) {
        if (aliases.count(int(j))) continue;
        if (!m.beam_node_ids.empty()) ids.insert(m.beam_node_ids[j]);
        point(fp64(m.beam_x[j]),state ? PointMotion{fp64(state->beam_u[j]),fp64(state->beam_v[j])}
                                     : PointMotion{});
    }

    Array types;
    for (int e=0; e<m.solid.element_count(); ++e)
        types.push_back(m.solid.corners(e)==8 ? 12 : m.solid.corners(e)==6 ? 13 : 10);
    types.insert(types.end(),m.beams.size()+m.discrete.size(),3.);
    for (const auto& h : m.shells) types.push_back(h.count==3 ? 5 : 9);
    types.insert(types.end(),m.point_masses.size(),1.);
    for (std::size_t i=0; i<m.rigid_bodies.size(); ++i) {
        const auto& body=m.rigid_bodies[i];
        const RigidMesh empty;
        const auto& mesh=m.rigid_meshes.empty() ? empty : m.rigid_meshes.at(i);
        for (std::size_t j=0; j<body.points.size(); ++j) {
            if (!mesh.node_ids.empty() && ids.count(mesh.node_ids[j])) continue;
            const auto p=body.points[j].x;
            point(p,state ? rigid_point_motion(m,*state,i,p) : PointMotion{});
        }
        for (const auto& c : mesh.cells) types.push_back(c.vtk_type);
        if (mesh.cells.empty()) types.insert(types.end(),body.points.size(),1.);
    }
    for (const auto& p : m.plate_mesh.points)
        point(p,state ? plate_point_motion(m,*state,p) : PointMotion{});
    for (const auto& c : m.plate_mesh.cells) types.push_back(c.vtk_type);
    check(k==x.size() && types==d.at("types"),"VTU mixed topology/count mismatch");
    return d;
}

template<class T>
Data check_frame(const Path& path,const StructuralModel<T>& m,const StructuralState<T>& s) {
    return verify(path,m,&s);
}

template<class T>
Array check_series(const Path& path,const StructuralModel<T>& m,const StructuralState<T>& s) {
    const auto xml=read(path);
    check(attribute(xml,"type")=="Collection" && xml.find("<Collection>")!=std::string::npos &&
          xml.find("</Collection>")<xml.find("</VTKFile>") && xml.find("</VTKFile>")!=std::string::npos,
          "Bad PVD collection");
    Array times;
    std::size_t p=0;
    while ((p=xml.find("<DataSet ",p))!=std::string::npos) {
        const auto end=xml.find("/>",p);
        check(end!=std::string::npos,"Bad PVD DataSet");
        const auto tag=xml.substr(p,end-p);
        p=end+2;
        const auto time=std::stod(attribute(tag,"timestep"));
        check((times.empty() || time>times.back()) && attribute(tag,"part")=="0","PVD time order");
        std::ostringstream expected;
        expected << path.stem().string() << "_frames/frame_" << std::setw(5) << std::setfill('0')
                 << times.size() << ".vtu";
        check(attribute(tag,"file")==expected.str(),"PVD frame path");
        verify(path.parent_path()/expected.str(),m,time==s.step.time ? &s : nullptr);
        times.push_back(time);
    }
    check(times.size()>=4 && times.back()==s.step.time,"PVD frame count or final time");
    return times;
}

inline void extra_cases(const Path& dir) {
    StructuralModel<double> m;
    StructuralState<double> s;
    auto& mesh=m.solid;
    mesh.origin_y=1200.;
    mesh.X0={0,1,0,0,1,0}; mesh.Y0={0,0,1,0,0,1}; mesh.Z0={0,0,0,1,1,1};
    mesh.bc.resize(6);
    mesh.forms={SolidForm::Wedge6_2Pt};
    mesh.nodes={0,1,2,3,4,5,-1,-1};
    mesh.build_adjacency();
    m.solid_ids={201}; m.solid_part_id={91};
    s.solid_state.resize(1); s.solid_state[0].stress[0]=900.;
    s.solid_u.resize(6); s.solid_v.resize(6); s.solid_alive={0};
    m.beam_x={{0,0,0},{0,-1,0},{-1,0,0},{5,5,5}};
    m.shared_nodes={{0,0}};
    m.point_masses={{3,5,65}}; m.point_mass_ids={331};
    m.beams.push_back({1,2});
    m.beams[0].mat.elform=3; m.beams[0].mat.A=.25;
    m.beam_ids={101}; m.beam_part_id={92};
    s.beam_state.resize(1); s.beam_state[0].fiber[0].stress.x=100;
    s.beam_u.resize(4); s.beam_v.resize(4); s.beam_alive={1};
    s.beam_u[2]={-.002,.05,.07};
    m.shells.push_back({{0,1,2,2},3,2});
    m.shell_ids={772}; m.shell_part_id={93};
    s.shell_state.resize(1); s.shell_alive={1};
    for (int q=0; q<2; ++q) {
        s.shell_state[0].ip[q].stress[0]=30;
        s.shell_state[0].ip[q].epsp=.001*q;
    }
    auto& body=m.rigid_bodies.emplace_back();
    body.pid=74;
    body.points={{{-1,0,1},1},{{1,0,1},1}};
    auto& rb=s.rigid_bodies.emplace_back();
    rb.q[0]=0; rb.q[3]=1; rb.omega.z=2;
    const auto path=dir/"mixed-extra.vtu";
    write_vtu(path.string(),m,s);
    const auto d=check_frame(path,m,s);
    check(d.at("element_id")==Array{201,101,772,331,1,2} &&
          d.at("part_id")==Array{91,92,93,65,74,74} && d.at("element_kind")==Array{1,3,2,5,6,6} &&
          d.at("connectivity")==Array{0,1,2,3,4,5,6,7,0,6,7,8,9,10},"VTU external IDs or aliases");
    check(d.at("alive")[0]==0 && d.at("pressure_pa")[0]==0 && d.at("axial_force_n")[1]==25 &&
          d.at("pressure_pa")[2]==-10 && d.at("von_mises_pa")[2]==30 && d.at("damage_or_epsp")[2]==.001,
          "VTU cell history");
    check(d.at("Points")[27]==1 && d.at("velocity")[28]==2,"VTU rotating rigid body");

    Grid g;
    g.nx=g.ny=g.nz=1;
    g.y_offset=1.e7;
    const auto bar=make_bar<float>(g);
    Checkpoint<float> state;
    state.resize(8,1);
    state.step.stable_dt=1.e-5;
    state.until_cfl=1;
    state.u[8]=.005f;
    const auto collection=dir/"a&b.pvd";
    PvdWriter writer(collection.string());
    writer.append(bar,SolverConfig{},state);
    const auto xml=read(collection);
    check(xml.find("a&amp;b_frames/frame_00000.vtu")!=std::string::npos &&
          xml.find("</VTKFile>")!=std::string::npos,"Live PVD or XML escaping");
    const auto legacy=parse(dir/"a&b_frames"/"frame_00000.vtu");
    check(legacy.at("Points")[1]==g.y_offset+double(state.u[8]),"VTU lost FP32 translated displacement");
}

} // namespace m9_vtu
