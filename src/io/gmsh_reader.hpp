#pragma once

#include "gmsh_config.hpp"
#include "k_reader.hpp"
#include <iomanip>
#include <set>
#include <sstream>
#include <unordered_set>

namespace fhy {
namespace gmsh_detail {

using Key=std::pair<int,int>; // (dimension, tag); Gmsh namespaces tags by dimension
using k_detail::Text;

struct Group {
    std::string name;
    int pid=0;
    std::vector<int> nodes,elements;
    const Part* section=nullptr;
};

struct Entity {
    std::vector<Key> physical,boundary;
    std::vector<int> nodes;
    bool declared=false;
};

struct Node {
    Vec<double> pos{};
    int solid=-1,line=-1;
};

struct Element {
    int id,type;
    Key entity;
    int n[8]{};
    Group* part=nullptr;
};

inline int corners(int type) {
    switch (type) {
        case 1: return 2;
        case 2: return 3;
        case 3: case 4: return 4;
        case 5: return 8;
        case 6: return 6;
        case 15: return 1;
        default: return 0;
    }
}

inline int dimension(int type) {
    return type==15 ? 0 : type==1 ? 1 : type==2 || type==3 ? 2 : 3;
}

// An ASCII block can wrap node IDs and coordinates across lines. Stream tokens
// from one line at a time and retain the original file locations for diagnostics.
class Reader {
    std::string path;
    std::ifstream file;
    std::string line;
    Text rest;
    std::size_t lineno=0;
    bool v4=false;
    DeckCheckReport report;
    Config config;
    std::map<Key,Group> groups;
    std::map<Key,Entity> entities;
    std::map<int,Node> nodes;
    std::vector<Element> elements;
    std::unordered_set<int> eids;

    [[noreturn]] void fail(const std::string& message) const {
        throw std::runtime_error(path+":"+std::to_string(lineno)+": "+message);
    }

    void note(const std::string& key,KeywordSupport level,const std::string& why={}) {
        report.keywords.push_back({key,path,lineno,level,why});
        if (level==KeywordSupport::Supported) ++report.supported[key];
        else if (level==KeywordSupport::CompatIgnored) ++report.compat_ignored[key];
        else report.unsupported_blockers.push_back(report.keywords.back());
    }

    bool available() {
        while (rest.empty()) {
            if (!std::getline(file,line)) {
                if (file.bad()) fail("I/O error reading mesh");
                return false;
            }
            ++lineno;
            if (!line.empty() && line.back()=='\r') line.pop_back();
            rest=line;
            if (lineno==1 && rest.substr(0,3)=="\xef\xbb\xbf") rest.remove_prefix(3);
            rest=k_detail::trim(rest);
        }
        return true;
    }
    Text word() {
        if (!available()) fail("Unexpected end of mesh");
        const auto count=rest.find_first_of(" \t");
        Text s=rest.substr(0,count);
        rest=k_detail::trim(rest.substr(s.size()));
        return s;
    }
    int integer(int minimum=0,int maximum=INT_MAX) {
        int i{};
        const auto s=word();
        if (s.front()=='&' || !k_detail::number(s,i) || i<minimum || i>maximum)
            fail("Invalid or out-of-range integer '"+std::string(s)+"'");
        return i;
    }
    double real() {
        double x=0;
        const auto s=word();
        if (s.front()=='&' || !k_detail::number(s,x)) fail("Invalid real number");
        return x;
    }
    Key key(int minimum=1) { return {integer(0,3),integer(minimum)}; }

    void physical_names() {
        for (int left=integer();left>0;--left) {
            const auto k=key();
            std::istringstream row{std::string(rest)};
            std::string name;
            if (row.peek()!='"' || !(row>>std::quoted(name)) || name.empty() || !(row>>std::ws).eof())
                fail("Expected a quoted physical name");
            if (!groups[k].name.empty()) fail("Duplicate physical tag");
            groups[k].name=std::move(name);
            rest={};
        }
    }
    void entity_table() {
        const int count[]={integer(),integer(),integer(),integer()};
        for (int d=0;d<=3;++d) for (int j=0;j<count[d];++j) {
            auto& e=entities[{d,integer(1)}];
            if (e.declared) fail("Duplicate entity");
            e.declared=true;
            for (int i=0;i<(d ? 6 : 3);++i) real();
            for (int i=integer();i>0;--i) e.physical.emplace_back(d,integer(1));
            if (d) for (int i=integer();i>0;--i)
                e.boundary.emplace_back(d-1,std::abs(integer(-INT_MAX)));
        }
    }
    int blocks(int& count) {
        if (!v4) { count=integer(); return 1; }
        const int n=integer();
        count=integer();
        integer(); integer(); // minTag, maxTag are hints, never allocation sizes
        return n;
    }
    void node_table() {
        int count=0;
        for (int b=blocks(count);b>0;--b) {
            // Some ASCII exporters use entity tag zero for unclassified nodes.
            const Key k=v4 ? key(0) : Key{};
            const int parametric=v4 ? integer(0,1) : 0;
            const int n=v4 ? integer(0,count) : count;
            count-=n;
            std::vector<int> tags;
            if (v4) for (int j=0;j<n;++j) tags.push_back(integer(1));
            for (int j=0;j<n;++j) {
                const int id=v4 ? tags[j] : integer(1);
                const Vec<double> xyz{real(),real(),real()};
                if (!nodes.emplace(id,Node{xyz}).second) fail("Duplicate node "+std::to_string(id));
                for (int i=0;i<parametric*k.first;++i) real();
            }
            if (v4) {
                auto& list=entities[k].nodes;
                list.insert(list.end(),tags.begin(),tags.end());
            }
        }
        if (count) fail("Inconsistent node count");
        report.raw_node_count=nodes.size();
    }

    void element_table() {
        int count=0;
        for (int b=blocks(count);b>0;--b) {
            const Key entity=v4 ? key(0) : Key{};
            const int kind=v4 ? integer(1) : 0;
            const int n=v4 ? integer(0,count) : count;
            count-=n;
            for (int j=0;j<n;++j) {
                const int id=integer(1),type=v4 ? kind : integer(1);
                if (!eids.insert(id).second) fail("Duplicate element "+std::to_string(id));
                ++report.raw_element_count;
                if (!corners(type)) {
                    if (!v4 || j==0)
                        note("$Elements",KeywordSupport::UnsupportedBlocker,
                             "Unsupported Gmsh element type "+std::to_string(type));
                    rest={}; // one element record per line
                    continue;
                }
                if (v4 && dimension(type)!=entity.first) fail("Element type does not match entity dimension");
                Element e{id,type,entity};
                if (!v4) {
                    const int tags=integer();
                    e.entity={dimension(type),tags ? integer() : 0};
                    for (int i=1;i<tags;++i) integer(INT_MIN);
                }
                for (int i=0;i<corners(type);++i) e.n[i]=integer(1);
                elements.push_back(e);
            }
        }
        if (count) fail("Inconsistent element count");
    }

    void parse() {
        if (!file) fail("Cannot open Gmsh mesh");
        if (word()!="$MeshFormat") fail("Missing $MeshFormat");
        note("$MeshFormat",KeywordSupport::Supported);
        const std::string version(word());
        v4=version=="4.1";
        if (!v4 && version!="2.2") fail("Unsupported Gmsh version "+version+" (expected 2.2 or 4.1)");
        if (integer()!=0) fail("Binary Gmsh meshes are unsupported, export ASCII 2.2 or 4.1");
        integer(1);
        if (word()!="$EndMeshFormat") fail("Missing $EndMeshFormat");
        while (available()) {
            const std::string section(word());
            if (section[0]!='$') fail("Expected a Gmsh section");
            const std::string end="$End"+section.substr(1);
            if (section=="$Nodes" || section=="$Elements" || section=="$PhysicalNames" ||
                (section=="$Entities" && v4)) {
                if (report.supported.count(section)) fail("Duplicate section "+section);
                note(section,KeywordSupport::Supported);
                if (section=="$PhysicalNames") physical_names();
                else if (section=="$Entities") entity_table();
                else if (section=="$Nodes") node_table();
                else element_table();
                if (word()!=end) fail("Expected "+end);
            } else {
                if (section=="$Comments" || section=="$NodeData" || section=="$ElementData" ||
                    section=="$ElementNodeData" || section=="$InterpolationScheme")
                    note(section,KeywordSupport::CompatIgnored,"Metadata or output fields");
                else note(section,KeywordSupport::UnsupportedBlocker,"Unsupported Gmsh section");
                while (available() && rest!=end) rest={};
                if (rest.empty()) fail("Missing "+end);
                rest={};
            }
        }
        if (!report.supported.count("$Nodes") || !report.supported.count("$Elements"))
            fail("Gmsh requires $Nodes and $Elements");
    }

    // Include nodes classified on the boundary of an entity. A surface
    // constraint may have no surface elements at all in a volume-only export.
    void collect(Key k,Group& g,std::set<Key>& seen) const {
        const auto it=entities.find(k);
        if (it==entities.end() || !seen.insert(k).second) return;
        const auto& e=it->second;
        g.nodes.insert(g.nodes.end(),e.nodes.begin(),e.nodes.end());
        for (const auto& boundary:e.boundary) collect(boundary,g,seen);
    }
    void physical_groups() {
        std::map<Key,std::set<Key>> visited;
        for (const auto& p:entities) for (const auto& tag:p.second.physical)
            collect(p.first,groups[tag],visited[tag]);
        for (auto& e:elements) {
            auto& tags=entities[e.entity].physical;
            // In MSH2 the "entity" key already contains the physical tag.
            if (tags.empty()) tags.push_back(v4 && report.supported.count("$Entities") ?
                                            Key{e.entity.first,0} : e.entity);
            for (const auto& tag:tags) {
                auto& g=groups[tag];
                g.elements.push_back(e.id);
                g.nodes.insert(g.nodes.end(),e.n,e.n+corners(e.type));
            }
        }
        std::map<std::string,int> names;
        for (const auto& p:groups) ++names[p.second.name];
        std::set<int> taken,reserved;
        std::set<std::string> known_names;
        for (const auto& p:groups) reserved.insert(p.first.second);
        int next=1;
        // Give the highest dimension the original physical tag on a collision.
        for (auto it=groups.rbegin();it!=groups.rend();++it) {
            const auto tag=it->first;
            auto& g=it->second;
            const auto code=std::to_string(tag.first)+":"+std::to_string(tag.second);
            if (g.name.empty()) g.name=code;
            else if (names[g.name]>1) g.name+="#"+code;
            if (!known_names.insert(g.name).second) fail("Ambiguous physical name "+g.name);
            std::sort(g.nodes.begin(),g.nodes.end());
            g.nodes.erase(std::unique(g.nodes.begin(),g.nodes.end()),g.nodes.end());
            if (tag.second && taken.insert(tag.second).second) g.pid=tag.second;
            else {
                while (reserved.count(next) || taken.count(next)) ++next;
                g.pid=next;
                taken.insert(next);
            }
            auto found=config.parts.find(g.name);
            if (found!=config.parts.end()) g.section=&found->second;
        }
        for (const auto& p:config.parts) if (!known_names.count(p.first))
            fail("Unknown physical group '"+p.first+"'");
    }

    void partition() {
        physical_groups();
        std::set<int> parts;
        for (auto& e:elements) {
            const auto& tags=entities.at(e.entity).physical;
            auto& first=groups.at(tags.front());
            for (int i=0;i<corners(e.type);++i)
                if (!nodes.count(e.n[i])) fail("Element "+std::to_string(e.id)+
                                               " references missing node "+std::to_string(e.n[i]));
            if (config.raw) e.part=&first;
            else for (const auto& tag:tags) {
                auto& g=groups.at(tag);
                if (!g.section) continue;
                if (g.section->kind=="boundary") {
                    if (!e.part) e.part=&g;
                    continue;
                }
                if (e.part && e.part->section->kind!="boundary")
                    fail("Multiple material assignments on element "+std::to_string(e.id));
                e.part=&g;
            }
            const int d=dimension(e.type);
            if (!d && !e.part) continue;
            if (!e.part) fail("Missing part binding for '"+first.name+"'");
            const auto* section=e.part->section;
            if (section && section->kind=="boundary") { e.part=nullptr; continue; }
            if (section && !((d==1 && (section->kind=="beam" || section->kind=="truss")) ||
                             (d==2 && section->kind=="shell") || (d==3 && section->kind=="solid")))
                fail("Section does not match dimension of '"+e.part->name+"'");
            if (!d) { e.part=nullptr; continue; }
            parts.insert(e.part->pid);
            if (d==3) ++report.raw_solid_count;
            else if (d==2) ++report.raw_shell_count;
            else ++report.raw_beam_count;
            for (int i=0;i<corners(e.type);++i) {
                auto& n=nodes.at(e.n[i]);
                (d==3 ? n.solid : n.line)=0;
            }
        }
        report.part_count=parts.size();
        if (parts.empty() && !config.raw) fail("No structural elements selected");
    }

    template<class T>
    void constraints(StructuralModel<T>& m) {
        std::set<std::pair<int,int>> constrained;
        for (const auto& a:config.actions) {
            const auto group=m.named_node_sets.find(a.group);
            if (group==m.named_node_sets.end() || group->second.empty())
                fail("Unknown or empty node group '"+a.group+"'");
            const int history=int(m.applied.curves.size());
            auto curve=a.curve;
            if (a.kind==Action::Load) m.applied.curves.push_back(curve);
            else if (a.kind!=Action::Fixed) {
                for (auto& pt:curve) {
                    pt.value*=a.scale;
                    if (!std::isfinite(pt.value)) fail("Non-finite prescribed motion");
                }
            }
            for (int id:group->second) {
                const Node& n=nodes.at(id);
                if (n.line<0 && (n.solid<0 || a.dof>=3))
                    fail("Inactive DOF on node "+std::to_string(id)+" in '"+a.group+"'");
                const auto mask=static_cast<unsigned char>(1<<a.dof);
                if (a.kind==Action::Load) {
                    const int i=n.line>=0 ? m.solid.node_count()+n.line : n.solid;
                    m.applied.nodes.push_back({i,a.dof,history,a.scale});
                } else if (!constrained.emplace(id,a.dof).second)
                    fail("Duplicate constraint at node "+std::to_string(id));
                else if (a.kind==Action::Fixed) {
                    if (n.solid>=0 && a.dof<3) m.solid_bc[n.solid]|=mask;
                    if (n.line>=0) m.beam_bc[n.line]|=mask;
                } else {
                    const bool velocity=a.kind==Action::Velocity;
                    if (n.solid>=0 && a.dof<3) m.solid_motion.push_back({n.solid,a.dof,curve,velocity});
                    if (n.line>=0) m.beam_motion.push_back({n.line,a.dof,curve,velocity});
                }
            }
        }
    }

    template<class T>
    StructuralModel<T> build() {
        StructuralModel<T> m;
        m.reference_steel=config.raw;
        m.title=std::filesystem::u8path(path).stem().u8string();
        m.implicit=config.implicit;
        for (auto& p:groups) {
            auto& g=p.second;
            m.named_node_sets.emplace(g.name,std::move(g.nodes));
            m.named_element_sets.emplace(g.name,std::move(g.elements));
            m.named_part_ids.emplace(g.name,g.pid);
        }
        auto& mesh=m.solid;
        for (auto& p:nodes) {
            Node& n=p.second;
            const Vec<T> x{T(n.pos.x),T(n.pos.y),T(n.pos.z)};
            if (n.solid>=0) {
                n.solid=mesh.node_count();
                mesh.X0.push_back(x.x);
                mesh.Y0.push_back(x.y);
                mesh.Z0.push_back(x.z);
                m.solid_node_ids.push_back(p.first);
            }
            if (n.line>=0) {
                n.line=int(m.beam_x.size());
                m.beam_x.push_back(x);
                m.beam_node_ids.push_back(p.first);
                if (n.solid>=0) m.shared_nodes.push_back({n.solid,n.line});
            }
            if (n.solid<0 && n.line<0) m.extra_nodes.emplace_back(p.first,n.pos);
        }
        mesh.bc.resize(mesh.X0.size());
        m.solid_bc.resize(mesh.X0.size());
        m.beam_bc.resize(m.beam_x.size());
        const auto count=report.raw_solid_count;
        if (count>INT_MAX/8) fail("Too many solid elements for 32-bit connectivity");
        mesh.nodes.assign(8*count,-1);
        m.shells.reserve(report.raw_shell_count);
        m.beams.reserve(report.raw_beam_count);
        Part reference;
        reference.thickness=.001;
        reference.diameter=.01;
        std::map<std::string,int> material_index;
        for (const auto& e:elements) {
            if (!e.part) continue;
            const int pid=e.part->pid;
            const auto& part=e.part->section ? *e.part->section : reference;
            const auto& law=config.materials.at(part.material);
            if (dimension(e.type)==3) {
                const auto found=material_index.emplace(part.material,int(m.solid_materials.size()));
                if (found.second) m.solid_materials.push_back(law);
                m.solid_material_id.push_back(found.first->second);
                const auto i=m.solid_ids.size();
                for (int j=0;j<corners(e.type);++j) mesh.nodes[count*j+i]=nodes.at(e.n[j]).solid;
                mesh.forms.push_back(e.type==4 ? SolidForm::Tet4_NodalPressure :
                                     e.type==6 ? SolidForm::Wedge6_2Pt : SolidForm::Hex8_1Pt);
                m.solid_ids.push_back(e.id);
                m.solid_part_id.push_back(pid);
                continue;
            }
            BeamMaterial<T> mat;
            mat.E=T(law.young);
            mat.nu=T(law.poisson);
            mat.rho=T(law.rho);
            mat.sigy=law.material==MaterialModel::Elastic ? T(1.e30) : T(law.sigy);
            mat.etan=T(law.etan);
            mat.beta=T(law.beta);
            mat.fs_fail=T(0);
            if (dimension(e.type)==2) {
                ShellElement<T> s;
                s.count=corners(e.type);
                for (int j=0;j<4;++j) s.node[j]=nodes.at(e.n[std::min(j,s.count-1)]).line;
                s.h=T(part.thickness);
                s.mat=mat;
                s.mat.validate();
                m.shells.push_back(s);
                m.shell_ids.push_back(e.id);
                m.shell_part_id.push_back(pid);
            } else {
                if (part.kind=="truss") {
                    mat.elform=3;
                    mat.A=T(part.area);
                } else if (part.diameter) mat.D=T(part.diameter);
                else {
                    mat.cst=0;
                    mat.b=T(part.width);
                    mat.h=T(part.height);
                }
                mat.validate();
                const auto dir=part.orientation;
                m.beams.push_back({nodes.at(e.n[0]).line,nodes.at(e.n[1]).line,mat,
                                   {T(dir.x),T(dir.y),T(dir.z)}});
                m.beam_ids.push_back(e.id);
                m.beam_part_id.push_back(pid);
                m.beam_guide_ids.push_back(0);
            }
        }
        if (count) {
            mesh.build_adjacency();
            mesh.validate();
        }
        m.cfg=m.solid_materials.empty() ? config.materials.begin()->second : m.solid_materials.front();
        if (m.solid_materials.size()==1) {
            m.solid_materials.clear();
            m.solid_material_id.clear();
        }
        m.cfg.tend=config.tend;
        m.cfg.dt=m.implicit.enabled ? 0 : config.dt;
        m.cfg.validate();
        constraints(m);
        return m;
    }

public:
    Reader(const std::string& mesh,const std::string& sidecar)
        : path(mesh),file(std::filesystem::u8path(path),std::ios::binary) {
        report.deck_format="gmsh";
        report.files.push_back(path);
        parse();
        if (!sidecar.empty()) report.files.push_back(sidecar);
        if (report.unsupported_blockers.empty()) config.load(sidecar);
        partition();
    }

    DeckCheckReport check() {
        if (!config.raw) {
            build<double>(); // Validate sidecar targets, constraints and material assignments.
            for (const auto& a:config.actions) if (a.kind!=Action::Fixed) ++report.curve_count;
        }
        return std::move(report);
    }

    template<class T>
    StructuralModel<T> run(DeckInfo* info) {
        if (!report.unsupported_blockers.empty()) {
            const auto& b=report.unsupported_blockers.front();
            throw std::runtime_error(path+":"+std::to_string(b.line)+": "+b.reason);
        }
        auto m=build<T>();
        if (info) {
            *info=DeckInfo{};
            info->input_files=std::move(report.files);
            info->raw_node_count=report.raw_node_count;
            info->deformable_solid_count=report.raw_solid_count;
            info->shell_count=report.raw_shell_count;
            info->beam_count=report.raw_beam_count;
            info->title=m.title;
        }
        return m;
    }
};

} // namespace gmsh_detail

inline DeckCheckReport check_gmsh_deck(const std::string& path,const std::string& config="") {
    return gmsh_detail::Reader(path,config).check();
}

template<class T>
StructuralModel<T> load_gmsh_deck(const std::string& path,DeckInfo* info=nullptr,
                                  const std::string& config="") {
    return gmsh_detail::Reader(path,config).run<T>(info);
}

} // namespace fhy
