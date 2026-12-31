#pragma once

#include "common/structural_model.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <locale>

namespace fhy {
namespace vtk_detail {

struct Cell {
    int part, alive;
    double pressure, mises, damage;
};

template<class T>
Cell hex(const SolverConfig& c, int pid, bool alive, const T* s, T lam, T epsp, T damage=T(0)) {
    Cell out{pid,int(alive),0,0,0};
    if (c.material==MaterialModel::KCConcrete) out.damage = kc_delta(c.kc,lam);
    else if (c.material==MaterialModel::CSCM) out.damage=damage;
    else if (c.material!=MaterialModel::Elastic) out.damage = epsp;
    if (alive) {
        const double x=s[0], y=s[1], z=s[2], xy=s[3], yz=s[4], zx=s[5];
        out.pressure = -(x+y+z)/3;
        out.mises = std::sqrt(.5*((x-y)*(x-y)+(y-z)*(y-z)+(z-x)*(z-x))
                              +3*(xy*xy+yz*yz+zx*zx));
    }
    return out;
}

template<class T>
Cell line(int pid, bool alive, const BeamState<T>& b, const BeamMaterial<T>& m) {
    Cell out{pid,int(alive),0,0,0};
    for (int i=0; i<m.fiber_count(); ++i) {
        const auto& f=b.point(i);
        const double weight=m.nfiber ? double(m.fibers[i].x)/m.area() : 1./m.fiber_count();
        out.damage = std::max(out.damage,double(f.epsp));
        if (alive) {
            const double x=f.stress.x, y=f.stress.y, z=f.stress.z;
            out.pressure -= weight*x/3;
            out.mises += weight*std::sqrt(x*x+3*(y*y+z*z));
        }
    }
    return out;
}

template<class T>
Cell shell(int pid,const StructuralModel<T>& m,const StructuralState<T>& s,int e) {
    const bool alive=s.shell_alive[e]!=0;
    const int nip=m.shells[e].nip;
    Cell out{pid,int(alive),0,0,0};
    for (int i=0; i<nip; ++i) {
        const auto ip=shell_point(m,s,e,i);
        out.damage=std::max(out.damage,double(ip.epsp));
        if (!alive) continue;
        const double x=ip.stress[0], y=ip.stress[1];
        const double xy=ip.stress[3], yz=ip.stress[4], zx=ip.stress[5];
        const double w=.5*shell_rule(m,e,i).w;
        out.pressure-=w*(x+y)/3;
        out.mises+=w*std::sqrt(x*x+y*y-x*y+3*(xy*xy+yz*yz+zx*zx));
    }
    return out;
}

// Access the checkpoint's SoA planes or the coupled model's AoS fields in
// place. The rigid body is not a deformable cell in the structural state.
template<class T, class NodeField, class CellField>
void write(const std::string& path, const Mesh<T>& mesh, const std::vector<Vec<T>>& bx,
           const std::vector<BeamElement<T>>& beams, NodeField node, CellField cell,
           const StructuralModel<T>* model=nullptr) {
    const auto ns=mesh.X0.size(), es=mesh.nodes.size()/8;
    const auto lines=beams.size()+(model ? model->discrete.size() : 0);
    const auto nh=model ? model->shells.size() : 0;
    // Collapse alias points so a shared corner is topologically continuous
    // in the exported grid as well as in the solver.
    std::vector<std::size_t> index(bx.size(),std::size_t(-1));
    std::vector<std::size_t> active;
    if (model) for (const auto pair : model->shared_nodes) index.at(pair.beam)=pair.solid;
    for (std::size_t j=0; j<bx.size(); ++j) {
        if (index[j]!=std::size_t(-1)) continue;
        index[j]=ns+active.size();
        active.push_back(ns+j);
    }
    const auto nn=ns+active.size();
    const auto vertices=es+lines+nh ? 0 : nn;
    const auto ne=es+lines+nh+vertices;
    const auto id=[&](std::size_t i) { return i<ns ? i : active[i-ns]; };
    if (ns || !mesh.nodes.empty()) mesh.validate();
    std::ofstream out(path);
    if (!out) throw std::runtime_error("Cannot create VTK file " + path);
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10)
        << "# vtk DataFile Version 3.0\n# OpenExplicit VTK export (true 1x physical deformation scale)\n"
           "ASCII\nDATASET UNSTRUCTURED_GRID\nPOINTS " << nn << " double\n";
    for (std::size_t i=0; i<nn; ++i) {
        const Vec<T> x = i<ns ? Vec<T>{mesh.X0[i],mesh.Y0[i],mesh.Z0[i]} : bx[id(i)-ns];
        const auto u = node(id(i),false);
        out << double(x.x)+u.x << ' ' << mesh.origin_y+x.y+u.y << ' ' << double(x.z)+u.z << '\n';
    }
    std::size_t size=es+mesh.node_corner_idx.size()+3*lines+2*vertices;
    if (model) for (const auto& e : model->shells) size+=1+e.count;
    out << "CELLS " << ne << ' ' << size << '\n';
    for (std::size_t e=0; e<es; ++e) {
        const int count=mesh.corners(int(e));
        out << count;
        for (int a=0; a<count; ++a) out << ' ' << mesh.nodes[a*es+e];
        out << '\n';
    }
    auto line_cell=[&](const auto& b) { out << "2 " << index.at(b.a) << ' ' << index.at(b.b) << '\n'; };
    for (const auto& b : beams) line_cell(b);
    if (model) {
        for (const auto& d : model->discrete) line_cell(d);
        for (const auto& e : model->shells) {
            out << e.count;
            for (int a=0; a<e.count; ++a) out << ' ' << index.at(e.node[a]);
            out << '\n';
        }
    }
    for (std::size_t i=0; i<vertices; ++i) out << "1 " << i << '\n';
    out << "CELL_TYPES " << ne << '\n';
    for (std::size_t i=0; i<es; ++i) {
        const int count=mesh.corners(int(i));
        out << (count==4 ? 10 : count==6 ? 13 : 12) << '\n';
    }
    for (std::size_t i=0; i<lines; ++i) out << "3\n";
    if (model) for (const auto& e : model->shells) out << (e.count==3 ? 5 : 9) << '\n';
    for (std::size_t i=0; i<vertices; ++i) out << "1\n";
    out << "POINT_DATA " << nn << '\n';
    for (int v=0; v<2; ++v) {
        out << "VECTORS " << (v ? "velocity_m_s" : "displacement_m") << " double\n";
        for (std::size_t i=0; i<nn; ++i) {
            const auto a = node(id(i),v!=0);
            out << a.x << ' ' << a.y << ' ' << a.z << '\n';
        }
    }
    out << "CELL_DATA " << ne << '\n';
    auto scalar = [&](const char* field, auto member) {
        out << "SCALARS " << field << " 1\nLOOKUP_TABLE default\n";
        for (std::size_t i=0; i<ne; ++i) out << cell(i).*member << '\n';
    };
    scalar("part_id int",&Cell::part);
    scalar("alive int",&Cell::alive);
    scalar("pressure_pa double",&Cell::pressure);
    scalar("von_mises_pa double",&Cell::mises);
    scalar("damage_or_epsp double",&Cell::damage);
    out.close();
    if (!out) throw std::runtime_error("VTK write failed " + path);
}

} // namespace vtk_detail

template<class T>
void write_vtk_unstructured(const std::string& path, const StructuralModel<T>& m,
                            const StructuralState<T>& s) {
    const auto ns=m.solid.X0.size(), nb=m.beam_x.size(), es=m.solid.nodes.size()/8, eb=m.beams.size();
    if (s.solid_u.size()!=ns || s.solid_v.size()!=ns || s.beam_u.size()!=nb || s.beam_v.size()!=nb ||
        s.solid_state.size()!=es || s.beam_state.size()!=eb || s.solid_alive.size()!=es ||
        s.shell_state.size()!=m.shells.size() || s.shell_alive.size()!=m.shells.size() ||
        s.discrete_state.size()!=m.discrete.size() || s.rigid_bodies.size()!=m.rigid_bodies.size() ||
        s.beam_alive.size()!=eb || (!m.solid_part_id.empty() && m.solid_part_id.size()!=es) ||
        (!m.beam_part_id.empty() && m.beam_part_id.size()!=eb))
        throw std::invalid_argument("Inconsistent structural fields for VTK");
    if (!ns && !nb && !m.rigid_bodies.empty()) {
        // A rigid-only deck has no deformable connectivity. Keep its actual
        // material points (including rotation about the center of mass).
        std::vector<Vec<double>> x,u,v;
        std::vector<int> pid;
        for (std::size_t j=0; j<m.rigid_bodies.size(); ++j) {
            const auto& body=m.rigid_bodies[j];
            const auto& state=s.rigid_bodies[j];
            Vec<double> center{};
            double mass=0;
            for (const auto& p : body.points) { center=center+p.x*p.mass; mass+=p.mass; }
            if (!(mass>0)) continue;
            center=center*(1./mass);
            for (const auto& p : body.points) {
                const auto arm=structural_detail::rigid_detail::rotate(state.q,p.x-center);
                x.push_back(p.x);
                u.push_back(state.u_cm+(arm-(p.x-center)));
                v.push_back(state.v_cm+cross(state.omega,arm));
                pid.push_back(body.pid);
            }
        }
        Mesh<double> empty;
        empty.origin_y=m.solid.origin_y;
        vtk_detail::write<double>(path,empty,x,{},
            [&](std::size_t i,bool speed) { return speed ? v[i] : u[i]; },
            [&](std::size_t i) { return vtk_detail::Cell{pid[i],1,0,0,0}; });
        return;
    }
    auto node = [&](std::size_t i, bool v) {
        if (i<ns) return v ? s.solid_v[i] : s.solid_u[i];
        return v ? s.beam_v[i-ns] : s.beam_u[i-ns];
    };
    auto cell = [&](std::size_t e) {
        if (e<es) {
            const auto& h = s.solid_state[e];
            return vtk_detail::hex(m.material(int(e)),m.solid_part_id.empty()?1:m.solid_part_id[e],
                                   s.solid_alive[e]!=0,h.stress,h.kc.lam,solid_scalar(m,s,int(e)),h.cscm.damage);
        }
        e -= es;
        if (e<eb) return vtk_detail::line(m.beam_part_id.empty()?2:m.beam_part_id[e],
                                      s.beam_alive[e]!=0,s.beam_state[e],m.beams[e].mat);
        e-=eb;
        if (e<m.discrete.size())
            return vtk_detail::Cell{m.discrete_part_id.empty()?4:m.discrete_part_id.at(e),1,0,0,0};
        e-=m.discrete.size();
        if (e<m.shells.size())
            return vtk_detail::shell(m.shell_part_id.empty()?3:m.shell_part_id.at(e),
                                     m,s,int(e));
        return vtk_detail::Cell{0,1,0,0,0};
    };
    vtk_detail::write(path,m.solid,m.beam_x,m.beams,node,cell,&m);
}

template<class T>
void write_vtk_unstructured(const std::string& path, const Mesh<T>& mesh,
                            const SolverConfig& cfg, const Checkpoint<T>& s) {
    const auto nn=mesh.X0.size(), ne=mesh.nodes.size()/8;
    s.validate(nn,ne);
    if (s.material!=cfg.material) throw std::invalid_argument("VTK material mismatch");
    auto node = [&](std::size_t i, bool v) {
        const auto& a = v ? s.v : s.u;
        return Vec<T>{a[i],a[i+nn],a[i+2*nn]};
    };
    auto cell = [&](std::size_t e) {
        T stress[6];
        for (int j=0; j<6; ++j) stress[j]=s.stress[j*ne+e];
        return vtk_detail::hex(cfg,1,s.alive.empty() || s.alive[e],stress,
                               s.kc_lam.empty()?T(0):s.kc_lam[e],s.epsp.empty()?T(0):s.epsp[e],
                               s.cscm.empty()?T(0):s.cscm[e].damage);
    };
    vtk_detail::write<T>(path,mesh,{},{},node,cell);
}

} // namespace fhy
