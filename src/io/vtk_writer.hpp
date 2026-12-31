#pragma once

#include "common/structural_model.hpp"
#include <algorithm>
#include <cmath>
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
    else if (c.material==MaterialModel::J2Plastic) out.damage = epsp;
    if (alive) {
        const double x=s[0], y=s[1], z=s[2], xy=s[3], yz=s[4], zx=s[5];
        out.pressure = -(x+y+z)/3;
        out.mises = std::sqrt(.5*((x-y)*(x-y)+(y-z)*(y-z)+(z-x)*(z-x))
                              +3*(xy*xy+yz*yz+zx*zx));
    }
    return out;
}

template<class T>
Cell line(int pid, bool alive, const BeamState<T>& b) {
    Cell out{pid,int(alive),0,0,0};
    for (const auto& f : b.fiber) {
        out.damage = std::max(out.damage,double(f.epsp));
        if (alive) {
            const double x=f.stress.x, y=f.stress.y, z=f.stress.z;
            out.pressure -= x/12;
            out.mises += .25*std::sqrt(x*x+3*(y*y+z*z));
        }
    }
    return out;
}

// Access the checkpoint's SoA planes or the coupled model's AoS fields in
// place. The rigid body is not a deformable cell in the structural state.
template<class T, class NodeField, class CellField>
void write(const std::string& path, const Mesh<T>& mesh, const std::vector<Vec<T>>& bx,
           const std::vector<BeamElement<T>>& beams, NodeField node, CellField cell) {
    const auto ns=mesh.X0.size(), es=mesh.nodes.size()/8;
    const auto nn=ns+bx.size(), ne=es+beams.size();
    if (ns || !mesh.nodes.empty()) mesh.validate();
    if (!ne) throw std::invalid_argument("VTK requires at least one element");
    std::ofstream out(path);
    if (!out) throw std::runtime_error("Cannot create VTK file " + path);
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10)
        << "# vtk DataFile Version 3.0\n# OpenExplicit VTK export (true 1x physical deformation scale)\n"
           "ASCII\nDATASET UNSTRUCTURED_GRID\nPOINTS " << nn << " double\n";
    for (std::size_t i=0; i<nn; ++i) {
        const Vec<T> x = i<ns ? Vec<T>{mesh.X0[i],mesh.Y0[i],mesh.Z0[i]} : bx[i-ns];
        const auto u = node(i,false);
        out << double(x.x)+u.x << ' ' << mesh.origin_y+x.y+u.y << ' ' << double(x.z)+u.z << '\n';
    }
    out << "CELLS " << ne << ' ' << es+mesh.node_corner_idx.size()+3*beams.size() << '\n';
    for (std::size_t e=0; e<es; ++e) {
        const int count=mesh.corners(int(e));
        out << count;
        for (int a=0; a<count; ++a) out << ' ' << mesh.nodes[a*es+e];
        out << '\n';
    }
    for (const auto& b : beams) out << "2 " << ns+b.a << ' ' << ns+b.b << '\n';
    out << "CELL_TYPES " << ne << '\n';
    for (std::size_t i=0; i<es; ++i) {
        const int count=mesh.corners(int(i));
        out << (count==4 ? 10 : count==6 ? 13 : 12) << '\n';
    }
    for (std::size_t i=es; i<ne; ++i) out << "3\n";
    out << "POINT_DATA " << nn << '\n';
    for (int v=0; v<2; ++v) {
        out << "VECTORS " << (v ? "velocity_m_s" : "displacement_m") << " double\n";
        for (std::size_t i=0; i<nn; ++i) {
            const auto a = node(i,v!=0);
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
        s.beam_alive.size()!=eb || (!m.solid_part_id.empty() && m.solid_part_id.size()!=es) ||
        (!m.beam_part_id.empty() && m.beam_part_id.size()!=eb))
        throw std::invalid_argument("Inconsistent structural fields for VTK");
    auto node = [&](std::size_t i, bool v) {
        if (i<ns) return v ? s.solid_v[i] : s.solid_u[i];
        return v ? s.beam_v[i-ns] : s.beam_u[i-ns];
    };
    auto cell = [&](std::size_t e) {
        if (e<es) {
            const auto& h = s.solid_state[e];
            return vtk_detail::hex(m.material(int(e)),m.solid_part_id.empty()?1:m.solid_part_id[e],
                                   s.solid_alive[e]!=0,h.stress,h.kc.lam,h.epsp,h.cscm.damage);
        }
        e -= es;
        return vtk_detail::line(m.beam_part_id.empty()?2:m.beam_part_id[e],
                                s.beam_alive[e]!=0,s.beam_state[e]);
    };
    vtk_detail::write(path,m.solid,m.beam_x,m.beams,node,cell);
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
