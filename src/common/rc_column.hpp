#pragma once

#include "structural_model.hpp"
#include <cmath>

namespace fhy {

enum class RCDamagePreset { Intact, PreDamaged, Crater };

struct RCColumnSpec {
    Grid grid{4,12,4,0,.16,.48,.16};
    double bar_cover = .03; // face to centreline
    int hoop_stride = 2;   // axial elements between hoops
    double delta = .004, ramp = .015, tend = .015;
    double clearance = .0005;
    double damage_lambda = 3.5e-4;
};

namespace rc_detail {

// Keep the lattice order, dropping both the crater cells and orphan nodes.
// Rebuild the corner-major connectivity and its per-node inverse together.
template<class T>
Mesh<T> excavate(const Mesh<T>& src, const Grid& g) {
    Mesh<T> dst{};
    dst.origin_y = src.origin_y;
    std::vector<int> remap(src.node_count(),-1), keep;
    for (int e=0; e<src.element_count(); ++e) {
        const double y = (e/(g.nx*g.nz)+.5)/g.ny;
        if ((e%g.nx+.5) > .5*g.nx && y >= 1./3 && y <= 2./3) continue;
        keep.push_back(e);
        for (int a=0; a<8; ++a) remap[src.nodes[a*src.element_count()+e]]=0;
    }
    for (int n=0; n<src.node_count(); ++n) {
        if (remap[n]<0) continue;
        remap[n] = dst.node_count();
        dst.X0.push_back(src.X0[n]);
        dst.Y0.push_back(src.Y0[n]);
        dst.Z0.push_back(src.Z0[n]);
        dst.bc.push_back(src.bc[n]);
    }
    const auto& p = src.probes;
    dst.probes = {remap[p.bottom],remap[p.middle],remap[p.top],remap[p.left],remap[p.middle]};
    const int ne = int(keep.size());
    dst.nodes.resize(8*ne);
    for (int e=0; e<ne; ++e) {
        for (int a=0; a<8; ++a) {
            const int n = remap[src.nodes[a*src.element_count()+keep[e]]];
            dst.nodes[a*ne+e] = n;
        }
    }
    dst.build_adjacency();
    return dst;
}

} // namespace rc_detail

template<class T>
StructuralModel<T> make_rc_column(RCDamagePreset preset, const RCColumnSpec& spec = {}) {
    const auto& g = spec.grid;
    const double dx = .5*g.width-spec.bar_cover, dz = .5*g.depth-spec.bar_cover;
    if (!(std::isfinite(g.width) && std::isfinite(g.height) && std::isfinite(g.depth) &&
          spec.bar_cover>0 && dx>0 && dz>0 && spec.hoop_stride>0 && spec.clearance>=0 &&
          std::isfinite(spec.clearance) && spec.damage_lambda>=0 && std::isfinite(spec.damage_lambda)))
        throw std::invalid_argument("Invalid RC column cage, clearance or damage");
    StructuralModel<T> m;
    m.cfg.material = MaterialModel::KCConcrete;
    m.cfg.delta = spec.delta;
    m.cfg.ramp = spec.ramp;
    m.cfg.tend = spec.tend;
    m.cfg.sample_every = 10;
    m.cfg.validate();
    m.solid = make_bar<T>(g);
    if (preset==RCDamagePreset::Crater)
        m.solid = rc_detail::excavate(m.solid,g);
    const int es = m.solid.element_count();
    m.solid_part_id.assign(es,1);
    m.solid_bc.resize(m.solid.node_count());
    for (int i=0; i<m.solid.node_count(); ++i)
        if (m.solid.bc[i]&Bottom) m.solid_bc[i]=FixX|FixY|FixZ;
    if (preset==RCDamagePreset::PreDamaged) {
        m.initial_solid_data.resize(es);
        // R12 IVEFLG=1 supplies this reference volume with the damage
        // history. Compute it before rounding individual nodal coordinates.
        const T volume = T((g.width/g.nx)*(g.height/g.ny)*(g.depth/g.nz));
        for (int e=0; e<es; ++e) {
            const double y = (e/(g.nx*g.nz)+.5)/g.ny;
            if ((e%g.nx+.5) > .5*g.nx && y>=.25 && y<=.75) {
                m.initial_solid_data[e].kc.lam = T(spec.damage_lambda);
                m.initial_solid_data[e].kc.V0 = volume;
            }
        }
    }

    // The cage survives excavation. CBIS leaves reinforcement inside the
    // void unbound and couples it again where the concrete resumes.
    m.cbis = true;
    constexpr unsigned char fixed = FixX|FixY|FixZ|FixRX|FixRY|FixRZ;
    const Vec<T> corners[] = {{T(-dx),0,T(-dz)}, {T(dx),0,T(-dz)},
                              {T(dx),0,T(dz)}, {T(-dx),0,T(dz)}};
    for (int j=0; j<=g.ny; ++j) {
        for (auto x : corners) {
            x.y = T(g.height*(double(j)/g.ny));
            m.beam_x.push_back(x);
            m.beam_bc.push_back(j ? static_cast<unsigned char>(0) : fixed);
        }
    }
    for (int i=0; i<4*g.ny; ++i) {
        m.beams.push_back({i,i+4,{}, {1,0,0}});
        m.beam_part_id.push_back(4);
    }
    BeamMaterial<T> hoop;
    hoop.E=T(180.e9);
    hoop.sigy=T(394.e6);
    hoop.D=T(.008);
    for (int j=spec.hoop_stride; j<g.ny; j+=spec.hoop_stride) {
        for (int k=0; k<4; ++k) {
            m.beams.push_back({4*j+k,4*j+(k+1)%4,hoop,{0,1,0}});
            m.beam_part_id.push_back(3);
        }
    }

    m.contact = true;
    const double w = g.width+.04, h = .02, d = g.depth+.04;
    const double mass = 7850*w*h*d;
    m.plate.center = {0,T(g.height+spec.clearance+.5*h),0};
    m.plate.half = {T(.5*w),T(.5*h),T(.5*d)};
    m.plate.mass = T(mass);
    m.plate.Izz = T(mass*(w*w+h*h)/12.);
    m.plate.nx = m.plate.nz = 8;
    // The analytical platen has a rectangular 8 x 8 contact grid. Expose
    // its two skins in the same order as gen_m3d_rc_column_deck.py.
    auto& mesh=m.plate_mesh;
    mesh.pid=10;
    const int first=int(m.solid.X0.size()+m.beam_x.size())+1;
    for (int j=0; j<2; ++j) for (int k=0; k<=8; ++k) for (int i=0; i<=8; ++i) {
        const int n=i+9*k+81*j;
        mesh.node_ids.push_back(first+n);
        mesh.points.push_back({w*(i-4)/8,g.height+spec.clearance+h*j,d*(k-4)/8});
        if (j==0 && k<8 && i<8)
            mesh.cells.push_back({es+1+i+8*k,10,12,{n,n+1,n+82,n+81,n+9,n+10,n+91,n+90}});
    }
    for (int i=0; i<=100; ++i) {
        const double r = double(i)/100;
        m.plate_uy.push_back({spec.ramp*r,-spec.delta*smooth_step(r)});
    }
    m.damping_global = {{0,200},{spec.ramp,200}};
    m.dt2ms = -1.5e-6;
    m.section_y = {.25*g.height,.5*g.height,.75*g.height};
    return m;
}

} // namespace fhy
