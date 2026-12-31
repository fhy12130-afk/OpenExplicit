#pragma once

#include "common/mesh.hpp"
#include "common/mixed_solid.hpp"
#include "cpu/structural_cpu.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace m5_solids {
using namespace fhy;

inline void check(bool ok, const char* reason) {
    if (!ok) throw std::runtime_error(reason);
}

template<class T>
void patch(SolidForm form) {
    // Unit cube or its simplex/prism subdivisions, then an isochoric shear.
    const Vec<T> box[] = {{0,0,0},{1,0,0},{1,1,0},{0,1,0},
                          {0,0,1},{1,0,1},{1,1,1},{0,1,1}};
    const int prism[] = {0,1,3,4,5,7};
    const int tetra[] = {0,1,3,4};
    const int n = solid_corners(form);
    Vec<T> x[8]{}, v[8]{}, f[8]{};
    for (int i=0; i<n; ++i) {
        const auto p = box[n==8 ? i : n==6 ? prism[i] : tetra[i]];
        x[i] = {p.x+T(.25)*p.z,p.y+T(.125)*p.x,p.z};
        v[i] = {x[i].x+T(.5)*x[i].y,T(-2)*x[i].y+x[i].z,T(.25)*x[i].z-x[i].x};
    }
    const auto g = solid_geometry(form,x);
    constexpr double tol = sizeof(T)==4 ? 2.e-5 : 2.e-12;
    const double expected_volume = n==8 ? 1. : n==6 ? .5 : 1./6;
    check(g.length>0 && std::abs(g.volume-expected_volume)<tol,"mixed solid volume or CFL");
    SolverConfig c;
    c.material = MaterialModel::J2Plastic;
    c.q1 = c.q2 = 0;
    const Material<T> m(c);
    State<T> s{}, points[8]{};
    const double dt = 1.e-5;
    const double tr = -.75;
    advance_solid(form,x,v,g,m,dt,s,f,points,tr,tr*dt);
    const double expected[] = {m.lambda*tr+2*m.shear,m.lambda*tr-4*m.shear,m.lambda*tr+.5*m.shear,
                               .5*m.shear,double(m.shear),-double(m.shear)};
    for (int i=0; i<6; ++i)
        check(std::abs(s.stress[i]-dt*expected[i])<tol*c.young*dt,"affine mixed solid stress");
    Vec<T> sum{}, torque{};
    for (int i=0; i<n; ++i) {
        sum = sum+f[i];
        torque = torque+cross(x[i],f[i]);
    }
    check(std::sqrt(dot(sum,sum)+dot(torque,torque))<tol*c.young*dt,"internal force or torque imbalance");

    // Rotate a nonzero prestress through pi/2. Rigid rotation must do no
    // work and leave the equivalent stress and plastic history unchanged.
    s = {};
    s.stress[0] = T(1.e6);
    for (auto& point : points) point = s;
    const auto angle = std::acos(-1.)/16.;
    for (int k=0; k<8; ++k) {
        const T sn = T(std::sin(angle)), cs = T(std::cos(angle));
        for (int i=0; i<n; ++i) {
            const auto p = x[i];
            x[i] = {cs*p.x-sn*p.y,sn*p.x+cs*p.y,p.z};
            v[i] = {-x[i].y,x[i].x,0};
        }
        advance_solid(form,x,v,solid_geometry(form,x),m,angle,s,f,points);
    }
    for (int i=0; i<6; ++i)
        check(std::abs(s.stress[i]-(i==1 ? 1.e6 : 0.))<tol*1.e6,"prestressed rotation");
    check(s.epsp==0 && std::abs(s.ie)<tol*1.e6 && s.hg==0,"rigid rotation work");
}

inline constexpr int tet[][4] = {{0,1,2,6},{0,2,3,6},{0,3,7,6},
                                 {0,7,4,6},{0,4,5,6},{0,5,1,6}};
inline constexpr int wedge[][6] = {{0,4,5,3,7,6},{0,5,1,3,6,2}};

// Six conforming tetrahedra about the 0--6 diagonal or two conforming
// prisms per brick. All four meshes share the same nodes and supports.
inline Mesh<double> split_mesh(SolidForm form) {
    Grid grid;
    grid.nx = grid.nz = 2;
    grid.ny = 10;
    grid.width = grid.depth = .04;
    grid.height = .20;
    auto mesh = make_bar<double>(grid);
    const int base = mesh.element_count();
    const int n = solid_corners(form);
    const int count = n==8 ? 1 : n==6 ? 2 : 6;
    const int ne = base*count;
    std::vector<int> nodes(8*ne,-1);
    for (int e=0; e<ne; ++e) {
        for (int i=0; i<n; ++i) {
            const int a = n==8 ? i : n==6 ? wedge[e%2][i] : tet[e%6][i];
            nodes[i*ne+e] = mesh.nodes[a*base+e/count];
        }
    }
    mesh.nodes.swap(nodes);
    mesh.forms.assign(ne,form);
    mesh.build_adjacency();
    check(int(mesh.node_corner_idx.size())==ne*n,"inactive corners present in CSR");
    return mesh;
}

inline StructuralModel<double> cantilever(SolidForm form) {
    StructuralModel<double> m;
    m.solid = split_mesh(form);
    m.cfg.young = 200.e9;
    m.cfg.poisson = .30;
    m.cfg.rho = 7800.;
    m.cfg.material = MaterialModel::J2Plastic;
    m.cfg.sigy = 300.e6;
    m.cfg.etan = 1.e9;
    m.cfg.beta = .5;
    m.cfg.tend = .010;
    TimeCurve tip;
    constexpr int segments = 1000;
    for (int i=0; i<=segments; ++i) {
        const double r = double(i)/segments;
        tip.push_back({m.cfg.tend*r,.010*smooth_step(r)});
    }
    m.solid_bc.resize(m.solid.node_count());
    for (int i=0; i<m.solid.node_count(); ++i) {
        if (m.solid.bc[i]&Bottom) m.solid_bc[i] = FixX|FixY|FixZ;
        if (m.solid.bc[i]&Top) m.solid_motion.push_back({i,0,tip});
    }
    return m;
}

inline double shear(const StructuralModel<double>& m, const StructuralResult<double>& r) {
    const auto& mesh = m.solid;
    double force = 0, total = 0;
    for (int i=0; i<mesh.node_count(); ++i) {
        if (mesh.bc[i]&Bottom) force -= r.state.solid_force[i].x;
        if (mesh.bc[i]&Top) check(std::abs(r.state.solid_u[i].x-.010)<1.e-14,"bending tip stroke");
        total += r.solid_mass[i];
    }
    const double mass = m.cfg.rho*.04*.04*.20;
    check(std::abs(r.physical_mass-mass)<1.e-12 && std::abs(total-mass)<1.e-12,"bending mass");
    return force/1.e3;
}

inline double bend(SolidForm form) {
    auto m = cantilever(form);
    const auto result = solve_structural_cpu(m);
    const double kN = shear(m,result);
    std::cout << "ELFORM=" << int(form) << " J2 base shear " << kN << " kN\n";
    if (solid_extra_ips(form)) {
        const auto& ips = result.state.solid_ip_state;
        check(int(ips.size())==solid_extra_ips(form)*m.solid.element_count(),"integration point count");
        check(ips[0].epsp>0 && std::abs(ips[0].epsp-ips[1].epsp)>1.e-6,"independent IP plasticity");
    }
#ifdef FHY_HAS_CUDA
    check(std::abs(shear(m,solve_structural_gpu(m))-kN)<.01,"mixed solid CUDA Gather");
    m.cfg.assembly = AssemblyMode::Atomic;
    check(std::abs(shear(m,solve_structural_gpu(m))-kN)<.01,"mixed solid CUDA Atomic");
#endif
    if (form==SolidForm::Tet4_NodalPressure) {
        m.cfg.assembly = AssemblyMode::Atomic;
        check(std::abs(shear(m,solve_structural_cpu(m))-kN)<1.e-6,"nodal pressure CPU Atomic");
    }
    return kN;
}

// Mirror tets with opposite volume increments. At each of their three
// shared nodes the volumetric rates cancel only for identical material
// IDs. Both cases must preserve the exact local stress difference.
inline void pressure_interface() {
    StructuralModel<double> m;
    m.cfg.dt = 1.e-6;
    m.cfg.steps = 1;
    m.cfg.threads = 2;
    auto& a = m.solid;
    a.X0 = {0,1,0,0,0};
    a.Y0 = {0,0,1,0,0};
    a.Z0 = {0,0,0,1,-1};
    a.bc.resize(5);
    a.forms.assign(2,SolidForm::Tet4_NodalPressure);
    a.nodes = {0,0,1,2,2,1,3,4};
    a.nodes.resize(16,-1);
    a.build_adjacency();
    m.solid_bc.assign(5,FixX|FixY|FixZ);
    for (int i=3; i<=4; ++i) m.solid_motion.push_back({i,2,{{0,0},{m.cfg.dt,m.cfg.dt}}});
    const MaterialModel laws[] = {MaterialModel::Elastic,MaterialModel::KCConcrete};
    for (auto law : laws) {
        m.cfg.material = law;
        m.solid_materials.assign(2,m.cfg);
        const Material<double> mat(m.cfg);
        for (int split=0; split<2; ++split) {
            m.solid_material_id = {0,split};
            const AssemblyMode modes[] = {AssemblyMode::Gather,AssemblyMode::Atomic};
            for (auto mode : modes) {
                m.cfg.assembly = mode;
                const auto result = solve_structural_cpu(m);
                for (int e=0; e<2; ++e) {
                    const auto* s = result.state.solid_state[e].stress;
                    const double dv = e ? -m.cfg.dt : m.cfg.dt;
                    const double local = dv/(1+dv);
                    const double volumetric = law==MaterialModel::Elastic ? local : std::log1p(dv);
                    const double expected = (mat.lambda+2*mat.shear/3)*volumetric*(split ? 1. : .25);
                    check(std::abs((s[0]+s[1]+s[2])/3-expected)<1.e-4,"Tet4 material pressure interface");
                    check(std::abs(s[2]-s[0]-2*mat.shear*local)<1.e-4,"Tet4 exact local deviator");
                }
            }
        }
    }
}

// A single mesh deliberately joins quads to pairs of triangular faces.
// Reference CBIS points visit all five formulations. The small plate misses
// every solid node, so the entire normal reaction uses reverse projection.
inline void mixed_hosts() {
    StructuralModel<double> m;
    auto& mesh = m.solid;
    mesh = make_bar<double>({1,5,1,0,.02,.10,.02});
    const SolidForm layers[] = {SolidForm::Hex8_1Pt,SolidForm::Hex8_8Pt,SolidForm::Tet4_1Pt,
                                SolidForm::Wedge6_2Pt,SolidForm::Tet4_NodalPressure};
    std::vector<std::array<int,8>> cells;
    for (int i=0; i<5; ++i) {
        const int n = solid_corners(layers[i]);
        const int count = n==8 ? 1 : n==6 ? 2 : 6;
        for (int k=0; k<count; ++k) {
            std::array<int,8> cell{};
            for (int a=0; a<n; ++a) {
                const int j = n==8 ? a : n==6 ? wedge[k][a] : tet[k][a];
                cell[a] = mesh.nodes[j*5+i];
            }
            cells.push_back(cell);
            mesh.forms.push_back(layers[i]);
        }
    }
    mesh.nodes.resize(8*cells.size());
    for (std::size_t e=0; e<cells.size(); ++e)
        for (int j=0; j<8; ++j) mesh.nodes[j*cells.size()+e]=cells[e][j];
    mesh.build_adjacency();

    m.cbis = true;
    m.ncoup = 3;
    m.beam_x = {{.003,.01,-.002},{.003,.09,-.002}};
    m.beam_v.assign(2,{.1,0,0});
    m.beams.push_back({0,1,{},{0,0,1}});
    const auto cbis = make_cbis(mesh,m.beam_x,m.beams,{1.},m.ncoup);
    std::array<bool,5> visited{};
    for (const auto& p : cbis.points) {
        check(p.host_eid>=0,"CBIS missed mixed solid");
        Vec<double> x{};
        double weight = 0;
        for (int i=0; i<8; ++i) {
            const int n = p.nodes[i];
            check(n>=0 && n<mesh.node_count() && p.N[i]>=0,"CBIS invalid corner");
            x = x+Vec<double>{mesh.X0[n],mesh.Y0[n],mesh.Z0[n]}*p.N[i];
            weight += p.N[i];
        }
        const auto goal = m.beam_x[p.a]*(1-p.s)+m.beam_x[p.b]*p.s;
        const int layer = int(goal.y/.02);
        check(layers[layer]==mesh.form(p.host_eid),"wrong mixed CBIS host");
        visited[layer]=true;
        check(std::abs(weight-1.)<1.e-13 && dot(x-goal,x-goal)<1.e-28,"mixed CBIS interpolation");
    }
    for (bool bound : visited) check(bound,"missing mixed CBIS layer");

    m.contact = true;
    m.plate = {{0,.105,0},{.005,.005,.005},2,1,false};
    m.plate.nx = m.plate.nz = 2;
    m.plate_uy = {{0,0},{2.e-6,-1.e-6}};
    const auto surface = make_contact(mesh,m.plate,false);
    check(surface.quad.size()==2 && surface.node.size()==4,"internal mixed face in contact");
    m.cfg.dt = .5e-6;
    m.cfg.steps = 4;
    m.solid_bc.assign(mesh.node_count(),FixX|FixY|FixZ);
    auto verify = [](const StructuralResult<double>& r) {
        const auto& s = r.state;
        for (int host : s.contact.reverse_host)
            check(host>=0,"missing reverse triangle sample");
        const auto& plate = s.contact.plate;
        double sum = plate.force.y;
        for (auto f : s.contact_force) sum += f.y;
        check(plate.force.y>0 && std::abs(sum)<1.e-9,"mixed reverse contact balance");
        check(std::abs(s.beam_v[0].x)<.1,"mixed beam not coupled");
        return plate.force.y;
    };
    const double reaction = verify(solve_structural_cpu(m));
    m.cfg.assembly = AssemblyMode::Atomic;
    check(std::abs(verify(solve_structural_cpu(m))-reaction)<1.e-9,"mixed contact scatter");
#ifdef FHY_HAS_CUDA
    check(std::abs(verify(solve_structural_gpu(m))-reaction)<1.e-6,"mixed contact CUDA");
#endif
}

} // namespace m5_solids

inline void test_m5_solids() {
    using namespace m5_solids;
    const SolidForm forms[] = {SolidForm::Hex8_8Pt, SolidForm::Wedge6_2Pt,
                               SolidForm::Tet4_1Pt, SolidForm::Tet4_NodalPressure};
    for (auto form : forms) {
        patch<double>(form);
        patch<float>(form);
    }
    pressure_interface();
    mixed_hosts();
    const double hex = bend(forms[0]), wedge_shear = bend(forms[1]);
    const double locked = bend(forms[2]), projected = bend(forms[3]);
    check(std::abs(hex/31.39-1.)<.05 && std::abs(wedge_shear/33.2-1.)<.05,"R12 hex/wedge bending");
    check(locked>85 && std::abs(locked/111.29-1.)<.05,"R12 constant strain tet locking");
    check(projected>30 && projected<52 && std::abs(projected/44.66-1.)<.05,"R12 nodal tet shear");
    check(projected<.5*locked && projected-hex<.5*(locked-hex),"nodal pressure locking reduction");
}
