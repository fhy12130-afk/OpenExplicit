#pragma once

#include "cpu/structural_cpu.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include <iostream>
#include <numeric>

namespace m3b_cbis {
using namespace fhy;

inline void check(bool ok, const char* what) {
    if (!ok) throw std::runtime_error(what);
}

template<class T>
double norm(Vec<T> a) { return std::sqrt(double(dot(a,a))); }

template<class T>
void projection(bool atomic) {
    const double tol = sizeof(T) == 4 ? 2e-6 : 1e-14;
    auto mesh = make_bar<T>({2,1,1,1050,.2,.1,.1});
    for (int n = 0; n < mesh.node_count(); ++n) {
        mesh.Y0[n] *= 1 + T(2.8)*mesh.Z0[n];
        mesh.X0[n] *= 1 + T(1.8)*mesh.Y0[n];
        mesh.Z0[n] *= 1 + T(.7)*mesh.Y0[n];
    }
    // A skew hex, two adjacent bars sharing a vertex, including an entire
    // bar on the common face, and a disconnected bar outside the mesh.
    const std::vector<Vec<T>> x{{T(-.04),T(.01),T(-.03)}, {0,T(.04),0}, {0,T(.09),T(.03)},
                                {T(.2),0,0}, {T(.2),T(.1),0}};
    const std::vector<BeamElement<T>> beams{{0,1},{1,2},{3,4}};
    auto coupling = make_cbis(mesh,x,beams,{T(.3),T(.4),T(.5)});
    auto c = coupling.view();
    check(c.nq == 11,"CBIS unique endpoint count");
    std::vector<double> share(x.size());
    for (const auto& p : coupling.points) {
        share[p.a] += (1-p.s)*p.mass;
        share[p.b] += p.s*p.mass;
        if (p.a >= 3) {
            check(p.host_eid == -1,"CBIS bound a point outside the mesh");
            continue;
        }
        check(p.host_eid == 0,"CBIS inverse map or shared-face tie break");
        Vec<T> mapped{};
        double sum = 0;
        for (int j = 0; j < 8; ++j) {
            const int n = p.nodes[j];
            sum += p.N[j];
            mapped = mapped + Vec<T>{mesh.X0[n],mesh.Y0[n],mesh.Z0[n]}*p.N[j];
        }
        const auto target = x[p.a]*(1-p.s)+x[p.b]*p.s;
        check(std::abs(sum-1)<tol && norm(mapped-target)<tol,"CBIS warped Hex8 weights");
    }
    const double lump[] = {.15,.35,.20,.25,.25};
    for (int n = 0; n < 5; ++n)
        check(std::abs(share[n]-lump[n]) < tol,"CBIS tributary beam mass");

    // Deliberately different effective and physical masses.
    std::vector<T> ms(mesh.node_count(),T(.21)), mb(x.size(),T(.45));
    std::vector<Vec<T>> vs(ms.size()), vb(mb.size());
    for (int i = 0; i < mesh.node_count(); ++i) vs[i] = {T(.1*i),T(-.02*i),T(.04*i)};
    for (int i = 0; i < 5; ++i) vb[i] = {T(-.1*i),T(.4),T(.15*i)};
    auto momentum = [&] {
        Vec<T> v{};
        for (int i = 0; i < mesh.node_count(); ++i) v = v + vs[i]*ms[i];
        for (int i = 0; i < 5; ++i) v = v + vb[i]*mb[i];
        return v;
    };
    unsigned char solid_alive[]{1,1}, beam_alive[]{1,1,1};
    auto step = [&] {
        if (atomic) {
            for (int i = 0; i < mesh.node_count(); ++i) c.begin_solid(i);
            for (int n = 0; n < 5; ++n) c.begin_beam(n);
        }
        for (int q = 0; q < c.nq; ++q) c.predict(q,solid_alive,beam_alive,vb.data(),vs.data(),atomic);
        for (int i = 0; i < mesh.node_count(); ++i) c.project_solid(i,ms.data(),vs.data(),atomic);
        for (int q = 0; q < c.nq; ++q) c.impulse(q,vs.data(),vb.data(),atomic);
        for (int n = 0; n < 5; ++n) c.project_beam(n,mb.data(),vb.data(),atomic);
    };
    // On a warped host, shape interpolation still reproduces an affine
    // velocity exactly. A compatible beam must not dissipate that motion.
    const auto original_solid = vs, original_beam = vb;
    const auto affine = [](Vec<T> a) {
        return Vec<T>{T(.2)-3*a.y,3*a.x+2*a.z,T(-.3)+a.z};
    };
    for (int i = 0; i < mesh.node_count(); ++i)
        vs[i] = affine({mesh.X0[i],mesh.Y0[i],mesh.Z0[i]});
    for (int i = 0; i < 5; ++i) vb[i] = affine(x[i]);
    step();
    for (int i = 0; i < mesh.node_count(); ++i)
        check(norm(vs[i]-affine({mesh.X0[i],mesh.Y0[i],mesh.Z0[i]}))<tol,"CBIS damped affine host");
    for (int i = 0; i < 5; ++i)
        check(norm(vb[i]-affine(x[i]))<tol,"CBIS damped compatible beam");
    vs = original_solid;
    vb = original_beam;
    const auto P = momentum();
    const auto original = vb;
    step();
    check(norm(vb[1]-original[1]) > .01 && norm(vb[3]-original[3]) == 0,"CBIS exchange");
    check(norm(momentum()-P)<tol,"CBIS conservation");
    beam_alive[0] = 0;
    step();
    const double live = std::accumulate(coupling.active_mass.begin(),coupling.active_mass.end(),0.);
    check(std::abs(live-.4) < tol,"CBIS mass after a shared beam fails");
    solid_alive[0] = 0;
    const auto saved = vb;
    step();
    for (int n = 0; n < 5; ++n)
        check(norm(vb[n]-saved[n]) == 0,"CBIS stale impulse or rebinding to neighboring solid");
}

inline StructuralModel<double> column() {
    StructuralModel<double> m;
    m.solid = make_bar<double>({1,10,1,0,.04,.20,.04});
    m.cfg.young = 30e9;
    m.cfg.rho = 2400;
    m.cfg.poisson = 0;
    m.cbis = true;
    m.ncoup = 2;
    const BeamMaterial<double> steel{160e9,.3,7850,410e6,1.5e9,.5,.14,.016};
    for (int n = 0; n <= 10; ++n) {
        m.beam_x.push_back({0,.02*n,0});
        if (n) m.beams.push_back({n-1,n,steel});
    }
    return m;
}

inline void dynamic() {
    auto m = column();
    m.cfg.dt = 1e-6;
    m.cfg.steps = 24;
    m.cfg.q1 = m.cfg.q2 = 0; // avoid lateral forces from volumetric viscosity
    m.solid_bc.assign(m.solid.node_count(),0);
    // Uniform transverse velocity projects to a rigid translation. The
    // axial gradient excites a wave to exercise both constitutive paths.
    for (int n = 0; n <= 10; ++n)
        m.beam_v.push_back({.12,.2+.01*(n-5),-.15});
    const auto cpu = solve_structural_cpu(m);
    const double steel_mass = .20*7850*std::acos(-1.)*.008*.008;
    check(std::abs(cpu.physical_mass-(.04*.04*.20*2400+steel_mass))<1e-13 && cpu.added_mass == 0,
          "CBIS double counted beam mass");
    Vec<double> p{};
    for (int i = 0; i < m.solid.node_count(); ++i)
        p = p + cpu.state.solid_v[i]*cpu.solid_mass[i];
    const double vx = .12*steel_mass/cpu.physical_mass;
    check(std::abs(cpu.state.solid_v.front().x-vx)<1e-11,"CBIS rigid translation projection");
    for (int i = 0; i <= 10; ++i)
        p = p + cpu.state.beam_v[i]*cpu.beam_mass[i];
    check(norm(p-m.beam_v[5]*steel_mass)<1e-12,"CBIS coupled linear momentum");
    auto compare = [&](const StructuralResult<double>& r) {
        for (int i = 0; i < m.solid.node_count(); ++i)
            check(norm(r.state.solid_v[i]-cpu.state.solid_v[i])<1e-10,"CBIS solid parity");
        for (int i = 0; i <= 10; ++i)
            check(norm(r.state.beam_v[i]-cpu.state.beam_v[i])<1e-10,"CBIS beam parity");
    };
#ifdef FHY_HAS_CUDA
    compare(solve_structural_gpu(m));
#endif
    m.cfg.assembly = AssemblyMode::Atomic;
    compare(solve_structural_cpu(m));
#ifdef FHY_HAS_CUDA
    compare(solve_structural_gpu(m));
#endif
}

inline void stiffness() {
    auto m = column();
    m.section_y = {.07,.11,.15};
    m.cfg.tend = .002;
    m.cfg.damping = 4000;
    const double shortening = 2e-5;
    // Parallel-bar stiffness assumes both constituents bear on the end
    // platens. Only their ends are driven; all interior DOFs are free.
    const TimeCurve platen{{0,0},{.0015,-shortening}};
    m.beam_bc.resize(m.beam_x.size());
    m.beam_bc.front() = FixY;
    m.beam_motion.push_back({10,1,platen});
    for (int i = 0; i < m.solid.node_count(); ++i)
        if (m.solid.bc[i] & Top)
            m.solid_motion.push_back({i,1,platen});
    const auto cpu = solve_structural_cpu(m);
    const double kc = 30e9*.04*.04/.20;
    const double ks = 160e9*std::acos(-1.)*.008*.008/.20;
    for (const auto& cut : cpu.samples.back().sections) {
        const double cc = cut.concrete_axial_force/shortening;
        const double cs = cut.rebar_axial_force/shortening;
        std::cout << "CBIS stiffness MN/m concrete=" << cc/1e6 << " steel=" << cs/1e6
                  << " total=" << (cc+cs)/1e6 << " target=" << (kc+ks)/1e6 << '\n';
        check(std::abs(cc/kc-1)<.02 && std::abs(cs/ks-1)<.02 &&
              std::abs((cc+cs)/(kc+ks)-1)<.01,"CBIS composite axial stiffness");
    }
}

inline void erosion() {
    StructuralModel<double> m;
    m.cbis = true;
    m.cfg.material = MaterialModel::KCConcrete;
    m.cfg.mxeps = .005;
    m.cfg.steps = 4;
    m.cfg.dt = 1e-6;
    m.solid = make_bar<double>({2,1,1,0,.2,.1,.1});
    m.beam_x = {{0,.02,0},{0,.08,0}};
    m.beams = {{0,1}};
    // Erode just the left host, then translate both solids. All points
    // lie on the shared face, where a fresh search would find the right hex.
    for (int n = 0; n < m.solid.node_count(); ++n) {
        const bool left = m.solid.X0[n] < 0;
        m.solid_bc.push_back(left ? FixZ : FixX|FixZ);
        if (left) m.solid_motion.push_back({n,0,{{0,0},{1e-6,-.001}}});
        m.solid_motion.push_back({n,1,{{0,0},{1e-6,0},{4e-6,3e-6}}});
    }
    const auto r = solve_structural_cpu(m);
    check(!r.state.solid_alive[0] && r.state.solid_alive[1],"CBIS concrete deletion event");
    check(norm(r.state.beam_u[0])<1e-15 && norm(r.state.beam_u[1])<1e-15,"CBIS post-erosion slip");
    m.cfg.steps = 1;
    const auto deleted = solve_structural_cpu(m);
    m.cfg.steps = 4;
    const auto resumed = solve_structural_cpu(m,&deleted.state);
    check(!deleted.state.solid_alive[0] && norm(resumed.state.beam_u[0])<1e-15 &&
          norm(resumed.state.beam_u[1])<1e-15,"CBIS rebound an eroded host on restart");
#ifdef FHY_HAS_CUDA
    const auto gpu = solve_structural_gpu(m);
    check(gpu.state.solid_alive == r.state.solid_alive && norm(gpu.state.beam_u[0])<1e-15 &&
          norm(gpu.state.beam_u[1])<1e-15,"CBIS GPU erosion parity");
#endif
    m.cfg.enable_erosion = false;
    const auto intact = solve_structural_cpu(m);
    check(std::abs(intact.state.beam_u[0].y-3e-6)<1e-14,"CBIS did not follow intact host");
}

} // namespace m3b_cbis

inline void test_m3b_cbis() {
    const bool modes[] = {false,true};
    for (bool atomic : modes) {
        m3b_cbis::projection<double>(atomic);
        m3b_cbis::projection<float>(atomic);
    }
    m3b_cbis::dynamic();
    m3b_cbis::stiffness();
    m3b_cbis::erosion();
}
