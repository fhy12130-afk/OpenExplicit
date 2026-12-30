#pragma once

#include "cpu/structural_cpu.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include <chrono>
#include <cstdio>
#include <iomanip>
#include <iostream>

namespace m3b_beam {
using namespace fhy;
using V = Vec<double>;

inline void check(bool ok, const char* what) {
    if (!ok) throw std::runtime_error(what);
}

inline void near(double x, double ref, double tol, const char* what) {
    if (!(std::abs(x-ref) <= tol)) {
        std::cerr << what << " got " << x << " expected " << ref << " +/- " << tol << '\n';
        throw std::runtime_error(what);
    }
}

inline double norm(V x) { return std::sqrt(dot(x,x)); }

inline void section_and_material() {
    BeamMaterial<double> m;
    const double pi = std::acos(-1.), R = m.D/2, I = pi*std::pow(R,4)/4;
    double A = 0, Iy = 0, Iz = 0, Iyz = 0;
    for (int k = 0; k < 4; ++k) {
        const auto r = beam_fiber_offset(m,k);
        const double w = m.area()/4;
        A += w;
        Iy += w*r.z*r.z;
        Iz += w*r.y*r.y;
        Iyz += w*r.y*r.z;
    }
    near(A,pi*R*R,1e-18,"beam area");
    near(Iy,I,1e-22,"beam Iy");
    near(Iz,I,1e-22,"beam Iz");
    near(Iyz,0,1e-22,"beam Iyz");
    near(Iy+Iz,2*I,1e-22,"beam Jp");

    const double betas[] = {0.,.5,1.};
    for (double beta : betas) {
        m.beta = beta;
        BeamFiber<double> f{};
        const V steps[] = {V{.012,.014,-.006},V{-.024,.006,.013},V{.003,-.019,-.006}};
        for (V de : steps) {
            const auto prev = f;
            beam_return(f,de,m);
            const double dp = f.epsp-prev.epsp, H = m.hardening(), G = m.shear();
            check(dp > 0,"expected combined axial and shear plasticity");
            const V r = f.stress-V{1.5*f.back.x,f.back.y,f.back.z};
            const double q = std::sqrt(r.x*r.x + 3*(r.y*r.y+r.z*r.z));
            near(q,m.sigy+beta*H*f.epsp,2e-5,"beam consistency");
            const V flow = r*(dp/q), ds = f.stress-prev.stress;
            near(norm(V{ds.x/m.E,ds.y/G,ds.z/G}+V{flow.x,3*flow.y,3*flow.z}-de),
                 0,1e-14,"beam backward Euler normality");
            const V da = V{2*flow.x/3,flow.y,flow.z}*((1-beta)*H);
            near(norm(f.back-prev.back-da),0,1e-6,"beam Prager hardening");
        }
    }

    BeamElement<double> b{0,1};
    auto s = make_beam_state(b,{.02,0,0});
    BeamForces<double> out{};
    unsigned char alive = 1;
    for (int i = 0; i < 3; ++i) s.fiber[i].epsp = b.mat.fs_fail;
    advance_beam(b,{.0201,0,0},{},{},1.,s,alive,out);
    check(alive && out.force[1].x > 0,"premature element failure");
    advance_beam(b,{.025,0,0},{},{},1.,s,alive,out);
    check(!alive && !norm(out.force[1]) && !norm(out.moment[0]),"failed beam resistance");
}

inline void objectivity(int n) {
    const BeamElement<double> b{0,1};
    const V chord{.02004,.00001,0};
    auto s = make_beam_state(b,{.02,0,0});
    unsigned char alive = 1;
    BeamForces<double> f{};
    advance_beam(b,chord,{-.002,.003,.019},{.002,-.003,-.019},1.,s,alive,f);
    const auto initial = s;
    const auto ref = f;
    check(norm(f.force[0]) > 1000 && norm(f.moment[0]) > 10 && s.fiber[2].epsp > 0,
          "objectivity needs a plastically bent, twisted, stressed beam");
    const V axis = V{1,2,-2}*(1./3);
    const double phi = std::acos(-1.)/n;
    for (int i = 1; i <= n; ++i) {
        const auto rotate = [=](V r) {
            const double sn = std::sin(i*phi), cs = std::cos(i*phi);
            return r*cs+cross(axis,r)*sn+axis*((1-cs)*dot(axis,r));
        };
        const V current = rotate(chord);
        advance_beam(b,current,axis*phi,axis*phi,1.,s,alive,f);
        for (int a = 0; a < 2; ++a) {
            near(norm(f.force[a]-rotate(ref.force[a])),0,5e-6,"rigid rotation force drift");
            near(norm(f.moment[a]-rotate(ref.moment[a])),0,1e-7,"rigid rotation torque drift");
            near(norm(s.end[a].y-rotate(initial.end[a].y)),0,1e-12,"end director drift");
        }
        near(norm(cross(current,f.force[1])+f.moment[0]+f.moment[1]),0,1e-9,"moment balance");
        for (int k = 0; k < 4; ++k) {
            near(norm(s.fiber[k].stress-initial.fiber[k].stress),0,.05,"rigid fiber stress drift");
            near(s.fiber[k].epsp,initial.fiber[k].epsp,1e-12,"rigid plastic strain drift");
        }
    }
}

inline void dynain() {
    struct File {
        std::string path = "m3b-"+std::to_string(
            std::chrono::steady_clock::now().time_since_epoch().count())+".tmp";
        ~File() { std::remove(path.c_str()); }
    } file;
    // Local (x,y,z) = global (Z,X,Y). The omitted alpha_ZZ carries all
    // of the local axial backstress and must be reconstructed by trace.
    const std::vector<BeamElement<double>> b{{0,1},{1,2}};
    const std::vector<V> x{{0,0,0},{0,0,.02},{0,0,.04}};
    const auto m = b[0].mat;
    const double p = .01, H = m.hardening(), Y = m.sigy+m.beta*H*p;
    const double shift = (1-m.beta)*H*p;
    std::vector<BeamState<double>> state;
    std::ofstream out(file.path);
    out << "*KEYWORD\n*initial_stress_beam\n$ eid rule npts local large nhisv naxes\n"
        << "   200   2.00  4  0  1  5  12\n";
    for (int k = 0; k < 4; ++k)
        out << " 1.000000000E+00 2.000000000E+00 3.000000000E+00-4.000000000E+00 5.000000000E+00\n"
            << "-6.0D+00 1.0D-3 7 8 9\n10 11\n";
    // Director-major card with opposite end rotations. The mean frame
    // still has e1 = Z, e2 = X, e3 = Y. The next card is node-major.
    out << ".8 0 -.6 .8 0\n.6 0 1 0 0\n1 0\n";
    out << "100,2,4,0,1,5,12\n" << std::setprecision(17);
    for (int k = 0; k < 4; ++k) {
        const double sign = k < 2 ? 1. : -1.;
        out << "0 0 " << sign*(Y+shift) << " 0 0\n0 " << p << ' '
            << -sign*shift/3 << ' ' << -sign*shift/3 << " 0\n0 0\n";
    }
    out << "1 0 0 0 1\n0 1 0 0 0\n1 0\n*END\n";
    out.close();
    check(bool(out),"beam dynain fixture");
    apply_dynain_beam_state(state,b,x,file.path,{100,200});
    near(norm(state[1].end[0].x-V{.6,0,.8}),0,1e-14,"beam first director");
    near(norm(state[1].end[1].x-V{-.6,0,.8}),0,1e-14,"beam second director");
    for (const auto& f : state[1].fiber) {
        near(norm(f.stress-V{3,-6,5}),0,1e-13,"global beam stress transformation");
        near(norm(f.back-V{-15,11,10}),0,1e-13,"global beam backstress transformation");
        near(f.epsp,.001,0,"beam plastic strain import");
    }
    // Unload the pre-bent section to the translated compression yield
    // surface, then reverse plastically before reaching -Y.
    BeamForces<double> f{};
    unsigned char alive = 1;
    auto reverse = [&](double strain) {
        const V w{0,strain*.02/(m.D/2),0};
        advance_beam(b[0],x[1],w,w*(-1.),1.,state[0],alive,f);
    };
    reverse(2*Y/m.E);
    auto& fiber = state[0].fiber[0];
    near(fiber.stress.x,-Y+shift,1e-5,"reverse yield after beam import");
    near(fiber.epsp,p,1e-14,"premature reverse yield");
    reverse(.0002);
    near(fiber.stress.x,-Y+shift-.0002*m.etan,1e-5,"reverse bending tangent");
    check(fiber.epsp > p && fiber.stress.x > -Y,"missing Bauschinger shift");

    std::ofstream(file.path) << "*INITIAL_STRESS_BEAM\n100 2 4 0 1 5 12\n1 2 3 4 5\n";
    bool rejected = false;
    try { apply_dynain_beam_state(state,b,x,file.path,{100,200}); }
    catch (const std::runtime_error&) { rejected = true; }
    check(rejected && state[0].fiber[0].epsp > p,"partial beam card replaced state");
}

inline StructuralModel<double> fixture(bool column, double disp) {
    StructuralModel<double> m;
    m.cfg.tend = .020;
    m.cfg.tssfac = .80;
    m.cfg.sample_every = column ? 1 : 0;
    const int n = column ? 12 : 10;
    for (int i = 0; i <= n; ++i) {
        const double x = column ? .0015*std::sin(std::acos(-1.)*i/n) : 0.;
        m.beam_x.push_back({std::round(1e8*x)*1e-8,.02*i,0});
        if (i < n) m.beams.push_back({i,i+1,{},V{-m.beam_x.back().x,0,.10}});
    }
    m.beam_bc.resize(n+1);
    m.beam_bc.front() = FixX|FixY|FixZ|FixRX|FixRY;
    if (column) m.beam_bc.back() = FixX|FixZ|FixRX|FixRY;
    else m.beam_bc.front() |= FixRZ;
    TimeCurve curve;
    for (int i = 0; i <= 100; ++i)
        curve.push_back({m.cfg.tend*i/100,disp*smooth_step(i/100.)});
    m.beam_motion.push_back({n,column ? 1 : 0,curve});
    return m;
}

inline void cantilever() {
    constexpr double tip = .00015;
    const auto m = fixture(false,tip);
    const double EI = m.beams[0].mat.E*std::acos(-1.)*std::pow(.008,4)/4;
    const auto small = solve_structural_cpu(m);
    const double k = -small.state.beam_force.front().x/tip;
    const auto result = solve_structural_cpu(fixture(false,.015));
    const double force = -result.state.beam_force.front().x;
    const double moment = result.state.beam_moment.front().z;
    std::cout << "Cantilever k/(3EI/L^3)=" << k*.008/(3*EI)
              << " 15mm F=" << force << " N M=" << moment << " Nm\n";
    near(k*.008/(3*EI),1,.02,"elastic cantilever stiffness");
    near(result.state.beam_u.back().x,.015,1e-14,"prescribed cantilever displacement");
    check(force >= 1750 && force <= 1850 && moment >= 345 && moment <= 365,
          "cantilever outside R12 end reaction interval");
#ifdef FHY_HAS_CUDA
    const auto gpu = solve_structural_gpu(fixture(false,.015));
    near(-gpu.state.beam_force.front().x,force,.5,"cantilever CUDA reaction");
    near(gpu.state.beam_moment.front().z,moment,.05,"cantilever CUDA moment");
#endif
}

inline void buckling() {
    const auto result = solve_structural_cpu(fixture(true,-.004));
    // The reference driver requests SPCFORC every 0.4 ms and prints
    // every fifth record. Retain both cadences AND the solver-step
    // maximum, since the short transient near 5.2 ms falls between rows.
    double full = 0, peak_time = 0, spc = 0, reported = 0;
    int j = 1;
    for (const auto& s : result.samples) {
        const double force = s.beam_force.y;
        if (force > full) { full = force; peak_time = s.time; }
        if (s.time+1e-14 < j*.0004) continue;
        spc = std::max(spc,force);
        if (j%5 == 0) reported = std::max(reported,force);
        ++j;
    }
    const double end = result.state.beam_force.front().y;
    std::cout << "Buckling peaks (kN) all steps=" << full/1000 << " at " << 1000*peak_time
              << " ms, SPCFORC 0.4ms=" << spc/1000 << ", reported 2ms=" << reported/1000
              << ", final=" << end/1000 << '\n';
    check(j == 51 && reported >= 33500 && reported <= 38500,"R12 printed buckling peak");
    check(full >= spc && spc >= reported && peak_time < .006,"buckling transient");
    if (full < 33500 || full > 38500)
        std::cout << "The full-resolution peak is outside 33.5-38.5 kN. "
                     "The comparison interval above applies to the printed samples only.\n";
    auto finer = fixture(true,-.004);
    finer.cfg.tssfac *= .5;
    const auto fine = solve_structural_cpu(finer);
    double refined = 0;
    for (const auto& s : fine.samples) refined = std::max(refined,s.beam_force.y);
    near(refined/full,1.,.01,"buckling peak time-step convergence");
    near(result.state.beam_u.back().y,-.004,1e-14,"prescribed compression");
    check(end > 0 && end < 22000 && result.state.beam_u[6].x > .012,
          "missing pin-ended post-buckling softening");
}
} // namespace m3b_beam

inline void test_m3b_beam() {
    m3b_beam::section_and_material();
    m3b_beam::objectivity(1);
    m3b_beam::objectivity(256);
    m3b_beam::dynain();
    m3b_beam::cantilever();
    m3b_beam::buckling();
}
