#pragma once

#include "common/dynain_io.hpp"
#include "cpu/explicit_hex8_cpu.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/explicit_hex8_gpu.hpp"
#endif
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>

namespace m3a_restart {
using namespace fhy;

inline void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

struct TempFile {
    const std::string path = "m3a-" +
        std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + ".tmp";
    ~TempFile() { std::remove(path.c_str()); }
};

template<class F>
void reject(F attempt) {
    try { attempt(); }
    catch (const std::runtime_error&) { return; }
    catch (const std::invalid_argument&) { return; }
    throw std::runtime_error("Accepted invalid K&C restart");
}

inline void cards() {
    TempFile file;
    const auto mesh = make_bar<double>({1,2,1,0,.01,.02,.01});
    SolverConfig c;
    c.material = MaterialModel::KCConcrete;
    c.steps = 1;
    // Reversed EIDs. Exercise touching signs, D exponents, a non-geometric
    // V0 and a rounded delta. Lambda, not the display index, drives restart.
    const std::string fixed =
        "*KEYWORD\n*INITIAL_STRESS_SOLID\n$ eid nint nhisv large iveflg\n"
        "         2         1         8         1         1         0\n"
        "-5.744534375E+04 1.932719375E+05-2.220684766E+04 4.000000000E+04-5.000000000E+04\n"
        " 6.000000000E+04 1.000000000E+00 2.500000000E-02-3.250000000E+03 9.990000000E-07\n"
        " 8.500000000E-04-1.250000000E+02 5.600000000E-05-1.100000000E-03 1.000000000E-06\n";
    auto load = [&](const std::string& header, const std::string& volume) {
        std::ofstream out(file.path);
        out << fixed << header << "\n11 22 33 44 -55\n66 1.49999 0.10 25 9e-7\n"
            << "3.2D-3 10 1.68e-4 -1.5e-3 " << volume << "\n*END\n";
        out.close();
        require(bool(out),"dynain fixture");
        Checkpoint<double> s;
        apply_dynain_solid_state(s,mesh,c,file.path);
        return s;
    };
    reject([&] { load("1 1 7 1 1","1e-6"); });
    reject([&] { load("2 1 8 1 1","1e-6"); });
    reject([&] { load("1 1 8 1 1","0"); });
    reject([&] { load("1 1 8 1 1",""); });
    const auto s = load("1 1 8 1 1","1.25e-6");
    require(s.stress == std::vector<double>{11,-57445.34375,22,193271.9375,33,-22206.84766,
                                            44,40000,-55,-50000,66,60000}, "dynain stresses");
    require(s.ie[1] == .025 && s.kc_visc_p[1] == -3250 && s.kc_V_prev[1] == 9.99e-7 &&
            s.kc_ev_p[0] == .0032 && s.kc_eta_slope[1] == -125 && s.kc_lam[0] == .000168 &&
            s.kc_ev_min[1] == -.0011 && s.kc_V0[0] == 1.25e-6, "dynain history mapping");
    // At corner zero the three integrated gradients are each -A/4.
    require(s.step.step == 0 && s.step.time == 0 &&
            std::abs(s.corner[0]+(.01*.01/4)*(11-25+44+66)) < 1e-15,
            "Fresh dynain must initialize the first kick");
    Checkpoint<double> next;
    solve_cpu(mesh,c,&s,&next);
    require(next.step.step == 1 && next.kc_V0 == s.kc_V0, "Fresh dynain reference volume");
    write_dynain_solid_state(file.path,s,mesh,c);
    std::ifstream in(file.path);
    std::string line;
    while (std::getline(in,line) && (line.size() != 80 || line[0] == '$')) {}
    require(std::getline(in,line) && line.size() == 80 && std::stod(line.substr(16,16)) == 1.5,
            "dynain field width or derived damage index");
    in.close();
    const auto dead = load("$ OpenExplicit eroded 1\n1 1 8 1 1","1e-6");
    write_dynain_solid_state(file.path,dead,mesh,c);
    Checkpoint<double> restored;
    apply_dynain_solid_state(restored,mesh,c,file.path);
    require(!restored.alive[0] && restored.alive[1] && restored.ie[0] == .1 &&
            !restored.stress[0] && !restored.corner[0], "dynain lost deletion state or energy");
    std::cout << "K&C fresh dynain, fixed and free format, all 15 slots passed\n";
}

template<class T>
void exact(const std::vector<T>& a, const std::vector<T>& b, const char* name) {
    require(a.size() == b.size() && (a.empty() || !std::memcmp(a.data(),b.data(),a.size()*sizeof(T))),
            name);
}

template<class T>
void exact(const Checkpoint<T>& a, const Checkpoint<T>& b) {
    require(!std::memcmp(&a.step,&b.step,sizeof(Step)) && a.until_cfl == b.until_cfl,
            "K&C restart clock or CFL phase");
    exact(a.u,b.u,"u"); exact(a.v,b.v,"v"); exact(a.corner,b.corner,"corner"); exact(a.f,b.f,"f");
    exact(a.stress,b.stress,"stress"); exact(a.Q,b.Q,"Q"); exact(a.ie,b.ie,"ie"); exact(a.hg,b.hg,"hg");
    exact(a.alive,b.alive,"alive"); exact(a.kc_lam,b.kc_lam,"lambda"); exact(a.kc_V0,b.kc_V0,"V0");
    exact(a.kc_ev_min,b.kc_ev_min,"ev_min"); exact(a.kc_ev_p,b.kc_ev_p,"ev_p");
    exact(a.kc_visc_p,b.kc_visc_p,"visc_p"); exact(a.kc_V_prev,b.kc_V_prev,"V_prev");
    exact(a.kc_eta_slope,b.kc_eta_slope,"eta_slope");
}

template<class T>
void near_field(const std::vector<T>& a, const std::vector<T>& b, double tol, const char* name) {
    require(a.size() == b.size(),name);
    double norm = 0, error = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        norm += double(a[i])*a[i];
        const double d = double(a[i])-b[i];
        error += d*d;
    }
    require(std::isfinite(norm) && std::sqrt(error) <= tol*std::sqrt(norm),name);
}

template<class T>
void compare(const Checkpoint<T>& a, const Checkpoint<T>& b, double tol) {
    exact(a.alive,b.alive,"alive");
    near_field(a.u,b.u,tol,"u"); near_field(a.corner,b.corner,tol,"corner");
    near_field(a.stress,b.stress,tol,"stress"); near_field(a.ie,b.ie,tol,"ie");
    near_field(a.kc_lam,b.kc_lam,tol,"lambda"); near_field(a.kc_ev_p,b.kc_ev_p,tol,"ev_p");
    near_field(a.kc_ev_min,b.kc_ev_min,tol,"ev_min"); near_field(a.kc_V0,b.kc_V0,tol,"V0");
}

template<class T>
using Solver = Result (*)(const Mesh<T>&, const SolverConfig&, const Checkpoint<T>*, Checkpoint<T>*);

template<class T>
void restart(Solver<T> solve, const char* name, int ny) {
    auto mesh = make_bar<T>({1,ny,1,0,.01,.01*ny,.01});
    for (int n = 0; n < mesh.node_count(); ++n) {
        if (mesh.X0[n] < 0) mesh.bc[n] |= LockX;
        if (mesh.Z0[n] < 0) mesh.bc[n] |= LockZ;
    }
    SolverConfig c;
    c.material = MaterialModel::KCConcrete;
    c.ramp = .001;
    c.delta = .006*.01*ny;
    c.damping = 2e4;
    c.tssfac = .45;
    c.cfl_every = 7;
    c.sample_every = 1;
    c.steps = 840;
    auto first = c;
    first.steps = 460;
    Checkpoint<T> ref, mid, end;
    const auto full = solve(mesh,c,nullptr,&ref);
    solve(mesh,first,nullptr,&mid);
    require(*std::max_element(mid.kc_lam.begin(),mid.kc_lam.end()) > c.kc.lam_base[4] &&
            mid.until_cfl == 2 && mid.step.prescribed_v != 0, "Expected moving post-peak split");
    TempFile file;
    save_checkpoint(file.path,mid);
    const auto loaded = load_checkpoint(file.path,mesh,c);
    exact(mid,loaded);
    const auto resumed = solve(mesh,c,&loaded,&end);
    exact(ref,end);
    require(resumed.samples.size() == c.steps-first.steps, "K&C restart sample count");
    for (std::size_t i = 0; i < resumed.samples.size(); ++i)
        require(!std::memcmp(&full.samples.at(std::size_t(first.steps)+i),&resumed.samples[i],
                             sizeof(Sample)), "K&C restart history differs");

    auto wrong = c;
    wrong.mxeps *= .5;
    reject([&] { load_checkpoint(file.path,mesh,wrong); });
    wrong = c;
    wrong.kc.post_stretch += .1;
    reject([&] { load_checkpoint(file.path,mesh,wrong); });
    std::fstream corrupt(file.path,std::ios::binary|std::ios::in|std::ios::out);
    corrupt.seekg(-9,std::ios::end); // Last byte of material history, before checksum.
    const char byte = char(corrupt.get() ^ 1);
    corrupt.seekp(-9,std::ios::end);
    corrupt.put(byte);
    corrupt.close();
    require(bool(corrupt),"K&C corruption fixture");
    reject([&] { load_checkpoint(file.path,mesh,c); });

    // Import refreshes the CFL estimate. Export on the next refresh step
    // so the two runs use the same time grid. Retain kinematics and clock,
    // clear material history and resistance, then resume through softening.
    auto aligned = c;
    aligned.steps = first.steps + loaded.until_cfl;
    solve(mesh,aligned,&loaded,&mid);
    write_dynain_solid_state(file.path,mid,mesh,c);
    auto imported = mid;
    auto clear = [](auto& field) {
        using Elem = typename std::decay_t<decltype(field)>::value_type;
        std::fill(field.begin(),field.end(),Elem(0));
    };
    clear(imported.stress); clear(imported.corner); clear(imported.ie);
    clear(imported.kc_lam); clear(imported.kc_ev_p); clear(imported.kc_ev_min);
    clear(imported.kc_V0); clear(imported.kc_visc_p); clear(imported.kc_V_prev);
    clear(imported.kc_eta_slope);
    apply_dynain_solid_state(imported,mesh,c,file.path);
    compare(mid,imported,1e-9);
    near_field(mid.kc_visc_p,imported.kc_visc_p,1e-9,"visc_p");
    near_field(mid.kc_V_prev,imported.kc_V_prev,1e-9,"V_prev");
    near_field(mid.kc_eta_slope,imported.kc_eta_slope,1e-9,"eta_slope");
    solve(mesh,c,&imported,&end);
    compare(ref,end,sizeof(T) == 8 ? 1e-7 : 1e-4);
#ifdef FHY_HAS_CUDA
    // Continue the same nonlinear state in both directions across backends.
    const auto other = solve == solve_cpu<T> ? solve_gpu<T> : solve_cpu<T>;
    other(mesh,c,&loaded,&end);
    compare(ref,end,sizeof(T) == 8 ? 1e-7 : 1e-4);
    if (ny == 1 && solve == solve_gpu<T>) {
        // Independent cold starts check device initialization and the
        // complete loading path as well as the final softened state.
        const auto cpu = solve_cpu(mesh,c,nullptr,&end);
        const double tol = sizeof(T) == 8 ? 1e-6 : 1e-3;
        require(ref.kc_lam[0] > c.kc.lam_base[4] && cpu.samples.size() == full.samples.size(),
                "CUDA Gather single-cell history");
        compare(end,ref,tol);
        for (std::size_t i = 0; i < full.samples.size(); ++i) {
            const auto& a = cpu.samples[i];
            const auto& b = full.samples[i];
            require(a.step == b.step && std::abs(a.time-b.time) <= tol*c.ramp &&
                    std::abs(a.top_force-b.top_force) <= tol*c.kc.fc*.01*.01,
                    "CUDA Gather single-cell loading path");
        }
    }
#endif
    std::cout << name << " FP" << 8*sizeof(T) << " ne=" << ny
              << " post-peak dynain, binary restart bit-exact through step " << c.steps << '\n';
}

inline void run() {
    for (auto model : {MaterialModel::Elastic,MaterialModel::J2Plastic}) {
        Checkpoint<double> s;
        SolverConfig c;
        c.material = model;
        c.steps = 1;
        solve_cpu(make_bar<double>({1,1,1}),c,nullptr,&s);
        require(s.alive.empty() && s.kc_lam.empty() && s.kc_ev_min.empty() &&
                s.kc_ev_p.empty() && s.kc_V0.empty() && s.kc_visc_p.empty() &&
                s.kc_V_prev.empty() && s.kc_eta_slope.empty(), "Non-K&C allocated K&C state");
    }
    cards();
    for (int ny : {1,3}) {
        restart<double>(solve_cpu<double>,"CPU",ny);
        restart<float>(solve_cpu<float>,"CPU",ny);
#ifdef FHY_HAS_CUDA
        restart<double>(solve_gpu<double>,"CUDA Gather",ny);
        restart<float>(solve_gpu<float>,"CUDA Gather",ny);
#endif
    }
}
} // namespace m3a_restart

inline void test_m3a_restarts() { m3a_restart::run(); }
