#pragma once

#include "cpu/structural_cpu.hpp"
#include "cpu/explicit_hex8_cpu.hpp"
#include "io/k_reader.hpp"
#include "structural_exact.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#include "gpu/explicit_hex8_gpu.hpp"
#endif
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>

namespace m6_metals {
using namespace fhy;
using test_detail::require;

inline void near(double x, double ref, double relative, const char* why) {
    if (!(std::abs(x-ref)<std::abs(ref)*relative)) {
        std::cerr << why << " got " << x << " expected " << ref << '\n';
        throw std::runtime_error(why);
    }
}

inline void curves() {
    // The trial update crosses two knots and continues past the last point.
    const TimePoint points[] = {{0,250.},{.005,320.},{.015,380.},{.1,450.},
                                {-100,2.},{0,.5},{100,1.5}};
    DynamicStrength law{40.4,5.,{0,4},{4,7}};
    const double scale = law.factor(points,75.);
    near(scale,1.25,1.e-12,"LCSR interpolation before Cowper-Symonds");
    const double trial = 230000.*.185 + scale*520.;
    near(law.increment(points,0.,trial,230000.,scale),.185,1.e-12,
         "piecewise return across knots and extrapolated final slope");
    near(law.dif(points,0.),1.,1.e-12,"K&C minimum DIF");
    near(law.dif(points,100.),1.5,1.e-12,"K&C compression branch");
    near(law.dif(points,100.,true),2.,1.e-12,"K&C tension branch");
}

struct File {
    std::string path = (std::filesystem::temp_directory_path()/("m6-steel-"+std::to_string(
        std::chrono::steady_clock::now().time_since_epoch().count())+".tmp")).string();
    ~File() { std::remove(path.c_str()); }
};

// Same 10 mm cube and boundary conditions for the R12 and alternate
// material cards. Only the lower face has lateral pins. The other edges
// can contract freely. The initial axial displacement is zero.
template<class T>
StructuralModel<T> cube(const std::string& material, double duration, bool rebar=false) {
    const File file;
    std::ofstream out(file.path);
    out << "*KEYWORD\n*NODE\n"
        "1,0,0,0\n2,.01,0,0\n3,.01,.01,0\n4,0,.01,0\n"
        "5,0,0,.01\n6,.01,0,.01\n7,.01,.01,.01\n8,0,.01,.01\n"
        "*ELEMENT_SOLID\n1,1,1,2,3,4,5,6,7,8\n*SECTION_SOLID\n1,1\n*PART\n1,1,1\n";
    if (rebar)
        out << "*SECTION_BEAM\n2,1,1,2,1\n.005,.005,0,0\n*PART\n2,2,1\n"
            "*ELEMENT_BEAM\n2,2,1,4\n";
    out << material << "*DEFINE_CURVE\n10\n0,250e6\n.005,320e6\n.015,380e6\n.1,450e6\n"
        "*DEFINE_CURVE\n11\n0,1.2\n500,1.2\n"
        "*DEFINE_CURVE\n12\n-100,2\n0,.5\n100,1.5\n"
        "*BOUNDARY_SPC_NODE\n1,0,1,1,1\n2,0,0,1,1\n5,0,1,1,0\n6,0,0,1,0\n"
        "*SET_NODE_LIST\n1\n3,4,7,8\n*BOUNDARY_PRESCRIBED_MOTION_SET\n1,2,2,1,1\n"
        "*DEFINE_CURVE\n1\n0,0\n" << duration << ",.0002\n"
        "*CONTROL_TIMESTEP\n2.5e-7\n*CONTROL_TERMINATION\n" << duration << "\n*END\n";
    out.close();
    require(bool(out),"steel deck fixture");
    require(check_k_deck(file.path).unsupported_blockers.empty(),"steel deck compatibility");
    return load_k_deck<T>(file.path);
}

template<class T>
void r12(bool table, double duration, double reference) {
    auto m = cube<T>(table ?
        "*MAT_PIECEWISE_LINEAR_PLASTICITY\n1,7850,200e9,.3,250e6\n40.4,5,10\n" :
        "*MAT_PLASTIC_KINEMATIC\n1,7850,200e9,.3,250e6,1e9,.5\n40.4,5,0\n",duration);
    const auto full = solve_structural_cpu(m);
    const auto& s = full.state.solid_state.at(0);
    const double mpa = double(s.stress[1])*1.e-6;
    std::cout << (table ? "MAT_024" : "MAT_003") << " FP" << 8*sizeof(T)
              << " rate " << .02/duration << "/s end syy " << mpa << " MPa\n";
    near(mpa,reference,.04,"Cowper-Symonds R12 end stress");
    require(full.state.solid_alive.at(0) && s.epsp > .014 && s.epsp < .019,
            "steel cube plasticity");
    m.cfg.threads = 4;
    test_detail::exact_state(full.state,solve_structural_cpu(m).state);
    auto first = m;
    first.cfg.steps = full.state.step.step/2;
    const auto half = solve_structural_cpu(first);
    test_detail::exact_state(full.state,solve_structural_cpu(m,&half.state).state);
#ifdef FHY_HAS_CUDA
    const auto gpu = solve_structural_gpu(m);
    const double device = double(gpu.state.solid_state.at(0).stress[1])*1.e-6;
    near(device,reference,.04,"CUDA Cowper-Symonds R12");
    near(device,mpa,.02,"CUDA/CPU dynamic steel stress");
#endif
}

template<class T>
void alternatives() {
    const auto tab = cube<T>("*MAT_024\n1,7850,200e9,.3\n0,0,10,11\n",8.e-5,true);
    // The standalone point API borrows separate vectors from SolverConfig.
    // At p=.01 the interpolated flow stress is 350 MPa before rate scaling.
    const Material<T> mat(tab.cfg);
    T stress[6] = {T(1.2*350.e6+.01*3.*mat.shear)}, back[6]{}, p=0;
    radial_return(stress,back,p,mat,T(1),T(0),T(0),T(0),250.);
    near(p,.01,1.e-5,"standalone return multiplier");
    near(stress[0]-stress[1],1.2*350.e6,1.e-5,"standalone hardening and rate curves");
    const auto inl = cube<T>("*MAT_024\n1,7850,200e9,.3\n0,0,0,11\n"
                             "0,.005,.015,.1,0,0,0,0\n250e6,320e6,380e6,450e6,0,0,0,0\n",
                             8.e-5,true);
    const auto result = solve_structural_cpu(tab);
    test_detail::exact_state(result.state,solve_structural_cpu(inl).state);
    near(result.state.solid_state.at(0).stress[1],1.2*382.e6,.04,"MAT_024 LCSR scaling");
    const auto& f = result.state.beam_state.at(0).fiber[0];
    near(f.stress.x,1.2*(380.e6+(f.epsp-.015)*70.e6/.085),1.e-5,"MAT_024 beam consistency");
#ifdef FHY_HAS_CUDA
    const auto gpu = solve_structural_gpu(tab);
    near(gpu.state.beam_state.at(0).fiber[0].stress.x,f.stress.x,1.e-4,"MAT_024 CUDA beam");
#endif

    const auto linear = cube<T>("*MAT_024\n1,7850,200e9,.3,250e6,1e9\n0,0,0,0\n",8.e-5);
    const auto isotropic = cube<T>("*MAT_003\n1,7850,200e9,.3,250e6,1e9,1\n0,0,1e20\n",8.e-5);
    test_detail::exact_state(solve_structural_cpu(linear).state,solve_structural_cpu(isotropic).state);
    const char* failure[] = {"*MAT_024\n1,7850,200e9,.3,0,0,.005\n0,0,10\n",
                             "*MAT_003\n1,7850,200e9,.3,250e6,1e9,.5\n40.4,5,.005\n"};
    for (auto card : failure) {
        const auto m = cube<T>(card,8.e-5,true);
        const auto r = solve_structural_cpu(m);
        require(!r.state.solid_alive.at(0) && !r.state.beam_alive.at(0),
                "steel FAIL/FS must delete both solid and beam");
    }
}

template<class T>
void concrete() {
    // A hydrostatic tension step just beyond the doubled tensile cutoff,
    // below the onset of damage softening. The table has a signed branch.
    auto m = cube<T>("*MAT_072R3\n1,2400,.2\n0,-40.43e6\n0,0,0,39.3701,.000145,12\n",1.e-6);
    m.cfg.dt = m.cfg.tend;
    m.solid_motion.clear();
    const auto& a = m.solid;
    for (int i=0; i<a.node_count(); ++i) {
        const double x[] = {double(a.X0[i]),double(a.Y0[i]),double(a.Z0[i])};
        for (int j=0; j<3; ++j)
            m.solid_motion.push_back({i,j,{{0.,0.},{m.cfg.tend,1.44e-4*x[j]}}});
    }
    const auto r = solve_structural_cpu(m);
    near(r.state.solid_state.at(0).stress[1],2*m.cfg.kc.ft,.005,"K&C LCRATE tensile cutoff");
#ifdef FHY_HAS_CUDA
    const auto gpu = solve_structural_gpu(m);
    near(gpu.state.solid_state.at(0).stress[1],2*m.cfg.kc.ft,.005,"K&C CUDA LCRATE");
#endif
}

// Native one-point Hex8 uses a separate SoA history and launch path.
// Exercise its rate tables, model-specific checkpoint records and deletion.
template<class T>
void direct() {
    const auto mesh = make_bar<T>({1,1,1,0,.01,.01,.01});
    auto steel = cube<T>("*MAT_024\n1,7850,200e9,.3\n0,0,10,11\n",8.e-5).cfg;
    steel.steps = 320;
    steel.delta = -.0002;
    steel.ramp = steel.tend;
    SolverConfig cap;
    cap.material = MaterialModel::CSCM;
    cap.rho = 2400;
    cap.cscm.generate(4.043e7,0,4);
    cap.cscm.pred = .1;
    cap.cscm.irate = 1;
    cap.steps = 320;
    cap.dt = 2.5e-7;
    cap.delta = .00006;
    cap.ramp = cap.tend = 8.e-5;
    const SolverConfig* laws[] = {&steel,&cap};
    for (auto law : laws) {
        Checkpoint<T> full, half, resumed;
        solve_cpu(mesh,*law,nullptr,&full);
        auto first = *law;
        first.steps /= 2;
        solve_cpu(mesh,first,nullptr,&half);
        const File file;
        save_checkpoint(file.path,half);
        const auto read = load_checkpoint(file.path,mesh,*law);
        solve_cpu(mesh,*law,&read,&resumed);
        test_detail::exact(full.stress,resumed.stress,"direct dynamic stress restart");
        test_detail::exact(full.epsp,resumed.epsp,"direct dynamic epsp restart");
        test_detail::exact(full.cscm,resumed.cscm,"direct cap restart");
        if (law==&steel) {
            require(full.epsp.at(0)>.015,"native MAT_024 flow");
            near(full.stress.at(1),1.2*382.e6,.04,"native MAT_024 LCSS/LCSR");
        } else {
            near(full.cscm.at(0).V0,1.e-6,1.e-5,"native CSCM V0");
            require(full.cscm.at(0).damage>=.099 && full.stress.at(1)<0,"native CSCM response");
        }
#ifdef FHY_HAS_CUDA
        Checkpoint<T> device;
        solve_gpu(mesh,*law,nullptr,&device);
        near(device.stress.at(1),full.stress.at(1),.01,"native CUDA stress");
#endif
    }
    steel.fs_fail=.005;
    steel.dt=0; // All-deleted adaptive CFL must retain a finite grid.
    steel.steps=100;
    steel.assembly=AssemblyMode::Atomic;
    Checkpoint<T> failed;
    solve_cpu(mesh,steel,nullptr,&failed);
    require(!failed.alive.at(0) && failed.stress.at(1)==0 && failed.step.stable_dt<1.e-5,
            "native MAT_024 deletion");
    const File file;
    save_checkpoint(file.path,failed);
    require(!load_checkpoint(file.path,mesh,steel).alive.at(0),"native deletion restart");
#ifdef FHY_HAS_CUDA
    solve_gpu(mesh,steel,nullptr,&failed);
    require(!failed.alive.at(0),"native CUDA failure");
#endif
}

template<class T>
void cases() {
    r12<T>(true,.010,596.84);
    r12<T>(true,8.e-5,941.83);
    r12<T>(false,.010,418.19);
    r12<T>(false,8.e-5,664.01);
    alternatives<T>();
    concrete<T>();
    direct<T>();
}

inline void run() {
    curves();
    cases<double>();
    cases<float>();
}

} // namespace m6_metals
