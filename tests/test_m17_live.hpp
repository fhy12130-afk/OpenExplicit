#pragma once

#include "cpu/explicit_hex8_cpu.hpp"
#include "cpu/thread_pool.hpp"
#include "gpu/metal_backend.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace m17::bar_tests {
using namespace fhy;

inline void check(bool ok,const std::string& what) {
    if (!ok) throw std::runtime_error("Metal bar " + what);
}

inline void relative(double ref,double value,double limit,const std::string& name) {
    const double error=std::abs((value-ref)/ref);
    if (!(error<limit)) {
        std::cerr << name << " reference=" << ref << " value=" << value
                  << " relative error=" << error << " limit=" << limit << '\n';
        throw std::runtime_error("Metal bar mismatch in " + name);
    }
}

inline void field(const std::vector<float>& ref,const std::vector<float>& value,
                  double limit,const std::string& name) {
    check(!ref.empty() && ref.size()==value.size(),name+" size");
    double norm=0, diff=0;
    for (std::size_t i=0;i<ref.size();++i) {
        const double d=double(value[i])-ref[i];
        diff+=d*d;
        norm+=double(ref[i])*ref[i];
    }
    const double error=std::sqrt(diff/norm);
    if (!(error<limit)) {
        std::cerr << name << " relative L2 error=" << error << " limit=" << limit << '\n';
        throw std::runtime_error("Metal bar field mismatch in " + name);
    }
}

// Compare the actual checkpoint payload, including the clock, resistance,
// history, accumulated energies and CFL phase. Avoid comparing vector metadata.
inline void exact(const Checkpoint<float>& a,const Checkpoint<float>& b,const std::string& name) {
    const auto bytes=[](const auto& state) {
        std::vector<unsigned char> result;
        checkpoint_detail::payload(state,[&](const void* p,std::size_t count) {
            const auto* data=static_cast<const unsigned char*>(p);
            result.insert(result.end(),data,data+count);
        });
        return result;
    };
    check(a.assembly==b.assembly && a.material==b.material &&
          a.topology_hash==b.topology_hash && a.setup_hash==b.setup_hash &&
          bytes(a)==bytes(b),name+" changed checkpoint bytes");
}

inline Sample metal_run(const Mesh<float>& mesh,const SolverConfig& c,Checkpoint<float>& end,
                        const Checkpoint<float>* initial=nullptr) {
    const auto result=solve_metal_bar_fp32(mesh,c,initial,&end);
    end.check_inputs(mesh,c);
    check(result.device_bytes>0 && !result.samples.empty() && result.executed_steps>0 &&
          result.executed_steps==end.step.step-(initial ? initial->step.step : 0.) &&
          result.samples.back().step==end.step.step &&
          (c.steps ? end.step.step==c.steps : end.step.time==c.tend),"incomplete GPU run");
    return result.samples.back();
}

inline void compare(const Sample& ref,const Sample& s,double limit,const std::string& label) {
    check(s.time==ref.time && s.top_uy==ref.top_uy && s.bottom_uy==0,label+" time or constraint");
    relative(ref.top_force,s.top_force,limit,label+" top force");
    relative(ref.bottom_force,s.bottom_force,limit,label+" bottom force");
    relative(ref.expansion,s.expansion,limit,label+" expansion");
    relative(ref.ie,s.ie,limit,label+" internal energy");
    std::cout << label << " top_N=" << s.top_force << " expansion_m=" << s.expansion
              << " IE_J=" << s.ie << '\n';
}

inline void elastic() {
    const auto m=make_bar<float>({10,50,10});
    SolverConfig c;
    c.threads=0;
    c.tend=c.ramp=.020;
    const auto ref=solve_cpu(m,c).samples.at(0);
    Checkpoint<float> base, shifted;
    compare(ref,metal_run(m,c,base),1e-4,"M1 Gather");
    for (double offset : {3.,100.}) {
        const auto translated=make_bar<float>({10,50,10,offset});
        metal_run(translated,c,shifted);
        exact(base,shifted,"M1 Gather translation "+std::to_string(offset)+" m");
    }
    // Atomic summation order is not deterministic, even for two identical runs.
    c.assembly=AssemblyMode::Atomic;
    compare(ref,metal_run(m,c,base),1e-4,"M1 Atomic");
    compare(ref,metal_run(make_bar<float>({10,50,10,3.}),c,shifted),1e-4,"M1 Atomic +3m");
}

inline void plastic() {
    const auto m=make_bar<float>({10,50,10});
    SolverConfig c;
    c.threads=0;
    c.material=MaterialModel::J2Plastic;
    c.beta=.5;
    c.delta=.002;
    c.tend=c.ramp=.020;
    Checkpoint<float> cpu, gpu, mid, end;
    const auto ref=solve_cpu(m,c,nullptr,&cpu).samples.at(0);
    check(ref.mean_epsp>0 && ref.max_epsp>0,"M2 did not yield");
    const auto compare_j2=[&](const Sample& s,const Checkpoint<float>& state,const std::string& label) {
        compare(ref,s,1e-4,label);
        relative(ref.mean_epsp,s.mean_epsp,1e-4,label+" mean epsp");
        relative(ref.max_epsp,s.max_epsp,1e-4,label+" max epsp");
        field(cpu.stress,state.stress,1e-4,label+" stress");
        field(cpu.epsp,state.epsp,1e-4,label+" epsp");
        field(cpu.back,state.back,1e-4,label+" backstress");
    };
    const auto full=metal_run(m,c,gpu);
    compare_j2(full,gpu,"M2 Gather");
    struct File {
        const std::string path="m17-j2-"+std::to_string(
            std::chrono::steady_clock::now().time_since_epoch().count())+".bin";
        ~File() { std::remove(path.c_str()); }
    } file;
    auto half=c;
    half.tend=.010;
    const auto split=metal_run(m,half,mid);
    check(split.time==.010 && split.mean_epsp>0 && mid.step.prescribed_v!=0,"M2 inactive split");
    save_checkpoint(file.path,mid);
    auto loaded=load_checkpoint(file.path,m,c);
    exact(mid,loaded,"M2 disk round trip");
    const auto resumed=metal_run(m,c,end,&loaded);
    exact(gpu,end,"M2 Gather restart");
    compare_j2(resumed,end,"M2 Metal to Metal");
    const auto to_cpu=solve_cpu(m,c,&loaded,&end).samples.at(0);
    compare_j2(to_cpu,end,"M2 Metal to CPU");

    // Isolate the first kick from the accumulated roundoff of the remaining
    // 10 ms. Both backends must consume the very same stored resistance.
    auto one=c;
    one.steps=loaded.step.step+1;
    solve_cpu(m,one,&loaded,&mid);
    metal_run(m,one,end,&loaded);
    constexpr double ulps=8*std::numeric_limits<float>::epsilon();
    check(mid.step.time==end.step.time && mid.step.kick==end.step.kick,"M2 first restart kick");
    field(mid.u,end.u,ulps,"M2 first kick displacement");
    field(mid.stress,end.stress,ulps,"M2 first kick stress");
    field(mid.epsp,end.epsp,ulps,"M2 first kick epsp");

    solve_cpu(m,half,nullptr,&mid);
    save_checkpoint(file.path,mid);
    loaded=load_checkpoint(file.path,m,c);
    exact(mid,loaded,"M2 CPU checkpoint");
    const auto to_metal=metal_run(m,c,end,&loaded);
    compare_j2(to_metal,end,"M2 CPU to Metal");
}

inline void concrete() {
    // M3a compression with symmetry constraints on the negative X and Z
    // faces. A fixed time grid isolates the material response through softening.
    auto m=make_bar<float>({1,1,1,0,.01,.01,.01});
    for (int n=0;n<m.node_count();++n) {
        if (m.X0[n]<0) m.bc[n]|=LockX;
        if (m.Z0[n]<0) m.bc[n]|=LockZ;
    }
    SolverConfig c;
    c.material=MaterialModel::KCConcrete;
    c.ramp=c.tend=.001;
    c.dt=1.e-6;
    c.delta=.006*.01;
    c.damping=2.e4;
    c.sample_every=25;
    Checkpoint<float> cpu, gpu;
    const auto ref=solve_cpu(m,c,nullptr,&cpu);
    const auto run=solve_metal_bar_fp32(m,c,nullptr,&gpu);
    gpu.check_inputs(m,c);
    check(run.device_bytes>0 && run.samples.size()==ref.samples.size() && run.samples.size()==40,
          "M3a sample cadence");
    double peak=0;
    for (std::size_t i=0;i<run.samples.size();++i) {
        const auto& a=ref.samples[i];
        const auto& b=run.samples[i];
        check(a.time==b.time && std::abs(b.top_force-a.top_force)<1e-3*c.kc.fc*.01*.01,
              "M3a force history at step "+std::to_string(b.step));
        peak=std::max(peak,b.top_force);
    }
    check(gpu.kc_lam.at(0)>c.kc.lam_base[4] && run.samples.back().top_force<.9*peak &&
          gpu.alive.at(0),"M3a expected post-peak damage");
    compare(ref.samples.back(),run.samples.back(),1e-3,"M3a K&C");
    field(cpu.stress,gpu.stress,1e-3,"M3a stress");
    field(cpu.kc_lam,gpu.kc_lam,1e-3,"M3a damage");
}

inline void benchmark() {
    const auto m=make_bar<float>({25,160,25});
    SolverConfig c;
    c.threads=0;
    c.steps=500;
    c.dt=1.e-6;
    c.ramp=c.steps*c.dt;
    std::cout << "100000 Hex8 x 500 steps, FP32, " << ThreadPool::resolve(c.threads)
              << " CPU threads, solver wall time including setup\n";
    for (auto model : {MaterialModel::Elastic,MaterialModel::J2Plastic}) {
        c.material=model;
        c.delta=model==MaterialModel::Elastic ? .001 : .002;
        for (auto mode : {AssemblyMode::Gather,AssemblyMode::Atomic}) {
            c.assembly=mode;
            for (bool metal : {false,true}) {
                using Clock=std::chrono::steady_clock;
                const auto start=Clock::now();
                const auto r=metal ? solve_metal_bar_fp32(m,c) : solve_cpu(m,c);
                const double seconds=std::chrono::duration<double>(Clock::now()-start).count();
                check(seconds>0 && r.executed_steps==c.steps && (!metal || r.device_bytes>0) &&
                      !r.samples.empty() && r.samples.back().ie>0 && std::isfinite(r.samples.back().ie) &&
                      (model!=MaterialModel::J2Plastic || r.samples.back().max_epsp>0),"benchmark run");
                std::cout << (model==MaterialModel::Elastic ? "Elastic" : "J2")
                          << (mode==AssemblyMode::Gather ? " Gather" : " Atomic")
                          << (metal ? " Metal" : " CPU") << " wall_s=" << seconds << "  "
                          << seconds*1e9/(m.element_count()*r.executed_steps) << " ns/zone-cycle\n";
            }
        }
    }
}
} // namespace m17::bar_tests

namespace m17 {
inline void live_tests() {
    bar_tests::elastic();
    bar_tests::plastic();
    bar_tests::concrete();
    bar_tests::benchmark();
}
} // namespace m17
