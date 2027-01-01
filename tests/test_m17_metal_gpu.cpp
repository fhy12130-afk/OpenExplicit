#include "cpu/structural_cpu.hpp"
#include "gpu/metal_driver.hpp"
#include "m17_shader_host.hpp"
#include "test_m17_live.hpp"
#include <cstdlib>
#include <filesystem>
#include <sstream>

namespace {
using namespace fhy;
using metal_detail::ShaderHost;
using m17::bar_tests::check;
using m17::bar_tests::relative;
namespace fs=std::filesystem;

struct Scratch {
    fs::path original=fs::current_path();
    fs::path path=fs::temp_directory_path()/("openexplicit-m17-"+std::to_string(
        std::chrono::steady_clock::now().time_since_epoch().count()));
    Scratch() {
        check(fs::create_directory(path),"create scratch directory");
        fs::current_path(path);
    }
    ~Scratch() {
        std::error_code ec;
        fs::current_path(original,ec);
        fs::remove_all(path,ec);
    }
};

std::string read(const char* path) {
    std::ifstream file(path);
    check(bool(file),std::string("missing ")+path);
    return {std::istreambuf_iterator<char>(file),{}};
}

std::string run(std::string args,bool success=true) {
    int status=std::system(("\"" M17_CLI "\" "+args+" >cli.log 2>&1").c_str());
    const auto log=read("cli.log");
    check(status!=-1 && (status==0)==success,args+"\n"+log);
    return log;
}

void probe(bool available) {
    const auto devices=probe_metal_gpus();
    check(available==!devices.empty(),"probe availability");
    for (auto d:devices)
        check(d.name[0] && d.unified_memory && d.recommended_working_set_mb &&
              d.max_threads_per_group>0,"Metal inventory");
    const auto json=run("--backend metal --detect-hardware --json");
    check(json.find(available ? "\"metal_available\":true" : "\"metal_available\":false")!=std::string::npos &&
          json.find(available ? "\"backend\":\"metal\"" : "\"metal_gpus\":[]")!=std::string::npos,"CLI inventory");
    check(run("--backend metal --prec fp64 --steps 1",false).find("FP32")!=std::string::npos,"FP64 guard");
    const std::string contact=" --deck \"" M17_EXAMPLES "/m9_impact.k\" --steps 2";
    check(run("--backend metal"+contact,false).find("contact")!=std::string::npos,"contact deck diagnostic");
    if (json.find("\"cuda_available\":false")!=std::string::npos) {
        run("--backend auto"+contact+" --json contact.json");
        check(read("contact.json").find("\"backend\": \"cpu\"")!=std::string::npos,"unsupported deck CPU fallback");
    }
    const std::string tiny=" --mesh custom --nx 2 --ny 4 --nz 2 --steps 4 --dt 1e-6";
    if (!available) {
        check(run("--backend metal"+tiny,false).find("Metal GPU")!=std::string::npos,"missing GPU diagnostic");
        bool unavailable=false;
        try { solve_metal_bar_fp32(make_bar<float>({1,1,1}),SolverConfig{}); }
        catch (const std::runtime_error& e) {
            unavailable=std::string(e.what()).find("Metal GPU")!=std::string::npos;
        }
        check(unavailable,"no-device API diagnostic");
        run("--backend auto"+tiny+" --json auto.json");
        if (json.find("\"cuda_available\":false")!=std::string::npos)
            check(read("auto.json").find("\"backend\": \"cpu\"")!=std::string::npos,"CPU fallback");
        return;
    }
    if (json.find("\"cuda_available\":false")!=std::string::npos) {
        run("--backend gpu"+tiny+" --json auto.json");
        check(read("auto.json").find("\"backend\": \"metal\"")!=std::string::npos,"GPU alias");
        check(run("--backend gpu --prec fp64"+tiny,false).find("FP32")!=std::string::npos,"GPU FP64 guard");
    }
    run("--backend metal --deck \"" M17_EXAMPLES "/m17_hex8.k\" --json cantilever.json --vtu cantilever.vtu");
    check(read("cantilever.json").find("\"backend\": \"metal\"")!=std::string::npos &&
          fs::file_size("cantilever.vtu")>0,"structural CLI dispatch");
    run("--backend metal"+tiny+" --sample-every 2 --plot-every 2 --vtu end.vtu --pvd mesh.pvd"
        " --d3plot d3plot --binout binout0000 --ipc-jsonl ipc.jsonl --json run.json");
    check(read("ipc.jsonl").find("\"event\":\"done\"")!=std::string::npos &&
          read("run.json").find("\"prec\": \"fp32\"")!=std::string::npos,"Metal IPC");
    for (auto file:{"end.vtu","mesh.pvd","d3plot","d3plot01","binout0000"})
        check(fs::file_size(file)>0,file);
    std::ofstream("control")<<"stop\n";
    run("--backend metal"+tiny+" --control-file control --save-ckpt stopped.bin --ipc-jsonl stopped.jsonl");
    check(!fs::exists("control") && read("stopped.jsonl").find("\"stopped\":true")!=std::string::npos,
          "Metal control-file stop");
    run("--backend metal"+tiny+" --load-ckpt stopped.bin");
}

void guards() {
    StructuralModel<float> base;
    base.solid=make_bar<float>({1,1,1});
    std::string why;
    check(metal_supports_structural(base,&why) && why.empty(),"elastic guard");
    auto rejects=[&](auto add,const std::string& word) {
        auto m=base;
        add(m);
        check(!metal_supports_structural(m,&why) && why.find("Metal v2 does not support ")==0 &&
              why.find(word)!=std::string::npos,word+" guard");
        try { solve_metal_structural_fp32(m); }
        catch (const std::invalid_argument& e) {
            check(why==e.what(),word+" inconsistent diagnosis");
            return;
        }
        throw std::runtime_error("Accepted "+word);
    };
    rejects([](auto& m){m.shells.resize(1);},"shell");
    rejects([](auto& m){m.beams.resize(1);},"beam");
    rejects([](auto& m){m.contacts.resize(1);},"contact");
    rejects([](auto& m){m.implicit.enabled=true;},"implicit");
    rejects([](auto& m){m.multiphysics.pore=true;},"multiphysics");
    rejects([](auto& m){m.rigid_bodies.resize(1);},"rigid");
    rejects([](auto& m){m.cfg.subcycle_max_ratio=2;},"subcycling");
    rejects([](auto& m){m.cfg.material=MaterialModel::JohnsonCook;},"material");
    base.cfg.material=MaterialModel::CSCM;
    base.applied.faces.resize(1);
    base.applied.blasts.resize(1);
    for (auto form:{SolidForm::Tet4_1Pt,SolidForm::Tet4_NodalPressure,SolidForm::Wedge6_2Pt}) {
        base.solid.forms={form};
        check(metal_supports_structural(base,&why) && why.empty(),"Metal v2 feature guard");
    }
}

struct Observer final : StructuralOutput<float> {
    std::vector<double> times;
    double last_work=0;
    Observer() {
        schedule.enabled=OutputSchedule::plot|OutputSchedule::glstat;
        schedule.every[8]=25;
        schedule.every[0]=50;
    }
    void append(const StructuralState<float>& s,const std::vector<SectionForce>& sections,unsigned mask) override {
        times.push_back(s.step.time);
        if (mask&OutputSchedule::glstat) {
            check(sections.size()==1,"structural section output");
            last_work=0;
            for (const auto& n:s.dynamics.nodes) last_work+=n.work;
        }
    }
};

StructuralModel<float> model(AssemblyMode mode) {
    StructuralModel<float> m;
    m.solid=make_bar<float>({1,2,1,3.,.01,.02,.01});
    m.solid.forms={SolidForm::Hex8_1Pt,SolidForm::Hex8_8Pt};
    m.cfg.dt=5.e-7;
    m.cfg.steps=150;
    m.cfg.assembly=mode;
    m.cfg.sample_every=30;
    m.solid_materials.resize(2);
    m.solid_material_id={0,1};
    auto& law=m.solid_materials.back();
    law.material=MaterialModel::J2Plastic;
    law.hardening={{0,2.e7},{.0002,2.05e7},{.005,2.6e7}};
    law.rate={{0,1},{100,1.1},{1000,1.2}};
    const double end=m.cfg.steps*m.cfg.dt;
    for (int n=0;n<m.solid.node_count();++n) {
        if (m.solid.bc[n]&Top) m.solid_motion.push_back({n,1,{{0,0},{end,-.00005}}});
    }
    m.load_body_y={{0,-9.81}};
    m.damping_global={{0,100},{end,200}};
    m.applied.curves={{{0,0},{end,10}}};
    m.applied.nodes={{m.solid.probes.right,0,0,1}};
    m.database.enabled=true;
    m.section_y={.015};
    return m;
}

void solids(bool live) {
    auto solve=[&](const StructuralModel<float>& m,const StructuralState<float>* s,StructuralOutput<float>* o) {
        return live ? solve_metal_structural_fp32(m,s,o) : metal_detail::structural<ShaderHost>(m,s,o);
    };
    // Same one-corner stretch as the M6 partial deletion check. Failed
    // points should stop carrying force and keep their work on restart.
    StructuralModel<float> block;
    block.solid=make_bar<float>({1,1,1,0,1,1,1});
    block.solid.forms={SolidForm::Hex8_8Pt};
    block.solid_bc.assign(8,FixX|FixY|FixZ);
    block.solid_motion.push_back({block.solid.nodes[2],1,{{0,0},{.01,.01}}});
    block.cfg.young=1000;
    block.cfg.poisson=0;
    block.cfg.rho=8;
    block.cfg.dt=.001;
    block.cfg.steps=10;
    block.cfg.erosion.mxeps=.005;
    block.cfg.erosion.numfip=-50;
    const auto partial=solve(block,nullptr,nullptr);
    const auto reference=solve_structural_cpu(block);
    int failures=0;
    for (int k=0;k<8;++k) {
        const auto& ip=partial.state.solid_ip_state[k];
        check(ip.failed==reference.state.solid_ip_state[k].failed,"NUMFIP point");
        failures+=ip.failed!=0;
    }
    check(failures>0 && failures<4 && partial.state.solid_alive.front(),"partial deletion");
    block.cfg.erosion.numfip=1;
    check(!solve(block,nullptr,nullptr).state.solid_alive.front(),"full deletion");
    for (auto mode:{AssemblyMode::Gather,AssemblyMode::Atomic}) {
        auto m=model(mode);
        Observer cpu,device;
        const auto ref=solve_structural_cpu_stream<float>(m,nullptr,&cpu);
        const auto result=solve(m,nullptr,&device);
        check(cpu.times==device.times && device.times.size()==7 && result.samples.size()==ref.samples.size(),
              "structural output cadence");
        relative(cpu.last_work,device.last_work,1.e-4,"applied work");
        const auto compare=[&](const auto& state) {
            check(state.solid_ip_state.size()==8 && state.solid_alive==ref.state.solid_alive &&
                  state.step.time==ref.state.step.time,"mixed Hex8 state");
            for (int e=0;e<2;++e) {
                const auto& a=ref.state.solid_state[e];
                const auto& b=state.solid_state[e];
                relative(a.stress[1],b.stress[1],1.e-4,"mixed Hex8 stress");
                relative(a.ie,b.ie,1.e-4,"mixed Hex8 IE");
            }
            relative(ref.state.solid_state.back().epsp,state.solid_state.back().epsp,1.e-4,"MAT_024 epsp");
        };
        compare(result.state);
        relative(10.,result.samples.back().applied_force.x,1.e-6,"node curve");
        relative(ref.samples.back().sections[0].concrete_axial_force,
                 result.samples.back().sections[0].concrete_axial_force,1.e-4,"section force");
        auto split=m;
        split.cfg.steps=75;
        const auto part=solve(split,nullptr,nullptr);
        save_structural_checkpoint("solid.bin",part.state);
        const auto checkpoint=load_structural_checkpoint("solid.bin",m);
        compare(solve(m,&checkpoint,nullptr).state);
        compare(solve_structural_cpu(m,&checkpoint).state);
    }
}

void host_checks() {
    // Exercise the exact embedded kernels, driver, CFL and checkpoint conversion
    // even when a runner has neither an MTLDevice nor the optional Metal tools.
    for (float power:{1.2345e-11f,-1.2345e-11f}) {
        float hi=1.f,lo=0.f;
        metal_detail::shader_host::add_energy(hi,lo,power,1.f,1.f,0.f);
        const double stored=double(hi)+lo;
        check(stored==1.+power && hi==float(stored) && lo==float(stored-double(hi)),
              "compensated work must round-trip through an FP64 checkpoint");
    }
    auto mesh=make_bar<float>({2,4,2});
    for (auto mat:{MaterialModel::Elastic,MaterialModel::J2Plastic,MaterialModel::KCConcrete}) {
        SolverConfig c;
        c.material=mat;
        c.cfl_every=7;
        c.steps=80;
        c.ramp=.002;
        c.delta=.0015;
        Checkpoint<float> mid;
        auto cpu=solve_cpu(mesh,c);
        auto run=metal_detail::bar<ShaderHost>(mesh,c,nullptr,&mid,nullptr);
        relative(cpu.samples.back().ie,run.samples.back().ie,mat==MaterialModel::KCConcrete ? .001 : .0001,
                 "host shader internal energy");
        c.assembly=AssemblyMode::Atomic;
        c.steps=90;
        cpu=solve_cpu(mesh,c,&mid);
        run=metal_detail::bar<ShaderHost>(mesh,c,&mid,nullptr,nullptr);
        relative(cpu.samples.back().top_force,run.samples.back().top_force,.001,"assembly conversion");
    }
    // Near the compressive meridian the Lode angle is sensitive to
    // roundoff. Remove both viscosity terms to expose that sensitivity.
    auto cube=make_bar<float>({1,1,1,0,.01,.01,.01});
    for (int n=0;n<cube.node_count();++n) {
        if (cube.X0[n]<0) cube.bc[n]|=LockX;
        if (cube.Z0[n]<0) cube.bc[n]|=LockZ;
    }
    SolverConfig c;
    c.material=MaterialModel::KCConcrete;
    c.ramp=c.tend=.01;
    c.delta=.00006;
    c.q1=c.q2=0;
    const auto ref=solve_cpu(cube,c);
    const auto result=metal_detail::bar<ShaderHost>(cube,c,nullptr,nullptr,nullptr);
    relative(ref.samples.back().top_force,result.samples.back().top_force,.001,"K&C without viscosity");
    solids(false);
    std::cout<<"AppleClang host checks of embedded shader bodies passed\n";
}

void offline_compile() {
    std::ofstream("kernels.metal")<<metal_detail::shader_source();
    if (std::system("xcrun -sdk macosx metal --version >/dev/null 2>&1")!=0) {
        // Unlike the arithmetic harness, Clang's OpenCL C++ frontend
        // enforces device/constant/thread pointer address spaces and real
        // atomic signatures. Compile the concatenated source into LLVM IR.
        // This does not check Metal binding attributes or generate AIR.
        std::ofstream("metal_stdlib")<<R"(
namespace metal {
template<class To, class From> inline To as_type(From x) { return __builtin_bit_cast(To,x); }
}
#define thread __private
#define device __global
#define constant __constant
#define kernel
)";
        check(std::system("xcrun clang++ -x clcpp -I. -Werror -Wno-unknown-attributes -ffp-contract=off "
                          "-emit-llvm -c kernels.metal -o kernels.bc")==0 && fs::file_size("kernels.bc")>0,
              "shader address spaces and atomics");
        std::cout<<"AppleClang address space and atomic checks passed. Native MSL compilation unverified.\n";
        return;
    }
    check(std::system("xcrun -sdk macosx metal -fno-fast-math -c kernels.metal -o kernels.air")==0 &&
          fs::file_size("kernels.air")>0,"offline MSL compilation");
    std::cout<<"Offline MSL compilation passed\n";
}
} // namespace

int main() {
    try {
        Scratch scratch;
        guards();
        const bool available=metal_gpu_available();
        probe(available);
        host_checks();
        if (!available) {
            offline_compile();
            const char* require=std::getenv("OPENEXPLICIT_REQUIRE_METAL");
            if (require && std::string(require)=="1")
                throw std::runtime_error("OPENEXPLICIT_REQUIRE_METAL=1 but no Apple Silicon Metal GPU is available");
            std::cout<<"METAL_DEVICE_UNAVAILABLE_SKIP\n";
            return 0;
        }
        solids(true);
        m17::live_tests();
        std::cout<<"Native Metal tests passed\n";
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
