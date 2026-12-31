#include "cpu/structural_cpu.hpp"
#include "implicit/tangent_assembly.hpp"
#include "io/k_reader.hpp"
#include "io/d3plot_reader.hpp"
#include "m12_linalg_cases.hpp"
#include "m12_mixed_cases.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include <array>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>

namespace {
using namespace fhy;
using Model=StructuralModel<double>;
using Snapshot=StructuralState<double>;
using Result12=StructuralResult<double>;
namespace fs=std::filesystem;

void check(bool valid,const std::string& message) {
    if (!valid) throw std::runtime_error(message);
}

void relative(double actual,double expected,double tolerance,const std::string& name) {
    check(std::abs(actual/expected-1)<tolerance,
          name+" computed "+std::to_string(actual)+" expected "+std::to_string(expected));
}

struct Scratch {
    fs::path dir=fs::temp_directory_path()/("openexplicit_m12_"+
        std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    Scratch() { check(fs::create_directory(dir),"scratch directory"); }
    ~Scratch() { std::error_code ec; fs::remove_all(dir,ec); }
    std::string path(const char* name) const { return (dir/name).string(); }
};

std::string deck(const char* name) { return (fs::path(M12_EXAMPLES)/name).string(); }

int tip(const Model& m) {
    const auto& mesh=m.solid;
    const double end=*std::max_element(mesh.X0.begin(),mesh.X0.end());
    for (int i=0;i<mesh.node_count();++i)
        if (mesh.X0[i]==end && std::abs(mesh.Y0[i]+mesh.origin_y-.05)<1.e-9 &&
            std::abs(mesh.Z0[i]-.05)<1.e-9) return i;
    throw std::runtime_error("Missing center tip node");
}

double internal(const Snapshot& s) {
    double e=0;
    for (const auto& h:s.solid_state) e+=h.ie;
    return e;
}

struct Trace final : StructuralOutput<double> {
    int node;
    std::vector<double> mass;
    double lo=0,hi=0,energy=0,switch_ke=-1,switch_energy=0,switch_u=0,drift=0,last=-1;
    int frames=0;
    explicit Trace(const Model& m,int every):node(tip(m)) {
        schedule.enabled=OutputSchedule::plot;
        schedule.every[8]=every;
        double h=0;
        mass=lump_mass(m.solid,Material<double>(m.material(0)),h);
    }
    void append(const Snapshot& s,const std::vector<SectionForce>&,unsigned) override {
        check(s.step.time>last,"Duplicate output at phase transition");
        last=s.step.time;
        ++frames;
        double ke=0;
        for (std::size_t i=0;i<mass.size();++i) ke+=.5*mass[i]*dot(s.solid_v[i],s.solid_v[i]);
        const double z=s.solid_u[node].z;
        lo=std::min(lo,z);
        hi=std::max(hi,z);
        energy=ke+internal(s);
        if (std::abs(last-.01)<1.e-14) { switch_ke=ke; switch_energy=energy; switch_u=z; }
        if (last>.01 && switch_energy>0) drift=std::max(drift,std::abs(energy/switch_energy-1.));
    }
};

void compare_static(const Result12& a,const Result12& b) {
    double diff=0,scale=0;
    for (std::size_t i=0;i<a.state.solid_u.size();++i) {
        const auto x=a.state.solid_u[i],error=x-b.state.solid_u[i];
        diff+=dot(error,error); scale+=dot(x,x);
    }
    check(std::sqrt(diff/scale)<1.e-6,"LDL and PCG displacement mismatch");
    relative(internal(b.state),internal(a.state),1.e-6,"LDL and PCG energy");
}

// R12.1-190 DP. The examples define the identical 10 x 2 x 2 mesh, clamp,
// nine-node loading patch, section and material in SI units.
void statics() {
    auto m=load_k_deck<double>(deck("m12_static.k"));
    check(m.solid.node_count()==99 && m.solid.element_count()==40 &&
          m.solid.form(0)==SolidForm::Hex8_8Pt && m.applied.nodes.size()==9,"R12 cantilever topology");
    const int n=tip(m);
    m.database.enabled=true;
    const auto elastic=solve_structural_cpu(m);
    relative(elastic.state.solid_u[n].z,-.002755057934997633,.01,"elastic tip");
    relative(internal(elastic.state),24.7983,.01,"elastic IE");
    double work=0;
    for (auto& db:elastic.state.dynamics.nodes) work+=db.work;
    relative(work,24.7983,.01,"elastic external work");
    m.implicit.solver="pcg";
    auto iterative=solve_structural_cpu(m);
    check(iterative.implicit_solver=="pcg","PCG override");
    compare_static(elastic,iterative);
#ifdef FHY_HAS_CUDA
    if (structural_gpu_available()) {
        auto gpu=solve_structural_gpu(m);
        compare_static(elastic,gpu);
        compare_static(iterative,gpu);
    }
#endif
    m.implicit.solver="auto";
    m.implicit.iauto=1; m.implicit.dt0=.1; m.implicit.dtmax=.2;
    // MAT_024 with bilinear hardening uses the isotropic J2 branch.
    auto& c=m.cfg;
    c.material=MaterialModel::J2Plastic; c.sigy=250.e6; c.etan=2.e9; c.beta=1;
    m.solid_materials.clear(); m.solid_material_id.clear();
    for (auto& p:m.applied.nodes) p.scale=-8000;
    const auto ep=solve_structural_cpu(m);
    relative(ep.state.solid_u[n].z,-.011038582649126813,.015,"MAT_024 tip");
    relative(internal(ep.state),398.015,.015,"MAT_024 work");
    for (auto& p:m.applied.nodes) p.scale=-15000;
    for (int algorithm:{12,2}) {
        m.implicit.nsolvr=algorithm;
        const auto heavy=solve_structural_cpu(m);
        const auto u=heavy.state.solid_u[n];
        relative(u.z,-.33773171583307304,.06,"heavy bending");
        relative(u.x,-.06329397898796119,.06,"geometric shortening");
        check(u.x<-.04 && heavy.state.unified.implicit_steps>1,"incremental shortening");
        check(std::any_of(heavy.state.solid_ip_state.begin(),heavy.state.solid_ip_state.end(),
            [](const auto& p){return p.epsp>.01;}),"plastic IP history");
        std::cout<<"NSOLVR "<<algorithm<<" tip "<<u.x<<" "<<u.z<<'\n';
    }
}

void legacy_file(const std::string& path,const Snapshot& s) {
    std::ofstream file(path,std::ios::binary);
    checkpoint_detail::Hash hash;
    auto emit=[&](const void* p,std::size_t size) {
        hash.add(p,size);
        file.write(static_cast<const char*>(p),std::streamsize(size));
    };
    const std::uint64_t header[]={5,sizeof(double),s.setup_hash};
    emit("FHYSTR05",8); emit(header,sizeof(header));
    structural_detail::payload(s,emit,5);
    file.write(reinterpret_cast<const char*>(&hash.value),sizeof(hash.value));
    check(bool(file),"v5 fixture write");
}

void dynamics(const Scratch& tmp) {
    auto m=load_k_deck<double>(deck("m12_static.k"));
    auto& c=m.implicit;
    c.imass=1; c.dt0=.0005; m.cfg.tend=.04;
    m.applied.curves[0]={{0,0},{.005,1},{.01,0}};
    for (auto& p:m.applied.nodes) p.scale=-1000;
    // R12 extrema were sampled at 2 ms, not every integration step.
    Trace trace(m,4);
    const auto result=solve_structural_cpu_stream<double>(m,nullptr,&trace);
    check(trace.frames==21 && result.state.step.step==80,"Newmark output cadence");
    relative(trace.lo,-.001905546426838517,.015,"pulse min");
    relative(trace.hi,.0017980768346846504,.015,"pulse max");
    relative(result.state.solid_u[tip(m)].z,-.0017473913151318798,.015,"pulse end");
    m.cfg.tend=.02;
    const auto half=solve_structural_cpu(m);
    save_structural_checkpoint(tmp.path("v6"),half.state);
    const auto checkpoint=load_structural_checkpoint(tmp.path("v6"),m);
    const auto& u=checkpoint.unified;
    check(u.phase==UnifiedState::Phase::Dynamic && u.implicit_steps==40 &&
          u.implicit_dt==c.dt0 && !u.acceleration.empty() &&
          u.acceleration==half.state.unified.acceleration && u.load_factor==half.state.unified.load_factor,
          "v6 Newmark metadata");
    m.cfg.tend=.04;
    const auto resumed=solve_structural_cpu(m,&checkpoint);
    relative(resumed.state.solid_u[tip(m)].z,result.state.solid_u[tip(m)].z,1.e-8,"Newmark resume");
    c.alpha=-.1;
    Trace dissipative(m,4);
    solve_structural_cpu_stream<double>(m,nullptr,&dissipative);
    check(dissipative.energy/dissipative.switch_energy<trace.energy/trace.switch_energy &&
          dissipative.energy<trace.energy,"HHT free vibration dissipation");
    std::cout<<"Newmark min/max/end "<<trace.lo<<" "<<trace.hi<<" "
             <<result.state.solid_u[tip(m)].z<<" energy "<<trace.energy<<" HHT "<<dissipative.energy<<'\n';
}

void outputs(Model& m,const Scratch& tmp) {
    m.implicit.eigout=tmp.path("eigout");
    m.implicit.d3eigv=tmp.path("d3eigv");
}

void eigen(const Scratch& tmp) {
    auto m=load_k_deck<double>(deck("m12_modal.k"));
    outputs(m,tmp);
    const auto modes=solve_structural_cpu(m).modes;
    const double hz[]={92.47038,92.47038,549.6281,549.6281,638.3242,1266.416,1437.357,
                       1437.357,1899.255,2590.155};
    D3plotReader reader(tmp.path("d3eigv"));
    check(modes.size()==10 && reader.n_states()==10,"modal frame count");
    std::ifstream in(tmp.path("eigout"));
    const std::string ascii((std::istreambuf_iterator<char>(in)),{});
    check(ascii.find("MODE    EIGENVALUE       RADIANS        CYCLES        PERIOD")!=std::string::npos &&
          ascii.find("MODAL PARTICIPATION FACTORS")!=std::string::npos &&
          fs::file_size(tmp.path("eigout.csv"))>500,"modal ASCII and CSV tables");
    const auto lumped=assemble_mass_diag(m);
    const auto consistent=assemble_mass_consistent(m);
    const auto sums=consistent.matvec(std::vector<double>(lumped.size(),1.));
    for (std::size_t j=0;j<sums.size();++j) relative(sums[j],lumped[j],1.e-11,"mass row sum");
    std::vector<std::vector<double>> shapes;
    double effective=0;
    for (std::size_t i=0;i<modes.size();++i) {
        relative(modes[i].frequency,hz[i],.005,"R12 modal "+std::to_string(i+1));
        relative(reader.times[i],modes[i].frequency,1.e-13,"d3eigv frequency");
        const auto frame=reader.read(i);
        std::vector<double> phi;
        for (std::size_t j=0;j<frame.coordinates.size();++j) for (int k=0;k<3;++k)
            phi.push_back(frame.coordinates[j][k]-reader.reference[j][k]);
        double mass=0;
        for (std::size_t j=0;j<phi.size();++j) mass+=phi[j]*phi[j]*lumped[j];
        relative(mass,1.,1.e-10,"1x mass-normalized mode");
        for (const auto& other:shapes) {
            double overlap=0;
            for (std::size_t j=0;j<phi.size();++j) overlap+=phi[j]*other[j]*lumped[j];
            check(std::abs(overlap)<1.e-8,"M-orthogonality");
        }
        shapes.push_back(phi);
        effective+=modes[i].effective_mass[2];
    }
    check(effective>0 && effective<=modes[0].total_mass[2],"modal participation");
    m.implicit.neig=2; m.implicit.center=560;
    m.implicit.eigout.clear(); m.implicit.d3eigv.clear();
    const auto shifted=solve_structural_cpu(m);
    for (const auto& mode:shifted.modes) relative(mode.frequency,hz[2],.005,"interior repeated pair");
}

void buckle(const Scratch& tmp) {
    Model m;
    Grid g;
    g.nx=16; g.ny=g.nz=2; g.width=2; g.depth=g.height=.1;
    m.solid=make_bar<double>(g);
    for (auto& x:m.solid.X0) x+=1;
    for (auto& z:m.solid.Z0) z+=.05;
    m.solid.forms.assign(64,SolidForm::Hex8_8Pt);
    m.cfg.tend=1; m.cfg.young=2.e11; m.cfg.rho=7850; m.cfg.poisson=.3;
    m.implicit.enabled=true; m.implicit.imflag=1; m.implicit.dt0=1; m.implicit.buckling_modes=4;
    m.applied.curves={{{0,0},{1,1}}};
    for (int i=0;i<m.solid.node_count();++i) {
        m.solid_bc.push_back(m.solid.X0[i]==0?7:0);
        if (m.solid.X0[i]==2) m.applied.nodes.push_back({i,0,0,-10000});
    }
    outputs(m,tmp);
    const auto r=solve_structural_cpu(m);
    const double factors[]={17.40913,17.40913,155.6668,155.6668};
    D3plotReader binary(tmp.path("d3eigv"));
    check(r.modes.size()==4 && binary.n_states()==4,"buckling mode count");
    for (int i=0;i<4;++i) {
        relative(r.modes[i].eigenvalue,factors[i],.01,"R12 buckling");
        relative(binary.times[i],r.modes[i].eigenvalue,1.e-12,"d3eigv buckling factor");
    }
}

void switching(const Scratch& tmp) {
    auto m=load_k_deck<double>(deck("m12_switch.k"));
    m.cfg.q1=m.cfg.q2=0; // Conservative release, no artificial bulk viscosity.
    m.solid_materials.clear(); m.solid_material_id.clear();
    Trace trace(m,1);
    const auto r=solve_structural_cpu_stream<double>(m,nullptr,&trace);
    check(trace.switch_ke==0 && trace.hi>.002 && trace.drift<.01,"static release and energy");
    relative(trace.switch_u,-.002755057934997633,.01,"preload displacement");
    check(r.state.unified.phase==UnifiedState::Phase::Explicit && r.state.unified.implicit_steps==4,
          "implicit to explicit phase");
    legacy_file(tmp.path("v5"),r.state);
    const auto old=load_structural_checkpoint(tmp.path("v5"),m);
    check(old.step.time==r.state.step.time && old.unified.implicit_steps==0 &&
          old.solid_ip_state[0].stress[0]==r.state.solid_ip_state[0].stress[0],"read structural v5");
    std::cout<<"release peak "<<trace.hi<<" drift "<<trace.drift<<'\n';
    m.implicit.imflag=2;
    m.implicit.switch_curve.push_back({.04,1});
    m.cfg.tend=.04;
    const auto springback=solve_structural_cpu(m);
    check(springback.state.unified.phase==UnifiedState::Phase::Static &&
          std::abs(springback.state.solid_u[tip(m)].z)<1.e-6,"return to implicit springback");

    m.cfg.material=MaterialModel::CSCM;
    m.cfg.cscm.generate(30.e6,.019,4);
    m.cfg.rho=2400;
    m.cfg.tend=.012;
    m.implicit.post_modal=2;
    outputs(m,tmp);
    // Gravity acts along the member. A 90 kN transverse triangular impact
    // of duration 0.4 ms occurs entirely within the explicit segment.
    m.load_body_x={{0,0},{.01,-9.81}};
    m.applied.curves[0]={{0,0},{.01,0},{.0102,5},{.0104,0}};
    Trace impact(m,1);
    const auto damaged=solve_structural_cpu_stream<double>(m,nullptr,&impact);
    check(impact.switch_energy>0 && impact.switch_ke==0,"gravity preload");
    double damage=0;
    for (const auto& h:damaged.state.solid_ip_state) damage=std::max(damage,h.cscm.dt);
    check(damage>0 && damaged.modes.size()==2 && damaged.intact_frequencies.size()==2 &&
          damaged.modes[0].frequency>0 && damaged.modes[0].frequency<damaged.intact_frequencies[0],
          "CSCM impact damage and residual tangent");
    D3plotReader reader(tmp.path("d3eigv"));
    check(reader.n_states()==2 && fs::file_size(tmp.path("eigout"))>0,"residual outputs");
    relative(reader.times[0],damaged.modes[0].frequency,1.e-12,"residual d3eigv");
    std::cout<<"CSCM impact "<<damaged.intact_frequencies[0]<<" -> "<<damaged.modes[0].frequency<<" Hz\n";
}

// Verify the constant-strain subspace independently of cantilever bending.
// Apply an affine axial extension, then recover it by end traction.
void patch_cases() {
    for (auto kind:{SolidForm::Hex8_1Pt,SolidForm::Hex8_8Pt,SolidForm::Tet4_1Pt,
                    SolidForm::Tet4_NodalPressure,SolidForm::Wedge6_2Pt}) {
        Model m;
        auto& mesh=m.solid;
        const int n=solid_corners(kind);
        const Vec<double> hex[]={{0,0,0},{1,0,0},{1,1,0},{0,1,0},{0,0,1},{1,0,1},{1,1,1},{0,1,1}};
        const Vec<double> simplex[]={{0,0,0},{1,0,0},{0,1,0},{0,0,1},{1,0,1},{0,1,1}};
        const double volume=n==8?1.:n==4?1./6:.5;
        const double strain=.0001;
        m.cfg.tend=1; m.cfg.young=3.e9; m.cfg.poisson=0;
        m.implicit.enabled=true; m.implicit.imflag=1; m.implicit.iform=1; m.implicit.dt0=.5;
        mesh.forms={kind};
        mesh.nodes.resize(8,-1);
        for (int i=0;i<n;++i) {
            auto p=n==8?hex[i]:simplex[i];
            mesh.X0.push_back(p.x); mesh.Y0.push_back(p.y); mesh.Z0.push_back(p.z);
            mesh.nodes[i]=i; mesh.bc.push_back(0);
            m.solid_bc.push_back(7);
            if (p.z==1) m.solid_motion.push_back({i,2,{{0,0},{1,strain}},false});
        }
        mesh.build_adjacency();
        const auto r=solve_structural_cpu(m);
        relative(r.state.solid_state[0].stress[2],m.cfg.young*strain,1.e-10,"solid strain patch");
        relative(internal(r.state),.5*m.cfg.young*strain*strain*volume,1.e-10,"solid energy patch");
        const auto mass=assemble_mass_consistent(m);
        const auto sums=mass.matvec(std::vector<double>(3*n,1.));
        for (double v:sums) relative(v,m.cfg.rho*volume/n,1.e-10,"element inertia");
        if (n==4) continue;
        for (auto& motion:m.solid_motion) m.solid_bc[motion.node]=3;
        m.solid_motion.clear();
        SurfaceLoad face;
        for (int j=0;j<4;++j) face.node[j]=n/2+std::min(j,n/2-1);
        face.history=0;
        m.applied.curves={{{0,0},{1,-m.cfg.young*strain}}};
        m.applied.faces.push_back(face);
        const auto pressure=solve_structural_cpu(m);
        for (int i=n/2;i<n;++i) relative(pressure.state.solid_u[i].z,strain,1.e-9,"segment traction");
    }
}

// Differentiate the shared return map independently, holding the rate
// factor fixed. The second increment starts from a translated yield surface.
void plastic_tangent() {
    for (int law=0;law<3;++law) {
        SolverConfig cfg;
        cfg.material=MaterialModel::J2Plastic;
        cfg.young=200.e9; cfg.poisson=.3; cfg.sigy=250.e6; cfg.etan=2.e9;
        cfg.beta=law==0?.35:1;
        if (law==2) cfg.hardening={{0,250.e6},{.001,261.e6},{.02,290.e6}};
        cfg.rate={{0,1},{5,1.25}};
        const Material<double> mat(cfg);
        auto integrate=[&](State<double> h,const std::array<double,6>& de) {
            const double mean=mat.lambda*(de[0]+de[1]+de[2]);
            for (int i=0;i<6;++i)
                h.stress[i]+=i<3?mean+2*mat.shear*de[i]:mat.shear*de[i];
            radial_return(h.stress,h.back,h.epsp,mat,1.,0.,0.,0.,2.);
            return h;
        };
        const auto old=integrate({},{.003,-.001,0,.001,0,0});
        const std::array<double,6> de{{.001,.002,-.003,.004,-.001,.002}};
        const auto end=integrate(old,de);
        check(end.epsp>old.epsp && old.epsp>0,"J2 active loading");
        double jac[6][6]{};
        implicit_detail::material_tangent(jac,mat,end,end.epsp-old.epsp,2.,false);
        for (int j=0;j<6;++j) {
            auto plus=de,minus=de;
            const double delta=1.e-8;
            plus[j]+=delta; minus[j]-=delta;
            const auto high=integrate(old,plus),low=integrate(old,minus);
            for (int i=0;i<6;++i) {
                const double slope=(high.stress[i]-low.stress[i])/(2*delta);
                check(std::abs(slope-jac[i][j])<1.e-8*cfg.young,"J2 consistent derivative");
            }
        }
    }
}

void adaptive_retry() {
    // A single Newton iteration cannot cross this slope change. The first
    // cutback reaches the corner, then the second half follows the new slope.
    Model m;
    m.cfg.tend=1;
    auto& c=m.implicit;
    c.enabled=true; c.imflag=1; c.dt0=1; c.nsolvr=2; c.ilimit=1;
    c.iteopt=1; c.itewin=0; c.iauto=1;
    m.beam_x={{0,0,0},{1,0,0}};
    m.beam_bc={7,6};
    m.point_masses={{1,1}};
    m.discrete.push_back({0,1});
    auto& spring=m.discrete[0];
    spring.kind=4; spring.dro=1; spring.curve={0,3};
    m.beam_tables={{0,0},{.01,1},{.02,3}};
    m.applied.curves={{{0,0},{1,2}}};
    m.applied.nodes={{1,0,0,1}};
    const auto r=solve_structural_cpu(m);
    check(r.state.unified.implicit_steps==2 && r.state.step.step==2,"cutback commits only converged steps");
    relative(r.state.beam_u[1].x,.015,1.e-10,"cutback solution");
    c.dtmin=.6;
    bool rejected=false;
    try { solve_structural_cpu(m); }
    catch (const std::runtime_error&) { rejected=true; }
    check(rejected,"DTMIN prevents excessive cutback");
}

void rigid_and_transient() {
    Model m;
    m.cfg.tend=.01;
    m.implicit.enabled=true; m.implicit.imflag=1; m.implicit.dt0=.001;
    m.beam_x={{0,0,0},{1,0,0}};
    m.beam_bc={7,6};
    m.discrete.push_back({0,1});
    m.discrete[0].dro=1; m.discrete[0].k=10000;
    m.point_masses={{1,1}};
    RigidBodySpec b;
    b.beam_nodes={1}; b.locks=62;
    b.loads.push_back({0,{{0,0},{.01,100}}});
    m.rigid_bodies.push_back(b);
    const auto stat=solve_structural_cpu(m);
    relative(stat.state.beam_u[1].x,.01,1.e-10,"rigid slave displacement");
    relative(stat.state.rigid_bodies[0].u_cm.x,.01,1.e-10,"rigid equilibrium");
    m.rigid_bodies[0].loads.clear();
    m.rigid_bodies[0].motions.push_back({0,2,{{0,0},{.01,.005}}});
    const auto imposed=solve_structural_cpu(m);
    relative(imposed.state.discrete_state[0].force,50,1.e-10,"rigid prescribed motion");

    // One spring-mass period has an exact solution. Carry nonzero velocity
    // through both transitions, one of which lies inside a linear ramp.
    m.rigid_bodies.clear();
    m.beam_v={{},{1,0,0}};
    m.implicit.imflag=-8; m.implicit.imass=1; m.implicit.dt0=.0002;
    m.implicit.switch_curve={{0,1},{.008,0},{.01,0},{.02,1}};
    m.cfg.dt=.0001; m.cfg.tend=.023;
    const auto motion=solve_structural_cpu(m);
    relative(motion.state.beam_u[1].x,std::sin(100*m.cfg.tend)/100,.0005,"switched displacement");
    relative(motion.state.beam_v[1].x,std::cos(100*m.cfg.tend),.0005,"switched velocity");
    check(motion.state.unified.phase==UnifiedState::Phase::Dynamic,"dynamic re-entry");

    // Stop once inside the explicit interval. The second run has to clip
    // an explicit step at the next crossing even under a cycle target.
    m.cfg.steps=37;
    const auto split=solve_structural_cpu(m);
    check(split.state.step.step==37 && split.state.unified.phase==UnifiedState::Phase::Explicit,
          "cycle target inside explicit phase");
    m.cfg.steps=motion.state.step.step;
    const auto resumed=solve_structural_cpu(m,&split.state);
    const auto counted=solve_structural_cpu(m);
    for (const auto* r:{&resumed,&counted}) {
        check(r->state.step.step==m.cfg.steps && r->state.unified.phase==UnifiedState::Phase::Dynamic,
              "cycle target inside second implicit phase");
        relative(r->state.step.time,motion.state.step.time,1.e-12,"switch clock by cycle");
        relative(r->state.beam_u[1].x,motion.state.beam_u[1].x,1.e-11,"switch restart by cycle");
        relative(r->state.beam_v[1].x,motion.state.beam_v[1].x,1.e-11,"switch velocity by cycle");
    }
}

void controls(const Scratch& tmp) {
    const std::string path=tmp.path("controls.k");
    std::ofstream(path)<<"*KEYWORD\n*INCLUDE\n"<<deck("m12_cantilever.inc")
        <<"\n*CONTROL_IMPLICIT_GENERAL\n2,.01,2,1,1,0,0\n*CONTROL_IMPLICIT_AUTO\n1,9,4,.001,.03,0,0,0\n"
          "*CONTROL_IMPLICIT_DYNAMICS\n1,,,,,,,-.1\n*CONTROL_IMPLICIT_SOLUTION\n2,25,10,.001,.01,.01,.9,1e-9\n"
          "*CONTROL_IMPLICIT_EIGENVALUE\n0,50,1,3,1,400\n*CONTROL_IMPLICIT_BUCKLE\n0,1\n"
          "*DEFINE_CURVE\n2\n0,1\n1,0\n*END\n";
    const auto report=check_k_deck(path);
    check(report.unsupported_blockers.empty(),"implicit preflight");
    for (const auto* key:{"GENERAL","AUTO","DYNAMICS","SOLUTION","EIGENVALUE","BUCKLE"})
        check(report.supported.count(std::string("*CONTROL_IMPLICIT_")+key)>0,"implicit keyword");
    const auto c=load_k_deck<double>(path).implicit;
    check(c.enabled && c.switch_curve.size()==2 && c.nsolvr==2 && c.ilimit==25 &&
          c.iteopt==9 && c.itewin==4 && c.center==50 && c.bckmth==1,"implicit parameters");
    relative(c.gamma,.6,1.e-12,"HHT gamma"); relative(c.beta,.3025,1.e-12,"HHT beta");
}

} // namespace

int main() {
    try {
        Scratch tmp;
        controls(tmp);
        fhy::test_m12_linalg_cases();
        patch_cases();
        plastic_tangent();
        adaptive_retry();
        rigid_and_transient();
        statics();
        dynamics(tmp);
        eigen(tmp);
        buckle(tmp);
        switching(tmp);
        fhy::test_m12_mixed_cases();
        std::cout<<"M12 implicit, modal, buckling and phase transfer passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr<<"M12 failure: "<<e.what()<<'\n';
        return 1;
    }
}
