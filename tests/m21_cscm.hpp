#pragma once

#include "m6_cscm.hpp"

namespace m21 {
namespace cscm_tests {

struct RestartFile {
    std::string path=(std::filesystem::temp_directory_path()/
        ("openexplicit-m21-cscm-"+std::to_string(
            std::chrono::steady_clock::now().time_since_epoch().count())+".bin")).string();
    ~RestartFile() {
        std::error_code ec;
        std::filesystem::remove(path,ec);
    }
};

inline void compare(const State<float>& a,const State<float>& b) {
    relative(a.stress[1],b.stress[1],.001,"CSCM axial stress");
    relative(a.ie,b.ie,.001,"CSCM internal energy");
    relative(a.epsp,b.epsp,.001,"CSCM plastic strain");
    relative(a.cscm.V0,b.cscm.V0,1.e-5,"CSCM crack band volume");
    relative(a.cscm.kappa,b.cscm.kappa,.001,"CSCM cap intersection");
    relative(a.cscm.damage,b.cscm.damage,0,"CSCM active damage",.0005);
    relative(a.cscm.dt,b.cscm.dt,0,"CSCM tensile damage",.0005);
    relative(a.cscm.dc,b.cscm.dc,0,"CSCM compressive damage",.0005);
    relative(a.cscm.back[1],b.cscm.back[1],.001,"CSCM kinematic hardening");
    check(a.failed==b.failed,"CSCM failure latch");
}

inline void hydrostatic(bool live) {
    StructuralModel<float> m;
    m.solid=make_bar<float>({1,1,1,0,.01,.01,.01});
    m.cfg.material=MaterialModel::CSCM;
    m.cfg.cscm.generate(4.043e7,0,4);
    m.cfg.dt=5.e-7;
    m.cfg.steps=100;
    // Isotropic 1% compression drives the cap without initiating fracture.
    for (int n=0;n<m.solid.node_count();++n) {
        const double x[]={m.solid.X0[n],m.solid.Y0[n],m.solid.Z0[n]};
        for (int axis=0;axis<3;++axis)
            m.solid_motion.push_back({n,axis,{{0,0},{m.cfg.dt*m.cfg.steps,-.01*x[axis]}}});
    }
    const auto ref=solve_structural_cpu(m).state.solid_state[0];
    const auto got=solve(live,m).state.solid_state[0];
    check(got.cscm.evp>0 && got.cscm.damage==0,"CSCM cap compaction");
    relative(ref.stress[1],got.stress[1],.001,"CSCM hydrostatic stress");
    relative(ref.cscm.kappa,got.cscm.kappa,.001,"CSCM moving cap");
    relative(ref.cscm.evp,got.cscm.evp,.001,"CSCM plastic compaction");
}

// Same strain histories for the inviscid and viscoplastic updates.
// The lateral degrees of freedom are free, including after softening.
inline void uniaxial(bool live,const m6_cscm::Cube& cube) {
    for (int rate:{0,1}) {
        const std::string law="*MAT_159_CONCRETE\n1,2400,0,0,"+
                              std::to_string(rate)+",1,0,0\n0\n4.043E7,0,4\n";
        for (double dy:{-6.e-5,2.5e-5,2.e-4}) {
            auto m=cube.load<float>(law,dy,125.e-6);
            m.cfg.dt=5.e-7;
            m.cfg.steps=250;
            const auto ref=solve_structural_cpu(m).state;
            const auto got=solve(live,m).state;
            const auto& h=got.solid_state[0];
            compare(ref.solid_state[0],h);
            const bool eroded=dy==2.e-4;
            check(ref.solid_alive==got.solid_alive && bool(got.solid_alive[0])!=eroded &&
                  (eroded ? h.cscm.damage>=.99 && h.stress[1]==0 : dy*h.stress[1]>0) &&
                  h.epsp>0 && h.ie>0,"CSCM uniaxial response and ERODE");
            std::cout<<"CSCM IRATE="<<rate<<" strain "<<dy/.01<<" axial MPa CPU "
                     <<ref.solid_state[0].stress[1]*1.e-6<<", "<<(live ? "Metal " : "ShaderHost ")
                     <<h.stress[1]*1.e-6<<", damage "<<h.cscm.damage<<", alive "<<int(got.solid_alive[0])<<'\n';
        }
    }

    // The default fit reaches the tensile apex during this dynamic ramp.
    // Its first return iteration is sensitive to rounding of the apex.
    auto dynamic=cube.load<float>("*MAT_159_CONCRETE\n1,2400,0,0,1\n0,0,4\n",2.5e-5,24.e-6);
    dynamic.cfg.dt=5.e-7;
    dynamic.cfg.steps=48;
    compare(solve_structural_cpu(dynamic).state.solid_state[0],solve(live,dynamic).state.solid_state[0]);

    // With ERODE > 1, damage alone cannot delete the element.
    auto m=cube.load<float>("*MAT_CSCM_CONCRETE\n1,2400,0,0,0,1.001,0,0\n.995\n4.043E7,0,4\n",2.e-5,.001);
    m.cfg.dt=1.e-6;
    m.cfg.steps=400;
    const auto before=solve(live,m).state;
    m.cfg.steps=600;
    const auto after=solve(live,m,&before).state;
    check(before.solid_alive[0] && before.solid_state[0].cscm.damage>=.99 && !after.solid_alive[0] &&
          after.solid_alive==solve_structural_cpu(m).state.solid_alive,"CSCM PRED and ERODE strain gate");
}

inline std::string explicit_card() {
    CSCMParams p;
    p.generate(4.043e7,0,4);
    std::ostringstream card;
    card<<std::setprecision(17)<<"*MAT_159\n1,2400,0,0,0,0,.25,1\n0\n"
        <<p.G<<','<<p.K<<','<<p.alpha<<','<<p.theta<<','<<p.lambda<<','<<p.beta<<",.8,400\n"
        <<p.alpha1<<','<<p.theta1<<','<<p.lambda1<<','<<p.beta1<<','
        <<p.alpha2<<','<<p.theta2<<','<<p.lambda2<<','<<p.beta2<<'\n'
        <<p.R<<','<<p.X0<<','<<p.W<<','<<p.D1<<','<<p.D2<<'\n'
        <<p.B<<','<<p.Gfc<<','<<p.D<<','<<p.Gft<<','<<p.Gfs<<",5,1,0\n"
        <<p.eta0c<<','<<p.nc<<','<<p.eta0t<<','<<p.nt<<','<<p.overc<<','<<p.overt<<",1,1\n";
    return card.str();
}

// Save while cracks are open, then reverse the prescribed motion and
// compare recovered strength, backstress and all eight point histories.
inline void reversal(bool live,const m6_cscm::Cube& cube,const std::string& path) {
    auto m=cube.load<float>(explicit_card(),2.5e-5,250.e-6);
    m.solid.forms={SolidForm::Hex8_8Pt};
    m.cfg.dt=5.e-7;
    m.cfg.steps=400;
    for (auto& a:m.solid_motion) a.displacement={{0,0},{125.e-6,2.5e-5},{250.e-6,-4.e-5}};
    const auto ref=solve_structural_cpu(m).state;
    auto verify=[&](const StructuralState<float>& s) {
        check(s.solid_ip_state.size()==8 && s.step.time==ref.step.time,"CSCM Hex8 quadrature restart");
        compare(ref.solid_state[0],s.solid_state[0]);
        for (int i=0;i<8;++i) compare(ref.solid_ip_state[i],s.solid_ip_state[i]);
        const auto& h=s.solid_state[0].cscm;
        check(h.dt>.4f && h.dc>0 && h.back[1]<0,"CSCM reversal histories");
        relative(.25*h.dt,h.damage,.001,"CSCM RECOV");
    };
    verify(solve(live,m).state);
    auto half=m;
    half.cfg.steps=250;
    for (bool cpu_first:{false,true}) {
        const auto cut=cpu_first ? solve_structural_cpu(half).state : solve(live,half).state;
        check(cut.solid_state[0].cscm.back[1]>0 && cut.solid_state[0].cscm.damage>.4,
              "CSCM open crack at checkpoint");
        save_structural_checkpoint(path,cut);
        const auto loaded=load_structural_checkpoint(path,m);
        test_detail::exact(cut.solid_ip_state,loaded.solid_ip_state,"CSCM disk point histories");
        verify(cpu_first ? solve(live,m,&loaded).state : solve_structural_cpu(m,&loaded).state);
    }
}

inline void bar(bool live,const std::string& path) {
    auto mesh=make_bar<float>({1,1,1,0,.01,.01,.01});
    for (int n=0;n<mesh.node_count();++n) {
        if (mesh.X0[n]<0) mesh.bc[n]|=LockX;
        if (mesh.Z0[n]<0) mesh.bc[n]|=LockZ;
    }
    SolverConfig cfg;
    cfg.material=MaterialModel::CSCM;
    cfg.cscm.generate(4.043e7,0,4);
    cfg.steps=500;
    cfg.dt=5.e-7;
    cfg.ramp=cfg.steps*cfg.dt;
    cfg.delta=6.e-5;
    check(metal_supports_bar(cfg),"CSCM bar support");
    if (!live) {
        // The state buffer should scale with the number of integration
        // points only when a CSCM law is present in the material table.
        using Buffers=metal_detail::Fields<ShaderHost>;
        const Buffers cap(mesh,cfg,true,false,{},8);
        for (auto model:{MaterialModel::Elastic,MaterialModel::J2Plastic,MaterialModel::KCConcrete}) {
            auto other=cfg;
            other.material=model;
            const Buffers plain(mesh,other,true,false,{},8);
            check(cap.cap && !plain.cap && cap.gpu.bytes+16==plain.gpu.bytes+
                  9*sizeof(metal_detail::MetalCSCMState)+sizeof(metal_detail::MetalCSCM),
                  "CSCM optional history buffer");
        }
    }
    auto run=[&](const SolverConfig& c,const Checkpoint<float>* initial,Checkpoint<float>& end) {
        return live ? solve_metal_bar_fp32(mesh,c,initial,&end)
                    : metal_detail::bar<ShaderHost>(mesh,c,initial,&end,nullptr);
    };
    Checkpoint<float> ref,got;
    const auto full=solve_cpu(mesh,cfg,nullptr,&ref);
    auto verify=[&](const Result& result) {
        got.check_inputs(mesh,cfg);
        check(got.cscm.size()==1 && got.cscm[0].dc>0 && got.step.time==ref.step.time,"CSCM bar history");
        relative(full.samples.back().top_force,result.samples.back().top_force,.001,"CSCM bar force");
        relative(ref.ie[0],got.ie[0],.001,"CSCM bar energy");
        relative(ref.epsp[0],got.epsp[0],.001,"CSCM bar plastic strain");
        relative(ref.cscm[0].damage,got.cscm[0].damage,0,"CSCM bar damage",.0005);
    };
    verify(run(cfg,nullptr,got));
    auto half=cfg;
    half.steps=300;
    for (bool cpu_first:{false,true}) {
        Checkpoint<float> cut;
        if (cpu_first) solve_cpu(mesh,half,nullptr,&cut);
        else run(half,nullptr,cut);
        check(cut.epsp[0]>0 && cut.cscm[0].rc>0,"CSCM bar checkpoint plastic history");
        save_checkpoint(path,cut);
        const auto loaded=load_checkpoint(path,mesh,cfg);
        test_detail::exact(cut.cscm,loaded.cscm,"CSCM bar disk history");
        verify(cpu_first ? run(cfg,&loaded,got) : solve_cpu(mesh,cfg,&loaded,&got));
    }
}
} // namespace cscm_tests

inline void cscm(bool live) {
    const m6_cscm::Cube cube;
    const cscm_tests::RestartFile file;
    cscm_tests::hydrostatic(live);
    cscm_tests::uniaxial(live,cube);
    cscm_tests::reversal(live,cube,file.path);
    cscm_tests::bar(live,file.path);
}

} // namespace m21
