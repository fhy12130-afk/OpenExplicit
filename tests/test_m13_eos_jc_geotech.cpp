#include "common/dynain_io.hpp"
#include "common/structural_setup.hpp"
#include "cpu/structural_cpu.hpp"
#include "io/d3plot_writer.hpp"
#include "io/vtu_writer.hpp"
#include "m9_vtu.hpp"
#include "m13_deck_cases.hpp"
#include "m13_engineering_cases.hpp"
#include "m13_geotech_cases.hpp"
#include "m13_mixed_solids.hpp"
#include "m13_sections.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using namespace fhy;
namespace fs=std::filesystem;

void check(bool ok,const char* message) {
    if (!ok) throw std::runtime_error(message);
}
void near(double value,double expected,double rel,const char* name) {
    if (!(std::abs(value-expected)<=rel*std::max(1.,std::abs(expected))))
        throw std::runtime_error(std::string(name)+" expected "+std::to_string(expected)+
                                 " got "+std::to_string(value));
}

void equations() {
    EosConfig g;
    g.model=EosModel::Gruneisen;
    g.sound=3940; g.s1=1.489; g.gamma=2.02; g.a=.47;
    g.validate();
    const double rho=8960, k=rho*3940.*3940.;
    for (double u:{.05,.15,-.02}) {
        const double v=1./(1.+u);
        const double cold=u<0 ? k*u : k*u*(1.-.01*u-.235*u*u)/std::pow(1.-.489*u,2);
        near(g.pressure(rho,v,0),cold,1.e-12,"Gruneisen cold pressure");
        near(g.pressure(rho,v,3.e8),cold+(2.02+.47*u)*3.e8,1.e-12,"Gruneisen energy");
    }
    g.s2=.18; g.s3=.025;
    const double v=.83, delta=1.e-6;
    const double derivative=(g.pressure(rho,v*std::exp(-delta),2.e8)-
                             g.pressure(rho,v*std::exp(delta),2.e8))/(2*delta);
    near(g.branch(rho,v).bulk(2.e8),derivative,1.e-8,"Gruneisen CFL derivative");
    check(std::isfinite(g.pressure(rho,.25,0)),"Gruneisen singularity guard");

    EosConfig l;
    l.model=EosModel::LinearPolynomial;
    for (int i=0;i<7;++i) l.c[i]=i+1.;
    l.validate();
    for (double u:{-.2,.25}) {
        const double x=1./(1+u),sq=u>0 ? u*u : 0.;
        const double cold=1+2*u+3*sq+4*u*u*u, a=5+6*u+7*sq;
        near(l.pressure(1,x,4),cold+a*4,1.e-12,"Polynomial branches");
        double h[]={2,0,1},p=0,bulk=0;
        check(l.update(1,x,11,.1,h,p,bulk),"Polynomial update");
        const double e=(2.1-5.5*(x-1))/(1+.5*a*(x-1));
        near(h[0],e,1.e-12,"Semi-implicit EOS energy");
        near(p,cold+a*e,1.e-12,"Semi-implicit EOS pressure");
    }
    EosConfig t;
    t.model=EosModel::TabulatedCompaction;
    t.count=3;
    for (int i=0;i<3;++i) {
        t.ev[i]=-.1*i; t.p[i]=10.*i*i; t.k[i]=300+100.*i; t.t[i]=i;
    }
    t.gamma=.5; t.validate();
    near(t.pressure(1,std::exp(-.15),4.),28.,1.e-12,"Interpolated thermal coefficient");
    t.gamma=0;
    double h[]={0,0,1},p=0,bulk=0;
    auto step=[&](double compression,double expected) {
        check(t.update(1,std::exp(-compression),p,0,h,p,bulk),"Compaction EOS update");
        near(p,expected,1.e-12,"Compaction loop");
    };
    step(.15,25); step(.14,20.5); step(.13,16); step(.04,0);
    step(.14,20.5); step(.15,25); step(.18,34);
    near(h[1],-.18,1.e-12,"Maximum compaction");
}

void flow_and_failure() {
    JohnsonCookConfig j;
    j.a=90.e6; j.b=292.e6; j.n=.31; j.c=.025; j.m=1.09; j.tm=1356; j.cp=383;
    near(j.flow(.02,.001,293),j.flow(.02,1,293),0,"Low-rate clamp");
    near(j.flow(.1,1.e5,1356),0,0,"Melt softening");
    for (double dt:{1.e-7,1.e-3,1.}) {
        const double trial=9.e8,g3=3*47.7e9;
        const auto result=jc_detail::project(j,.02,650,dt,trial*trial,0.,g3,g3);
        const double y=(90.e6+292.e6*std::pow(.02+result.dp,.31))*
            (1.+.025*std::log(std::max(1.,result.dp/dt)))*(1.-std::pow(357./1063,1.09));
        near(trial-g3*result.dp,y,1.e-12,"J-C hot radial return");
    }
    StructuralModel<double> m;
    m.solid=make_bar<double>({1,1,1});
    m.cfg.material=MaterialModel::JohnsonCook;
    m.cfg.extended().jc=j;
    m.cfg.steps=1; m.cfg.dt=1.e-7;
    m.cfg.extended().jc.pc=-1.e6; m.cfg.extended().jc.spall=1;
    for (int i=0;i<8;++i)
        if (m.solid.Y0[i]>0) m.solid_motion.push_back({i,1,{{0.,0.},{m.cfg.dt,.001}}});
    const auto broken=solve_structural_cpu(m);
    check(!broken.state.solid_alive[0] && broken.state.ext_value(0,0,1)>=1,"Spall erosion");
    m.cfg.extended().jc.spall=0;
    const auto intact=solve_structural_cpu(m);
    check(intact.state.solid_alive[0],"Disabled spall");
    m.cfg.erosion.sigp1=1.e6;
    check(!solve_structural_cpu(m).state.solid_alive[0],"Independent erosion layer");
}

struct Scratch {
    fs::path dir=fs::temp_directory_path()/("oe_m13_"+
        std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    Scratch() { check(fs::create_directory(dir),"M13 scratch directory"); }
    ~Scratch() { std::error_code ec; fs::remove_all(dir,ec); }
    std::string file(const char* name) const { return (dir/name).string(); }
};

// One deck per material so a mistaken offset cannot be hidden by another
// material's storage. Exercise full integration and the R12 IP permutation.
template<class T>
void restart(const Scratch& tmp,bool cap) {
    const auto deck=[&](bool imported) {
        std::ofstream out(tmp.file("coupon.k"));
        out.exceptions(std::ios::badbit|std::ios::failbit);
        out<<"*KEYWORD\n";
        if (imported) out<<"*INCLUDE\nstate.dynain\n";
        else out<<R"(*NODE
1,0,0,0
2,1,0,0
3,1,1,0
4,0,1,0
5,0,0,1
6,1,0,1
7,1,1,1
8,0,1,1
)";
        out<<R"(*ELEMENT_SOLID
101,1,1,2,3,4,5,6,7,8
*SECTION_SOLID
1,2
*PART
)";
        if (cap) out<<R"(1,1,1
*MAT_025
1,1800,1e8,4e7,1e5,.1,1e4,1e-6
2,1e-6,.08,5e5,0,0
)";
        else out<<R"(1,1,1,4
*MAT_JOHNSON_COOK
1,8960,4.77e10,0,0
9e7,2.92e8,.31,.025,1.09,1356,293,1
383,0,0,0,.1,.3,-2,.002
.61
*EOS_GRUNEISEN
4,3940,1.489,0,0,2.02,.47,0
1
)";
        out<<"*CONTROL_TERMINATION\n1.e-5\n*END\n";
        out.close();
        return load_k_deck<T>(tmp.file("coupon.k"));
    };
    auto m=deck(false);
    m.cfg.dt=1.e-7;
    m.cfg.steps=8;
    m.solid_bc.assign(8,7);
    for (int i=0;i<8;++i) if (m.solid.Z0[i]>0)
        m.solid_motion.push_back({i,2,{{0.,0.},{8.e-7,-.02-.01*m.solid.X0[i]}}});
    const auto continuous=solve_structural_cpu(m);
    const auto& end=continuous.state;
    const int width=cap ? 3 : 8;
    check(end.ext_history.size()==std::size_t(8*width),"SoA extent");
    check(end.ext_value(0,0,cap ? 2 : 0)>0,"Plastic history exercised");
    if (cap) check(end.ext_value(0,0,0)>m.cfg.extended().geo.initial_kappa(),"Cap hardening");
    else check(end.ext_value(0,0,2)>293 && end.ext_value(0,0,1)>0,"J-C temperature and damage");
    m.cfg.steps=4;
    const auto half=solve_structural_cpu(m);
    save_structural_checkpoint(tmp.file("restart.bin"),half.state);
    m.cfg.steps=8; m.cfg.threads=3;
    const auto loaded=load_structural_checkpoint(tmp.file("restart.bin"),m);
    check(loaded.ext_history==half.state.ext_history,"v6.1 history payload");
    const auto resumed=solve_structural_cpu(m,&loaded);
    const auto bytes=[&](const StructuralState<T>& s,const char* name) {
        save_structural_checkpoint(tmp.file(name),s);
        std::ifstream in(tmp.file(name),std::ios::binary);
        return std::string(std::istreambuf_iterator<char>(in),std::istreambuf_iterator<char>());
    };
    check(bytes(end,"whole.bin")==bytes(resumed.state,"resumed.bin"),"Checkpoint continuation differs");
    write_structural_dynain(tmp.file("state.dynain"),m,end);
    const auto cold=deck(true);
    const structural_detail::Workspace<T> restored(cold,nullptr,1);
    const auto& r=restored.result.state;
    const double tol=sizeof(T)==4 ? 2.e-6 : 2.e-8;
    for (int ip=0;ip<8;++ip) {
        for (int k=0;k<width;++k)
            near(r.ext_value(0,ip,k),end.ext_value(0,ip,k),tol,"dynain material history");
        for (int k=0;k<6;++k)
            near(r.solid_ip_state[ip].stress[k],end.solid_ip_state[ip].stress[k],tol,"dynain stress");
    }
    write_vtu(tmp.file("state.vtu"),m,end);
    const auto vtu=m9_vtu::parse(tmp.file("state.vtu"));
    const double scalar=cap ? end.solid_state[0].epsp : jc_peak(end,0,8);
    near(vtu.at("damage_or_epsp").at(0),scalar,tol,"VTU material scalar");
    near(vtu.at("Points").at(3*6+2),m.solid.Z0[6]+end.solid_u[6].z,tol,"VTU 1x geometry");
    D3plotWriter<T> writer(tmp.file("d3plot"),m,true);
    writer.write(end); writer.close();
    const auto plot=D3plotReader(tmp.file("d3plot")).read(0);
    near(plot.solids.at(6),scalar,tol,"d3plot material scalar");
    near(plot.coordinates.at(6)[2],m.solid.Z0[6]+end.solid_u[6].z,tol,"1x geometry");
}

void legacy_and_modal() {
    StructuralModel<double> m;
    m.solid=make_bar<double>({1,2,1});
    m.cfg.steps=1;
    m.cfg.cscm.generate(30.e6,.019,4);
    for (auto kind:{MaterialModel::Elastic,MaterialModel::J2Plastic,MaterialModel::KCConcrete,MaterialModel::CSCM}) {
        m.cfg.material=kind;
        const auto r=solve_structural_cpu(m);
        check(r.state.ext_history.capacity()==0 && r.state.ext_history_offset.capacity()==0,
              "Legacy material allocated extended history");
    }
    m.solid.forms.assign(2,SolidForm::Hex8_8Pt);
    m.solid_bc.assign(m.solid.node_count(),0);
    for (int i=0;i<m.solid.node_count();++i) if (!m.solid.Y0[i]) m.solid_bc[i]=7;
    m.implicit.enabled=true; m.implicit.imflag=1; m.implicit.neig=2;
    m.cfg.steps=0;
    m.cfg.extended().jc.a=1.e8;
    auto& g=m.cfg.extended().geo;
    g.kun=1.e8; g.a0=1.e8; g.count=2; g.eps[1]=-.1; g.p[1]=1.e6;
    g.alpha=1.e5; g.cval=1.e4; g.phi=.4; g.r=2; g.x0=1.e6;
    for (auto kind:{MaterialModel::JohnsonCook,MaterialModel::SoilFoam,MaterialModel::MohrCoulomb,
                    MaterialModel::DruckerPrager,MaterialModel::GeologicCap}) {
        m.cfg.material=kind;
        m.cfg.extended().eos.model=kind==MaterialModel::JohnsonCook ? EosModel::LinearPolynomial : EosModel::None;
        m.cfg.extended().eos.c[1]=1.e10;
        const auto r=solve_structural_cpu(m);
        check(r.modes.size()==2 && r.modes.front().frequency>0,"M13 modal tangent");
    }
}
} // namespace

int main() {
    try {
        equations();
        flow_and_failure();
        test_m13_geotech();
        test_m13_mixed_solids();
        test_m13_deck();
        test_m13_sections();
        legacy_and_modal();
        const Scratch tmp;
        for (bool cap:{false,true}) {
            restart<double>(tmp,cap);
            restart<float>(tmp,cap);
        }
        test_m13_engineering();
        std::cout<<"M13 material, EOS, erosion, restart and engineering verification passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr<<error.what()<<'\n';
        return 1;
    }
}
