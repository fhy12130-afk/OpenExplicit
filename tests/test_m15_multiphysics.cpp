#include "cpu/structural_cpu.hpp"
#include "io/k_reader.hpp"
#include "io/d3plot_writer.hpp"
#include "multiphysics/thermal_solver.hpp"
#include "m15_io.hpp"
#include "m15_deck.hpp"
#include "m15_coupling.hpp"
#include "m15_impulse.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include <chrono>
#include <filesystem>
#include <iostream>
#include <numeric>

namespace {
using namespace fhy;
using Model=StructuralModel<double>;
using Snapshot=StructuralState<double>;
constexpr double pi=3.14159265358979323846;

void require(bool ok,const std::string& reason) {
    if (!ok) throw std::runtime_error(reason);
}

void relative(double actual,double exact,double bound,const char* what) {
    require(std::abs(actual/exact-1)<bound,std::string(what)+" got "+std::to_string(actual)+
            ", expected "+std::to_string(exact));
}

Model example(const char* name) {
    return load_k_deck<double>((std::filesystem::path(M15_EXAMPLES)/name).string());
}

void fourier() {
    Model m;
    m.solid=make_bar<double>({1,32,1,0,.1,1,.1});
    auto& c=m.multiphysics;
    c.soln=1;
    { auto& tm=c.thermal_material[1]; tm.rho=2; tm.cp=5; tm.k=10; }
    c.its=.0005;
    m.cfg.tend=.1;
    const auto& y=m.solid.Y0;
    for (int i=0;i<m.solid.node_count();++i) {
        c.initial_temp.push_back({i,{{0,300+100*std::sin(pi*y[i])}}});
        if (y[i]==0 || y[i]==1) c.temp_bc.push_back({i,{{0,300}}});
    }
    for (const double theta:{1.,.5}) {
        c.tip=theta;
        c.solver=theta==1?1:2;
        const auto s=solve_structural_cpu(m).state;
        require(s.step.time==m.cfg.tend && s.solid_u[10].y==0 && s.node_pore_pressure.empty(),
                "Thermal-only clock/fields");
        const double amplitude=100*std::exp(-pi*pi*s.step.time);
        double worst=0;
        for (std::size_t i=0;i<y.size();++i) {
            const double exact=amplitude*std::sin(pi*y[i]);
            worst=std::max(worst,std::abs(s.node_temp[i]-300-exact)/amplitude);
        }
        std::cout<<"Fourier theta="<<theta<<" max relative error "<<worst<<'\n';
        require(worst<.005,"Transient conduction amplitude");
#ifdef FHY_HAS_CUDA
        if (c.solver==2 && structural_gpu_available()) {
            const auto g=solve_structural_gpu(m);
            require(g.device_bytes>0,"Thermal CUDA PCG allocation");
            for (std::size_t i=0;i<y.size();++i)
                relative(g.state.node_temp[i],s.node_temp[i],1.e-8,"CUDA thermal parity");
        }
#endif
    }

    // Unit step at x=0, Bi=2 at x=1. Eigenfunctions of the homogeneous
    // problem satisfy lambda cos(lambda)+Bi sin(lambda)=0.
    for (auto& v:c.initial_temp) v.value={{0,300}};
    c.temp_bc.clear();
    for (int i=0;i<4;++i) c.temp_bc.push_back({i,{{0,400}}});
    const int last=m.solid.node_count()-4;
    c.surfaces.push_back({{last,last+1,last+3,last+2},4,false,{{0,20}},{{0,300}}});
    c.tip=1;
    c.solver=1;
    m.cfg.tend=.25;
    const auto step=solve_structural_cpu(m).state;
    std::vector<double> roots;
    for (int j=0;j<12;++j) {
        double a=pi*(j+.5),b=pi*(j+1.);
        for (int k=0;k<60;++k) {
            const double l=.5*(a+b);
            if (l+2*std::tan(l)<0) a=l;
            else b=l;
        }
        roots.push_back(.5*(a+b));
    }
    for (std::size_t i=0;i<y.size();++i) {
        double exact=1-2*y[i]/3;
        for (double l:roots)
            exact-=std::sin(l*y[i])*std::exp(-l*l*m.cfg.tend)/(.5*l-.25*std::sin(2*l));
        relative(step.node_temp[i]-300,100*exact,.005,"Dirichlet/Robin step");
    }
}

void thermal_balance() {
    Model m;
    m.solid=make_bar<double>({1,1,1,0,1,1,1});
    auto& c=m.multiphysics;
    c.soln=1; c.its=1;
    m.cfg.tend=1;
    { auto& tm=c.thermal_material[1]; tm.rho=10; tm.cp=10; tm.k=0; }
    c.thermal_material[1].generation={{0,100}};
    for (int i=0;i<8;++i) {
        c.initial_temp.push_back({i,{{0,300}}});
        c.heat.push_back({i,{{0,12.5}}});
    }
    // All four surface nodes have the same temperature by symmetry.
    c.surfaces.push_back({{4,5,7,6},4,true,{{0,.8}},{{0,500}}});
    const auto s=solve_structural_cpu(m).state;
    const double t=s.node_temp[4];
    relative(50*(t-302),.8*5.670374419e-8*(std::pow(500.,4)-std::pow(t,4)),1.e-9,
             "Stefan-Boltzmann energy balance");
    relative(s.node_temp[0],302,1.e-12,"Volumetric and nodal power");
}

struct Pushdown final : StructuralOutput<double> {
    const Model& model;
    double force=0;
    explicit Pushdown(const Model& m):model(m) {
        schedule.enabled=OutputSchedule::plot;
        schedule.interval[8]=60;
    }
    void append(const Snapshot& s,const std::vector<SectionForce>&,unsigned) override {
        if (s.step.time!=1860) return;
        for (int i=0;i<model.solid.node_count();++i)
            if (model.solid.Z0[i]==2) force-=s.solid_force[i].z;
    }
};

void fire() {
    auto m=example("m15_fire_column.k");
    m.implicit.post_modal=2;
    Pushdown hot(m);
    const auto exposed=solve_structural_cpu_stream<double>(m,nullptr,&hot);
    const auto& s=exposed.state;
    const auto range=std::minmax_element(s.node_temp.begin(),s.node_temp.end());
    require(*range.first>800 && *range.second<1115 && *range.second>*range.first+1,
            "Nonuniform fire temperature");
    namespace fs=std::filesystem;
    const auto dir=fs::temp_directory_path()/("oe_m15_fire_"+
        std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    const auto path=(dir/"d3plot").string();
    D3plotWriter<double> writer(path,m,true);
    writer.write(s);
    writer.close();
    const D3plotReader reader(path);
    const auto frame=reader.read(0);
    require(reader.control[19]==1 && frame.temperature.size()==s.node_temp.size(),"IT=1 fire d3plot");
    for (std::size_t i=0;i<reader.node_ids.size();++i) {
        const auto id=std::find(m.solid_node_ids.begin(),m.solid_node_ids.end(),reader.node_ids[i]);
        require(id!=m.solid_node_ids.end(),"Missing d3plot solid NID");
        const auto j=std::size_t(id-m.solid_node_ids.begin());
        require(frame.temperature[i]==s.node_temp[j] &&
                frame.coordinates[i][2]==m.solid.Z0[j]+s.solid_u[j].z,"Fire field or physical coordinates");
    }
    fs::remove_all(dir);
    m.multiphysics.surfaces.clear();
    Pushdown ambient(m);
    const auto cold=solve_structural_cpu_stream<double>(m,nullptr,&ambient);
    std::cout<<"Pushdown reaction N, hot/ambient "<<hot.force<<" / "<<ambient.force
             <<", residual Hz "<<exposed.modes.at(0).frequency<<" / "<<cold.modes.at(0).frequency<<'\n';
    require(ambient.force>3.5e6 && hot.force>0 && hot.force<.6*ambient.force,"Fire capacity loss");
    require(exposed.modes.at(0).frequency>0 && exposed.modes.at(0).frequency<.8*cold.modes.at(0).frequency,
            "Thermal residual modal reduction");
}

struct Consolidation final : StructuralOutput<double> {
    const Model& model;
    double last=0;
    int comparisons=0;
    explicit Consolidation(const Model& m):model(m) {
        schedule.enabled=OutputSchedule::plot;
        schedule.every[8]=1;
    }
    void append(const Snapshot& s,const std::vector<SectionForce>&,unsigned) override {
        if (s.step.step==0) return;
        const auto& p=s.node_pore_pressure;
        const auto& z=model.solid.Z0;
        const double settlement=-s.solid_u.back().z;
        require(settlement+1.e-11>=last && settlement<=.0200001,"Nonmonotone or excessive settlement");
        last=settlement;
        if (s.step.step==1) {
            relative(p.front(),1.e5,.01,"Undrained base pressure from surcharge");
            require(s.solid_state.front().stress[2]>-1000,"Initial load must be carried by water");
        }
        const double tv=s.step.time/400;
        if (tv!=.05 && tv!=.2 && tv!=.5 && tv!=1) return;
        ++comparisons;
        // Depth is measured from the drained face. The impermeable base
        // z=0 has depth H and hence sin(M), not sin(0).
        double base=0,u=1;
        for (int j=0;j<50;++j) {
            const double a=pi*(j+.5),b=2*std::exp(-a*a*tv)/a;
            base+=b*std::sin(a);
            u-=b/a;
        }
        double mean=0;
        for (std::size_t i=0;i<p.size();++i) {
            mean+=(z[i]==0 || z[i]==2 ? .5 : 1.)*p[i]/(4*model.solid.element_count());
            if (z[i]==2) require(std::abs(p[i])<1.e-7,"Drained surface");
        }
        std::cout<<"Terzaghi Tv="<<tv<<" base Pa "<<p.front()<<" vs "<<1.e5*base
                 <<" U "<<1-mean/1.e5<<" vs "<<u<<" settlement m "<<settlement<<'\n';
        relative(p.front(),1.e5*base,.015,"Terzaghi base pressure");
        relative(1-mean/1.e5,u,.015,"Average degree of consolidation");
        relative(settlement/.02,u,.015,"Settlement from coupled displacements");
    }
};

void coupled_patch() {
    Model m;
    m.solid=make_bar<double>({1,1,1,0,1,1,1});
    m.cfg.young=1.e9; m.cfg.poisson=.25; m.cfg.tend=1;
    m.implicit.enabled=true; m.implicit.imflag=1; m.implicit.iform=1; m.implicit.dt0=1;
    m.implicit.solver="pcg";
    auto& c=m.multiphysics;
    c.soln=2; c.its=.25; c.ts=1; c.dtemp=.75;
    auto& mat=c.thermal_material[1];
    mat.rho=2000; mat.cp=500; mat.k=10;
    mat.alpha[0]={{0,1.e-5}};
    mat.generation={{0,1.e7}};
    c.pore=true;
    auto& water=c.permeability[1];
    water.biot=.8; water.porosity=.25; water.ks=36.e9;
    const double compression=1.e-4;
    for (int i=0;i<8;++i) {
        m.solid_bc.push_back(FixX|FixY|FixZ);
        if (m.solid.Z0[i]>0) m.solid_motion.push_back({i,2,{{0,0},{1,-compression}}});
    }
    const double storage=.25/2.2e9+(.8-.25)/36.e9;
    const auto s=solve_structural_cpu(m).state;
    const double pressure=.8*compression/storage;
    const double skeleton=1.2e9*compression+2.e9*1.e-5*10;
    double reaction=0;
    for (int i=0;i<8;++i) {
        relative(s.node_temp[i]-293.15,10,1.e-10,"Adaptive heating");
        relative(s.node_pore_pressure[i],pressure,1.e-10,"Sealed Biot storage");
        if (m.solid.Z0[i]>0) reaction-=s.solid_force[i].z;
    }
    relative(-s.solid_state.front().stress[2],skeleton,1.e-10,"Thermal effective stress");
    relative(reaction,skeleton+.8*pressure,1.e-10,"Combined thermal and Biot total traction");
    c.pore_bc.push_back({0,{{0,0},{1,123456.789}}});
    require(solve_structural_cpu(m).state.node_pore_pressure.front()==123456.789,
            "PCG failed to preserve nonzero pressure boundary");
}

void terzaghi() {
    auto m=example("m15_terzaghi_consolidation.k");
    auto& c=m.multiphysics;
    auto& p=c.permeability.at(1);
    // Set the hydraulic conductivity so that c_v is exactly 0.01 m²/s
    // also with the finite water compressibility in the deck.
    const double k=.01*(p.porosity/c.k_w+1.e-7)*c.rho_w*c.grav;
    for (double& v:p.perm) v=k;
    m.cfg.tend=2000;
    Consolidation trace(m);
    const auto run=solve_structural_cpu_stream<double>(m,nullptr,&trace);
    require(trace.comparisons==4,"Missing Terzaghi output times");
    relative(trace.last,1.e5*2/1.e7,.0001,"Final drained settlement");

    // Replacing hydraulic conductivity by intrinsic permeability gives
    // the same solution, also on the iterative Schur path.
    m.cfg.tend=2;
    const auto direct=solve_structural_cpu(m);
    m.implicit.solver="pcg";
    c.wtype=1;
    for (double& v:p.perm) v*=p.visc/(c.rho_w*c.grav);
    const auto iterative=solve_structural_cpu(m);
    relative(iterative.state.node_pore_pressure[0],direct.state.node_pore_pressure[0],1.e-7,"Biot PCG");
    relative(iterative.state.solid_u.back().z,direct.state.solid_u.back().z,1.e-7,"Schur displacement");
#ifdef FHY_HAS_CUDA
    if (structural_gpu_available()) {
        const auto gpu=solve_structural_gpu(m);
        relative(gpu.state.node_pore_pressure[0],direct.state.node_pore_pressure[0],1.e-7,"CUDA Biot PCG");
        relative(gpu.state.solid_u.back().z,direct.state.solid_u.back().z,1.e-7,"CUDA Schur displacement");
    }
#endif
    require(run.state.node_temp.empty() && run.state.plastic_heat.empty(),"Unexpected thermal history");
}

} // namespace

int main() {
    try {
        test_m15_deck();
        fourier();
        thermal_balance();
        test_m15_coupling();
        fire();
        coupled_patch();
        terzaghi();
        test_m15_impulse();
        m15_io();
        std::cout<<"M15 multiphysics passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr<<"M15 failure: "<<e.what()<<'\n';
        return 1;
    }
}
