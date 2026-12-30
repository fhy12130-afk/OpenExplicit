#include "m3c_contact.hpp"
#include <chrono>
#include <cstdio>
#include <fstream>
#include <numeric>

namespace {
using namespace fhy;

void require(bool ok, const char* why) {
    if (!ok) throw std::runtime_error(why);
}

void near(double actual, double expected, double tol, const char* why) {
    if (!(std::abs(actual-expected) <= tol)) {
        std::cerr << why << " got " << actual << " expected " << expected << '\n';
        throw std::runtime_error(why);
    }
}

void controls() {
    StructuralModel<double> m;
    m.solid = make_bar<double>({1,1,1,0,.1,.1,.1});
    m.solid_bc.assign(8,0);
    m.solid_v.assign(8,{1,.3,-.2});
    m.cfg.steps=200;
    m.cfg.dt=1e-5;
    m.cfg.sample_every=17;
    // Include off-grid knots in the damping integral.
    m.damping_global={{0,100},{.000317,100},{.001145,700},{.002,700}};
    const double cdt = .000317*100+.000828*400+.000855*700;
    auto r = solve_structural_cpu(m);
    near(r.state.solid_v[1].x,std::exp(-cdt),1e-13,"global damping integral");
    near(r.state.solid_v[3].y,.3*std::exp(-cdt),1e-13,"global damping Y");
    require(r.samples.size()==12 && r.samples.back().step==200,"sample clock");

    // Physical gravity, freely translating body. Increase inertia by 4x.
    const Material<double> mat(m.cfg);
    const double base = .1/mat.cp;
    m.dt2ms = -2*base;
    m.solid_v.clear();
    m.damping_global.clear();
    m.load_body_y={{0,-9.81}};
    m.cfg.steps=10;
    m.cfg.dt=0;
    r = solve_structural_cpu(m);
    near(r.state.step.dt,m.cfg.tssfac*2*base,1e-16,"scaled time step");
    near(r.physical_mass,2.4,1e-13,"solid mass");
    near(r.added_mass,7.2,1e-12,"scaled added mass");
    const double weight = -9.81*r.physical_mass;
    double impulse = 0;
    for (std::size_t i=0; i<8; ++i) impulse += r.state.solid_v[i].y*r.solid_mass[i];
    near(impulse/r.state.step.time,weight,1e-10,"mass scaling changed the weight");
    m.solid.load_y.assign(8,-weight/8);
    const auto balanced = solve_structural_cpu(m);
    for (auto v : balanced.state.solid_v)
        near(v.y,0,1e-15,"physical weight and nodal load equilibrium");
    std::cout << "Damping v/v0=" << std::exp(-cdt) << " gravity=" << impulse/r.state.step.time
              << " N added mass=" << r.added_mass << " kg\n";
}

void boundary_rates_and_j2() {
    StructuralModel<double> m;
    m.solid=make_bar<double>({1,1,1,0,.1,.1,.1});
    m.solid_bc.assign(8,0);
    m.solid_bc[0]=FixY;
    m.solid_v.resize(8);
    m.solid_v[0].y=7.;
    m.cfg.steps=1;
    const auto rest=solve_structural_cpu(m);
    for (auto v : rest.state.solid_v)
        near(dot(v,v),0,0,"locked initial rate leaked through viscosity");

    m.solid_v.clear();
    m.cfg.material=MaterialModel::J2Plastic;
    m.cfg.sigy=50e6;
    m.cfg.etan=1e9;
    m.cfg.dt=1e-6;
    m.cfg.steps=5;
    m.solid_bc.assign(8,FixX|FixY|FixZ);
    for (int i=4;i<8;++i)
        m.solid_motion.push_back({i,1,{{0,-.0003},{5e-6,-.0008},{10e-6,.0003}}});
    const auto compressed=solve_structural_cpu(m);
    const auto& h=compressed.state.solid_state[0];
    require(h.epsp>0 && h.back[1]<0 && h.stress[1]<0,"structural J2 plastic state");
    m.cfg.steps=10;
    m.cfg.assembly=AssemblyMode::Atomic;
    const auto reverse=solve_structural_cpu(m,&compressed.state);
    require(reverse.state.solid_state[0].epsp>h.epsp &&
            reverse.state.solid_state[0].stress[1]>0,"structural J2 reversal");
    const auto whole=solve_structural_cpu(m);
    require(reverse.state.solid_state[0].epsp==whole.state.solid_state[0].epsp,
            "J2 Gather to Atomic transition");
#ifdef FHY_HAS_CUDA
    const auto gpu=solve_structural_gpu(m,&compressed.state);
    near(gpu.state.solid_state[0].epsp,whole.state.solid_state[0].epsp,1e-11,"J2 CPU to GPU restart");
#endif
}

void velocity_plate() {
    auto m=m3c_contact::fixture(0,false);
    m.plate.center.y=1.;
    m.plate_uy.clear();
    m.plate_vy={{0,0},{11.2e-6,-2},{21e-6,-2},{39e-6,0}};
    const auto r=solve_structural_cpu(m);
    near(r.state.contact.plate.uy,-(11.2+2*9.8+18)*1e-6,1e-16,"integrated plate velocity");
    near(r.state.contact.plate.vy,0,0,"terminal plate velocity");
}

void selective_scaling() {
    StructuralModel<double> m;
    m.solid = make_bar<double>({2,1,1,0,.1,.08,.08});
    for (auto& x : m.solid.X0) if (x==0) x=-.03; // h=.02 and .08
    m.cfg.steps=5;
    m.cfg.sample_every=1;
    const Material<double> mat(m.cfg);
    m.dt2ms = -.04/mat.cp;
    const auto r = solve_structural_cpu(m);
    near(r.state.solid_scale[0],4,1e-13,"small solid mass ratio");
    near(r.state.solid_scale[1],1,0,"large solid was scaled");
    near(r.added_mass,3*2400*.02*.08*.08,1e-13,"selective added mass");
    near(std::accumulate(r.solid_mass.begin(),r.solid_mass.end(),0.),
         r.physical_mass+r.added_mass,1e-13,"effective mass sum");
    for (const auto& s : r.samples)
        near(s.dt,-m.cfg.tssfac*m.dt2ms,1e-17,"selective time step floor");

    // Pure beam scaling, with body load and no elastic strain.
    StructuralModel<double> b;
    b.beam_x = {{0,0,0},{0,.02,0}};
    b.beams = {{0,1}};
    b.cfg.steps=3;
    b.dt2ms = -3*beam_dt(b.beams[0].mat,.02);
    b.load_body_y={{0,-9},{1,-9}};
    const auto q = solve_structural_cpu(b);
    near(q.added_mass/q.physical_mass,8,1e-12,"beam mass scaling");
    near(q.state.beam_v[0].y/q.state.step.time,-1.,1e-12,"beam physical gravity");
    near(q.state.step.dt,-b.dt2ms*b.cfg.tssfac,1e-16,"beam scaled dt");
}

struct Temp {
    std::string path = "m3c-"+std::to_string(
        std::chrono::steady_clock::now().time_since_epoch().count())+".tmp";
    ~Temp() { std::remove(path.c_str()); }
};

template<class F>
void reject(F f) {
    try { f(); }
    catch (const std::exception&) { return; }
    throw std::runtime_error("Accepted an invalid structural restart or model");
}

template<class T>
StructuralModel<T> coupled() {
    StructuralModel<T> m;
    m.solid = make_bar<T>({2,3,2,0,.04,.06,.04});
    m.cfg.material=MaterialModel::KCConcrete;
    m.cfg.steps=173;
    m.cfg.tssfac=.55;
    m.cfg.sample_every=7;
    m.dt2ms=-3e-6;
    m.damping_global={{0,15},{.00023,90}};
    m.load_body_y={{0,-9.81}};
    m.beam_x={{T(.006),0,0},{T(.006),T(.02),0},{T(.006),T(.04),0},{T(.006),T(.06),0}};
    m.beams={{0,1},{1,2},{2,3}};
    m.beam_bc={FixY,0,0,0};
    m.cbis=true;
    m.contact=true;
    m.plate={{T(-.004),T(.07),0},{T(.03),T(.01),T(.03)},5,T(.02),true};
    m.plate_uy={{0,0},{.0004,-.0002}};
    m.section_y={.015,.035};
    return m;
}

void combined_assembly() {
    auto m = coupled<double>();
    m.cfg.steps=40;
    const auto ref=solve_structural_cpu(m);
    auto compare=[&](const StructuralResult<double>& r) {
        require(r.samples.size()==ref.samples.size(),"coupled sample count");
        for (std::size_t i=0; i<r.samples.size(); ++i) {
            const auto& a=ref.samples[i];
            const auto& b=r.samples[i];
            near(b.plate.theta_z,a.plate.theta_z,1e-10,"coupled RZ parity");
            near(b.plate.normal_force,a.plate.normal_force,1e-3,"coupled contact parity");
            for (std::size_t j=0; j<m.section_y.size(); ++j) {
                near(b.sections[j].concrete_axial_force,a.sections[j].concrete_axial_force,1e-3,
                     "coupled concrete force parity");
                near(b.sections[j].rebar_axial_force,a.sections[j].rebar_axial_force,1e-3,
                     "coupled steel force parity");
            }
        }
        for (std::size_t i=0; i<m.beam_x.size(); ++i) {
            const auto d=r.state.beam_v[i]-ref.state.beam_v[i];
            require(dot(d,d)<1e-12,"coupled beam velocity parity");
        }
    };
#ifdef FHY_HAS_CUDA
    compare(solve_structural_gpu(m));
#endif
    m.cfg.assembly=AssemblyMode::Atomic;
    compare(solve_structural_cpu(m));
#ifdef FHY_HAS_CUDA
    compare(solve_structural_gpu(m));
#endif
}

template<class U>
void exact(const std::vector<U>& a, const std::vector<U>& b, const char* why) {
    require(a.size()==b.size() && (a.empty() ||
            !std::memcmp(a.data(),b.data(),a.size()*sizeof(U))),why);
}

template<class T>
void exact_state(const StructuralState<T>& a, const StructuralState<T>& b) {
    require(a.setup_hash==b.setup_hash && !std::memcmp(&a.step,&b.step,sizeof(Step)),
            "structural restart clock");
    exact(a.solid_u,b.solid_u,"restart u"); exact(a.solid_v,b.solid_v,"restart v");
    exact(a.solid_force,b.solid_force,"restart solid force");
    exact(a.contact_force,b.contact_force,"restart contact force");
    exact(a.beam_u,b.beam_u,"restart beam u"); exact(a.beam_v,b.beam_v,"restart beam v");
    exact(a.beam_omega,b.beam_omega,"restart beam omega");
    exact(a.beam_force,b.beam_force,"restart beam force");
    exact(a.beam_moment,b.beam_moment,"restart moment");
    exact(a.solid_alive,b.solid_alive,"restart solid deletion");
    exact(a.beam_alive,b.beam_alive,"restart beam deletion");
    exact(a.solid_scale,b.solid_scale,"restart solid scaling");
    exact(a.beam_scale,b.beam_scale,"restart beam scaling");
    exact(a.beam_state,b.beam_state,"restart beam history");
    exact(a.solid_state,b.solid_state,"restart solid history");
    exact(a.contact.friction,b.contact.friction,"restart tangential spring");
    exact(a.contact.reverse_host,b.contact.reverse_host,"restart reverse host");
    require(!std::memcmp(&a.contact.plate,&b.contact.plate,sizeof(a.contact.plate)),
            "restart plate");
}

template<class T, class Solve>
void restart(Solve solve) {
    auto m = coupled<T>();
    const auto full = solve(m,nullptr);
    require(full.samples.size()==25 && full.samples[0].step==7 && full.samples.back().step==173,
            "sample schedule across batches");
    require(full.added_mass>0 && full.state.contact.plate.theta_z>0 &&
            full.state.solid_state[0].kc.V_prev>0,"coupled model inactive");
    m.cfg.steps=71;
    const auto part = solve(m,nullptr);
    const auto& friction = part.state.contact.friction;
    require(std::any_of(friction.begin(),friction.end(),[](auto h){return h.x!=0 || h.z!=0;}),
            "restart did not exercise stick history");
    Temp f;
    save_structural_checkpoint(f.path,part.state);
    m.cfg.steps=173;
    const auto s = load_structural_checkpoint(f.path,m);
    exact_state(s,part.state);
    const auto resumed = solve(m,&s);
    exact_state(full.state,resumed.state);
    require(resumed.samples.front().step==77 && resumed.samples.back().sections.size()==2,
            "restarted output cadence");
    auto changed=m;
    changed.plate.Izz *= 2;
    reject([&]{load_structural_checkpoint(f.path,changed);});
    changed=m;
    changed.beams[0].mat.sigy *= 2;
    reject([&]{solve(changed,&s);});
    std::fstream bad(f.path,std::ios::binary|std::ios::in|std::ios::out);
    bad.seekg(64);
    const int byte=bad.get();
    bad.seekp(64);
    bad.put(char(byte^1));
    bad.close();
    reject([&]{load_structural_checkpoint(f.path,m);});
    save_structural_checkpoint(f.path,part.state);
    std::ofstream(f.path,std::ios::app|std::ios::binary).put('x');
    reject([&]{load_structural_checkpoint(f.path,m);});
    std::cout << "Coupled " << 8*sizeof(T) << "-bit Gather binary restart exact\n";
}

void imported_states() {
    Temp f;
    std::ofstream file(f.path);
    file << "*KEYWORD\n*INITIAL_STRESS_SOLID\n1 1 8 1 1\n0 -200000 0 0 0\n"
         << "0 0 0 0 0\n0 0 0 0 1e-3\n*INITIAL_STRESS_BEAM\n101 2 4 0 1 5 12\n";
    for (int i=0; i<4; ++i) file << "0 -1000000 0 0 0\n0 0.001 0 0 0\n0 0\n";
    file << "0 0 1 1 0\n0 0 0 1 1\n0 0\n*END\n";
    file.close();
    StructuralModel<double> m;
    m.solid=make_bar<double>({1,1,1,0,.1,.1,.1});
    m.solid_bc.assign(8,FixX|FixY|FixZ);
    m.cfg.material=MaterialModel::KCConcrete;
    m.beam_x={{0,0,0},{0,.1,0}};
    m.beams={{0,1}};
    m.beam_ids={101};
    m.beam_bc.assign(2,63);
    m.cfg.steps=1;
    m.section_y={.05};
    m.cbis=true;
    m.initial_stress_solid=m.initial_stress_beam=f.path;
    const auto r = solve_structural_cpu(m);
    near(r.state.beam_state[0].fiber[1].epsp,.001,1e-14,"beam dynain in solver");
    near(r.samples.back().sections.front().rebar_axial_force,1e6*m.beams[0].mat.area(),1e-9,
         "beam section after dynain");
    // Zero volumetric strain reprojects pressure onto the K&C EOS.
    near(r.samples.back().sections.front().concrete_axial_force,2000.*2/3,1e-6,
         "concrete section after dynain");
}
} // namespace

int main() {
    try {
        controls();
        selective_scaling();
        boundary_rates_and_j2();
        velocity_plate();
        imported_states();
        test_m3c_contact();
        combined_assembly();
        restart<double>(fhy::solve_structural_cpu<double>);
        restart<float>(fhy::solve_structural_cpu<float>);
#ifdef FHY_HAS_CUDA
        restart<double>(fhy::solve_structural_gpu<double>);
        restart<float>(fhy::solve_structural_gpu<float>);
#endif
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "M3c failure: " << e.what() << '\n';
        return 1;
    }
}
