#include "common/rc_column.hpp"
#include "cpu/explicit_hex8_cpu.hpp"
#include "cpu/structural_cpu.hpp"
#include "cpu/thread_pool.hpp"
#include "io/k_reader.hpp"
#include "io/vtk_writer.hpp"
#include "structural_exact.hpp"
#include <chrono>
#include <cstdio>
#include <iostream>
#include <iterator>

namespace {
using namespace fhy;
using test_detail::require;

void near(double x, double y, double tolerance, const char* why) {
    if (!(std::abs(x-y)<=tolerance)) {
        std::cerr << why << " got " << std::setprecision(17) << x << " expected " << y << '\n';
        throw std::runtime_error(why);
    }
}

struct Temp {
    std::string path = "m4-"+std::to_string(
        std::chrono::steady_clock::now().time_since_epoch().count())+".tmp";
    ~Temp() { std::remove(path.c_str()); }
};

template<class Fn>
void reject(Fn fn) {
    try { fn(); }
    catch (const std::exception&) { return; }
    throw std::runtime_error("Invalid input accepted");
}

void pool_contract() {
    SolverConfig invalid;
    invalid.threads=-1;
    reject([&]{ invalid.validate(); });
    reject([]{ ThreadPool pool(-1); });
    ThreadPool pool(4);
    int owners[19]{};
    for (int n=0; n<=19; ++n) {
        pool.parallel_for(n,[&](int i,int t){ owners[i]=t; });
        int last=-1;
        for (int i=0; i<n; ++i) {
            require(owners[i]==last || owners[i]==last+1,"Discontiguous worker chunks");
            last=owners[i];
        }
        require(last+1==std::min(n,4),"Wrong number of active workers");
    }
    int done[4]{};
    bool caught=false;
    try {
        pool.parallel_for(4,[&](int, int tid) {
            if (tid==2) throw std::logic_error("worker");
            done[tid]=1;
        });
    } catch (const std::logic_error& e) { caught=std::string(e.what())=="worker"; }
    require(caught && done[0] && done[1] && done[3],"Exception must join every worker");
    pool.parallel_for(4,[&](int, int tid){ ++done[tid]; });
    require(done[2]==1 && done[3]==2,"Pool reuse after exception");
}

template<class T>
void exact_checkpoint(const Checkpoint<T>& a, const Checkpoint<T>& b) {
    require(a.material==b.material && a.assembly==b.assembly && a.topology_hash==b.topology_hash &&
            a.setup_hash==b.setup_hash,"Checkpoint header changed with threads");
    // Compare all serialized payload spans, including clock, forces and histories.
    std::vector<std::pair<const void*,std::size_t>> spans;
    checkpoint_detail::payload(a,[&](const void* p, std::size_t n){ spans.emplace_back(p,n); });
    std::size_t i=0;
    checkpoint_detail::payload(b,[&](const void* p, std::size_t n){
        const auto& span=spans.at(i++);
        require(span.second==n && !std::memcmp(span.first,p,n),"Gather checkpoint differs");
    });
    require(i==spans.size(),"Missing checkpoint fields");
}

template<class T>
void bar_threads(MaterialModel material) {
    const auto mesh=make_bar<T>({});
    SolverConfig c;
    c.material=material;
    c.steps=120;
    c.sample_every=17;
    c.ramp=.002;
    c.cfl_every=3;
    Checkpoint<T> ref, other;
    const auto first=solve_cpu(mesh,c,nullptr,&ref);
    const int counts[]={2,4,8};
    for (int threads : counts) {
        c.threads=threads;
        const auto r=solve_cpu(mesh,c,nullptr,&other);
        exact_checkpoint(ref,other);
        test_detail::exact(first.samples,r.samples,"Gather samples differ");
    }
    c.threads=4;
    c.assembly=AssemblyMode::Atomic;
    const auto atomic=solve_cpu(mesh,c,nullptr,&other);
    const double rel=sizeof(T)==4 ? 5.e-4 : 1.e-10;
    const double peak_force=std::abs(first.samples.back().top_force);
    require(first.samples.back().top_force>0,"Bar did not load");
    for (std::size_t i=0; i<first.samples.size(); ++i) {
        const auto& a=first.samples[i];
        const auto& b=atomic.samples.at(i);
        near(a.top_force,b.top_force,rel*std::max(std::abs(a.top_force),peak_force),"Atomic force");
        near(a.ie,b.ie,rel*a.ie,"Atomic internal energy");
        near(a.ke,b.ke,rel*a.ke,"Atomic kinetic energy");
    }
    if (material==MaterialModel::KCConcrete) {
        c.threads=1; c.assembly=AssemblyMode::Gather; c.steps=53;
        solve_cpu(mesh,c,nullptr,&other);
        Temp file;
        save_checkpoint(file.path,other);
        c.steps=120; c.threads=4;
        const auto initial=load_checkpoint(file.path,mesh,c);
        solve_cpu(mesh,c,&initial,&other);
        exact_checkpoint(ref,other);
    }
    std::cout << (material==MaterialModel::KCConcrete?"KC":"J2") << " FP" << 8*sizeof(T)
              << " Mesh-S 1/2/4/8 threads exact, Atomic within " << rel << '\n';
}

void structural_threads() {
    auto m=make_rc_column<double>(RCDamagePreset::Crater);
    m.cfg.steps=80;
    const auto ref=solve_structural_cpu(m);
    m.cfg.threads=4;
    test_detail::exact_state(ref.state,solve_structural_cpu(m).state);
    // Now also exercise concurrent contact, projection and binning, with
    // more than 512 items and a stroke that engages from the first step.
    RCColumnSpec spec;
    spec.grid.nx=spec.grid.nz=8;
    spec.clearance=0;
    m=make_rc_column<double>(RCDamagePreset::Crater,spec);
    m.ncoup=8;
    m.cfg.steps=80;
    m.cfg.sample_every=1;
    const auto full=solve_structural_cpu(m);
    require(full.peak_normal_force>0,"Contact did not engage");
    m.cfg.steps=31;
    const auto part=solve_structural_cpu(m);
    m.cfg.threads=4;
    m.cfg.steps=80;
    m.cfg.sample_every=0;
    const auto resumed=solve_structural_cpu(m,&part.state);
    test_detail::exact_state(full.state,resumed.state);
    const auto multi=solve_structural_cpu(m);
    test_detail::exact_state(full.state,multi.state);
    double peak=0;
    for (const auto& s : full.samples) peak=std::max(peak,s.plate.normal_force);
    near(multi.peak_normal_force,peak,0,"Peak lost between samples");
    m.cfg.assembly=AssemblyMode::Atomic;
    const auto atomic=solve_structural_cpu(m);
    near(atomic.peak_normal_force,peak,1.e-7*peak,"Atomic contact");
    near(atomic.state.contact.plate.theta_z,full.state.contact.plate.theta_z,1.e-10,"Atomic tilt");
}

void mixed_deck() {
    Temp f;
    std::ofstream out(f.path,std::ios::binary);
    out << "*KEYWORD\r\n*TITLE\r\nTouching cards\r\n"
        << "*PART_TITLE\ncolumn\n1,1,1,0,1\n*PART\nbeam\n3,3,2\n"
        << "*SECTION_SOLID_TITLE\nsolid\n1,1\n*SECTION_BEAM_TITLE\nhoop\n3,1,1,2,1\n.008,.008\n"
        << "*MAT_CONCRETE_DAMAGE_REL3_TITLE\nConcrete\n1,2400,0.2\n0,-4.043D7\n"
        << "         0         0         0   39.37011.45000E-4\n"
        << "*HOURGLASS_TITLE\nsolid\n1,1,.04,1,1.4,.05\n"
        << "*MAT_PLASTIC_KINEMATIC_TITLE\nSteel\n"
        << "         2    7800.01.80000E11       0.33.940000E81.500000E9       0.5\n0,0,0\n"
        << "*node\n";
    for (int i=0; i<16; ++i) out << i+1 << ' ' << i%2 << ' ' << i/4 << ' ' << i/2%2 << '\n';
    out << "700001,0,0,0\n10598915,0,1,0\n800001,0,0,2\n"
        << "*ELEMENT_SOLID\n  700001       1\n"
        << "       1       2       6       5       3       4       8       7\n"
        << "    920012         1         5         6        10         9         7         8        12        11\n"
        << "200,1,9,10,14,13,11,12,16,15\n"
        << "*ELEMENT_BEAM\n"
        << "15000001       3  70000110598915  800001       0       0       0       0       2\n"
        << "*DAMPING_GLOBAL\n         2     600.0\n*LOAD_BODY_Y\n3,9.81 $ base acceleration\n"
        << "*DEFINE_CURVE_TITLE\nDamping\n         2         0         1     600.0\n0 1\n1 1\n"
        << "*DEFINE_CURVE\n3,0,0,0\n0,1\n1,1\n"
        << "*DEFINE_CURVE\n4,0,2,4,.1,.25\n-.1,-.25\n.4,.25\n"
        << "*SET_NODE_LIST_TITLE\nSupports\n        10                                              MECH\n"
        << "         1    700001         0\n*BOUNDARY_SPC_SET\n10,0,1,1,1,1,1,1\n"
        << "*BOUNDARY_SPC_NODE\n2,0,0,1,0,0,0,0\n"
        << "*BOUNDARY_PRESCRIBED_MOTION_SET\n10,1,0,4,2\n"
        << "*BOUNDARY_PRESCRIBED_MOTION_NODE\n10598915,7,2,4,1\n"
        << "*CONTROL_TIMESTEP\n1e-6,.7,0,0,-2e-6\n*CONTROL_TERMINATION\n.145,1.0e8\n"
        << "*DATABASE_CROSS_SECTION_PLANE_ID\n       101Sec_Conc_y0155\n1,0,.155,0,0,1,0\n"
        << "*DATABASE_CROSS_SECTION_PLANE\n2,0,.1550002,0,0,1,0\n"
        << "*INITIAL_STRESS_SOLID\n"
        << "    700001         1         8         1         1         0         0         0\n"
        << "-5.744534375E+04 1.932719375E+05-2.220684766E+04 0.000000000E+00 0.000000000E+00\n"
        << "0,1,23,0,1\n0,0,3.5D-4,0,1\n"
        << "$ OpenExplicit eroded 920012\r\n920012 1 8 1 1\r\n1 2 3 4 5\n0 0 0 0 0\n0 0 0 0 .9\n"
        << "999999 1 8 1 1\n0 0 0 0 0\n0 0 0 0 0\n0 0 0 0 1\n"
        << "*INITIAL_STRESS_BEAM\n  15000001         2         4         0         1         5        12\n";
    // Chord +Y, transverse axes +Z,+X. Exercise all shear components.
    for (int i=0; i<60; ++i) {
        const double values[]={1,-1.e6,3,4,5,6,.001,7,8,9,10,11};
        const double axes[]={0,0,1,1,0,0};
        dynain_detail::write_value(out,i<48 ? values[i%12] : axes[i%6]);
        if (i%5==4) out << '\n';
    }
    out << "*END\n";
    out.close();
    DeckInfo info;
    auto m=load_k_deck<double>(f.path,&info);
    require(info.title=="Touching cards" && info.raw_node_count==19 &&
            info.imported_solid_stress_count==2 && info.imported_beam_stress_count==1,"Deck metadata");
    require(m.solid.node_count()==16 && m.beam_x.size()==2 && m.beam_ids.at(0)==15000001 &&
            m.beam_part_id.at(0)==3 && m.solid_part_id.size()==3,"Partition, guide node or EID");
    const auto& b=m.beams.at(0);
    require(b.a==0 && b.b==1 && b.orient.z==2 && b.mat.E==180.e9 && b.mat.sigy==394.e6 &&
            b.mat.etan==1.5e9 && b.mat.D==.008 && b.mat.fs_fail==1.e30,"Touching beam fields");
    const auto& c=m.cfg;
    require(c.material==MaterialModel::KCConcrete && !c.enable_erosion && c.kc.wc==.0254 &&
            c.qm==.04 && c.q1==1.4 && c.q2==.05,"Solid material or hourglass");
    require(m.damping_global.at(0).value==600 && m.load_body_y.at(0).value==-9.81,
            "Damping double-scaled or gravity sign");
    require(m.section_y.size()==1 && m.section_y[0]==.155 && c.steps==0 && c.tend==.145 &&
            c.dt==1e-6 && c.tssfac==.7 && m.dt2ms==-2e-6,"Plane deduplication or controls");
    require(m.solid_bc[0]==7 && m.beam_bc[0]==63 && m.solid_bc[1]==FixY &&
            m.beam_motion.at(1).axis==5,"SPC masks or rotational DOF");
    const auto h=m.initial_solid_data.at(0);
    require(h.stress[0]==-5.744534375e4 && h.stress[1]==1.932719375e5 &&
            h.stress[2]==-2.220684766e4 && h.ie==23 && h.kc.lam==3.5e-4,"Solid dynain slots");
    const auto& fiber=m.initial_beam_data.at(0).fiber[3];
    require(fiber.stress.x==-1.e6 && fiber.stress.y==5 && fiber.stress.z==4 && fiber.epsp==.001 &&
            fiber.back.x==8 && fiber.back.y==10 && fiber.back.z==9,"Global to local fiber rotation");
    m.cfg.steps=2;
    const auto r=solve_structural_cpu(m);
    near(r.state.solid_u[0].x,8e-12,1e-25,"Integrated nodal velocity and curve offsets");
    near(r.state.beam_u[0].x,8e-12,1e-25,"Integrated beam velocity");
    require(r.state.solid_alive==std::vector<unsigned char>({1,0,1}) &&
            r.state.solid_state[1].kc.V0==.9 && r.state.solid_state[2].kc.V0==1,
            "Cold-start volume, erosion or missing EID");
    m.cfg.steps=3;
    m.initial_solid_data[0].kc.lam+=1.e-6;
    reject([&]{ solve_structural_cpu(m,&r.state); });
    m.initial_solid_data[0]=h;
    m.initial_solid_alive[0]=0;
    reject([&]{ solve_structural_cpu(m,&r.state); });
    m.initial_solid_alive[0]=1;
    m.initial_beam_data[0].fiber[0].epsp=.002;
    reject([&]{ solve_structural_cpu(m,&r.state); });
    m.initial_solid_alive.pop_back();
    reject([&]{ solve_structural_cpu(m); });

    // Move all histories before the geometry and retain both the unknown
    // solid EID and the deletion marker. This must yield the same state.
    std::ifstream input(f.path,std::ios::binary);
    const std::string text((std::istreambuf_iterator<char>(input)),{});
    input.close();
    const auto start=text.find("*INITIAL_STRESS_SOLID");
    const auto end=text.find("*END");
    std::ofstream(f.path,std::ios::binary) << "*KEYWORD\n" << text.substr(start,end-start)
        << text.substr(text.find("*TITLE"),start-text.find("*TITLE")) << "*END\n";
    auto early=load_k_deck<double>(f.path);
    early.cfg.steps=2;
    test_detail::exact_state(r.state,solve_structural_cpu(early).state);
}

void material_controls() {
    Temp f;
    std::ofstream(f.path) <<
        "*KEYWORD\n*MAT_CONCRETE_DAMAGE_REL3\n1,2450,.19\n0,-8.086e7\n0,0,0,19.68505\n"
        "*MAT_ADD_EROSION\n1,0,0,0,1.8\n0,0,0,.7\n*MAT_RIGID\n10,7850,210e9,.3\n1,6,7\n"
        "*PART\nplate\n10,1,10\n*PART\nconcrete\n2,1,1\n"
        "*NODE\n1,0,0,0\n2,1,0,0\n3,1,1,0\n4,0,1,0\n5,0,0,1\n6,1,0,1\n7,1,1,1\n8,0,1,1\n"
        "9,1,2,0\n10,0,2,0\n11,1,2,1\n12,0,2,1\n"
        "*ELEMENT_SOLID\n92,10,4,3,9,10,8,7,11,12\n68,2,1,2,3,4,5,6,7,8\n"
        "*INITIAL_STRESS_SOLID\n      68       1       8       1       1\n"
        "0 0 0 0 0\n0 0 1 0 0\n0 0 0 0 0\n"
        "*CONTACT_AUTOMATIC_SURFACE_TO_SURFACE_ID\n         1Plate_PierTop\n"
        "2,10,3,3\n.4,0,0,0,15\n1,1\n0,0\n1,.08\n"
        "*BOUNDARY_PRESCRIBED_MOTION_RIGID\n10,2,0,10,-2\n"
        "*DEFINE_CURVE\n10,0,1,1\n0 0\n1 1\n"
        "*CONTROL_TERMINATION\n0,15\n*DAMPING_GLOBAL\n0,40\n*END\n";
    const auto m=load_k_deck<double>(f.path);
    require(m.contact && !m.plate.free_rz && m.plate_vy.at(1).value==-2 && m.plate.mu==.4 &&
            m.plate.vdc==15 && m.plate.sofscl==.08 && m.cfg.steps==15 && m.cfg.damping==40,
            "Rigid velocity, fifth contact card or constant controls");
    require(m.solid_part_id.at(0)==2 && m.initial_solid_data.at(0).ie==1 &&
            m.initial_solid_alive.at(0)==1,"Compaction after rigid solid");
    const auto& k=m.cfg.kc;
    const KCParams base;
    require(k.rho==2450 && k.nu==.19 && k.fc==2*base.fc && k.a0==2*base.a0 &&
            k.a2y==base.a2y/2 && k.wc==2*base.wc && m.cfg.enable_erosion &&
            m.cfg.voleps==1.8 && m.cfg.mxeps==.7,"Scaled concrete and erosion controls");
    near(k.ft,base.ft*std::pow(2.,2./3.),1e-8,"Scaled tensile strength");
}

#ifdef FHY_TEST_DECK_DIR
void generated_deck(const char* name, RCDamagePreset preset) {
    DeckInfo info;
    auto deck=load_k_deck<double>(std::string(FHY_TEST_DECK_DIR "/m4_")+name+".k",&info);
    auto native=make_rc_column<double>(preset);
    const bool crater=preset==RCDamagePreset::Crater;
    require(info.raw_node_count==(crater?577u:607u) && info.rigid_solid_count==64 &&
            info.deformable_solid_count==(crater?160u:192u) && info.beam_count==68 &&
            info.imported_solid_stress_count==(preset==RCDamagePreset::PreDamaged?48u:0u),
            "Generated deck counts");
    require(deck.contact && deck.cbis && deck.ncoup==2 && deck.plate.free_rz &&
            deck.plate.nx==8 && deck.plate.nz==8 && deck.plate.mu==.3 && deck.plate.vdc==20 &&
            deck.plate.sofscl==.1 && deck.section_y==native.section_y &&
            deck.cfg.enable_erosion && deck.cfg.voleps==1.5 && deck.cfg.mxeps==.8,
            "Generated deck controls");
    near(deck.plate.mass,6.28,2e-14,"Rigid mass");
    near(deck.plate.Izz,native.plate.Izz,1e-15,"Rigid inertia");
    require(deck.solid.nodes==native.solid.nodes && deck.beam_part_id==native.beam_part_id &&
            deck.solid_bc==native.solid_bc && deck.beam_bc==native.beam_bc,"Generated geometry or BCs");
    auto compare=[](const StructuralResult<double>& x, const StructuralResult<double>& y) {
        const auto& a=x.samples.back();
        const auto& b=y.samples.back();
        near(a.plate.uy,b.plate.uy,1e-15,"Generated stroke");
        near(a.plate.normal_force,b.plate.normal_force,1.e-2,"Generated contact force");
        near(a.plate.theta_z,b.plate.theta_z,1.e-9,"Generated tilt");
        for (std::size_t i=0; i<a.sections.size(); ++i) {
            near(a.sections[i].concrete_axial_force,b.sections.at(i).concrete_axial_force,
                 1.e-2,"Generated concrete section");
            near(a.sections[i].rebar_axial_force,b.sections.at(i).rebar_axial_force,
                 1.e-2,"Generated rebar section");
        }
    };
    native.cfg.steps=deck.cfg.steps=100;
    const auto x=solve_structural_cpu(native);
    const auto y=solve_structural_cpu(deck);
    compare(x,y);
    // At 100 cycles the plate is still in the initial gap. Continue through
    // contact so the comparison includes nonzero section and plate reactions.
    native.cfg.steps=deck.cfg.steps=6000;
    const auto a=solve_structural_cpu(native,&x.state);
    const auto b=solve_structural_cpu(deck,&y.state);
    require(a.peak_normal_force>1.e5 && a.samples.back().sections[1].rebar_axial_force>1.e3,
            "Generated deck comparison missed pushdown");
    compare(a,b);
    near(a.peak_normal_force,b.peak_normal_force,.01,"Generated peak force");
    std::cout << name << " deck matches native through step 6000\n";
}
#endif

void vtk_round_trip() {
    RCColumnSpec spec;
    spec.clearance=0;
    spec.grid.y_offset=-.25;
    auto m=make_rc_column<double>(RCDamagePreset::PreDamaged,spec);
    m.cfg.steps=300;
    auto s=solve_structural_cpu(m).state;
    const auto ns=m.solid.X0.size(), es=m.solid.nodes.size()/8;
    const auto nn=ns+m.beam_x.size(), ne=es+m.beams.size();
    require(s.solid_u.back().y!=0 && s.beam_u.back().y!=0,"Undeformed VTK fixture");
    s.solid_state[0].stress[0]=-30;
    for (int j=1; j<6; ++j) s.solid_state[0].stress[j]=0;
    s.solid_alive[1]=0;
    s.beam_alive[1]=0;
    for (auto& f : s.beam_state[0].fiber) f.stress={-12,3,4};
    s.beam_state[0].fiber[1].epsp=.123;
    Temp file;
    write_vtk_unstructured(file.path,m,s);
    std::ifstream in(file.path);
    std::string word;
    auto token=[&](const char* text){ require(bool(in>>word) && word==text,text); };
    auto integer=[&](std::size_t n){
        std::size_t v;
        require(bool(in>>v) && v==n,"VTK count, type or connectivity");
    };
    auto number=[&] {
        double a;
        require(bool(in>>a) && std::isfinite(a),"Missing or nonfinite VTK value");
        return a;
    };
    std::getline(in,word);
    require(word.find("# vtk DataFile")==0,"VTK signature");
    std::getline(in,word);
    require(word.find("true 1x")!=std::string::npos,"VTK scale label");
    token("ASCII"); token("DATASET"); token("UNSTRUCTURED_GRID");
    token("POINTS"); integer(nn); token("double");
    for (std::size_t i=0; i<nn; ++i) {
        const auto x=i<ns ? Vec<double>{m.solid.X0[i],m.solid.Y0[i],m.solid.Z0[i]} : m.beam_x[i-ns];
        const auto u=i<ns ? s.solid_u[i] : s.beam_u[i-ns];
        near(number(),x.x+u.x,0,"VTK physical X");
        near(number(),m.solid.origin_y+x.y+u.y,0,"VTK physical Y");
        near(number(),x.z+u.z,0,"VTK physical Z");
    }
    token("CELLS"); integer(ne); integer(9*es+3*m.beams.size());
    for (std::size_t e=0; e<es; ++e) {
        integer(8);
        for (int j=0; j<8; ++j) integer(m.solid.nodes[j*es+e]);
    }
    for (const auto& b : m.beams) { integer(2); integer(ns+b.a); integer(ns+b.b); }
    token("CELL_TYPES"); integer(ne);
    for (std::size_t e=0; e<ne; ++e) integer(e<es ? 12 : 3);
    token("POINT_DATA"); integer(nn);
    for (int field=0; field<2; ++field) {
        token("VECTORS"); token(field?"velocity_m_s":"displacement_m"); token("double");
        for (std::size_t i=0; i<nn; ++i) {
            const auto v=i<ns ? (field?s.solid_v:s.solid_u)[i] : (field?s.beam_v:s.beam_u)[i-ns];
            require(number()==v.x && number()==v.y && number()==v.z,"VTK vectors");
        }
    }
    token("CELL_DATA"); integer(ne);
    const char* fields[]={"part_id","alive","pressure_pa","von_mises_pa","damage_or_epsp"};
    for (int j=0; j<5; ++j) {
        token("SCALARS"); token(fields[j]); token(j<2?"int":"double"); integer(1);
        token("LOOKUP_TABLE"); token("default");
        for (std::size_t e=0; e<ne; ++e) {
            const double v=number();
            if (j==0) near(v,e<es ? 1 : m.beam_part_id[e-es],0,"VTK part");
            if (j==1) near(v,e==1 || e==es+1 ? 0 : 1,0,"VTK alive");
            if ((j==2 || j==3) && (e==1 || e==es+1)) near(v,0,0,"Dead cell stress");
            if (j==2 && e==0) near(v,10,0,"Solid pressure");
            if (j==2 && e==es) near(v,4,0,"Beam pressure");
            if (j==3 && e==0) near(v,30,0,"Solid Mises");
            if (j==3 && e==es) near(v,std::sqrt(219.),1e-14,"Beam Mises");
            if (j==4 && e==es) near(v,.123,0,"Beam epsp");
            if (j==4 && e<es) near(v,kc_delta(m.cfg.kc,s.solid_state[e].kc.lam),0,"Solid damage");
        }
    }
    require(!(in>>word),"Unexpected VTK data");
    in.close();
    SolverConfig cfg;
    cfg.steps=12;
    const auto bar=make_bar<float>({1,1,1,10});
    Checkpoint<float> final;
    solve_cpu(bar,cfg,nullptr,&final);
    write_vtk_unstructured(file.path,bar,cfg,final);
    in.open(file.path);
    while (in>>word && word!="POINTS") {}
    integer(8); token("double");
    for (int i=0; i<8; ++i) {
        near(number(),double(bar.X0[i])+final.u[i],0,"Bar VTK X");
        near(number(),bar.origin_y+bar.Y0[i]+final.u[8+i],0,"Bar VTK Y");
        near(number(),double(bar.Z0[i])+final.u[16+i],0,"Bar VTK Z");
    }
}
} // namespace

int main() {
    try {
        pool_contract();
        mixed_deck();
        material_controls();
        vtk_round_trip();
        structural_threads();
        bar_threads<double>(MaterialModel::J2Plastic);
        bar_threads<double>(MaterialModel::KCConcrete);
        bar_threads<float>(MaterialModel::J2Plastic);
        bar_threads<float>(MaterialModel::KCConcrete);
#ifdef FHY_TEST_DECK_DIR
        generated_deck("intact",RCDamagePreset::Intact);
        generated_deck("pre_damaged",RCDamagePreset::PreDamaged);
        generated_deck("crater",RCDamagePreset::Crater);
#endif
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "M4 failure: " << e.what() << '\n';
        return 1;
    }
}
