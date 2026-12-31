#include "cpu/structural_cpu.hpp"
#include "io/deck_reader.hpp"
#include "io/vtu_writer.hpp"
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#ifndef _WIN32
#include <sys/wait.h>
#endif

namespace {
using namespace fhy;
namespace fs=std::filesystem;
using Model=StructuralModel<double>;

void check(bool ok,const std::string& what) {
    if (!ok) throw std::runtime_error(what);
}

struct Scratch {
    fs::path dir=fs::temp_directory_path()/("oe_m18_"+std::to_string(
        std::chrono::steady_clock::now().time_since_epoch().count()));
    fs::path cwd=fs::current_path();
    Scratch() {
        check(fs::create_directory(dir),"M18 scratch directory");
        fs::current_path(dir);
    }
    ~Scratch() {
        std::error_code ec;
        fs::current_path(cwd,ec);
        fs::remove_all(dir,ec);
    }
};

std::string example(const char* file) { return (fs::path(M18_EXAMPLES)/file).string(); }
std::string read(const std::string& path) {
    std::ifstream in(path,std::ios::binary);
    check(bool(in),"Cannot read "+path);
    return {std::istreambuf_iterator<char>(in),{}};
}
void write(const std::string& path,const std::string& content) {
    std::ofstream out(path,std::ios::binary);
    out << content;
    out.close();
    check(bool(out),"Cannot write "+path);
}
std::string cli(const std::string& args,int expected=0) {
    const std::string command="\"" M18_CLI "\" "+args+" > out.txt 2> err.txt";
#ifdef _WIN32
    const int code=std::system(("\""+command+"\"").c_str());
#else
    const int status=std::system(command.c_str());
    const int code=status>=0 && WIFEXITED(status) ? WEXITSTATUS(status) : -1;
#endif
    check(code==expected,args+" returned "+std::to_string(code)+" "+read("err.txt"));
    return read("out.txt");
}
double relative(double actual,double ref,const std::string& label,double tolerance=1.e-4) {
    const double error=std::abs(actual/ref-1.);
    std::cout<<label<<" "<<actual<<" reference "<<ref<<" relative error "<<error<<'\n';
    check(error<tolerance,label);
    return error;
}
int node(const Model& m,int nid) {
    const auto& ids=m.solid_node_ids;
    const auto it=std::find(ids.begin(),ids.end(),nid);
    check(it!=ids.end(),"Missing external node "+std::to_string(nid));
    return int(it-ids.begin());
}
double tip(const Model& m) { return solve_structural_cpu(m).state.solid_u.at(node(m,95)).z; }

void cantilevers() {
    const auto path=example("m18_abaqus_cantilever.inp");
    const auto a=load_deck<double>(path);
    const auto preflight=check_deck(path);
    check(a.implicit.enabled && a.solid.form(0)==SolidForm::Hex8_8Pt && preflight.deck_format=="abaqus" &&
          preflight.raw_node_count==99 && preflight.raw_element_count==40,"Abaqus static model");
    auto k=load_k_deck<double>(example("m12_static.k"));
    const double reference=tip(k);
    check(reference<-.0027 && reference>-.0028,"M12 physical deflection");
    relative(tip(a),reference,"Abaqus static tip (m)");
    auto text=read(path);
    const auto step=text.find("*Step");
    check(step!=std::string::npos,"Missing step");
    text.resize(step);
    write("modes.INP",text+"*STEP, PERTURBATION\n*FREQUENCY\n4\n*END STEP\n");
    auto modal=load_deck<double>("modes.INP");
    auto base=load_k_deck<double>(example("m12_modal.k"));
    base.implicit.neig=4;
    const auto modes=solve_structural_cpu(modal).modes, ref=solve_structural_cpu(base).modes;
    check(modes.size()==4 && ref.size()==4,"modal extraction count");
    for (int i=0;i<4;++i) relative(modes[i].frequency,ref[i].frequency,"Abaqus mode "+std::to_string(i+1)+" (Hz)");
    write("buckle.inp",text+"*STEP\n*Buckle\n3\n*End Step\n");
    check(load_deck<double>("buckle.inp").implicit.buckling_modes==3,"buckling procedure");
    write("dynamic.inp",text+"*Step\n*Dynamic\n.001, .1\n*End Step\n");
    const auto dynamic=load_deck<double>("dynamic.inp");
    check(dynamic.implicit.enabled && dynamic.implicit.imass && dynamic.cfg.tend==.1,"implicit dynamic procedure");

    const auto msh=example("m18_gmsh_beam_v4.msh"), config=example("m18_gmsh_beam_config.json");
    const auto p=check_deck(msh);
    check(p.deck_format=="gmsh" && p.raw_element_count==40 && p.raw_solid_count==40 &&
          p.part_count==1 && p.raw_node_count==99,"Gmsh v4.1 preflight");
    const auto g=load_deck<double>(msh,nullptr,config);
    check(g.named_node_sets.at("Clamp").size()==9 && g.named_node_sets.at("Tip").size()==9 &&
          g.named_element_sets.at("Beam").size()==40 && g.solid.form(0)==SolidForm::Hex8_1Pt,
          "Gmsh entity to physical group bindings");
    k.solid.forms.clear(); // Match Gmsh type 5 (one point) on the same M12 mesh.
    const double displacement=tip(g);
    check(displacement<-.0036 && displacement>-.0037,"Gmsh physical deflection");
    relative(displacement,tip(k),"Gmsh v4.1 tip (m)");
    const auto raw=inspect_mesh_quality(load_gmsh_deck<double>(msh));
    const auto bound=inspect_mesh_quality(g);
    check(raw.wave_speed_source=="reference_steel" && bound.wave_speed_source=="deck_materials",
          "Wave speed provenance");
    relative(raw.min_dt_s,.05/std::sqrt(210.e9*.7/(7850*1.3*.4)),"Gmsh raw dt (s)",1.e-12);
    relative(bound.min_dt_s,.05/std::sqrt(200.e9*.7/(7850*1.3*.4)),"Gmsh bound dt (s)",1.e-12);
    fs::copy_file(msh,"beam.MsH");
    fs::copy_file(config,"beam.oe.json");
    cli("--deck beam.MsH",1);
    cli("--deck beam.MsH --gmsh-config --json solve.json");
    check(read("solve.json").find("implicit_static")!=std::string::npos,"Gmsh explicit sidecar opt-in");
    check(cli("--mesh-quality beam.MsH --json").find("reference_steel")!=std::string::npos,"no implicit opt-in");
    check(cli("--mesh-quality beam.MsH --gmsh-config beam.oe.json --json").find("deck_materials")!=std::string::npos,
          "manual configuration path");
    cli("--mesh-quality beam.MsH --gmsh-config --json beam.oe.json",1);
    check(read("beam.oe.json")==read(config),"Protect input configuration");
}

const std::string nodes="*NODE\n1,0,0,0\n2,.01,0,0\n3,.01,.01,0\n4,0,.01,0\n"
                        "5,0,0,.01\n6,.01,0,.01\n7,.01,.01,.01\n8,0,.01,.01\n";
void plastic() {
    write("steel.k","*KEYWORD\n"+nodes+
        "*ELEMENT_SOLID\n1,1,1,2,3,4,5,6,7,8\n*SECTION_SOLID\n1,1\n*PART\n1,1,1\n"
        "*MAT_024\n1,7850,200e9,.3\n0,0,10\n*DEFINE_CURVE\n10\n0,250e6\n.005,320e6\n.015,380e6\n.1,450e6\n"
        "*BOUNDARY_SPC_NODE\n1,0,1,1,1\n2,0,0,1,1\n5,0,1,1,0\n6,0,0,1,0\n"
        "*SET_NODE_LIST\n1\n3,4,7,8\n*BOUNDARY_PRESCRIBED_MOTION_SET\n1,2,2,1,.0002\n"
        "*DEFINE_CURVE\n1\n0,0\n8e-5,1\n*LOAD_NODE_POINT\n7,1,1,20\n"
        "*CONTROL_TIMESTEP\n2.5e-7\n*CONTROL_TERMINATION\n8e-5\n*END\n");
    write("steel.inp",nodes+
        "*Element, type=C3D8R, elset=Cube\n1,1,2,3,4,\n5,6,7,8\n*Solid Section, elset=Cube, material=steel\n,\n"
        "*Material, name=Steel\n*Density\n7850\n*Elastic\n200.e9,.3\n*Plastic\n250e6,0\n320e6,.005\n380e6,.015\n450e6,.1\n"
        "*Nset, nset=Top\n3,4,7,8\n*Boundary\n1,1,3\n2,2,3\n5,1,2\n6,2,2\n"
        "*Amplitude, name=Ramp, definition=Tabular\n0,0,8e-5,1\n*Step\n*Dynamic,Explicit\n2.5e-7,8e-5\n"
        "*Boundary, amplitude=Ramp, type=displacement\nTop,2,2,.0002\n*Cload, amplitude=Ramp\n7,1,20\n*End Step\n");
    auto evaluate=[](const Model& m) {
        check(m.material(0).hardening.size()==4 && m.applied.nodes.size()==1 &&
              !m.implicit.enabled && m.cfg.dt==2.5e-7,"explicit J2 model");
        const auto result=solve_structural_cpu(m);
        const auto& s=result.state;
        const auto& cell=s.solid_state.at(0);
        double reaction=0;
        for (int id:{1,2,5,6}) reaction+=s.solid_force.at(node(m,id)).y;
        check(cell.epsp>.01 && cell.ie>0 && std::abs(reaction)>1000,"nontrivial plastic state");
        return std::array<double,4>{s.solid_u.at(node(m,7)).x,cell.ie,reaction,cell.epsp};
    };
    const auto ref=evaluate(load_k_deck<double>("steel.k"));
    const auto result=evaluate(load_deck<double>("steel.inp"));
    const char* names[]={"free ux (m)","internal energy (J)","support Fy (N)","equivalent plastic strain"};
    for (int i=0;i<4;++i) relative(result[i],ref[i],names[i]);
}

void assembly() {
    fs::create_directory("part");
    write("part/mesh.inc",nodes+
        "*Element,type=S4R,elset=skin\n1,1,2,3,4\n*Element,type=S3,elset=skin\n2,5,6,7\n"
        "*Element,type=B31,elset=rod\n3,1,5\n*Element,type=T3D2,elset=tie\n4,3,7\n"
        "*Element,type=MASS,elset=weight\n5,7\n*Element,type=C3D8I,elset=bulk\n6,1,2,3,4,5,6,7,8\n"
        "*Element,type=C3D4,elset=bulk\n7,1,2,3,5\n*Element,type=C3D6,elset=bulk\n8,1,2,3,5,6,7\n"
        "*Nset,nset=root,generate\n1,4,1\n*Nset,nset=end\n7\n");
    write("part/body.inc",
        "*Part,name=Body\n*Include,input=mesh.inc\n*Shell section,material=s,elset=skin\n<t>,7\n"
        "*Beam Section,material=s,\n elset=rod,section=rect\n.002,.003\n1,0,0\n"
        "*Solid section,elset=tie,material=s\n.00001\n*Solid section,elset=bulk,material=s\n,\n"
        "*Mass,elset=weight\n.5\n*End Part\n");
    write("assembly.inp","\xef\xbb\xbf** test BOM and CRLF\r\n*Parameter\r\nt = .001\r\n"
        "*include, input=part/body.inc\n*Assembly,name=assembly\n*Instance,name=Inst-1,part=Body\n*End Instance\n"
        "*Instance,name=Inst-2,part=body\n2,0,0\n0,0,0,0,0,1,90\n*End Instance\n"
        "*Nset,instance=Inst-2,nset=Clamp,generate\n1,4,1\n*Elset,instance=Inst-1,elset=SkinA,generate\n1,2,1\n"
        "*End Assembly\n*Material,name=S\n*Density\n7850\n*Elastic\n2e11,.3\n"
        "*Amplitude, name=A,definition=Smooth Step\n0,0,.1,1\n*Boundary\nClamp,Encastre\nInst-1.root,pinned\n"
        "*Initial Conditions,type=velocity\nInst-1.end,3,.25\n*Step\n*Dynamic,Explicit\n,.1\n"
        "*Boundary,type=velocity,amplitude=A\nInst-2.end,6,6,.5\n"
        "*Dload,amplitude=A\n,GRAV,9.81,0,-1,0\nSkinA,P,5\nInst-1.6,P6,10\nInst-1.7,P4,20\nInst-1.8,P5,30\n"
        "*Output,field\n*Node Output\nU,V\n*End Step\n");
    const auto p=check_deck("assembly.inp");
    check(p.files.size()==3 && p.raw_node_count==16 && p.raw_element_count==16 && p.raw_mass_count==2 &&
          p.compat_ignored.count("*NODE OUTPUT") && p.supported.count("*INSTANCE"),"instance and include counts");
    const auto a=load_deck<double>("assembly.inp");
    check(a.named_node_sets.at("CLAMP")==std::vector<int>({9,10,11,12}) &&
          a.named_element_sets.at("INST-2.BULK")==std::vector<int>({14,15,16}),"instance numbering");
    check(a.shells.size()==4 && a.shells[0].nip==7 && a.shells[0].h==.001 && a.shells[1].count==3 &&
          a.beams.size()==4 && a.beams[1].mat.elform==3 && a.point_masses.size()==2 &&
          a.point_masses[0].mass==.5 && a.solid.form(1)==SolidForm::Tet4_NodalPressure &&
          a.solid.form(2)==SolidForm::Wedge6_2Pt,"mixed element mapping");
    check(a.beam_bc.at(8)==63 && a.solid_bc.at(0)==7 && a.solid_v.at(node(a,7)).z==.25 &&
          a.beam_motion.size()==1 && a.beam_motion[0].velocity && a.beam_motion[0].axis==5 &&
          a.beam_motion[0].displacement.size()>100 && a.beam_motion[0].displacement.back().value==.5,
          "presets, smooth step and initial velocities");
    check(std::abs(a.beam_x[9].y-2.01)<1.e-12 && std::abs(a.beams[2].orient.y-1)<1.e-12,
          "instance point and director rotation");
    check(a.applied.faces.size()==5 && a.load_body_y.back().value==-9.81 &&
          a.applied.faces[2].node[0]==node(a,4) && a.applied.faces[3].node[2]==a.applied.faces[3].node[3],
          "gravity and pressure faces");
    const auto q=inspect_mesh_quality(a);
    check(q.total_elements==14 && !q.inverted_count,"mixed quality");
    write_initial_vtu("assembly.vtu",a,q);
}

void rejection() {
    write("bad.inp","*Heading\nmain\n*Include, input=physics.inc\n");
    write("physics.inc","** ignored\n*Element, Type=C3D20R\n1,2\n*Contact Pair\n*Hyperelastic\n"
                         "*User Material\n*Cohesive Section\n*System\n1,2,3\n");
    const auto p=check_deck("bad.inp");
    check(p.unsupported_blockers.size()==6,"all blockers enumerated");
    const auto& b=p.unsupported_blockers.at(0);
    check(b.keyword=="*ELEMENT" && b.reason.find("C3D20R")!=std::string::npos && b.line==2 &&
          fs::equivalent(b.file,"physics.inc") && p.unsupported_blockers[1].line==4,"precise blocker location");
    check(cli("--check-deck bad.inp --json",2).find("physics.inc")!=std::string::npos,"CLI blocker source");
    cli("--mesh-quality bad.inp --export-initial-vtu blocked.vtu --json",2);
    check(!fs::exists("blocked.vtu"),"no partial mesh on blocker");
    cli("--deck bad.inp",1);
    write("loop.inp","*Include,input=loop.inp\n");
    cli("--check-deck loop.inp",1);
    write("binary.msh","$MeshFormat\n4.1 1 8\n");
    cli("--check-deck binary.msh",1);
    check(read("err.txt").find("Binary")!=std::string::npos,"binary format diagnostic");
    write("future.msh","$MeshFormat\n5.0 0 8\n");
    cli("--check-deck future.msh",1);
    check(read("err.txt").find("5.0")!=std::string::npos,"unknown Gmsh version diagnostic");
}

void gmsh_mixed() {
    write("mixed.msh",R"MSH($MeshFormat
2.2 0 8
$EndMeshFormat
$PhysicalNames
5
3 9 "Volume"
2 7 "Skin panels"
1 3 "Edge"
0 1 "Corner"
3 4 "Wedge"
$EndPhysicalNames
$Nodes
8
1 0 0 0
2 1 0 0
3 1 1 0
4 0 1 0
5 0 0 1
6 1 0 1
7 1 1 1
8 0 1 1
$EndNodes
$Elements
7
71 5 2 9 1 1 2 3 4 5 6 7 8
72 4 2 9 2 1 2 3 5
73 6 2 4 3 1 2 3 5 6 7
74 2 2 7 4 1 2 3
75 3 2 7 5 5 6 7 8
76 1 2 3 6 3 7
77 15 2 1 7 8
$EndElements
)MSH");
    const auto r=check_deck("mixed.msh");
    check(r.raw_node_count==8 && r.raw_element_count==7 && r.raw_solid_count==3 &&
          r.raw_shell_count==2 && r.raw_beam_count==1 && r.part_count==4,"v2.2 group counts");
    const auto m=load_gmsh_deck<double>("mixed.msh");
    check(m.named_node_sets.at("Corner")==std::vector<int>{8} &&
          m.named_element_sets.at("Skin panels")==std::vector<int>({74,75}) &&
          m.solid_part_id==std::vector<int>({9,9,4}) && m.shared_nodes.size()==7,
          "physical names, part IDs and shared nodes");
    const auto q=inspect_mesh_quality(m);
    check(q.total_elements==6 && !q.inverted_count && q.elements.at(1).kind=="tet4" &&
          q.elements.at(2).kind=="wedge6" && q.elements.at(4).kind=="tri3","mixed Gmsh types");
    relative(q.elements[1].char_length_m,1/std::sqrt(2.),"tet altitude",1.e-12);
    relative(q.elements[2].char_length_m,1.5/(3+std::sqrt(2.)),"wedge length",1.e-12);
    relative(q.elements[4].char_length_m,.5/std::sqrt(2.),"triangle length",1.e-12);
    relative(q.elements[5].wave_speed_m_s,std::sqrt(210.e9/(7850*.91)),"plane stress speed",1.e-12);
    auto bad=read("mixed.msh");
    bad.replace(bad.find("71 5"),4,"71 11");
    write("unknown.msh",bad);
    cli("--check-deck unknown.msh --json",2);
}

#include "m18_gmsh_cases.hpp"
#include "m18_abaqus_cases.hpp"

void bottleneck() {
    Model m;
    m.cfg.young=210e9; m.cfg.rho=7850; m.cfg.poisson=.3;
    m.solid=make_bar<double>({12,1,1,1.e6,12,1,1});
    for (auto& x:m.solid.X0) if (x>5.5) x=5.1;
    for (int i=0;i<12;++i) m.solid_ids.push_back(101+i);
    m.solid_part_id.assign(12,23);
    const auto q=inspect_mesh_quality(m);
    const auto& e=q.top_cfl_bottlenecks.at(0);
    check(q.total_elements==12 && !q.inverted_count && q.top_cfl_bottlenecks.size()==10 && e.eid==112 &&
          e.part_id==23 && e.centroid.y==1.e6+.5 && e.kind=="hex8" && q.cfl_ratio_median_to_min>=8.,
          "thin element, external IDs and translated centroid");
    relative(e.char_length_m,.1,"bottleneck length",1.e-12);
    relative(e.mass_kg,785,"thin element mass",1.e-12);
    relative(q.cfl_ratio_median_to_min,10.,"CFL slowdown",1.e-12);
    std::cout<<"min dt "<<q.min_dt_s<<" median "<<q.median_dt_s<<" EID "<<e.eid<<'\n';
    check(q.dt2ms_recommendations.size()==2,"mass budgets");
    for (const auto& r:q.dt2ms_recommendations) {
        const double ratio=std::sqrt(1+r.mass_budget_pct*.01*111);
        check(r.scaled_element_count==1 && r.dt_target_s==-r.recommended_dt2ms_s,"negative DT2MS");
        relative(r.dt_target_s,q.min_dt_s*ratio,"target dt (s)",1.e-12);
        relative(r.predicted_speedup,ratio,"speedup",1.e-12);
        relative(r.actual_added_mass_pct,r.mass_budget_pct,"added mass (%)",1.e-12);
    }
    Model degenerate;
    degenerate.beam_x={{1,0,2},{1,0,2},{2,0,2}};
    degenerate.beams={{0,1,{}},{1,2,{}}};
    degenerate.beams[1].mat.elform=6;
    degenerate.beams[1].mat.A=.01;
    degenerate.beams[1].mat.volume=.02;
    const auto d=inspect_mesh_quality(degenerate);
    check(d.inverted_count==1 && d.top_cfl_bottlenecks.size()==1 && d.top_cfl_bottlenecks[0].kind=="cable" &&
          d.elements[1].mass_kg==.02*degenerate.beams[1].mat.rho,"zero length beam and cable mass");
}

template<class T>
std::vector<T> block(const std::string& bytes,const std::string& name) {
    const std::string marker="<AppendedData encoding=\"raw\">_";
    const auto start=bytes.find(marker), field=bytes.find("Name=\""+name+"\"");
    check(start!=std::string::npos && field<start,"missing VTU array "+name);
    const auto pos=bytes.find("offset=\"",field);
    check(pos<start,"missing offset");
    const auto offset=start+marker.size()+std::stoull(bytes.substr(pos+8,20));
    check(offset+8<=bytes.size(),"truncated size word");
    std::uint64_t n=0;
    std::memcpy(&n,bytes.data()+offset,8);
    check(n%sizeof(T)==0 && n && n<=bytes.size()-offset-8,"invalid VTU block size");
    std::vector<T> v(n/sizeof(T));
    std::memcpy(v.data(),bytes.data()+offset+8,n);
    return v;
}

void cli_quality() {
    write("inverted.KEY","*KEYWORD\n"+nodes+
          "*MAT_ELASTIC\n1,7850,200e9,.3\n*SECTION_SOLID\n1,1\n*PART\n1,1,1\n"
          "*ELEMENT_SOLID\n91,1,1,4,3,2,5,8,7,6\n92,1,1,3,2,5\n*END\n");
    const auto inverted=cli("--mesh-quality inverted.KEY --json --export-initial-vtu inverted.vtu");
    check(inverted.find("\"inverted_count\": 2")!=std::string::npos &&
          inverted.find("\"deck_format\": \"lsdyna\"")!=std::string::npos,"inverted inspection succeeds");
    const auto jac=block<double>(read("inverted.vtu"),"min_jacobian");
    check(jac.size()==2 && jac[0]<0 && jac[1]<0,"inverted Hex8 and Tet4");
    cli("--deck inverted.KEY",1); // The normal LS-DYNA reader must still reject this mesh.
    const auto file=example("m18_abaqus_cantilever.inp");
    const auto text=cli("--mesh-quality \""+file+"\" --json --export-initial-vtu first.vtu");
    check(text.find("\"rank\": 10")!=std::string::npos && text.find("\"total_elements\": 40")!=std::string::npos &&
          text.find("\"inverted_count\": 0")!=std::string::npos,"quality JSON stdout");
    const auto json=read("out.txt");
    check(cli("--mesh-quality \""+file+"\" --json q.json").find("DT2MS")!=std::string::npos &&
          read("q.json")==json,"file mode summary and JSON");
    const auto data=read("first.vtu");
    check(data.find("byte_order=\"LittleEndian\" header_type=\"UInt64\"")!=std::string::npos &&
          block<double>(data,"deformation_scale")==std::vector<double>{1} &&
          block<double>(data,"Points").size()==297 && block<std::int32_t>(data,"element_id").size()==40 &&
          block<std::uint8_t>(data,"alive")==std::vector<std::uint8_t>(40,1),"raw initial VTU");
    for (const auto* name:{"displacement","velocity","von_mises_pa","damage_or_epsp"}) {
        const auto values=block<double>(data,name);
        check(std::all_of(values.begin(),values.end(),[](double x){return x==0;}),"zero initial fields");
    }
    const auto q=inspect_mesh_quality(load_deck<double>(file));
    const auto times=block<double>(data,"cfl_dt_s"), ratios=block<double>(data,"aspect_ratio");
    check(times.size()==40 && ratios.size()==40 && times.front()==q.elements[0].dt_cfl_s &&
          ratios.front()==q.elements[0].aspect_ratio,"quality VTU fields");
    cli("--mesh-quality \""+file+"\" --json a.json --export-initial-vtu a.json",1);
    cli("--mesh-quality assembly.inp --export-initial-vtu part/mesh.inc",1);
    write("point.msh","$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n1\n9 2 4 6\n$EndNodes\n"
                      "$Elements\n1\n1 15 0 9\n$EndElements\n");
    cli("--mesh-quality point.msh --export-initial-vtu point.vtu");
    check(block<double>(read("point.vtu"),"Points")==std::vector<double>({2,4,6}),"standalone Gmsh anchor");
}

void benchmark() {
    Model m;
    m.solid=make_bar<double>({50,40,50,0,1.,.8,1.});
    const auto start=std::chrono::steady_clock::now();
    const auto q=inspect_mesh_quality(m);
    const auto ms=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
    check(q.total_elements==100000 && q.top_cfl_bottlenecks.size()==10 &&
          !q.inverted_count && !q.poor_jacobian_count && !q.high_aspect_count,"uniform block quality");
    std::cout<<"100000 Hex8 quality only (ms) "<<ms<<'\n';
}
} // namespace

int main() {
    try {
        Scratch tmp;
        std::cout<<std::setprecision(17);
        cantilevers();
        plastic();
        assembly();
        abaqus_additional_cases();
        rejection();
        gmsh_mixed();
        gmsh_sidecar_cases();
        bottleneck();
        cli_quality();
        benchmark();
        return 0;
    } catch (const std::exception& e) {
        std::cerr<<"M18: "<<e.what()<<'\n';
        return 1;
    }
}
