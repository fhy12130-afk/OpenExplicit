#pragma once

#include "cpu/structural_cpu.hpp"
#include "io/abaqus_reader.hpp"
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#ifndef _WIN32
#include <sys/wait.h>
#endif

namespace m22_abaqus {
using namespace fhy;
namespace fs=std::filesystem;

inline void expect(bool ok,const char* message) {
    if (!ok) throw std::runtime_error(message);
}

struct Deck {
    fs::path path=fs::temp_directory_path()/("m22_abaqus_"+std::to_string(
        std::chrono::steady_clock::now().time_since_epoch().count())+".inp");
    ~Deck() {
        std::error_code ec;
        fs::remove(path,ec);
    }
    void write(const std::string& data) const {
        std::ofstream out(path);
        out<<data;
        out.close();
        expect(bool(out),"Cannot write Abaqus test deck");
    }
    StructuralModel<double> read(const std::string& data) const {
        write(data);
        return load_abaqus_deck<double>(path.string());
    }
    void check(int expected,bool solve=false) const {
        const auto command=std::string("\"")+M22_CLI+(solve ? "\" --deck \"" : "\" --check-deck \"")+
                           path.string()+(solve ? "\"" : "\" --json");
#ifdef _WIN32
        const int code=std::system(("\""+command+"\"").c_str());
#else
        const int status=std::system(command.c_str());
        const int code=status>=0 && WIFEXITED(status) ? WEXITSTATUS(status) : -1;
#endif
        expect(code==expected,"Unexpected Abaqus CLI exit code");
    }
};

inline std::string cube(const std::string& type="C3D8") {
    return "*Node,Nset=All\n1,0,0,0\n2,1,0,0\n3,1,1,0\n4,0,1,0\n5,0,0,1\n6,1,0,1\n7,1,1,1\n8,0,1,1\n"
           "*Element,Type="+type+",Elset=A\n1,1,2,3,4,5,6,7,8\n*Solid Section,Elset=A,Material=A\n"
           "*Nset,Nset=Top\n5,6,7,8\n*Material,Name=A\n*Density\n1\n";
}

inline void hyperelastic(const Deck& deck) {
    const char* laws[]={"NEO HOOKE\n3,0","MOONEY-RIVLIN\n3,2,.01","OGDEN,N=1\n6,1.5,.01",
                        "OGDEN,N=2\n6,1.5,2,-4,.01,.1","OGDEN,N=3\n6,1.5,2,-4,1,3,.01,.1,\n.2"};
    double max_error=0;
    for (int n=0;n<5;++n) {
        const auto m=deck.read(cube()+"*Hyperelastic,"+laws[n]+"\n");
        const auto& r=m.cfg.extended().rubber;
        expect(r.n==std::max(0,n-1),"Abaqus hyperelastic type/order");
        expect(n ? r.bulk==200 : std::abs(m.cfg.poisson-.495)<1.e-14,"D1 to bulk conversion");
        for (double l:{.7,1.4}) {
            const double t=1/std::sqrt(l);
            const double f[]={l,0,0,0,t,0,0,0,t};
            double stress[6]{};
            expect(rubber_stress(r,f,stress),"Abaqus hyperelastic stress");
            const auto ogden=[&](double mu,double a) {
                return 2*mu/a*(std::pow(l,a)-std::pow(l,-.5*a));
            };
            const double exact=n<2 ? 2*(3+(n?2/l:0))*(l*l-1/l) :
                ogden(6,1.5)+(n>=3?ogden(2,-4):0)+(n==4?ogden(1,3):0);
            const double error=std::abs((stress[0]-stress[1])/exact-1);
            expect(error<1.e-6,"Uniaxial stretch/compression stress");
            max_error=std::max(max_error,error);
        }
        if (n<2) {
            const double f[]={1,.3,0,0,1,0,0,0,1};
            double s[6]{};
            expect(rubber_stress(r,f,s) && std::abs(s[3]-.6*(n?5:3))<1.e-12,"Rubber simple shear");
        }
        if (n==4) {
            const double f[]={1.2,0,0,0,1,0,0,0,1};
            double s[6]{},c[6][6]{};
            const double pressure=200*.2+40*std::pow(.2,3)+30*std::pow(.2,5);
            expect(rubber_stress(r,f,s) && std::abs((s[0]+s[1]+s[2])/3-pressure)<1.e-12,
                   "Ogden D2 and D3 pressure");
            const double plus[]={1.2000012,0,0,0,1,0,0,0,1},minus[]={1.1999988,0,0,0,1,0,0,0,1};
            double hi[6]{},lo[6]{};
            expect(rubber_tangent(r,f,c) && rubber_stress(r,plus,hi) && rubber_stress(r,minus,lo) &&
                   std::abs(c[0][0]-((hi[0]-lo[0])/2.e-6-s[0]))<1.e-6 &&
                   std::abs((rubber_energy(r,plus)-rubber_energy(r,minus))/2.4e-6-s[0])<1.e-6,
                   "Ogden pressure energy and tangent consistency");
            const Material<double> material(m.cfg);
            const double bulk=200+120*.04+150*.0016;
            const double speed=dispatch_detail::rubber_speed(material,r,1.2);
            expect(std::abs(speed*speed-(1.44*bulk+4*9./3))<1.e-10,"Ogden volumetric wave speed");
        }
    }
    std::cout<<"Abaqus axial stress max relative error "<<max_error<<'\n';
}

inline void stages(const Deck& deck) {
    const auto m=load_abaqus_deck<double>((fs::path(M22_EXAMPLES)/"m22_abaqus_multistep_contact.inp").string());
    expect(m.preload && m.preload->implicit.imflag==1 && !m.implicit.enabled && m.contacts.size()==2 &&
           m.contacts[0].kind==ContactKind::TiedSurface && m.contacts[1].kind==ContactKind::Surface &&
           m.contacts[1].fs==.25 && m.contacts[1].fd==.25,"Static preload and friction pair");
    const auto r=solve_structural_cpu(m);
    const auto& s=r.state;
    expect(s.unified.implicit_steps>0 && s.step.step>s.unified.implicit_steps &&
           std::abs(s.step.time-1.001)<1.e-12 && s.solid_state.at(1).stress[2]<0 &&
           r.peak_contact_force.at(0).z>0 && r.peak_contact_force.at(1).z>0,"Contact across static/explicit switch");
    std::cout<<"Abaqus bearing stress "<<s.solid_state.at(1).stress[2]<<" Pa, peak contact "
             <<r.peak_contact_force.at(1).z<<" N\n";
    const auto preload=cube()+"*Elastic\n100,.3\n*Amplitude,Name=Local,Time=Step Time\n0,0,2,2\n"
        "*Amplitude,Name=Global,Time=Total Time\n0,0,2,4\n*Boundary\nAll,1,2\n"
        "*Step\n*Static\n.1,1\n*Boundary\n1,3\n*Cload,Amplitude=Local\nTop,3,4\n"
        "*Cload,Amplitude=Global\n2,3,2\n*Dload\n1,P1,2\n1,P3,3\n*End Step\n"
        "*Step\n*Dynamic,Explicit\n,.5\n";
    const auto mod=deck.read(preload+"*Boundary,Amplitude=Local\n5,1,1,.1\n*Cload,Op=Mod,Amplitude=Local\n"
        "5,3,5\n*Dload,Amplitude=Global\n1,P1,4\n*End Step\n");
    expect(mod.applied.nodes.size()==5 && mod.applied.faces.size()==2 && mod.solid_bc.at(4)==FixY &&
           mod.solid_bc.at(0)==7 && std::abs(scalar_value(mod.solid_motion.at(0).displacement,1.25)-.025)<1.e-14,
           "OP=MOD inherited set override");
    for (const auto& load:mod.applied.nodes) {
        const double value=load.scale*scalar_value(mod.applied.curves.at(load.history),1.25);
        expect(value==(load.node==4 ? 1.25 : load.node==1 ? 5 : 4),"Local and total amplitude clocks");
    }
    const auto reset=deck.read(preload+"*Boundary,Op=New\n6,1\n*Cload,Op=New\n8,3,1\n"
        "*Dload,Op=New\n*End Step\n");
    expect(reset.applied.nodes.size()==1 && reset.applied.faces.empty() && reset.solid_bc.at(5)==1 &&
           !reset.solid_bc.at(0) && reset.preload->applied.faces.size()==2,"OP=NEW independent reset");
    auto mode=[&](int force) {
        const auto beam=deck.read("*Node\n1,0,0,0\n2,1,0,0\n*Element,Type=B31,Elset=Bar\n1,1,2\n"
            "*Material,Name=Steel\n*Elastic\n2e11,.3\n*Density\n7850\n"
            "*Beam Section,Section=RECT,Elset=Bar,Material=Steel\n.1,.05\n0,1,0\n*Boundary\n1,Encastre\n"
            "*Step,NLGEOM=Yes\n*Static\n.25,1.\n*Cload\n2,1,"+std::to_string(force)+
            "\n*End Step\n*Step,Perturbation\n*Frequency\n2\n*End Step\n");
        const auto result=solve_structural_cpu(beam);
        expect(result.state.unified.implicit_steps && result.modes.size()==2,"Preloaded modal extraction");
        return result.modes[0].frequency;
    };
    const double low=mode(-200000),base=mode(0),high=mode(200000);
    expect(low<base && high>base,"Geometric stiffness in compression and tension");
    std::cout<<"Abaqus compression, unloaded, tension frequencies "<<low<<", "<<base<<", "<<high<<" Hz\n";
    const std::string loaded_bar="*Node\n1,0,0,0\n2,1,0,0\n*Element,Type=T3D2,Elset=Bar\n1,1,2\n"
        "*Material,Name=A\n*Elastic\n100,0\n*Density\n1\n*Solid Section,Material=A,Elset=Bar\n1\n"
        "*Boundary\n1,1,3\n2,2,3\n*Step\n*Static\n.25,1.\n*Cload\n2,1,.5\n*End Step\n";
    const auto moving=deck.read(loaded_bar+
        "*Step\n*Dynamic,Explicit\n.01,.1\n*Boundary,Type=Velocity\n2,1,1,.03\n*End Step\n");
    const auto initial=solve_structural_cpu(*moving.preload).state;
    const auto final=solve_structural_cpu(moving).state;
    expect(initial.beam_u.at(1).x>0 && std::abs(final.beam_u.at(1).x-initial.beam_u.at(1).x-.003)<1.e-12,
           "Explicit velocity starts at the static displacement");
    const auto bar=deck.read(loaded_bar+
        "*Step,NLGEOM=Yes\n*Static,Riks\n.01,.1,1.e-6,.01\n*Cload\n2,1,1.\n*End Step\n");
    const auto a=solve_structural_cpu(bar).state;
    expect(a.unified.arc && std::abs(a.step.time-1.1)<1.e-12 && a.unified.load_factor>0 &&
           std::abs(100*a.beam_u.at(1).x-.5*(1+a.unified.load_factor))<1.e-7,"Riks dead + proportional load");
    auto partial=bar;
    partial.implicit.lsmtp=3;
    const auto midway=solve_structural_cpu(partial).state;
    expect(midway.unified.preload_steps==initial.unified.implicit_steps &&
           midway.unified.implicit_steps==midway.unified.preload_steps+3,"Separate Riks increment budget");
    save_structural_checkpoint(deck.path.string(),midway);
    const auto snapshot=load_structural_checkpoint(deck.path.string(),bar);
    const auto resumed=solve_structural_cpu(bar,&snapshot).state;
    expect(resumed.unified.arc_dead==a.unified.arc_dead &&
           std::abs(resumed.unified.load_factor-a.unified.load_factor)<1.e-12 &&
           std::abs(resumed.beam_u.at(1).x-a.beam_u.at(1).x)<1.e-12,"Riks restart retains static preload");
}

inline void thermal(const Deck& deck) {
    for (const bool coupled:{false,true}) {
        const auto m=deck.read(cube(coupled?"C3D8T":"DC3D8")+(coupled?"*Elastic\n1000,.25\n":"")+
            "*Specific Heat\n2\n*Conductivity\n1\n*Expansion\n1.e-5\n*Damping,Alpha=.01,Beta=.001\n"
            "*Initial Conditions,Type=Temperature\nAll,300\n*Amplitude,Name=Warm\n0,.75,1,1\n"+
            (coupled?"*Boundary\nAll,1,3\n*Step\n*Coupled Temperature-Displacement\n":"*Step\n*Heat Transfer\n")+
            ".1,1,.1,.1\n*Temperature,Amplitude=Warm\nTop,400\n*End Step\n");
        expect(m.cfg.rayleigh_alpha==.01 && m.cfg.rayleigh_beta==.001 && m.multiphysics.soln==(coupled?2:1),
               "Abaqus thermal and Rayleigh controls");
        const auto s=solve_structural_cpu(m).state;
        const double bottom=s.node_temp.at(0);
        expect(s.node_temp.at(7)==400 && bottom>300 && bottom<400,"Transient thermal diffusion");
        const double stress=coupled ? -1000*1.e-5*(bottom+400-600) : 0;
        expect(std::abs(s.solid_state.at(0).stress[2]-stress)<1.e-7,"Thermal restraint stress");
        if (coupled) deck.check(0);
    }
    const auto rubber=deck.read(cube("C3D8T")+"*Hyperelastic,Neo Hooke\n3,.01\n*Expansion\n1.e-5\n"
        "*Conductivity\n1\n*Specific Heat\n2\n*Initial Conditions,Type=Temperature\nAll,300\n"
        "*Boundary\nAll,1,3\n*Step\n*Coupled Temperature-Displacement\n.5,1\n"
        "*Boundary\nAll,11,11,400\n*End Step\n");
    const auto heated=solve_structural_cpu(rubber).state;
    expect(std::abs(heated.solid_state.at(0).stress[0]-200*std::expm1(-.003))<1.e-10,
           "Thermal stretch in total-deformation rubber");
}

inline void restrictions(const Deck& deck) {
    const std::string preload="*Step\n*Static\n*End Step\n";
    const std::string explicit_step="*Step\n*Dynamic,Explicit\n,.1\n*End Step\n";
    deck.write(preload+explicit_step+explicit_step);
    deck.check(2);
    deck.check(2,true);
    for (const auto& data:std::vector<std::string>{explicit_step+"*Step\n*Buckle\n1\n*End Step\n",
             preload+"*Step\n*Frequency\n1\n*Cload\n2,1,1\n*End Step\n",
             preload+"*Step\n*Static,Riks\n.1,1\n*Boundary\n1,1,1,.1\n*End Step\n",
             "*Step\n*Static\n*Boundary,Type=Velocity\n1,1,1,.1\n*End Step\n"+explicit_step,
             "*Step\n*Static\n*Dload\n,GRAV,1,0,0,1\n,GRAV,2,0,1,0\n*End Step\n",
             "*Step\n*Static\n*Dload\nA,GRAV,1,0,0,1\n*End Step\n*Step\n*Dynamic,Explicit\n,.1\n"
             "*Dload\nB,GRAV,1,0,1,0\n*End Step\n",
             preload+preload,"*Hyperelastic,Ogden,N=4\n1,2,3\n","*Hyperelastic,Neo Hooke,Test Data Input\n",
             "*Surface,Name=Bad,Type=Segment\n","*Friction\n.1,.2\n","*Conductivity,Type=Ortho\n1,2,3\n",
             "*Damping,Structural=.1\n","*Boundary,Op=Erase\n1,2\n"}) {
        deck.write(data);
        expect(!check_abaqus_deck(deck.path.string()).unsupported_blockers.empty(),"Unsupported Abaqus case accepted");
    }
    const auto m=deck.read("*Node\n1,0,0,0\n2,1,0,0\n3,0,1,0\n4,0,0,1\n5,1,0,1\n6,0,1,1\n"
        "*Element,Type=S3,Elset=Skin\n1,1,2,3\n2,4,5,6\n*Material,Name=A\n*Density\n1\n*Elastic\n100,.3\n"
        "*Shell Section,Elset=Skin,Material=A\n.01\n*Surface,Type=Element,Name=Neg\n2,SNEG\n"
        "*Surface,Name=Pos\n1,SPOS\n*Surface,Type=Node,Name=Nodes\n1,1\n*TIE,NAME=T\nNodes,Neg\n"
        "*Surface Interaction,Name=I\n*Contact Pair,Interaction=I\nNeg,Pos\n");
    expect(m.contacts[0].kind==ContactKind::TiedNodes && m.contacts[0].slave_nodes.at(0).body==-2 &&
           m.contacts[0].master_faces.at(0).p[1].node==5 && m.contacts[1].master_faces.at(0).p[1].node==1,
           "Nodal tie and triangular SPOS/SNEG winding");
}
} // namespace m22_abaqus

inline void test_m22_abaqus() {
    using namespace m22_abaqus;
    const Deck deck;
    hyperelastic(deck);
    stages(deck);
    thermal(deck);
    restrictions(deck);
}
