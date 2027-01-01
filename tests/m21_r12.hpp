#pragma once

#include "cpu/structural_cpu.hpp"
#include "io/database_writer.hpp"
#include "io/gmsh_config.hpp"
#include "m13_deck_cases.hpp"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace m21_r12 {
using namespace fhy;

inline void require(bool ok,const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}

inline void cards() {
    const m13_deck::Fixture file;
    for (const auto* options:{"LONG=S","MEMORY=100M"}) {
        std::ofstream out(file.path);
        out.exceptions(std::ios::badbit|std::ios::failbit);
        out<<"*KEYWORD "<<options<<"\n*DATABASE_TPRINT\n1\n*END\n";
        out.close();
        const auto report=check_k_deck(file.path.string());
        require(report.supported.count("*KEYWORD")==1 &&
                report.compat_ignored.count("*DATABASE_TPRINT")==1 &&
                report.unsupported_blockers.empty(),std::string("R12 *KEYWORD ")+options);
    }

    const std::string soil="*PART\n1,1,1\n*MAT_173\n1,1800,2.5e7,.3,,.5235988,3.e4,.1745329\n";
    const auto cutoff=[&](const char* row) {
        return file.load(soil+row+"\n").cfg.extended().geo.tval;
    };
    const auto apex=cutoff("");
    require(apex<0 && cutoff("0,0,0,0,0,0,0,0")==apex &&
            cutoff("0,0,0,0,0,0,0,0\n0,0,0,0,0,0,0,1")==apex &&
            cutoff("0,0")==0 && cutoff("0,500,0,0,0,0,0,0")==0 &&
            cutoff("1000,0,0,0,0,0,0,0")==1000,"R12 MAT_173 continuation and TVAL");
    file.reject(soil+"0,0,0,0,0,0,0,0\n0,0,0,0,0,0,0,2\n","MAT_173 Card 3");
}

// Use GLSTAT's own energy accounting. Cycle sampling for the SSI peak
// leaves both the implicit switch time and explicit CFL grid unchanged.
struct Trace final : StructuralOutput<double> {
    database_detail::Samples<double> samples;
    double initial_ke=0,peak_x=0;
    explicit Trace(const StructuralModel<double>& m,bool peak) : samples(m) {
        schedule.enabled=OutputSchedule::plot;
        if (peak) schedule.every[8]=1;
    }
    void append(const StructuralState<double>& s,const std::vector<SectionForce>&,unsigned) override {
        if (!s.step.step) initial_ke=samples.energy(s).all.ke;
        if (schedule.every[8]) for (const auto& u:s.solid_u)
            peak_x=std::max(peak_x,u.x);
    }
};

inline void regression(const char* cli,const gmsh_detail::Json& refs,const std::string& name) {
    const auto& ref=refs.get(name);
    const std::string path=std::string(M21_EXAMPLES)+"/"+name+".k";
    const std::string cmd=std::string("\"")+cli+"\" --check-deck \""+path+"\"";
#ifdef _WIN32
    const int status=std::system(("\""+cmd+" >NUL\"").c_str());
#else
    const int status=std::system((cmd+" >/dev/null").c_str());
#endif
    require(status==0,name+" --check-deck failed");
    auto m=load_k_deck<double>(path);
    m.database.enabled=true;
    m.cfg.threads=2;
    Trace trace(m,name=="m13_geotech_ssi");
    const auto result=solve_structural_cpu_stream<double>(m,nullptr,&trace);
    const auto& s=result.state;
    const auto energy=trace.samples.energy(s);
    require(s.step.time==m.cfg.tend,name+" did not reach termination");
    const auto relative=[&](const char* key,double actual,double limit) {
        const double target=ref.get(key).num();
        const double error=std::abs(actual-target)/std::abs(target);
        std::ostringstream line;
        line<<std::setprecision(15)<<name<<' '<<key<<" FP64 "<<actual<<" R12 "<<target
            <<" error "<<100*error<<"% (limit "<<100*limit<<"%)";
        require(error<=limit,line.str());
        std::cout<<line.str()<<'\n';
    };
    if (name=="m13_taylor_jc") {
        double length=0;
        for (int i=0;i<m.solid.node_count();++i)
            length=std::max(length,m.solid.Z0[i]+s.solid_u[i].z);
        relative("L_over_L0",length/.0324,.02);
        relative("glstat_internal_energy_end",energy.all.ie,.02);
        relative("glstat_kinetic_energy_init",trace.initial_ke,.001);
    } else if (name=="m13_geotech_ssi") {
        relative("ux_peak_max",trace.peak_x,.015);
        relative("glstat_kinetic_energy_end",energy.all.ke,.03);
    } else if (name=="m14_lrb_rubber") {
        relative("glstat_internal_energy_end",energy.all.ie,.002);
        relative("glstat_external_work_end",energy.work,.002);
    } else if (name=="m14_cfrp_impact") {
        const auto& striker=s.rigid_bodies.at(0);
        relative("rbdout_global_vz_end",striker.v_cm.z,.02);
        relative("rbdout_global_dz_end",striker.u_cm.z,.015);
        require(s.shell_alive.size()==64 && std::count(s.shell_alive.begin(),s.shell_alive.end(),0)==4,
                "Expected four failed central CFRP shells");
    } else if (name=="m15_thermal_bar") {
        require(s.node_temp.size()==12 && m.solid_node_ids.at(8)==9,"Thermal bar node mapping");
        relative("T_end_min",*std::min_element(s.node_temp.begin(),s.node_temp.end()),.0001);
        relative("dz9_end",s.solid_u.at(8).z,.001);
        std::cout<<name<<" glstat_internal_energy_end FP64 "<<energy.all.ie
                 <<" R12 "<<ref.get("glstat_internal_energy_end").num()<<'\n';
        require(std::abs(energy.all.ie)<1.e-6,"Free thermal expansion stores mechanical energy");
    }
}
} // namespace m21_r12

inline void run_m21_r12(const char* cli) {
    m21_r12::cards();
    const auto refs=fhy::gmsh_detail::JsonParser().parse(M21_REFS);
    for (const auto* name:{"m13_taylor_jc","m13_geotech_ssi","m14_lrb_rubber",
                           "m14_cfrp_impact","m15_thermal_bar"})
        m21_r12::regression(cli,refs,name);
}
