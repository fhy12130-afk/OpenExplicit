#pragma once

#include "cpu/structural_cpu.hpp"
#include "io/k_reader.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>

namespace m15_deck {

inline void require(bool ok,const char* message) {
    if (!ok) throw std::runtime_error(message);
}

struct Input {
    std::filesystem::path path=std::filesystem::temp_directory_path()/
        ("oe_m15_"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count())+".k");

    ~Input() { std::error_code ec; std::filesystem::remove(path,ec); }

    std::string write(const std::string& cards) const {
        std::ofstream out(path);
        out.exceptions(std::ios::badbit|std::ios::failbit);
        out<<"*KEYWORD\n"<<cards<<"*END\n";
        return path.string();
    }

    void reject(const std::string& cards,const char* reason) const {
        const auto name=write(cards);
        try { (void)fhy::check_k_deck(name); }
        catch (const std::runtime_error& error) {
            if (std::string(error.what()).find(reason)==std::string::npos) throw;
            return;
        }
        throw std::runtime_error(std::string("M15 accepted invalid ")+reason);
    }
};

} // namespace m15_deck

inline void test_m15_deck() {
    using namespace fhy;
    using m15_deck::require;
    const m15_deck::Input file;
    // Sparse NIDs, an unused node, forward references and a thermal material
    // bound by equal MID/TMID rather than by PID or card order.
    const std::string mesh=R"(*NODE
10,0,0,0
20,2,2,2
30,1,0,0
40,0,1,0
50,0,0,1
*ELEMENT_SOLID_TET4
10,11,10,30,40,50
*PART
11,1,9
*SET_NODE_LIST
4
30,40
*SET_SEGMENT
7
10,30,40,40
)";
    const auto mixed=file.write(R"(*CONTROL_SOLUTION
2
*CONTROL_THERMAL_SOLVER
1,1,2,1e-9,8,,
*CONTROL_THERMAL_TIMESTEP
1,.5,.02,.001,.1,10,.5,2
*CONTROL_PORE_FLUID
0,1
*MAT_ADD_PERMEABILITY
11,1e-12,,0,.34,.9,.002,36e9
*MAT_THERMAL_ISOTROPIC
9,2100,2,5,10,20,30,40
1000,2
*MAT_ADD_THERMAL_EXPANSION
11,3,2,0,1.5e-5
*MAT_ADD_THERMAL_DEGRADATION
11,1
*MAT_001
9,2100,1e9,.3
*INITIAL_TEMPERATURE_NODE
10,350
*INITIAL_TEMPERATURE_SET
4,320
*BOUNDARY_TEMPERATURE_NODE
10,0,400
*BOUNDARY_TEMPERATURE_SET
4,2,300,0
*LOAD_THERMAL_CONSTANT_NODE
50,10
*LOAD_THERMAL_VARIABLE_NODE
30,2,20
*BOUNDARY_CONVECTION_SET
7,2,5,0,293
*BOUNDARY_RADIATION_SET
7,1,0,.75,2,300
*INITIAL_PORE_PRESSURE_SET
4,2,1
*BOUNDARY_PORE_PRESSURE_SET
4,2,3,1
*DEFINE_CURVE
1
293,1
800,.5
*DEFINE_CURVE
2
0,1
1,2
*DEFINE_CURVE
3
300,4e-6
500,6e-6
)"+mesh);
    const auto report=check_k_deck(mixed);
    require(report.unsupported_blockers.empty() && report.compat_ignored.empty(),
            "M15 keyword support classification");
    const auto model=load_k_deck<double>(mixed);
    const auto& p=model.multiphysics;
    const auto& mat=p.thermal_material.at(11);
    const auto& soil=p.permeability.at(11);
    require(p.soln==2 && p.ts==1 && p.tip==.5 && p.solver==2 && p.cgtol==1.e-9 &&
            p.gpt==8 && p.eqheat==1 && p.fwork==.9 && p.its==.02 && p.tmin==.001 &&
            p.tmax==.1 && p.dtemp==10 && p.tscp==.5 && scalar_value(p.lcts,.5)==1.5,
            "M15 thermal default and time integration controls");
    require(mat.rho==2100 && mat.cp==1000 && mat.k==2 && mat.t[3]==40 &&
            scalar_value(mat.generation,.5)==7.5 && scalar_value(mat.alpha[0],300)==8.e-6 &&
            scalar_value(mat.alpha[1],400)==1.5e-5 && scalar_value(mat.alpha[2],500)==12.e-6 &&
            scalar_value(mat.modulus,800)==.5 && scalar_value(mat.yield,800)==.5,
            "M15 thermal material and curve multipliers");
    require(p.initial_temp.size()==3 && p.temp_bc.at(1).node==1 &&
            scalar_value(p.temp_bc[1].value,.5)==450 && p.heat.at(0).node==3 &&
            scalar_value(p.heat.at(1).value,.5)==30 && p.surfaces.at(0).count==3 &&
            p.surfaces[0].node[1]==1 && p.surfaces.at(1).radiation &&
            scalar_value(p.surfaces[1].ambient,1)==600,"M15 thermal boundary mapping");
    require(p.pore && p.wtype==1 && p.rho_w==1000 && p.k_w==2.2e9 &&
            soil.perm[1]==1e-12 && soil.perm[2]==0 && soil.ks==36.e9 &&
            soil.visc==.002 && p.initial_pore.at(0).node==1 && p.pore_bc.at(1).node==2 &&
            scalar_value(p.initial_pore[0].value,0)==19620 &&
            scalar_value(p.pore_bc[1].value,1)==58860,"M15 Darcy material and pressure head");

    // A pure thermal problem needs no mechanical material. Uniform source
    // gives dT = q dt/(rho cp) independently of the insulated conductivity.
    const auto path=file.write(mesh+R"(*CONTROL_SOLUTION
1
*MAT_THERMAL_ISOTROPIC
9,2,0,24
3,1
*CONTROL_THERMAL_SOLVER
1,1,1,0,0,1,0
*CONTROL_THERMAL_TIMESTEP
0,1,.125
*CONTROL_TERMINATION
.5
*INITIAL_TEMPERATURE_NODE
10,300
30,300
40,300
50,300
)");
    const auto pure=load_k_deck<double>(path);
    const auto state=solve_structural_cpu(pure).state;
    require(pure.multiphysics.fwork==0 && state.node_temp.size()==4 &&
            state.node_pore_pressure.empty() && state.step.step==4,"M15 thermal-only dispatch");
    for (double t:state.node_temp) require(std::abs(t-302)<1.e-10,"M15 thermal-only source");

    file.reject("*CONTROL_SOLUTION\n3\n","SOLN");
    file.reject("*CONTROL_THERMAL_TIMESTEP\n0,.25,.05\n","TIP");
    file.reject("*CONTROL_THERMAL_SOLVER\n1,1,2,1.e-9,0,1,1.05\n","FWORK");
    file.reject("*MAT_THERMAL_ISOTROPIC\n1,10\n0,1\n","thermal material");
    file.reject("*MAT_ADD_PERMEABILITY\n1,1,,,0.3,1.01\n","Biot");
    file.reject(mesh+"*CONTROL_SOLUTION\n1\n*MAT_THERMAL_ISOTROPIC\n9,1\n1,1\n"
                "*BOUNDARY_TEMPERATURE_NODE\n20,0,300\n","outside active solid");
    for (const auto* name:{"m15_fire_column.k","m15_terzaghi_consolidation.k"}) {
        const auto example=(std::filesystem::path(M15_EXAMPLES)/name).string();
        const auto r=check_k_deck(example);
        require(r.unsupported_blockers.empty() && r.compat_ignored.empty(),"M15 example keyword support");
        const auto parsed=load_k_deck<float>(example);
        const auto& c=parsed.multiphysics;
        require(c.pore ? c.pore_bc.size()==4 && c.permeability.count(1)==1 :
                c.soln==2 && c.surfaces.size()==64 && c.thermal_material.at(1).cp==600,
                "M15 example binding");
    }
}
