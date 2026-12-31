#pragma once

#include "cpu/structural_cpu.hpp"
#include "io/k_reader.hpp"
#include "io/output_writer.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace m9_database {

inline void require(bool ok,const std::string& message) {
    if (!ok) throw std::runtime_error("M9 databases: "+message);
}

inline void same(double actual,double expected,const char* field) {
    require(std::abs(actual-expected)<=1.e-11*std::max(1.,std::abs(expected)),field);
}

struct Row {
    std::vector<double> numbers;
    std::string label;
    double operator[](std::size_t i) const { return numbers.at(i); }

    template<class T>
    void compare(std::size_t column,fhy::Vec<T> v,const char* field) const {
        same(numbers.at(column),v.x,field);
        same(numbers.at(column+1),v.y,field);
        same(numbers.at(column+2),v.z,field);
    }
};

// The impact deck writes all eight tables every 20 cycles from step 0
// through step 200. Keep the expected schemas independent of the writer.
inline std::vector<Row> table(const std::filesystem::path& dir,const std::string& name,
                              const std::string& fields,std::size_t stride) {
    std::ifstream input(dir/(name+".csv"));
    std::string line;
    require(std::getline(input,line) && line=="step,time_s,"+fields,name+" header");
    const auto width=3+std::size_t(std::count(fields.begin(),fields.end(),','));
    std::vector<Row> rows;
    while (std::getline(input,line)) {
        std::istringstream stream(line);
        Row row;
        std::string field;
        while (std::getline(stream,field,',')) {
            double x=0;
            if ((name=="rcforc" || name=="elout") && row.numbers.size()==3) row.label=field;
            else {
                std::size_t parsed=0;
                x=std::stod(field,&parsed);
                require(parsed==field.size() && std::isfinite(x),name+" bad number");
            }
            row.numbers.push_back(x);
        }
        const double cycle=20.*double(rows.size()/stride);
        require(!line.empty() && line.back()!=',' && row.numbers.size()==width &&
                row[0]==cycle && std::abs(row[1]-cycle*1.e-7)<1.e-18,name+" width or cadence");
        rows.push_back(std::move(row));
    }
    require(rows.size()==11*stride,name+" row count");
    return rows;
}

template<class T>
void check(const std::filesystem::path& dir,const fhy::StructuralModel<T>& m,
           const fhy::StructuralResult<T>& result) {
    const auto gl=table(dir,"glstat","dt_s,kinetic_energy_j,internal_energy_j,hourglass_energy_j,"
        "spring_damper_energy_j,contact_sliding_energy_j,external_work_j,total_energy_j,energy_ratio,added_mass_kg",1);
    const auto mat=table(dir,"matsum","part_id,kinetic_energy_j,internal_energy_j,hourglass_energy_j,"
        "px_ns,py_ns,pz_ns,eroded_count",7);
    const auto spc=table(dir,"spcforc","set_id,fx_n,fy_n,fz_n,mx_nm,my_nm,mz_nm",2);
    const auto rc=table(dir,"rcforc","contact_id,side,fx_n,fy_n,fz_n,fn_n,ft_n",2);
    const auto rb=table(dir,"rbdout","rigid_pid,ux_m,uy_m,uz_m,vx_ms,vy_ms,vz_ms,rx_rad,ry_rad,rz_rad,"
        "wx_rads,wy_rads,wz_rads,fx_n,fy_n,fz_n,mx_nm,my_nm,mz_nm",1);
    const auto nod=table(dir,"nodout","nid,ux_m,uy_m,uz_m,vx_ms,vy_ms,vz_ms",3);
    const auto sec=table(dir,"secforc","secid,fx_n,fy_n,fz_n,normal_force_n,concrete_axial_n,rebar_axial_n",1);
    const auto el=table(dir,"elout","eid,domain,sxx_pa,syy_pa,szz_pa,sxy_pa,syz_pa,szx_pa,epsp_or_dmg,axial_force_n",5);

    // A 20 mm rigid steel cube enters at (1,0,-10) m/s. The support does
    // no work and the two sides of the impact exchange internal impulses.
    const double e0=.5*7850*.02*.02*.02*101;
    same(gl.front()[3],e0,"incident kinetic energy");
    const int pid[]={1,2,4,5,6,7,8};
    const int eid[]={1,40,60,70,50};
    const char* const domain[]={"solid","solid","beam","beam","shell"};
    for (std::size_t i=0; i<gl.size(); ++i) {
        const auto& g=gl[i];
        const double total=g[3]+g[4]+g[5]+g[6]+g[7];
        same(g[9],total,"GLSTAT total energy");
        same(g[10],total/(e0+g[8]),"GLSTAT ratio");
        require(std::abs(total-g[8]-e0)<.02*std::max(e0,total),"energy drift over 2%");
        require(std::abs(g[8])<1.e-7 && g[11]==0,"spurious work or added mass");
        require(std::abs(g[2]-(i ? 1.e-7 : 0.))<1.e-18,"GLSTAT dt");
        double sum[3]{};
        for (std::size_t j=0; j<7; ++j) {
            const auto& part=mat[7*i+j];
            require(part[2]==pid[j] && part[9]==0,"MATSUM PID or erosion");
            for (std::size_t k=0; k<3; ++k) sum[k]+=part[3+k];
        }
        for (std::size_t k=0; k<3; ++k)
            require(std::abs(sum[k]-g[3+k])<1.e-9,"MATSUM and GLSTAT disagree");

        const auto& slave=rc[2*i];
        const auto& master=rc[2*i+1];
        require(slave[2]==19 && master[2]==19 && slave.label=="slave" && master.label=="master",
                "RCFORC CID or side");
        for (std::size_t j=4; j<7; ++j) {
            require(slave[j]+master[j]==0,"unbalanced contact");
            same(slave[j],rb[i][11+j],"RCFORC slave vs rigid wrench");
        }
        require(spc[2*i][2]==0 && spc[2*i+1][2]==21,"SPCFORC set IDs");
        for (std::size_t k=3; k<9; ++k) same(spc[2*i][k],spc[2*i+1][k],"SPCFORC total");
        require(rb[i][2]==2 && sec[i][2]==31,"RBDOUT PID or SECFORC ID");
        same(sec[i][5],sec[i][6],"section normal projection");
        same(sec[i][6],sec[i][7]+sec[i][8],"section decomposition");
        require(nod[3*i][2]==1 && nod[3*i+1][2]==5 && nod[3*i+2][2]==9,"history node/set union");
        for (std::size_t j=0; j<5; ++j)
            require(el[5*i+j][2]==eid[j] && el[5*i+j].label==domain[j],"ELOUT selection");
    }
    require(gl.back()[4]>0 && gl.back()[6]>0 && gl.back()[7]>0 &&
            rc.back()[7]>0 && rc.back()[8]>0,"inactive impact or missing diagnostics");

    const auto& s=result.state;
    const auto& b=s.rigid_bodies.at(0);
    rb.back().compare(3,b.u_cm,"rigid displacement");
    rb.back().compare(6,b.v_cm,"rigid velocity");
    rb.back().compare(9,b.angle,"rigid rotation");
    rb.back().compare(12,b.omega,"rigid spin");
    rb.back().compare(15,b.force,"rigid resultant");
    rb.back().compare(18,b.moment,"rigid moment");
    rc[rc.size()-2].compare(4,s.contact_resultants.at(0),"contact resultant");
    for (std::size_t j=0; j<2; ++j) {
        const auto& row=nod[nod.size()-3+j];
        row.compare(3,s.solid_u.at(j*4),"NODOUT displacement");
        row.compare(6,s.solid_v.at(j*4),"NODOUT velocity");
    }
    using V=fhy::Vec<double>;
    using fhy::structural_detail::rigid_detail::fp64;
    const V arm{-.01,-.01,-.01};
    const V turned=fhy::structural_detail::rigid_detail::rotate(b.q,arm);
    nod.back().compare(3,b.u_cm+(turned-arm),"rigid point displacement");
    nod.back().compare(6,b.v_cm+cross(b.omega,turned),"rigid point velocity");

    // Each shared support appears once in the assembled solid force.
    V force{}, moment{};
    for (int j=0; j<4; ++j) {
        const V x{m.solid.X0.at(j),m.solid.Y0.at(j),m.solid.Z0.at(j)};
        const auto f=fp64(s.solid_force.at(j));
        force=force+f;
        moment=moment+cross(x,f)+fp64(s.beam_moment.at(j));
    }
    spc.back().compare(3,force,"support resultant");
    spc.back().compare(6,moment,"support moment");
    const auto& cut=result.samples.back().sections.at(0);
    sec.back().compare(3,cut.force,"section vector");
    same(sec.back()[7],cut.concrete_axial_force,"concrete cut");
    same(sec.back()[8],cut.rebar_axial_force,"rebar cut");

    for (std::size_t j=0; j<2; ++j) {
        const auto& solid=el[el.size()-5+j];
        for (int k=0; k<6; ++k) same(solid[4+k],s.solid_state.at(j).stress[k],"solid stress");
        const auto& bar=el[el.size()-3+j];
        const int count=j ? 1 : 4;
        V stress{};
        for (int k=0; k<count; ++k) stress=stress+fp64(s.beam_state.at(j).point(k).stress)*(1./count);
        same(bar[4],stress.x,"beam stress");
        same(bar[7],stress.y,"beam xy");
        same(bar[9],stress.z,"beam zx");
        same(bar[11],stress.x*m.beams.at(j).mat.area(),"axial force");
    }
    const auto& ip=s.shell_state.at(0).ip;
    for (int j=0; j<6; ++j) {
        const double stress=(5.*ip[0].stress[j]+8.*ip[1].stress[j]+5.*ip[2].stress[j])/18.;
        same(el.back()[4+j],stress,"shell layer average");
    }
}

// The fast platen path accepts either ordering of the contact pair.
// Swapping SSID and MSID must swap the two output vectors.
inline void plate_sides(const std::filesystem::path& dir) {
    using namespace fhy;
    const auto deck=dir/"plate.k";
    for (int slave=0; slave<2; ++slave) {
        std::ofstream(deck) << R"(*KEYWORD
*MAT_ELASTIC
1,7850,2e11,.3
*MAT_RIGID
10,7850,2e11,.3
1,6,7
*PART
10,1,10
*PART
2,1,1
*NODE
1,0,0,0
2,1,0,0
3,1,1,0
4,0,1,0
5,0,0,1
6,1,0,1
7,1,1,1
8,0,1,1
9,1,2,0
10,0,2,0
11,1,2,1
12,0,2,1
13,0,1,0
14,1,1,0
15,0,1,1
16,1,1,1
*ELEMENT_SOLID
92,10,13,14,9,10,15,16,11,12
68,2,1,2,3,4,5,6,7,8
*CONTACT_AUTOMATIC_SURFACE_TO_SURFACE_ID
25,Plate
)" << (slave ? "10,2,3,3\n" : "2,10,3,3\n") << R"(.4,0,0,0,15
1,1
1,.08
*BOUNDARY_PRESCRIBED_MOTION_RIGID
10,2,0,10,-2
*DEFINE_CURVE
10
0,1
1,1
*CONTROL_TIMESTEP
1e-6
*CONTROL_TERMINATION
0,15
*END
)";
        auto m=load_k_deck<double>(deck.string());
        OutputOptions options;
        options.db_dir=(dir/"plate_db").string();
        StructuralWriter<double> writer(m,options);
        const auto run=solve_structural_cpu_stream<double>(m,nullptr,&writer);
        writer.close();
        const auto f=run.state.contact.plate.force.y;
        require(m.contact && f>0,"Expected an active platen");
        std::ifstream input(dir/"plate_db"/"rcforc.csv");
        std::string line;
        int sides=0;
        while (std::getline(input,line)) {
            if (line.find("15,")!=0) continue;
            std::istringstream row(line);
            std::string field;
            for (int j=0; j<4; ++j) std::getline(row,field,',');
            const bool on_plate=(field=="slave")==bool(slave);
            std::getline(row,field,',');
            std::getline(row,field,',');
            same(std::stod(field),on_plate ? f : -f,"Platen RCFORC side");
            ++sides;
        }
        require(sides==2,"Platen RCFORC rows");
    }
}

} // namespace m9_database
