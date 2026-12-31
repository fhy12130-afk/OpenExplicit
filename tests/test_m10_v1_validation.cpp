#ifndef FHY_V1_MATRIX_DIR
// Without generated decks exercise the case04 rigid kernel directly. This
// subset also builds standalone on drivers whose default predates C++17.
#include "common/rigid_body.hpp"
#include <cmath>
#include <iostream>

int main() {
    using namespace fhy;
    using namespace fhy::structural_detail::rigid_detail;
    std::cout << "No generated matrix. Running the case04 rigid-body subset.\n";
    Properties body;
    // Each arm has two identical bricks, with mass lumped to the corners.
    const double mx=7800*.20*.10*.08, my=7800*.08*.16*.12;
    body.mass=mx+my;
    const V a{.10,.05,.04}, b{.04,.18,.06};
    body.center=(a*mx+b*my)*(1/body.mass);
    const auto arm=[&](double mass,V center,V half,int split_axis) {
        const auto r=center-body.center;
        const double xx=r.x*r.x+half.x*half.x*(split_axis==0 ? .5 : 1.);
        const double yy=r.y*r.y+half.y*half.y*(split_axis==1 ? .5 : 1.);
        const double zz=r.z*r.z+half.z*half.z;
        body.J.xx+=mass*(yy+zz);
        body.J.yy+=mass*(xx+zz);
        body.J.zz+=mass*(xx+yy);
        body.J.xy-=mass*r.x*r.y;
        body.J.xz-=mass*r.x*r.z;
        body.J.yz-=mass*r.y*r.z;
    };
    arm(mx,a,{.10,.05,.04},0);
    arm(my,b,{.04,.08,.06},1);
    body.inv=body.J.inverse();
    RigidBodyState s;
    const double dt=1.e-5;
    const V torque{400,250,600};
    const auto kick=[&]() {
        s.v_cm.x+=1500*.5*dt/body.mass;
        s.omega=s.omega+increment(body,s.q,torque*(.5*dt),0,{});
    };
    double free_ke=0;
    for (int i=0; i<1200; ++i) {
        if (i<=400) kick();
        spin(s,body,0,dt);
        if (i<400) kick();
        const auto w=rotate(s.q,s.omega,true);
        const double ke=.5*(body.mass*dot(s.v_cm,s.v_cm)+dot(w,body.J.apply(w)));
        if (i==400) free_ke=ke;
        if (i>=400 && !(std::abs(ke/free_ke-1)<1.e-6)) return 1;
    }
    std::cout << "case04 free KE = " << free_ke << " J\n";
    return std::abs(free_ke/18.6361-1)<.03 ? 0 : 1;
}

#else
#include "common/contact_setup.hpp"
#include "cpu/structural_cpu.hpp"
#include "io/k_reader.hpp"
#include "io/output_writer.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace fhy;
namespace fs=std::filesystem;

void require(bool ok,const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}

struct Scratch {
    fs::path dir;
    Scratch() {
        const auto stamp=std::chrono::steady_clock::now().time_since_epoch().count();
        dir=fs::temp_directory_path()/("openexplicit-m10-"+std::to_string(stamp));
        require(fs::create_directory(dir),"Cannot create matrix scratch directory");
    }
    ~Scratch() {
        std::error_code ec;
        fs::remove_all(dir,ec);
    }
};

// Read the public M9 tables, so the same measurements can be reproduced
// with --db-dir. Use external IDs, especially NID 1 vs the roof in case11.
using Series=std::vector<double>;

std::vector<std::string> split(const std::string& line) {
    std::istringstream in(line);
    std::vector<std::string> fields;
    std::string value;
    while (std::getline(in,value,',')) fields.push_back(value);
    return fields;
}

struct History {
    fs::path dir;
    Series read(const std::string& table,const std::string& field,const std::string& id={}) const {
        std::ifstream in(dir/(table+".csv"));
        std::string line;
        require(bool(std::getline(in,line)),table+" missing");
        const auto names=split(line);
        const auto col=std::find(names.begin(),names.end(),field);
        require(col!=names.end(),table+" missing "+field);
        Series data;
        while (std::getline(in,line)) {
            const auto row=split(line);
            require(row.size()==names.size(),table+" incomplete row");
            if (!id.empty() && row.at(2)!=id) continue;
            const auto& value=row.at(std::size_t(col-names.begin()));
            std::size_t used=0;
            const double x=std::stod(value,&used);
            require(used==value.size() && std::isfinite(x),table+" invalid "+field);
            data.push_back(x);
        }
        require(!data.empty(),table+" missing record "+id);
        return data;
    }
};

double low(const Series& a) { return *std::min_element(a.begin(),a.end()); }
double high(const Series& a) { return *std::max_element(a.begin(),a.end()); }
double peak(const Series& a) { return std::max(std::abs(low(a)),std::abs(high(a))); }

struct Metric {
    std::string name;
    double value;
    double parity;
};

struct Measurements {
    std::vector<Metric> values;
    double add(const std::string& name,double value,double parity=.01) {
        require(std::isfinite(value),name+" is nonfinite");
        std::cout << ' ' << name << '=' << value;
        values.push_back({name,value,parity});
        return value;
    }
    void near(const std::string& name,double value,double ref,double tolerance,double parity=.01) {
        add(name,value,parity);
        require(std::abs(value-ref)<=tolerance*std::abs(ref),
                name+" outside tolerance of "+std::to_string(ref));
    }
    void band(const std::string& name,double value,double lo,double hi,double parity=.01) {
        add(name,value,parity);
        require(value>=lo && value<=hi,name+" outside ["+std::to_string(lo)+","+std::to_string(hi)+"]");
    }
#ifdef FHY_HAS_CUDA
    void compare(const Measurements& cpu) const {
        require(values.size()==cpu.values.size(),"Missing GPU metric");
        for (std::size_t i=0; i<values.size(); ++i) {
            const auto& a=values[i];
            const auto& b=cpu.values[i];
            require(a.name==b.name && std::abs(a.value-b.value)<=a.parity*std::abs(b.value),
                    "CPU/GPU discrepancy for "+a.name+" (CPU "+std::to_string(b.value)+")");
        }
    }
#endif
};

template<class T>
void tube_dynain(const fs::path& dir,const fs::path& deck,const StructuralModel<T>& m,
                 const StructuralState<T>& s) {
    require(m.springback && m.shells.size()==768 && m.contacts.size()==1,"tube topology");
    const auto file=dir/"tube.dynain", stage=dir/"stage.k";
    write_structural_dynain(file.string(),m,s);
    std::ofstream(stage) << "*KEYWORD\n*INCLUDE\n" << fs::absolute(deck).string()
                         << "\n*INCLUDE\n" << file.string() << "\n*END\n";
    DeckInfo info;
    const auto loaded=load_k_deck<T>(stage.string(),&info);
    require(info.imported_shell_stress_count==m.shells.size() && loaded.beam_node_ids==m.beam_node_ids,
            "tube dynain node IDs or INITIAL_STRESS_SHELL missing");
    double stroke=0;
    for (std::size_t i=0; i<m.beam_x.size(); ++i) {
        const auto dx=loaded.beam_x.at(i)-(m.beam_x[i]+s.beam_u[i]);
        require(dot(dx,dx)<(sizeof(T)==8 ? 1.e-20 : 1.e-12),"tube dynain deformed NODE mismatch");
        stroke=std::min(stroke,double(s.beam_u[i].z));
    }
    require(stroke<=-.0239,"tube did not complete the 24 mm stroke");
}

template<class T,class Solve>
Measurements run(int id,const fs::path& deck,const fs::path& dir,Solve solve) {
    auto m=load_k_deck<T>(deck.string());
    m.cfg.threads=4;
    OutputOptions options;
    options.db_dir=dir.string();
    StructuralWriter<T> writer(m,options);
    const auto r=solve(m,nullptr,&writer);
    writer.close();
    const auto& s=r.state;
    require(s.step.step>0 && std::abs(s.step.time-m.cfg.tend)<1.e-12,"early termination");
    const History h{dir};
    const auto ke=h.read("glstat","kinetic_energy_j");
    const auto ie=h.read("glstat","internal_energy_j");
    const auto spc=[&](const char* field){ return h.read("spcforc",field,"0"); };
    const auto uz=[&](const char* nid){ return low(h.read("nodout","uz_m",nid))*1000; };
    Measurements v;
    // SCNet Kunshan SMP 16, R12.1-190 (data/scnet_r12_12cases.json).
    // See STRUCTURAL.md for the two supplementary measurements, case07
    // reinforcement and case11 translations. kN, mm and J throughout.
    switch (id) {
    case 1: {
        Series mech=ke;
        for (std::size_t i=0; i<mech.size(); ++i) mech[i]+=ie.at(i);
        v.near("ME_peak",high(mech),.252784,.05);
        v.add("ME_end",mech.back());
        require(mech.back()>=0 && mech.back()/high(mech)<.12,"insufficient NRB absorption");
        break;
    }
    case 2: {
        const auto fy=spc("fy_n");
        v.near("Fy_min",low(fy)/1000,-518.35,.05);
        v.near("Fy_peak",high(fy)/1000,530.89,.05);
        v.near("IE_end",ie.back(),4288.66,.05);
        break;
    }
    case 3:
        v.near("Fx_end",spc("fx_n").back()/1000,-48.057,.06);
        v.near("IE_end",ie.back(),454.588,.06);
        break;
    case 4: {
        require(s.rigid_bodies.size()==1,"unmerged gyroscope");
        v.near("KE_end",ke.back(),18.6361,.03);
        const auto time=h.read("glstat","time_s");
        Series free_spin;
        for (std::size_t i=0; i<ke.size(); ++i)
            if (time.at(i)>.00401) free_spin.push_back(ke[i]);
        require(free_spin.size()>=2,"missing torque-free samples");
        const double drift=(high(free_spin)-low(free_spin))/free_spin.front();
        std::cout << " relative_drift=" << drift;
        require(drift<1.e-6,"free-spin energy drift");
        break;
    }
    case 5:
        v.band("uz_min",uz("145"),-85,-45,.03);
        v.add("Fz_peak",peak(spc("fz_n"))/1000,.05);
        v.band("IE_end",ie.back(),45000,85000,.05);
        break;
    case 6:
        v.band("uz_min",uz("739"),-7.5,-3.5,.05);
        v.band("Fz_peak",peak(spc("fz_n"))/1000,700,1250,.05);
        v.add("IE_end",ie.back(),.10);
        break;
    case 7:
        require(m.contact && m.cbis,"crater plate contact or CBIS missing");
        v.near("P_peak",r.peak_normal_force/1000,771.522,.15,.03);
        v.near("theta_z",s.contact.plate.theta_z,-.013541,.25,.05);
        v.near("rebar",h.read("secforc","rebar_axial_n","102").back()/1000,337.5,.06,.03);
        break;
    case 8: {
        v.near("Fz_end",spc("fz_n").back()/1000,317.23,.15,.03);
        v.add("IE_end",ie.back(),.03);
        require(m.beams.size()==4,"girder tendon count");
        for (std::size_t i=0; i<m.beams.size(); ++i) {
            const auto& mat=m.beams[i].mat;
            const double tension=double(s.beam_state.at(i).fiber[0].stress.x)*mat.A/1000;
            const auto eid=std::to_string(m.beam_ids.at(i));
            v.add("T"+eid,tension);
            require(mat.elform==6 && mat.f0==50000 && tension>mat.f0/1000.+15,"tendon gain "+eid);
            if (eid=="5001" || eid=="5002") {
                const auto force=h.read("elout","axial_force_n",eid);
                require(std::abs(force.front()-50000)<1 && force.back()-force.front()>15000,
                        "tendon history "+eid);
            }
        }
        break;
    }
    case 9: {
        v.near("KE_initial",ke.front(),900,.001);
        v.near("uz_min",uz("246"),-9.02945,.35,.10);
        v.near("Fz_peak",peak(h.read("rcforc","fz_n"))/1000,653.959,.35,.10);
        const double vz=s.rigid_bodies.at(0).v_cm.z;
        std::cout << " hammer_vz_end=" << vz;
        require(std::isfinite(vz) && vz>.3,"hammer did not rebound");
        // Compare total rebound velocity reversal (vz - (-6.0 m/s)) across
        // backends so late-time CSCM fracture chatter is scaled by incident impact.
        v.add("hammer_dv",vz+6.0,.12);
        break;
    }
    case 10:
        v.near("Fz_peak",peak(spc("fz_n"))/1000,389.22,.20,.05);
        // The folding pattern can bifurcate across precisions.
        v.near("IE_end",ie.back(),5049.86,.20,.20);
        tube_dynain(dir,deck,m,s);
        break;
    case 11: {
        const auto base=h.read("nodout","ux_m","1");
        v.near("KE_initial",ke.front(),3783.66,.06);
        v.near("ux_max",high(base)*1000,45.2475,.06);
        v.near("Fx_peak",peak(spc("fx_n"))/1000,136.71,.06);
        // The second R12 NODOUT table holds rotations, not translations.
        v.near("ux1_end",base.back()*1000,41,.06);
        v.near("ux17_end",h.read("nodout","ux_m","17").back()*1000,43,.06);
        break;
    }
    case 12: {
        // R12 reports a *peak* of 2219.8 J. The deck's incident energy is
        // 0.5 * (7850 * .04 * .04 * .06) * 75^2.
        v.near("KE_initial",ke.front(),2119.5,.001);
        v.add("KE_peak",high(ke));
        v.add("KE_end",ke.back(),.15);
        const auto eroded=v.add("eroded",h.read("matsum","eroded_count","2").back(),0.);
        const auto momentum=h.read("matsum","pz_ns","1");
        require(eroded>0 && momentum.front()<0 && std::abs(momentum.back())<std::abs(momentum.front())
                && ke.back()>=0 && ke.back()<1400,"target erosion or projectile deceleration missing");
        // Exposure and a subsequent nonzero force on a newly exposed
        // facet are separate events. M8 also tests immediate recontact.
        contact3d::Workspace<T> topology;
        topology.build(m);
        const auto exposed=std::count_if(topology.faces.begin(),topology.faces.end(),[&](const auto& face) {
            return face.right>=0 && face.left>=0 && face.orientation(s.solid_alive.data(),nullptr)!=0;
        });
        v.add("exposed_faces",static_cast<double>(exposed),0.);
        v.add("exposed_hit",r.exposed_contacts.at(0),0.);
        require(exposed>0,"no internal contact surface exposed");
        break;
    }
    default: throw std::logic_error("Unknown matrix case");
    }
    std::cout << " (" << r.loop_seconds << " s)\n" << std::flush;
    return v;
}

template<class T>
void validate(int id,const fs::path& deck,const fs::path& dir,bool gpu) {
    std::cout << deck.stem().string() << " FP" << sizeof(T)*8 << " CPU";
    const auto cpu=run<T>(id,deck,dir,solve_structural_cpu_stream<T>);
#ifdef FHY_HAS_CUDA
    if (gpu) {
        std::cout << deck.stem().string() << " FP" << sizeof(T)*8 << " CUDA";
        run<T>(id,deck,dir,solve_structural_gpu_stream<T>).compare(cpu);
    }
#else
    (void)gpu;
    (void)cpu;
#endif
}

} // namespace

int main() {
    try {
        const Scratch scratch;
        const auto unknown=scratch.dir/"unknown.k";
        std::ofstream(unknown) << "*KEYWORD\n*DATABASE_HISTORY_UNKNOWN\n1\n*END\n";
        require(check_k_deck(unknown.string()).unsupported_blockers.size()==1,"unknown history accepted");
        bool gpu=false;
#ifdef FHY_HAS_CUDA
        gpu=structural_gpu_available();
        if (!gpu) std::cout << "No CUDA device, running CPU checks only\n";
#endif
        std::cout << std::setprecision(10);
        const char* const files[]={
            "case01_elastic_wave_nrb.k","case02_j2_cyclic_bar.k","case03_tet13_cantilever.k",
            "case04_rigid_3d_gyro.k","case05_conwep_hemispherical_slab.k","case06_cscm_rc_blast_column.k",
            "case07_rc_column_crater_pushdown.k","case08_prestressed_box_girder.k","case09_rc_beam_drop_hammer.k",
            "case10_steel_tube_crush_dynain.k","case11_isolated_portal_frame.k","case12_eroding_projectile_slab.k"
        };
        int failures=0;
        for (const auto* file : files) {
            const auto deck=fs::path(FHY_V1_MATRIX_DIR)/file;
            try {
                const int id=std::stoi(deck.filename().string().substr(4,2));
                const auto report=check_k_deck(deck.string());
                require(report.unsupported_blockers.empty() && report.compat_ignored.empty(),"preflight");
                validate<double>(id,deck,scratch.dir,gpu);
                validate<float>(id,deck,scratch.dir,gpu);
            } catch (const std::exception& e) {
                std::cerr << "\n" << deck.filename().string() << ": " << e.what() << '\n';
                ++failures;
            }
        }
        require(!failures,std::to_string(failures)+" matrix cases failed");
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

#endif // FHY_V1_MATRIX_DIR
