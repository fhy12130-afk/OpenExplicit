#pragma once

#include "io/output_writer.hpp"
#include "m9_vtu.hpp"
#include <chrono>
#include <cstring>
#include <filesystem>
#include <sstream>

namespace m15_output {

using namespace fhy;
using Path=std::filesystem::path;
using m9_vtu::check;

inline std::vector<double> row(const Path& path,bool ascii=false) {
    std::ifstream in(path);
    std::string line;
    for (int i=0;i<(ascii ? 5 : 2);++i)
        check(bool(std::getline(in,line)),"Missing multiphysics history row");
    std::replace(line.begin(),line.end(),',',' ');
    std::istringstream values(line);
    return {std::istream_iterator<double>(values),{}};
}

template<class T>
void round_trip(const Path& dir) {
    StructuralModel<T> m;
    m.solid=make_bar<T>({1,1,1,12,1,1,1});
    m.solid_node_ids={8,7,6,5,4,3,2,1};
    // A shared solid NID is integrated by the beam domain. The ninth
    // point is a dry six-DOF node and carries no thermal record.
    m.beam_x={{T(-.5),0,T(-.5)},{2,0,0}};
    m.shared_nodes={{0,0}};
    m.beam_node_ids={8,9};
    m.point_masses={{1,1,2}};
    StructuralState<T> dry;
    structural_detail::resize_state(dry,m);
    dry.step.stable_dt=.125;
    dry.setup_hash=structural_detail::fingerprint(m);
    check(!dry.node_temp.capacity() && !dry.node_pore_pressure.capacity() &&
          !dry.plastic_heat.capacity() && !dry.thermal_lag.capacity() &&
          !dry.vertical_effective_reference.capacity(),"Unexpected dry field allocation");
    std::filesystem::create_directories(dir);
    const auto cold=(dir/"cold.bin").string();
    save_structural_checkpoint(cold,dry);
    check(m9_vtu::read(cold).find("MPX1")==std::string::npos &&
          load_structural_checkpoint<T>(cold,m).node_temp.empty(),"Dry checkpoint layout");

    // Exercise the pre-existing EXT1 history block together with MPX1.
    m.cfg.material=MaterialModel::JohnsonCook;
    m.cfg.extended().jc.a=1.e6;
    auto& mp=m.multiphysics;
    mp.soln=2;
    mp.pore=true;
    auto& tm=mp.thermal_material[1];
    tm.rho=4; tm.cp=2; tm.k=1;
    mp.permeability[1].porosity=.25;
    mp.sigv0=8000;
    StructuralState<T> s;
    structural_detail::resize_state(s,m);
    s.setup_hash=structural_detail::fingerprint(m);
    s.step.stable_dt=.125;
    s.solid_state[0].kc.V0=T(1);
    s.solid_state[0].stress[2]=T(-6000);
    std::vector<T> reference;
    initialize_scalars(m,s,reference,false);
    s.solid_u[2].x=T(.125);
    s.solid_v[2].z=T(3);
    s.solid_scale[0]=10;
    s.history_view().point(0,5)[2]=T(303.5);
    for (int i=0;i<8;++i) {
        s.node_temp[i]=T(300+i);
        s.node_pore_pressure[i]=T(2000+1000*i);
        s.plastic_heat[i]=.5*i;
        s.thermal_lag[i]=T(.25*i);
    }
    const auto path=(dir/"coupled.bin").string();
    save_structural_checkpoint(path,s);
    const auto restored=load_structural_checkpoint<T>(path,m);
    const auto identical=[](const auto& a,const auto& b) {
        return a.size()==8 && b.size()==8 && std::memcmp(a.data(),b.data(),8*sizeof(a[0]))==0;
    };
    check(restored.ext_history==s.ext_history &&
          identical(restored.node_temp,s.node_temp) &&
          identical(restored.node_pore_pressure,s.node_pore_pressure) &&
          identical(restored.plastic_heat,s.plastic_heat) &&
          identical(restored.thermal_lag,s.thermal_lag) &&
          identical(restored.vertical_effective_reference,s.vertical_effective_reference),
          "Lossy multiphysics v6 checkpoint");
    bool rejected=false;
    mp.permeability[1].biot=.8;
    try { (void)load_structural_checkpoint<T>(path,m); }
    catch (const std::runtime_error&) { rejected=true; }
    check(rejected,"Restart accepted changed Biot coefficient");
    mp.permeability[1].biot=1;

    OutputOptions options;
    options.db_dir=options.lsdyna_ascii_dir=dir.string();
    options.d3plot=(dir/"d3plot").string();
    options.d3plot_dp=sizeof(T)==8;
    options.pvd=(dir/"fields.pvd").string();
    {
        StructuralWriter<T> writer(m,options);
        for (int i=0;i<4;++i) {
            if (i) s.step={double(i),.125*i,.125,.125,.125,0,0};
            s.node_temp[0]=T(300+i);
            writer.append(s,{},OutputSchedule::plot|OutputSchedule::glstat);
        }
        writer.close();
    }
    const D3plotReader reader(options.d3plot);
    const auto last=reader.read(3);
    check(reader.control[19]==1 && reader.n_states()==4 && reader.read(0).temperature.at(7)==300 &&
          last.temperature==std::vector<double>{307,306,305,304,303,302,301,303,0} &&
          last.velocity.at(5)[2]==3 && last.coordinates.at(5)[0]==-.375 &&
          last.solids.at(2)==-6000,"IT=1 scalar ordering or adjacent d3plot block");
    check(m9_vtu::check_series(options.pvd,m,s).size()==4,"M15 PVD sequence");
    const auto data=m9_vtu::check_frame(dir/"fields_frames/frame_00003.vtu",m,s);
    check(data.at("temperature_k")==std::vector<double>{303,301,302,303,304,305,306,307,0} &&
          data.at("pore_pressure_pa")==std::vector<double>{2000,3000,4000,5000,6000,7000,8000,9000,0},
          "VTU multiphysics values");
    for (bool ascii:{false,true}) {
        const auto h=row(dir/(ascii ? "thout" : "thout.csv"),ascii);
        check(h.size()==7 && h[2]==300 && h[3]==307 && h[4]==303.5 &&
              std::abs(h[5]-2428)<1.e-9 && h[6]==14,"Thermal energy or nodal heat history");
    }
    check(row(dir/"poreout.csv")==std::vector<double>{0,0,2000,9000,5500,.75,1.125,1},
          "Pore pressure or effective stress ratio history");
}

} // namespace m15_output

inline void m15_io() {
    namespace fs=std::filesystem;
    const auto tick=std::chrono::steady_clock::now().time_since_epoch().count();
    const auto dir=fs::temp_directory_path()/("openexplicit-m15-"+std::to_string(tick));
    m15_output::check(fs::create_directory(dir),"M15 scratch directory");
    m15_output::round_trip<double>(dir/"dp");
    m15_output::round_trip<float>(dir/"sp");
    fs::remove_all(dir);
}
