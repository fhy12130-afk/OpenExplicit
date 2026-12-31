#pragma once

#include "m14_rubber_cases.hpp"
#include "io/k_reader.hpp"
#include "io/d3plot_writer.hpp"
#include "io/d3plot_reader.hpp"
#include "m9_vtu.hpp"
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <iostream>

namespace m14_engineering {
using namespace fhy;
using m14_rubber::require;
using m14_rubber::close;

struct Files {
    std::filesystem::path dir=std::filesystem::temp_directory_path()/
        ("oe_m14_"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    Files() { require(std::filesystem::create_directory(dir),"Temporary M14 directory"); }
    ~Files() { std::error_code ec; std::filesystem::remove_all(dir,ec); }
    std::string path(const char* name) const { return (dir/name).string(); }
};

template<class T>
void checkpoint(StructuralModel<T> m,int steps) {
    const Files tmp;
    m.cfg.steps=steps;
    const auto whole=solve_structural_cpu(m);
    m.cfg.steps=steps/2;
    const auto half=solve_structural_cpu(m);
    save_structural_checkpoint(tmp.path("half"),half.state);
    m.cfg.steps=steps;
    const auto loaded=load_structural_checkpoint(tmp.path("half"),m);
    require(half.state.ext_history==loaded.ext_history,"Checkpoint history columns changed");
    const auto end=solve_structural_cpu(m,&loaded);
    save_structural_checkpoint(tmp.path("full"),whole.state);
    save_structural_checkpoint(tmp.path("continued"),end.state);
    const auto bytes=m9_vtu::read(tmp.path("full"));
    require(bytes.substr(0,8)=="FHYSTR06" && bytes==m9_vtu::read(tmp.path("continued")),
            "M14 v6 checkpoint continuation is not bit exact");

    const auto& s=half.state;
    const bool shell=!m.shells.empty();
    const int node=shell ? 40 : 2;
    const auto x=shell ? m.beam_x[node]+s.beam_u[node] :
        Vec<T>{m.solid.X0[node],m.solid.Y0[node],m.solid.Z0[node]}+s.solid_u[node];
    write_vtu(tmp.path("grid.vtu"),m,s);
    const auto vtk=m9_vtu::parse(tmp.path("grid.vtu"));
    D3plotWriter<T> writer(tmp.path("d3plot"),m,true);
    writer.write(s); writer.close();
    const auto plot=D3plotReader(tmp.path("d3plot")).read(0);
    for (int i=0;i<3;++i) {
        const double target=i==0 ? x.x : i==1 ? x.y+m.solid.origin_y : x.z;
        close(vtk.at("Points").at(3*node+i),target,2.e-6,"VTU physical scale");
        close(plot.coordinates.at(node)[i],target,2.e-6,"d3plot physical scale");
    }
}

struct Loop { double work=0,stiffness=0; };

template<class T>
struct Bearing final : StructuralOutput<T> {
    double previous=0,force=0,work=0,plus=0,minus=0,compression=0;
    Bearing() {
        this->schedule.enabled=OutputSchedule::plot;
        this->schedule.interval[8]=.00025;
    }
    void append(const StructuralState<T>& s,const std::vector<SectionForce>&,unsigned) override {
        const double u=s.solid_u[48].x;
        double reaction=0,z=0;
        // The guide moves at half the cap velocity, so it contributes
        // half its reaction to the generalized force conjugate to u.
        for (int i=48;i<64;++i) {
            reaction+=s.solid_force[i].x+.5*(double(s.solid_force[i-16].x)+s.solid_force[i-32].x);
            z+=s.solid_force[i].z;
        }
        if (std::abs(s.step.time-.01)<1.e-10) compression=z;
        if (std::abs(s.step.time-.02)<1.e-10) plus=reaction;
        if (std::abs(s.step.time-.04)<1.e-10) minus=reaction;
        work+=.5*(reaction+force)*(u-previous);
        force=reaction; previous=u;
        for (const auto& cell:s.solid_state)
            require(cell.hg==0 && std::isfinite(cell.ie),"LRB instability or hourglass work");
    }
};

template<class T>
Loop bearing(bool implicit,bool gpu) {
    auto m=load_k_deck<T>(M14_EXAMPLES "/m14_lrb_rubber.k");
    if (!implicit) m.implicit={};
    Bearing<T> record;
    const auto result=m14_rubber::solve<T>(m,gpu,&record);
    const auto& s=result.state;
    require((s.unified.implicit_steps>0)==implicit,"LRB solver path");
    bool yielded=false;
    for (int e=0;e<m.solid.element_count();++e)
        if (m.solid_part_id[e]==4 && s.solid_state[e].epsp>0) yielded=true;
    require(record.compression<0 && yielded,"LRB preload and lead yielding");
    require(std::count(s.solid_alive.begin(),s.solid_alive.end(),0)==0,"Bearing erosion");
    const Loop value{record.work,(record.plus-record.minus)/.02};
    std::cout<<"LRB "<<(implicit?"implicit":"explicit")<<" FP"<<sizeof(T)*8
             <<" work "<<value.work<<" J, secant "<<value.stiffness<<" N/m\n";
    // Parallel rubber and fully yielded lead. The ideal plastic core
    // supplies tau_y = sig_y/sqrt(3) at each reversal.
    const double yield_force=1.e7*.04*.04/std::sqrt(3.);
    const double estimate=1.e6*(.2*.2-.04*.04)/.05+yield_force/.01;
    close(value.stiffness,estimate,.10*estimate,"LRB secant stiffness");
    close(value.work,4.*yield_force*.01,.10*4.*yield_force*.01,"LRB hysteresis work");
    return value;
}

template<class T>
struct Damage final : StructuralOutput<T> {
    bool progressive=false,partial=false,eroded=false;
    int matrix=0,fiber=0;
    Damage() {
        this->schedule.enabled=OutputSchedule::plot;
        this->schedule.every[8]=1;
    }
    void append(const StructuralState<T>& s,const std::vector<SectionForce>&,unsigned) override {
        matrix=fiber=0;
        for (int e=0;e<int(s.shell_alive.size());++e) {
            int dead=0;
            for (int k=0;k<4;++k) {
                const auto h=s.point(e,Laminate::slots).ip(k);
                const bool cracked=h[ply_detail::em_t] || h[ply_detail::em_c];
                matrix+=int(cracked);
                fiber+=int(h[ply_detail::ef_t] || h[ply_detail::ef_c]);
                dead+=int(h[ply_detail::dead]);
                if (cracked && !h[ply_detail::dead]) {
                    const double transverse=k==0 || k==3 ? h[ply_detail::syy] : h[ply_detail::sxx];
                    close(transverse,0.,1.,"Failed matrix still carries transverse stress");
                    progressive=true;
                }
            }
            require((dead==4)==!s.shell_alive[e],"Shell deleted before all plies failed");
            if (dead && dead<4) partial=true;
            if (dead==4) eroded=true;
        }
    }
};

template<class T>
StructuralResult<T> impact(bool tsai,bool gpu) {
    auto m=load_k_deck<T>(M14_EXAMPLES "/m14_cfrp_impact.k");
    if (tsai) for (auto& entry:m.laminates) {
        auto& l=entry.second;
        for (int k=0;k<l.count;++k) l.layers[k].mat.tsai_wu=true;
    }
    Damage<T> damage;
    auto result=m14_rubber::solve<T>(m,gpu,&damage);
    require(result.peak_contact_force.at(0).z>0 && result.state.rigid_bodies.at(0).v_cm.z>-150.,
            "CFRP striker did not transfer momentum");
    require(damage.progressive && damage.partial && damage.eroded && damage.matrix && damage.fiber,
            "CFRP impact did not produce progressive matrix and fiber failure");
    return result;
}

template<class T>
void cases() {
    const auto stat=bearing<T>(true,false),dyn=bearing<T>(false,false);
    close(dyn.work,stat.work,.05*stat.work,"Explicit vs implicit LRB work");
    close(dyn.stiffness,stat.stiffness,.05*stat.stiffness,"Explicit vs implicit LRB stiffness");
#ifdef FHY_HAS_CUDA
    if (structural_gpu_available()) for (bool implicit:{true,false}) {
        const auto cpu=implicit ? stat : dyn, gpu=bearing<T>(implicit,true);
        close(gpu.work,cpu.work,.005*cpu.work,"CUDA LRB work");
        close(gpu.stiffness,cpu.stiffness,.005*cpu.stiffness,"CUDA LRB stiffness");
    }
#endif
    for (bool tsai:{false,true}) {
#ifdef FHY_HAS_CUDA
        const auto cpu=impact<T>(tsai,false);
        if (structural_gpu_available()) {
            const auto gpu=impact<T>(tsai,true);
            require(gpu.state.shell_alive==cpu.state.shell_alive,"CUDA laminate erosion");
            close(gpu.state.rigid_bodies[0].v_cm.z,cpu.state.rigid_bodies[0].v_cm.z,.01,
                  "CUDA post-impact velocity");
        }
#else
        impact<T>(tsai,false);
#endif
    }
    checkpoint(m14_rubber::patch<T>(m14_rubber::rubber(false),false,true),4);
    checkpoint(load_k_deck<T>(M14_EXAMPLES "/m14_cfrp_impact.k"),400);

    StructuralModel<T> legacy;
    legacy.solid=make_bar<T>({1,1,1}); legacy.cfg.steps=1;
    const auto state=solve_structural_cpu(legacy).state;
    static_assert(sizeof(HistoryLayout)==9*sizeof(int),"Legacy history layout grew");
    require(state.ext_history.empty() && state.ext_history.capacity()==0 &&
            state.ext_history_offset.capacity()==0,"Legacy history overhead");
}
} // namespace m14_engineering
