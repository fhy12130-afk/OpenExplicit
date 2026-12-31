#pragma once

#include "common/structural_checkpoint.hpp"
#include "cpu/structural_cpu.hpp"
#include "io/k_reader.hpp"
#include "io/vtk_writer.hpp"
#include "structural_exact.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <string>

namespace m7_mixed {
using namespace fhy;
using test_detail::require;

struct Scratch {
    std::string path=(std::filesystem::temp_directory_path()/("oe-m7-mixed-"+std::to_string(
        std::chrono::steady_clock::now().time_since_epoch().count()))).string();
    ~Scratch() {
        std::error_code ignored;
        std::filesystem::remove(path,ignored);
    }
};

inline void near(double x,double ref,double tolerance,const char* what) {
    require(std::abs(x-ref)<=tolerance*std::abs(ref),what);
}

template<class T>
void deck(const StructuralModel<T>& m) {
    require(m.shared_nodes.size()==8 && m.beam_x.size()==10 && m.beams.size()==9 &&
            m.shells.size()==3 && m.point_masses.size()==3 && m.discrete.size()==5,
            "M7 mixed connectivity");
    const auto& c=m.beams[4].mat;
    require(c.elform==6 && c.f0==50000 && c.rho==7850 && c.E==T(1.95e11) &&
            c.volume==T(.00023) && c.area()==T(.00014),"M7 touching cable fields and VOL/CA");
    require(m.discrete[0].scale==T(1.25) && m.discrete[0].k==1.e6 && m.discrete[0].pf==20 &&
            m.discrete[1].k==400 && m.discrete[1].scale==1 && m.discrete[4].ctf==-1,
            "M7 mixed-width discrete cards");
    require(m.point_masses[0].mass==10 && m.point_masses[0].pid==12 &&
            m.point_masses[1].mass==20 && m.point_masses[2].mass==20,
            "M7 2I8/E16/I8 point and set masses");
    require(m.shells[0].count==4 && m.shells[0].nip==5 && m.shells[1].nip==9 &&
            m.shells[2].count==3 && m.shells[0].lobatto,
            "M7 shell sort and corner thickness");
    near(m.shells[2].h,.03,1.e-7,"Element shell thickness");
    near(m.shells[0].h,.0055,1.e-7,"Section shell thickness");
    require(m.shells[0].ihq==4 && m.shells[0].qh==T(.08) && m.shells[1].ihq==1 &&
            m.shells[1].qh==T(.035),"Shell hourglass by part");
    require(m.beams[0].mat.nfiber==9 && m.beams[1].mat.inner==T(.02) &&
            m.beams[2].mat.J==T(3.e-6) && m.beams[3].mat.elform==3 &&
            m.beams[7].mat.nfiber==4,"M7 beam section types");
    // The I-section removes material on each side of its web. The box
    // removes one centered opening. Check both axes independently.
    for (int k=0; k<2; ++k) {
        const auto& mtl=m.beams[5+k].mat;
        double iy=0, iz=0;
        for (int j=0; j<mtl.nfiber; ++j) {
            const auto f=mtl.fibers[j];
            iy+=double(f.x)*f.z*f.z;
            iz+=double(f.x)*f.y*f.y;
        }
        const double removed=k ? .28 : .29;
        const double width3=k ? std::pow(.28,3) : std::pow(.30,3)-std::pow(.01,3);
        near(mtl.area(),.3*.6-removed*.56,1.e-6,"M7 net section area");
        near(iy,(.3*std::pow(.6,3)-removed*std::pow(.56,3))/12,1.e-6,"M7 integrated Iyy");
        near(iz,(.6*std::pow(.3,3)-.56*width3)/12,1.e-6,"M7 integrated Izz");
    }
}

template<class T>
void equilibrium(const StructuralModel<T>& m,const StructuralResult<T>& r) {
    using V=Vec<double>;
    const auto fp=[](Vec<T> p) { return V{double(p.x),double(p.y),double(p.z)}; };
    const auto& s=r.state;
    double mass=0;
    for (const auto& n : m.shared_nodes) {
        const auto i=n.solid,j=n.beam;
        const auto u=s.solid_u[i]-s.beam_u[j], v=s.solid_v[i]-s.beam_v[j];
        const auto f=s.solid_force[i]-s.beam_force[j];
        require(dot(u,u)==0 && dot(v,v)==0 && dot(f,f)==0 && r.beam_mass[j]==r.solid_mass[i],
                "Shared NID split during assembly or integration");
        mass+=r.beam_mass[j];
    }
    const double tube=std::acos(-1.)*(.04*.04-.02*.02)/4;
    const double top=.5+(.008+.03)/2+.00023+.0176+.0232+.0004+.0024/2;
    const double total=7850*(top+.5+.0055+.0024*2.5+tube+.00014)+50;
    near(r.physical_mass,total,1.e-6,"Mixed physical mass");
    near(mass,total,1.e-6,"Duplicate or missing tributary masses");
    require(r.beam_mass[8]==0 && r.beam_mass[9]==0 &&
            dot(s.beam_u[8],s.beam_u[8])==0 && dot(s.beam_v[9],s.beam_v[9])==0,
            "Massless fixed anchors");
    // Initially only the applied force, pressure and the internal cable
    // prestress act on the CNRB. Both cable ends belong to the same body.
    const auto& first=r.samples.at(0).rigid_bodies.at(0);
    const double half=.5*m.cfg.dt*m.cfg.dt/(7850*top);
    near(first.u_cm.x,2.4e6*half,1.e-6,"CNRB X initial acceleration");
    near(first.u_cm.z,-3.e6*half,1.e-6,"CNRB pressure initial acceleration");

    // Reconstruct the final resultant independently in deformed coordinates,
    // including the vertical frame's end couple and the moving triangle load.
    const auto& b=s.rigid_bodies.at(0);
    const auto pos=[&](int i){return fp(m.beam_x[i])+fp(s.beam_u[i]);};
    const V pressure=cross(pos(5)-pos(4),pos(6)-pos(4))*(-3.e6);
    V center{};
    double sum=0;
    for (int i=4; i<8; ++i) {
        center=center+pos(i)*double(r.beam_mass[i]);
        sum+=r.beam_mass[i];
        const V spin=fp(s.beam_omega[i])-b.omega;
        require(dot(spin,spin)<1.e-12,"Shell/beam spin differs from CNRB");
    }
    near(sum,7850*top,1.e-6,"CNRB tributary mass");
    center=center*(1/sum);
    V force{2.4e6,0,0}, moment{0,0,3.6e5};
    for (int i=4; i<8; ++i) {
        const V df=(i==7 ? V{} : pressure*(1./3))-fp(s.beam_force[i]);
        force=force+df;
        moment=moment+cross(pos(i)-center,df)-fp(s.beam_moment[i]);
    }
    const V df=force-b.force, dm=moment-b.moment;
    const double tol=sizeof(T)==4 ? 2. : 1.e-6;
    require(dot(df,df)<tol*tol && dot(dm,dm)<tol*tol,"CNRB force and moment equilibrium");
    require(dot(s.beam_moment[6],s.beam_moment[6])>1,"Missing frame end moment");
}

inline void vtk(const StructuralModel<double>& m,const StructuralState<double>& s) {
    const Scratch file;
    write_vtk_unstructured(file.path,m,s);
    std::ifstream in(file.path);
    std::string word;
    while (in>>word && word!="POINTS") {}
    int n=0, size=0;
    in>>n>>word;
    require(n==10 && word=="double","VTK should merge shared NIDs");
    for (int i=0; i<n; ++i) {
        Vec<double> p{};
        in>>p.x>>p.y>>p.z;
        const auto q=m.beam_x[i]+s.beam_u[i];
        require(in && p.x==q.x && p.y==q.y && p.z==q.z,"VTK coordinates must be X0+u at 1x");
    }
    in>>word>>n>>size;
    require(word=="CELLS" && n==18 && size==64,"Mixed VTK connectivity extent");
    for (int j=0; j<n; ++j) {
        int count=0;
        in>>count;
        require(count==(j==0 ? 8 : j<15 ? 2 : j==15 ? 4 : 3),"VTK cell arity");
        for (int a=0; a<count; ++a) {
            int id=-1;
            in>>id;
            require(id>=0 && id<10,"VTK alias index");
        }
    }
    in>>word>>n;
    require(word=="CELL_TYPES" && n==18,"Mixed VTK cell count");
    for (int j=0; j<n; ++j) {
        int type=0;
        in>>type;
        require(type==(j==0 ? 12 : j<15 ? 3 : j==15 ? 9 : 5),"Mixed VTK cell type");
    }
}

template<class T>
void solve() {
    auto m=load_k_deck<T>(M7_MIXED_DECK);
    deck(m);
    m.cfg.sample_every=1;
    const auto serial=solve_structural_cpu(m);
    equilibrium(m,serial);
    if constexpr (sizeof(T)==8) vtk(m,serial.state);
    m.cfg.threads=4;
    test_detail::exact_state(serial.state,solve_structural_cpu(m).state);
    auto first=m;
    first.cfg.steps=47;
    const auto partial=solve_structural_cpu(first);
    const Scratch file;
    save_structural_checkpoint(file.path,partial.state);
    const auto restored=load_structural_checkpoint(file.path,m);
    test_detail::exact_state(partial.state,restored);
    test_detail::exact_state(serial.state,solve_structural_cpu(m,&restored).state);
#ifdef FHY_HAS_CUDA
    equilibrium(m,solve_structural_gpu(m));
#endif
    m.cfg.assembly=AssemblyMode::Atomic;
    equilibrium(m,solve_structural_cpu(m));
#ifdef FHY_HAS_CUDA
    equilibrium(m,solve_structural_gpu(m));
#endif
}

inline void run() {
    const auto report=check_k_deck(M7_MIXED_DECK);
    require(report.unsupported_blockers.empty() && report.raw_element_count==20 &&
            report.raw_shell_count==3 && report.raw_discrete_count==5 && report.raw_mass_count==2,
            "M7 compatibility report");
    solve<double>();
    solve<float>();
}
} // namespace m7_mixed
