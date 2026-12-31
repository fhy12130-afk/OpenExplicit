#pragma once

#include "cpu/structural_cpu.hpp"
#include "gpu/coupled_fields.hpp"
#include "multiphysics/explicit_coupling.hpp"
#include "multiphysics/initial_fields.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include <iostream>
#include <type_traits>

namespace m19_gpu {
using namespace fhy;
namespace resident=structural_detail::coupled_gpu;

inline void compare(double a,double b,const char* label) {
    if (!(std::abs(a-b)<=2.e-8*std::max(1.,std::abs(b))))
        throw std::runtime_error(std::string("M19 resident ")+label+" mismatch: "+
                                 std::to_string(a)+" vs "+std::to_string(b));
}

inline StructuralModel<double> specimen(bool diffusion) {
    StructuralModel<double> m;
    m.solid=make_bar<double>({1,2,1,0,.01,.02,.01});
    m.solid.forms={SolidForm::Hex8_8Pt,SolidForm::Hex8_1Pt};
    m.cfg.material=MaterialModel::J2Plastic;
    m.cfg.q1=m.cfg.q2=0;
    m.cfg.dt=1.e-7;
    m.cfg.steps=73;
    auto& c=m.multiphysics;
    c.soln=2;
    c.pore=true;
    c.solver=2;
    m.implicit.solver="pcg";
    auto& t=c.thermal_material[1];
    t.rho=m.cfg.rho; t.cp=460; t.k=diffusion ? 150 : 0;
    t.alpha[0]={{293.,1.e-5},{294.,2.e-5},{310.,1.2e-5}};
    t.modulus={{290.,1.},{300.,.75}};
    t.yield={{290.,1.},{300.,.9}};
    auto& p=c.permeability[1];
    p.porosity=.4; p.biot=.8; p.ks=36.e9;
    if (diffusion) for (double& k:p.perm) k=1.e-5;
    for (int i=0;i<m.solid.node_count();++i) {
        m.solid_bc.push_back(FixX|FixY|FixZ);
        if (m.solid.Y0[i]==0)
            m.solid_motion.push_back({i,1,{{0.,0.},{m.cfg.steps*m.cfg.dt,.0001}}});
        if (m.solid.Y0[i]>.015) {
            c.temp_bc.push_back({i,{{0.,293.15},{.00001,300.}}});
            c.pore_bc.push_back({i,{{0.,2000.},{.00001,1000.}}});
        }
    }
    return m;
}

// Alias immutable tables, allocate only kernel scratch. This lets CPU-only
// CI exercise the exact FHY_HD formulas without emulating a GPU runtime.
struct HostFields {
    std::vector<CoupledSolid> cells;
    std::vector<std::vector<double>> buffers;
    template<class V> auto operator()(V& v) const { return v.empty() ? nullptr : v.data(); }
    template<class U> U* copy(const U*,std::size_t n) {
        if constexpr (std::is_same_v<U,CoupledSolid>) {
            cells.resize(n);
            return cells.data();
        } else return buffers.emplace_back(n).data();
    }
};

inline void formulas(StructuralModel<double> m,bool diffusion,bool restart_eroded=false) {
    using namespace structural_detail;
    auto& mesh=m.solid;
    // Distortion matters: equal shares of volume are incorrect on this mesh.
    mesh.X0[5]+=.0008;
    StructuralState<double> s;
    resize_state(s,m);
    if (restart_eroded) s.solid_alive[0]=0;
    std::vector<double> reference;
    initialize_scalars(m,s,reference,false);
    for (int i=0;i<mesh.node_count();++i) {
        s.solid_v[i]={1.,.25-5*mesh.Y0[i],.125};
        s.thermal_lag[i]=.2;
        s.node_temp[i]+=.2;
    }
    auto expected=s;
    Control clock;
    clock.step.dt=clock.step.time=5.e-6;
    View<double> v{};
    v.clock=&clock;
    v.es=mesh.element_count(); v.ns=mesh.node_count();
    v.solid.ptr=mesh.node_corner_ptr.data(); v.solid.idx=mesh.node_corner_idx.data();
    v.solid.v=s.solid_v.data(); v.corners=mesh.nodes.data(); v.forms=mesh.forms.data();
    v.alive=s.solid_alive.data();
    const resident::Tables tables(m,reference,s.solid_alive);
    if (tables.conduction!=diffusion || tables.darcy!=diffusion)
        throw std::runtime_error("M19 scalar solve selection");
    HostFields storage;
    const auto d=tables.view(storage,s,m.multiphysics);
    ExplicitCoupling<double> cpu(m);
    cpu.prepare(m,expected,reference,clock.step,false,nullptr);
    for (int i=0;i<v.ns;++i) d.temperature(v,i);
    for (int e=0;e<v.es;++e) d.divergence(v,e);
    for (int i=0;i<v.ns;++i) d.pressure(v,i);
    if (diffusion) {
        std::copy(expected.node_temp.begin(),expected.node_temp.end(),s.node_temp.begin());
        const scalar_fem::Field rhs(d.pore_rhs,d.pore_rhs+v.ns);
        PoreStep(m,s,clock.step.dt,clock.step.time,nullptr,&rhs).solve_projected(s.node_pore_pressure);
    }
    for (int e=0;e<v.es;++e) {
        d.prepare(v,e,false);
        if (!s.solid_alive[e]) continue;
        const auto& a=d.d_coupled_fields[e];
        const auto& b=cpu.fields[e];
        compare(a.temperature,b.temperature,"temperature");
        compare(a.pore,b.pore,"Biot force");
        compare(a.undrained,b.undrained,"undrained stiffness");
        compare(a.modulus_change,b.modulus_change,"elastic modulus");
        compare(a.yield_change,b.yield_change,"yield");
        compare(a.volume_factor,b.volume_factor,"thermal volume");
        for (int j=0;j<3;++j) compare(a.strain[j],b.strain[j],"thermal expansion");
        d.d_plastic_work[e]=cpu.work[e]=2.+e;
    }
    // Deletion occurs in the force kernel, after pressure and before heat.
    expected.solid_alive[0]=s.solid_alive[0]=0;
    deposit_plastic_heat(m,expected,cpu.work);
    for (int i=0;i<v.ns;++i) {
        d.deposit(v,i);
        compare(s.node_pore_pressure[i],expected.node_pore_pressure[i],"pressure");
        compare(s.node_temp[i],expected.node_temp[i],"heating");
        compare(s.thermal_lag[i],expected.thermal_lag[i],"lag");
        compare(s.plastic_heat[i],expected.plastic_heat[i],"deposited work");
    }
}

inline void mixed_selection() {
    auto m=specimen(true);
    m.solid_part_id={1,2};
    auto& c=m.multiphysics;
    c.temp_bc.clear();
    c.pore_bc.clear();
    c.thermal_material[2]=c.thermal_material.at(1);
    c.thermal_material[2].k=0;
    c.permeability[2]=c.permeability.at(1);
    for (double& k:c.permeability[2].perm) k=0;
    c.its=1.e-6;
    c.thermal_material[1].generation={{0.,1.e8}};
    // Only the sealed, insulated material survives this restart.
    formulas(m,false,true);
    // With both materials active, prescribe just the conductive cell.
    for (int i=0;i<8;++i) {
        c.temp_bc.push_back({i,{{0.,298.}}});
        c.pore_bc.push_back({i,{{0.,1500.}}});
    }
    c.surfaces.push_back({{0,1,3,2},4,false,{{0.,10.}},{{0.,305.}}});
    c.heat.push_back({2,{{0.,125.}}});
    formulas(m,false);
    const std::vector<double> reference(m.solid.X0.size(),293.15);
    auto needs_heat=[&] { return resident::Tables(m,reference,{1,1}).conduction; };
    c.heat.front().node=8;
    if (!needs_heat()) throw std::runtime_error("M19 free substepped heat source skipped");
    c.heat.clear();
    c.surfaces.front()={{8,9,11,10},4,false,{{0.,10.}},{{0.,305.}}};
    if (!needs_heat()) throw std::runtime_error("M19 free surface flux skipped");
}

inline void erosion_snapshots() {
    auto m=specimen(false);
    m.solid_materials.assign(2,m.cfg);
    m.solid_material_id={0,1};
    m.solid_materials[1].erosion.failtm=31.5*m.cfg.dt;
    for (int i=4;i<8;++i) m.solid_bc[i]=FixX|FixZ;
    struct Capture final : StructuralOutput<double> {
        struct Frame { double step,u,temp,pressure; unsigned char alive; };
        std::vector<Frame> frames;
        Capture() {
            schedule.enabled=OutputSchedule::plot;
            schedule.every[8]=17;
        }
        bool needs_full_state() const override { return false; }
        void append(const StructuralState<double>& s,const std::vector<SectionForce>&,unsigned) override {
            frames.push_back({s.step.step,s.solid_u[4].y,s.node_temp[4],s.node_pore_pressure[4],
                              s.solid_alive[1]});
        }
    };
    Capture cpu;
    solve_structural_cpu_stream<double>(m,nullptr,&cpu);
    if (cpu.frames.size()!=6 || cpu.frames[1].step!=17 || !cpu.frames[1].alive ||
        cpu.frames[2].step!=34 || cpu.frames[2].alive || cpu.frames.back().step!=73 ||
        cpu.frames.back().u==0 || cpu.frames.back().temp<=293.15 || cpu.frames[1].pressure==0)
        throw std::runtime_error("M19 partial output or free-node erosion response");
#ifdef FHY_HAS_CUDA
    if (structural_gpu_available()) {
        Capture gpu;
        solve_structural_gpu_stream<double>(m,nullptr,&gpu);
        if (gpu.frames.size()!=cpu.frames.size()) throw std::runtime_error("M19 missing GPU snapshot");
        for (std::size_t i=0;i<gpu.frames.size();++i) {
            const auto& a=gpu.frames[i];
            const auto& b=cpu.frames[i];
            compare(a.step,b.step,"snapshot cycle");
            compare(a.alive,b.alive,"snapshot deletion");
            compare(a.u*1.e6,b.u*1.e6,"snapshot free displacement (um)");
            compare(a.temp,b.temp,"snapshot temperature");
            compare(a.pressure,b.pressure,"snapshot pressure");
        }
    }
#endif
}

#ifdef FHY_HAS_CUDA
inline void runtime(StructuralModel<double> m) {
    const auto c=solve_structural_cpu(m).state;
    const auto g=solve_structural_gpu(m).state;
    m.cfg.steps=65;
    const auto split=solve_structural_gpu(m).state;
    m.cfg.steps=73;
    const auto resumed=solve_structural_gpu(m,&split).state;
    if (!(c.node_pore_pressure.front()>0 && c.plastic_heat.front()>0))
        throw std::runtime_error("M19 coupled patch did not load");
    for (const auto* s:{&g,&resumed}) {
        compare(s->step.step,c.step.step,"step count");
        for (int i=0;i<m.solid.node_count();++i) {
            compare(s->node_temp[i],c.node_temp[i],"temperature");
            compare(s->thermal_lag[i],c.thermal_lag[i],"temperature lag");
            compare(s->plastic_heat[i],c.plastic_heat[i],"plastic heat");
            compare(s->node_pore_pressure[i],c.node_pore_pressure[i],"pressure");
            compare(s->solid_force[i].y,c.solid_force[i].y,"reaction");
        }
    }
}
#endif
} // namespace m19_gpu

inline void test_m19_gpu() {
    using namespace m19_gpu;
    auto dry=specimen(false);
    dry.multiphysics={};
    if (!resident::Tables(dry,std::vector<double>{},{}).cells.empty())
        throw std::runtime_error("M19 mechanical run created scalar buffers");
    for (bool diffusion:{false,true}) formulas(specimen(diffusion),diffusion);
    mixed_selection();
    erosion_snapshots();
    auto heated=specimen(false);
    heated.multiphysics.tip=.5;
    heated.multiphysics.thermal_material[1].generation={{0.,1.e11},{1.e-5,2.e11}};
    heated.multiphysics.heat={{1,{{0.,150.}}},{1,{{0.,100.},{1.e-5,250.}}}};
    formulas(heated,false);
    auto fixed=specimen(true);
    fixed.multiphysics.temp_bc.clear();
    fixed.multiphysics.pore_bc.clear();
    for (int i=0;i<fixed.solid.node_count();++i) {
        fixed.multiphysics.temp_bc.push_back({i,{{0.,293.},{1.e-5,305.}}});
        fixed.multiphysics.pore_bc.push_back({i,{{0.,1500.}}});
    }
    formulas(fixed,false);
#ifdef FHY_HAS_CUDA
    if (fhy::structural_gpu_available()) {
        for (bool diffusion:{false,true}) runtime(specimen(diffusion));
        std::cout<<"M19 coupled CUDA parity and restart passed\n";
        return;
    }
#endif
    std::cout<<"M19 coupled formulas passed on host, CUDA hardware check skipped\n";
}
