#pragma once

#include "cpu/structural_cpu.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include <iostream>

namespace m3c_contact {
using namespace fhy;

inline void check(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

struct HostMap {
    template<class U> U* operator()(std::vector<U>& v) { return v.data(); }
    template<class U> U* scalar(U& x) { return &x; }
};

// On a sloping top quad, only the +x,+z corner of a small plate penetrates.
// All concrete nodes lie outside the footprint. A one-way search sees nothing.
inline void reverse_and_friction() {
    const auto m = make_bar<double>({1,1,1,0,2,1,2});
    RigidPlate<double> p{{0,1.22,0},{.5,.2,.5}};
    p.nx=p.nz=1;
    auto data = make_contact(m,p);
    HostMap host;
    ContactHistory<double> h;
    data.init(h);
    const auto c = data.view(h,host);
    check(c.nforward == 4 && c.nquad == 1 && c.npoint == 8,"Top contact surface");
    Vec<double> x[8], u[8]{}, v[8]{};
    double mass[8];
    unsigned char alive = 1;
    for (int n = 0; n < 8; ++n) {
        x[n]={m.X0[n],m.Y0[n],m.Z0[n]};
        u[n].y=.04*(x[n].x+x[n].z);
        mass[n]=1;
    }
    auto evaluate = [&](Vec<double> rate) {
        for (auto& a : v) a=rate;
        for (int i=0;i<c.nbucket;++i) c.clear_bucket(i);
        c.bin(0,x,u,&alive);
        for (int i=0;i<c.npoint;++i) c.evaluate(i,x,u,v,mass,&alive,.001,.001);
        c.resultant();
        return h.plate.force;
    };
    auto f = evaluate({1,0,0});
    check(f.y > 0 && std::abs(h.plate.moment_z-.5*f.y-.18*f.x) < 1e-11,
          "Reverse corner force and eccentric torque");
    for (int i=0;i<c.npoint-1;++i)
        check(c.hits[i].force.y==0,"Finite plate cutoff");
    Vec<double> scattered[8]{};
    for (int i=0;i<c.npoint;++i) c.scatter(i,scattered);
    double moment = h.plate.moment_z;
    for (int i=0;i<c.nforward;++i) {
        const int n = c.gather_node(i);
        const double w = (.5+.25*x[n].x)*(.5+.25*x[n].z);
        const auto applied = c.gather(i);
        moment += cross(x[n]+u[n]-p.center,applied).z;
        check(std::abs(applied.y+w*f.y)<1e-11 && std::abs(applied.x+w*f.x)<1e-11 &&
              scattered[n].y==applied.y,"Reverse nodal action/reaction and bilinear weights");
    }
    check(std::abs(moment)<1e-11,"Reverse angular momentum balance");
    check(std::abs(f.x/f.y-.05)<1e-12,"Sticking traction");
    f = evaluate({1,0,0});
    check(std::abs(f.x/f.y-.10)<1e-12,"Tangential displacement history");
    f = evaluate({100,0,100});
    check(std::abs(std::hypot(f.x,f.z)/f.y-.3)<1e-12,"Coulomb disk");
    f = evaluate({0,-100,0});
    check(f.y==0 && f.x==0 && f.z==0,"No adhesive dashpot");
    f = evaluate({});
    check(f.x==0 && f.z==0 && f.y>0,"Contact loss resets shear spring");
    alive=0;
    check(evaluate({}).y==0,"Eroded concrete retained contact");
}

inline void newly_exposed() {
    const auto mesh = make_bar<double>({1,2,1,0,.04,.04,.04});
    const RigidPlate<double> p{{0,.022,0},{.03,.003,.03}};
    auto data = make_contact(mesh,p);
    HostMap map;
    ContactHistory<double> h;
    data.init(h);
    auto c=data.view(h,map);
    Vec<double> x[12],u[12]{},v[12]{};
    double mass[12];
    for (int i=0; i<12; ++i) {
        x[i]={mesh.X0[i],mesh.Y0[i],mesh.Z0[i]};
        mass[i]=1;
    }
    unsigned char alive[]={1,1};
    auto evaluate = [&] {
        for (int i=0;i<c.nbucket;++i) c.clear_bucket(i);
        for (int q=0;q<c.nquad;++q) c.bin(q,x,u,alive);
        int forward=0,reverse=0;
        for (int i=0;i<c.npoint;++i) {
            c.evaluate(i,x,u,v,mass,alive,.001,.001);
            if (c.hits[i].force.y>0) ++(i<c.nforward ? forward : reverse);
        }
        return std::make_pair(forward,reverse);
    };
    check(evaluate()==std::make_pair(0,0),"Contact reached an internal face");
    alive[1]=0;
    auto active=evaluate();
    check(active.first==4 && active.second>0,"Top surface after erosion");
    alive[0]=0;
    check(evaluate()==std::make_pair(0,0),"Contact remained after complete deletion");
}

// Transform an asymmetric set of nodes and their velocities into the world
// frame. Only one node is inside the rotated footprint. Common spin produces
// no tangential traction, including at the finite penalty penetration.
inline void rotated_footprint() {
    const auto m = make_bar<double>({1,1,1,0,2,1,2});
    const RigidPlate<double> p{{0,1,0},{.5,.1,.5}};
    auto data = make_contact(m,p);
    HostMap host;
    ContactHistory<double> h;
    data.init(h);
    h.plate.theta_z=.4;
    h.plate.omega_z=5.;
    h.plate.vy=-.25;
    const double cs=std::cos(.4), sn=std::sin(.4);
    const auto c = data.view(h,host);
    Vec<double> x[8], u[8]{}, v[8]{};
    double mass[8];
    unsigned char alive = 1;
    for (int n=0;n<8;++n) {
        const double lx=.5*m.X0[n]+.01, lz=.5*m.Z0[n]+.01;
        const Vec<double> r{cs*lx+.08*sn,sn*lx-.08*cs,lz};
        x[n]=p.center+r;
        v[n]={-5*r.y,-.25+5*r.x,0};
        mass[n]=1;
    }
    for (int i=0;i<c.nbucket;++i) c.clear_bucket(i);
    c.bin(0,x,u,&alive);
    int inside=0;
    for (int i=0;i<c.npoint;++i) {
        c.evaluate(i,x,u,v,mass,&alive,.001,.001);
        const auto f=c.hits[i].force;
        check(std::abs(cs*f.x+sn*f.y)+std::abs(f.z)<1e-10,"Spurious rigid spin slip");
        if (i<c.nforward && f.y>0) {
            const int n=c.gather_node(i);
            check(m.X0[n]<0 && m.Z0[n]<0,"Rotated box edge cutoff");
            ++inside;
        }
    }
    check(inside==1,"Rotated forward contact");
}

inline StructuralModel<double> fixture(double offset, bool free_rz, bool slide = false) {
    StructuralModel<double> m;
    m.solid = make_bar<double>({4,2,2,0,.2,.12,.10});
    // A rigidly supported block isolates the contact and plate dynamics.
    m.solid_bc.assign(m.solid.node_count(),slide ? FixY|FixZ : FixX|FixY|FixZ);
    m.cfg.dt=1e-6;
    m.cfg.steps=40;
    m.cfg.sample_every=1;
    m.contact=true;
    m.plate={{offset,.14,0},{.15,.02,.075},40,1,free_rz};
    m.plate.nx=8;
    m.plate.nz=4;
    m.plate_uy={{0,0},{40e-6,-20e-6}};
    if (slide)
        for (int i=0;i<m.solid.node_count();++i)
            m.solid_motion.push_back({i,0,{{0,0},{40e-6,.0004}}});
    return m;
}

inline void compare(const StructuralResult<double>& ref, const StructuralResult<double>& result) {
    check(ref.samples.size()==result.samples.size(),"Contact sample counts");
    for (std::size_t i=0;i<ref.samples.size();++i) {
        const auto& a = ref.samples[i].plate;
        const auto& b = result.samples[i].plate;
        check(std::abs(a.theta_z-b.theta_z)<1e-12 && std::abs(a.omega_z-b.omega_z)<1e-8 &&
              std::abs(a.force.x-b.force.x)<1e-5 && std::abs(a.force.y-b.force.y)<1e-4 &&
              std::abs(a.moment_z-b.moment_z)<1e-5,"Rigid plate backend parity");
    }
    for (std::size_t n=0;n<ref.state.contact_force.size();++n) {
        const auto d = ref.state.contact_force[n]-result.state.contact_force[n];
        check(dot(d,d)<1e-8,"Contact nodal force backend parity");
    }
}

inline void plate_dynamics() {
    const auto axial = solve_structural_cpu(fixture(0,true)).state.contact.plate;
    auto m = fixture(-.03,true);
    const auto eccentric = solve_structural_cpu(m);
    const auto& free = eccentric.state.contact.plate;
    const auto locked = solve_structural_cpu(fixture(-.03,false)).state.contact.plate;
    check(axial.force.y>0 && std::abs(axial.theta_z)<1e-13,"Concentric RZ symmetry");
    check(free.force.y>0 && free.theta_z>0 && free.omega_z>0,"Eccentric positive RZ tilt");
    check(locked.moment_z>0 && locked.theta_z==0 && locked.omega_z==0,"Locked RZ reaction");
    const auto slide = solve_structural_cpu(fixture(0,false,true));
    for (const auto& s : slide.samples)
        check(std::abs(s.plate.force.x)<=.3*s.plate.force.y+1e-8,"Sliding friction bound");
    const auto f = slide.state.contact.plate.force;
    check(f.y>0 && std::abs(f.x/f.y-.3)<1e-10,"Sliding reached Coulomb limit");
    Vec<double> balance = free.force;
    double moment = free.moment_z;
    for (int n=0;n<m.solid.node_count();++n) {
        const auto v=eccentric.state.contact_force[n];
        const Vec<double> x{m.solid.X0[n],m.solid.Y0[n],m.solid.Z0[n]};
        const Vec<double> r=x-m.plate.center-Vec<double>{0,free.uy,0};
        moment += cross(r,v).z;
        balance = balance+v;
    }
    check(dot(balance,balance)<1e-14,"Contact linear momentum balance");
    check(std::abs(moment)<1e-8,"Contact angular momentum balance");
    std::cout<<"supported_block theta="<<free.theta_z<<" locked_Mz="<<locked.moment_z
             <<" slide_Fx/Fn="<<f.x/f.y<<'\n';
#ifdef FHY_HAS_CUDA
    compare(eccentric,solve_structural_gpu(m));
#endif
    m.cfg.assembly=AssemblyMode::Atomic;
    compare(eccentric,solve_structural_cpu(m));
#ifdef FHY_HAS_CUDA
    compare(eccentric,solve_structural_gpu(m));
#endif
}

// Reproduce the geometric and loading data of the R12 eccentric_plate_rz
// comparison. The prescribed data specify tilt sign and the Coulomb bound.
inline void eccentric_r12() {
    StructuralModel<double> m;
    m.solid = make_bar<double>({2,5,2,0,.04,.10,.04});
    for (auto& x : m.solid.X0) x += .03;
    m.solid_bc.resize(m.solid.node_count());
    for (int n=0; n<m.solid.node_count(); ++n)
        if (m.solid.bc[n]&Bottom) m.solid_bc[n]=FixX|FixY|FixZ;
    m.cfg.tend=.015;
    m.cfg.sample_every=1;
    m.contact=true;
    const double mass = 7850*.16*.02*.08;
    m.plate={{0,.1105,0},{.08,.01,.04},mass,mass*(.16*.16+.02*.02)/12,true};
    m.plate.nx=8; m.plate.nz=4;
    for (int i=0; i<=100; ++i)
        m.plate_uy.push_back({m.cfg.tend*i/100,-.0015*smooth_step(i*.01)});
    const auto result = solve_structural_cpu(m);
    double peak=0, peak_x=0, local_ratio=0, global_ratio=0;
    for (const auto& s : result.samples) {
        const auto& p = s.plate;
        const double c = std::cos(p.theta_z), r = std::sin(p.theta_z);
        const double fn = c*p.force.y-r*p.force.x;
        const double ft = c*p.force.x+r*p.force.y;
        check(std::hypot(ft,p.force.z)<=.3*fn+1e-8,"R12 eccentric plate friction bound");
        check(std::abs(p.normal_force-fn)<1e-8 &&
              std::abs(p.friction_force.x)<=.3*fn+1e-8 &&
              std::abs(p.friction_force.x-c*ft)<1e-8,
              "Horizontal friction component of the tilted plate");
        // Global Fx also contains the horizontal projection of the normal.
        // Keep this separate from the local tangential traction.
        if (fn>0) {
            local_ratio = std::max(local_ratio,std::hypot(ft,p.force.z)/fn);
            global_ratio = std::max(global_ratio,std::abs(p.force.x)/fn);
        }
        peak_x = std::max(peak_x,std::abs(p.force.x));
        peak = std::max(peak,fn);
    }
    const auto& p = result.state.contact.plate;
    check(peak>0 && p.theta_z>0,"R12 eccentric contact and tilt direction");
    std::cout<<"eccentric_plate_rz theta="<<p.theta_z<<" peak_Fn="<<peak
             <<" peak_abs_Fx="<<peak_x<<" max_local_Ft/Fn="<<local_ratio
             <<" max_global_abs_Fx/Fn="<<global_ratio<<'\n';
#ifdef FHY_HAS_CUDA
    const auto gpu = solve_structural_gpu(m);
    check(std::abs(p.theta_z-gpu.state.contact.plate.theta_z)<1e-6,
          "R12 eccentric free rotation CPU/CUDA parity");
#endif
}

} // namespace m3c_contact

inline void test_m3c_contact() {
    m3c_contact::reverse_and_friction();
    m3c_contact::rotated_footprint();
    m3c_contact::newly_exposed();
    m3c_contact::plate_dynamics();
    m3c_contact::eccentric_r12();
}
