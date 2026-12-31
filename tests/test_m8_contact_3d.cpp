#include "cpu/structural_cpu.hpp"
#include "common/contact_setup.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include "m8_decks.hpp"
#include "m8_frontend.hpp"
#include "m8_geometry.hpp"
#include "m8_topology.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>

namespace m8 {
using V=Vec<double>;
template<class T>
V fp(Vec<T> x) { return {double(x.x),double(x.y),double(x.z)}; }
double norm(V a) { return std::sqrt(dot(a,a)); }

template<class T>
void exact_state(const StructuralState<T>& a,const StructuralState<T>& b) {
    test_detail::exact_state(a,b);
    test_detail::exact(a.contact_springs,b.contact_springs,"3D contact springs");
    test_detail::exact(a.rigid_contact,b.rigid_contact,"3D rigid contact wrenches");
    test_detail::exact(a.contact_resultants,b.contact_resultants,"3D contact resultants");
}

template<class T>
void parity(const StructuralResult<T>& ref,const StructuralResult<T>& run) {
    const double tol=sizeof(T)==4 ? .02 : 1.e-5;
    double scale=0, error=0;
    for (std::size_t i=0; i<ref.state.solid_u.size(); ++i) {
        const V u=fp(ref.state.solid_u[i]), diff=fp(run.state.solid_u.at(i))-u;
        require(std::isfinite(dot(diff,diff)),"nonfinite contact displacement");
        scale=std::max(scale,norm(u));
        error=std::max(error,norm(diff));
    }
    require(error<=1.e-10+tol*scale,"M8 displacement parity");
    require(ref.state.solid_alive==run.state.solid_alive,"M8 erosion parity");
    const auto peak=ref.peak_contact_force.at(0);
    require(norm(run.peak_contact_force.at(0)-peak)<=1.e-6+tol*norm(peak),"M8 peak force parity");
}

// Stop by step to preserve the continuous time grid and all kick lengths.
template<class T,class Solve,class Inspect>
void restart_at(const Files& files,const StructuralModel<T>& m,Solve solve,
                const StructuralResult<T>& full,int steps,Inspect inspect) {
    auto cut=m;
    cut.cfg.steps=steps;
    cut.cfg.threads=4;
    const auto partial=solve(cut,nullptr);
    inspect(partial);
    save_structural_checkpoint(files.checkpoint(),partial.state);
    const auto saved=load_structural_checkpoint(files.checkpoint(),m);
    exact_state(saved,partial.state);
    const auto resumed=solve(m,&saved);
    exact_state(resumed.state,full.state);
}

// Check R12 criteria on every path. Compare the complete CPU Gather state
// byte-for-byte, including the ordered output history and contact springs.
template<class T,class Check,class Restart>
void exercise(StructuralModel<T> m,Check check,Restart restart) {
    require(!m.contact && m.contacts.size()==1,"M8 interface routing");
    m.cfg.threads=1;
    const auto ref=solve_structural_cpu(m);
    check(ref,true);
    m.cfg.threads=4;
    const auto parallel=solve_structural_cpu(m);
    exact_state(parallel.state,ref.state);
    test_detail::exact(parallel.peak_contact_force,ref.peak_contact_force,"Gather peak resultants");
    test_detail::exact(parallel.exposed_contacts,ref.exposed_contacts,"Gather eroding contacts");
    require(parallel.samples.size()==ref.samples.size(),"Gather sample count");
    for (std::size_t i=0; i<ref.samples.size(); ++i)
        test_detail::exact(parallel.samples[i].contact_resultants,ref.samples[i].contact_resultants,
                           "Gather resultant samples");
    restart(solve_structural_cpu<T>,ref);
    const auto compare=[&](const auto& run) { check(run,false); parity(ref,run); };
#ifdef FHY_HAS_CUDA
    const auto gpu=solve_structural_gpu(m);
    compare(gpu);
    restart(solve_structural_gpu<T>,gpu);
#endif
    m.cfg.assembly=AssemblyMode::Atomic;
    compare(solve_structural_cpu(m));
#ifdef FHY_HAS_CUDA
    compare(solve_structural_gpu(m));
#endif
}

template<class T,class Check>
void exercise(const StructuralModel<T>& m,Check check) {
    exercise(m,check,[&](auto,const auto&){});
}

template<class T>
V velocity(Block b,const StructuralResult<T>& r,double mass) {
    V p{};
    double total=0;
    for (int n=b.first; n<b.end(); ++n) {
        total+=r.solid_mass[n];
        p=p+fp(r.state.solid_v[n])*double(r.solid_mass[n]);
    }
    require(std::abs(total-mass)<(sizeof(T)==4 ? 1.e-5 : 1.e-12),"block mass");
    return p*(1/total);
}

// Independent nodal integral about a fixed origin, including orbital and
// spin contributions. A change of tangential impulse application point
// without a balancing couple is detectable even with perfect linear balance.
template<class T>
void balance(const StructuralModel<T>& m,const StructuralResult<T>& r) {
    V dp{}, dh{};
    for (int n=0; n<m.solid.node_count(); ++n) {
        const V x0{m.solid.X0[n],m.solid.Y0[n],m.solid.Z0[n]};
        const V x=x0+fp(r.state.solid_u[n]);
        const V p0=fp(m.solid_v[n])*double(r.solid_mass[n]);
        const V p=fp(r.state.solid_v[n])*double(r.solid_mass[n]);
        dp=dp+(p-p0);
        dh=dh+(cross(x,p)-cross(x0,p0));
    }
    const double tol=sizeof(T)==4 ? 1.e-4 : 1.e-10;
    require(norm(dp)<tol,"free bars: linear momentum");
    require(norm(dh)<tol,"free bars: angular momentum");
}

template<class T>
void bars(const Files& files) {
    Deck d(1.e-6,.00035);
    d.cards << "*PART\n2,1,1\n";
    const auto a=d.block(1,2,2,10,{0,0,0},{.04,.04,.20});
    const auto b=d.block(2,2,2,10,{0,0,.2005},{.04,.04,.20});
    d.cards << "*INITIAL_VELOCITY_GENERATION\n1,2,0,2,0,10\n0,0,0,0,0,0,0\n"
               "*CONTACT_AUTOMATIC_SURFACE_TO_SURFACE\n1,2,3,3\n.2,.2,0,0,0,0,0,1e20\n1,1\n";
    auto m=files.load<T>(d);
    m.cfg.sample_every=1;
    const auto check=[&](const StructuralResult<T>& r,bool report) {
        const V v1=velocity(a,r,2.512), v2=velocity(b,r,2.512);
        const double peak=r.peak_contact_force.at(0).z;
        if (report) std::cout << "bars FP" << 8*sizeof(T) << " vz " << v1.z << ", " << v2.z
                              << " vx " << v1.x << ", " << v2.x << " m/s, Fz peak " << .001*peak << " kN\n";
        balance(m,r);
        require(std::abs(v1.z)<.7 && v2.z>9.3,"R12 bars vz (0.205, 9.795 m/s)");
        require(v2.x>=.28 && v2.x<=.44,"R12 bars vx (1.644, 0.356 m/s)");
        require(peak>=180000 && peak<=290000,"R12 bars Fz peak (225.67 kN)");
        V impulse{}, prev{};
        double sampled=0;
        for (const auto& s : r.samples) {
            const auto f=s.contact_resultants.at(0);
            impulse=impulse+(prev+f)*(.5*s.dt);
            prev=f;
            sampled=std::max(sampled,std::abs(f.z));
        }
        require(sampled==peak,"bar sampled force peak");
        require(norm(impulse+v2*2.512)<(sizeof(T)==4 ? 1.e-4 : 1.e-10),
                "bar slave resultant impulse vs master momentum");
    };
    const auto restart=[&](auto solve,const StructuralResult<T>& full) {
        restart_at(files,m,solve,full,80,[&](const auto& hit) {
            balance(m,hit);
            const auto& springs=hit.state.contact_springs;
            require(std::any_of(springs.begin(),springs.end(),[&](const auto& h){
                return h.face>=0 && dot(h.slip,h.slip)>0;
            }),"checkpoint is not in frictional contact");
        });
        auto changed=m;
        changed.contacts.front().fs+=.01;
        bool rejected=false;
        try { (void)load_structural_checkpoint(files.checkpoint(),changed); }
        catch (const std::runtime_error&) { rejected=true; }
        require(rejected,"restart accepted different static friction");
    };
    exercise(m,check,restart);
}

template<class T>
V reaction(const StructuralModel<T>& m,const StructuralResult<T>& r) {
    V f{};
    for (int n=0; n<m.solid.node_count(); ++n)
        if (m.solid_bc[n]) f=f+fp(r.state.solid_force[n]);
    return f;
}

template<class T>
void arms(const Files& files) {
    Deck d(1.e-6,.01);
    const auto lo=d.block(1,8,1,1,{0,0,0},{.16,.010,.02});
    const auto hi=d.block(1,8,1,1,{0,.012,0},{.16,.010,.02});
    d.clamp(lo.x_face(0));
    d.clamp(hi.x_face(0));
    d.drive(hi.x_face(8),2,-.006);
    const auto free=files.load<T>(d);
    const auto baseline=solve_structural_cpu(free);
    const double single=reaction(free,baseline).y;
    const double free_gap=.002+baseline.state.solid_u[hi.index(8,0,0)].y-
                          baseline.state.solid_u[lo.index(8,1,0)].y;
    require(single>0 && baseline.state.solid_u[lo.index(8,1,0)].y==0 &&
            std::abs(free_gap+.004)<1.e-9,"uncoupled arms must overlap by 4 mm");
    d.cards << "*CONTACT_AUTOMATIC_SINGLE_SURFACE\n1,0,3,0\n0,0\n1,1\n";
    const auto m=files.load<T>(d);
    exercise(m,[&](const StructuralResult<T>& r,bool report){
        const auto& u=r.state.solid_u;
        double gap=1, dy=0;
        for (int k=0; k<=1; ++k) for (int i=0; i<=8; ++i) {
            const double lower=u[lo.index(i,1,k)].y;
            gap=std::min(gap,.002+u[hi.index(i,0,k)].y-lower);
            if (i==8) dy+=.5*lower;
        }
        const double ratio=reaction(m,r).y/single;
        if (report) std::cout << "arms FP" << 8*sizeof(T) << " dy_bot " << 1000*dy
                              << " mm, minimum gap " << 1000*gap << " mm, Fy ratio " << ratio << '\n';
        require(dy<-.00030 && gap>=-.0002,"single surface tip and gap");
        require(ratio>1.7,"single surface root reaction ratio");
    });
}

template<class T>
void tied(const Files& files) {
    Deck mono(1.e-6,.01);
    const auto ref=mono.block(1,2,2,8,{0,0,0},{.06,.06,.2});
    mono.clamp(ref.z_face(0));
    mono.drive(ref.z_face(8),1,.002);
    const auto continuous=files.load<T>(mono);
    const double base=reaction(continuous,solve_structural_cpu(continuous)).x;
    require(std::abs(base+153490)<.05*153490,"R12 monolithic root Fx");
    Deck d(1.e-6,.01);
    d.cards << "*PART\n2,1,1\n";
    const auto lo=d.block(1,2,2,4,{0,0,0},{.06,.06,.10});
    const auto hi=d.block(2,3,3,4,{0,0,.10},{.06,.06,.10});
    d.clamp(lo.z_face(0));
    d.drive(hi.z_face(4),1,.002);
    d.cards << "*CONTACT_TIED_SURFACE_TO_SURFACE\n2,1,3,3\n0,0\n1,1\n";
    const auto m=files.load<T>(d);
    exercise(m,[&](const StructuralResult<T>& r,bool report) {
        const double fx=reaction(m,r).x;
        double gap=0;
        const auto& u=r.state.solid_u;
        // Reconstruct Q4 displacements independently at all 16 fine nodes.
        for (int j=0; j<=3; ++j) for (int i=0; i<=3; ++i) {
            const int a=i/2, b=j/2;
            const double x=2.*i/3-a, y=2.*j/3-b;
            V q{};
            for (int t=0; t<=1; ++t) for (int s=0; s<=1; ++s)
                q=q+fp(u[lo.index(a+s,b+t,4)])*((s ? x : 1-x)*(t ? y : 1-y));
            gap=std::max(gap,norm(q-fp(u[hi.index(i,j,0)])));
        }
        if (report) std::cout << "tied FP" << 8*sizeof(T) << " Fx " << .001*fx
                              << " kN, monolithic " << .001*base << " kN, max jump " << 1.e6*gap << " um\n";
        require(std::abs(fx+153900)<.05*153900,"R12 tied root Fx");
        require(gap<.01*.002,"tied jump exceeds 1% of imposed displacement");
    });
}

template<class T>
void erosion(const Files& files) {
    Deck d(1.e-6,.0012);
    d.cards << "*PART\n2,1,2\n*MAT_PLASTIC_KINEMATIC\n2,2400,30e9,.2,40e6,100e6,1\n0,0,.06\n";
    // Use the same initial 0.5 mm clearance as in the two-bar impact.
    const auto striker=d.block(1,2,2,2,{.02,.02,.0605},{.04,.04,.04});
    const auto target=d.block(2,4,4,3,{0,0,0},{.08,.08,.06});
    const int top=d.elements-target.nx*target.ny, middle=top-target.nx*target.ny;
    d.clamp(target.z_face(0));
    d.cards << "*INITIAL_VELOCITY_GENERATION\n1,2,0,0,0,-60\n0,0,0,0,0,0,0\n"
               "*CONTACT_ERODING_SURFACE_TO_SURFACE\n1,2,3,3\n0,0\n1,1\n1,0,0\n";
    auto m=files.load<T>(d);
    m.cfg.sample_every=1;
    contact3d::Workspace<T> topology;
    topology.build(m);
    const auto check=[&](const StructuralResult<T>& r,bool report) {
        const auto& alive=r.state.solid_alive;
        const auto lost=std::count(alive.begin()+top,alive.end(),0);
        const double vz=velocity(striker,r,.5024).z;
        // A deleted cell can also expose a vertical side wall. Inspect the
        // final striker spring hosts to require a *horizontal* face at the
        // original z=40 mm boundary of the surviving second layer.
        int hits=0;
        for (std::size_t i=0; i<topology.queries.size(); ++i) {
            const auto& h=r.state.contact_springs.at(i);
            if (h.face<0 || topology.queries[i].sign<0) continue;
            const auto& f=topology.faces.at(h.face);
            if (f.left>=middle && f.left<top && f.right>=top && alive.at(f.left) && !alive.at(f.right))
                ++hits;
        }
        double late=0;
        for (const auto& s : r.samples)
            if (s.time>.0005) late=std::max(late,s.contact_resultants.at(0).z);
        if (report) std::cout << "erosion FP" << 8*sizeof(T) << " top layer deleted " << lost
                              << ", second-layer hosts " << hits << ", second peak " << .001*late
                              << " kN, striker vz " << vz << " m/s\n";
        require(lost>0 && hits>0 && r.exposed_contacts.at(0)>0 && late>0,
                "eroding surface did not expose and engage layer two");
        require(vz>=-25 && vz<=15,"R12 striker vz (-13.22 m/s)");
    };
    const auto restart=[&](auto solve,const StructuralResult<T>& full) {
        restart_at(files,m,solve,full,500,[&](const auto& partial) {
            const auto& alive=partial.state.solid_alive;
            require(std::count(alive.begin()+top,alive.end(),0)>0 &&
                    partial.state.contact_resultants.at(0).z==0,"restart between erosion and impact");
        });
    };
    exercise(m,check,restart);
}
} // namespace m8

int main() {
    try {
        test_m8_geometry();
        test_m8_topology();
        test_m8_frontend();
        const m8::Files files;
        m8::bars<double>(files);
        m8::bars<float>(files);
        m8::arms<double>(files);
        m8::arms<float>(files);
        m8::tied<double>(files);
        m8::tied<float>(files);
        m8::erosion<double>(files);
        m8::erosion<float>(files);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
