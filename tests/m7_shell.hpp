#pragma once

#include "common/shell.hpp"
#include "structural_exact.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

namespace m7_shell {
using namespace fhy;
using test_detail::require;

inline void material(bool tabulated) {
    // Exact backward-Euler uniaxial plastic loading, including the lateral
    // contraction. Starting from zero this crosses the first hardening knot.
    ShellMaterial<double> m;
    m.sigy=350.e6;
    m.etan=1.e9;
    m.beta=.3;
    const TimePoint table[]={{0,350.e6},{.002,375.e6},{.02,410.e6}};
    if (tabulated) m.dynamic.hardening={0,3};
    const double p=.01;
    const double sigma=tabulated ? 375.e6+35.e6*(p-.002)/.018 : m.sigy+m.hardening()*p;
    const Vec<double> strain{sigma/m.E+p,-m.nu*sigma/m.E-.5*p,0};
    ShellPoint<double> ip{};
    shell_detail::plane_stress(ip,m,strain,{},.001,table);
    require(std::abs(ip.stress[0]/sigma-1)<1.e-10 && std::abs(ip.stress[1]/sigma)<1.e-10 &&
            ip.stress[2]==0 && std::abs(ip.epsp-p)<1.e-12,"shell plane stress return");
    if (!tabulated)
        require(std::abs(1.5*ip.back[0]/((1-m.beta)*m.hardening()*p)-1)<1.e-10,
                "shell mixed hardening");

    // Pure shear at the Cowper-Symonds reference rate doubles flow stress.
    m.dynamic.src=1;
    m.dynamic.srp=5;
    m.etan=0;
    ip={};
    shell_detail::plane_stress(ip,m,{0,0,.02},{},.02/std::sqrt(3.),table);
    const double flow=tabulated ? m.dynamic.flow(table,ip.epsp) : m.sigy;
    require(std::abs(ip.stress[3]*std::sqrt(3.)/(2*flow)-1)<1.e-10 && ip.epsp>0,
            "shell dynamic shear return");

    ShellElement<double> e;
    e.h=.01;
    e.mat=m;
    e.mat.fs_fail=.001;
    const Vec<double> x[4]={{0,0,0},{1,0,0},{1,1,0},{0,1,0}};
    const Vec<double> v[4]={{0,0,0},{0,0,0},{std::sqrt(3.),0,0},{std::sqrt(3.),0,0}}, w[4]{};
    auto s=make_shell_state(e,x);
    ShellForces<double> out;
    unsigned char alive=1;
    advance_shell(e,x,v,w,.02/std::sqrt(3.),s,alive,out,table);
    require(!alive && s.ip[0].epsp>.001 && s.ip[e.nip-1].epsp>.001,"shell FS/FAIL");
    for (int a=0; a<4; ++a)
        require(dot(out.force[a],out.force[a])==0 && dot(out.moment[a],out.moment[a])==0,
                "eroded shell resistance");
}

// Pivoted symmetric elimination also detects negative stiffness.
inline int rank(double a[][24], int n) {
    int k=0;
    for (; k<n; ++k) {
        int p=k;
        for (int i=k; i<n; ++i) {
            require(a[i][i]>-1.e-11,"shell negative eigenvalue");
            if (a[i][i]>a[p][p]) p=i;
        }
        if (a[p][p]<1.e-11) break;
        if (p!=k) {
            for (int i=k; i<n; ++i) std::swap(a[i][p],a[i][k]);
            for (int i=k; i<n; ++i) std::swap(a[p][i],a[k][i]);
        }
        for (int i=k+1; i<n; ++i)
            for (int j=k+1; j<n; ++j) a[i][j]-=a[i][k]*a[k][j]/a[k][k];
    }
    return k;
}

inline double& component(Vec<double>* u, Vec<double>* w, int i) {
    auto& a=(i%6<3 ? u : w)[i/6];
    return i%3==0 ? a.x : i%3==1 ? a.y : a.z;
}

inline void modes(int n, const Vec<double>* x) {
    ShellElement<double> e;
    e.h=.04;
    e.count=n;
    const auto base=make_shell_state(e,x);
    const double mass=e.mat.rho*base.area*e.h/n;
    const double inertia=mass*shell_gyration2(e,base);
    const int dofs=6*n;
    // Form the tangent from individual velocity columns. The normalized
    // stiffness dt^2 M^-1/2 K M^-1/2 must have spectrum in [0,4).
    double k[24][24]{}, margin[24][24]{};
    for (int i=0; i<dofs; ++i) {
        auto s=base;
        Vec<double> v[4]{}, w[4]{};
        component(v,w,i)=1/std::sqrt(i%6<3 ? mass : inertia);
        unsigned char alive=1;
        ShellForces<double> out{};
        const double dt=advance_shell(e,x,v,w,1.,s,alive,out);
        Vec<double> f{}, torque{};
        for (int a=0; a<n; ++a) {
            f=f+out.force[a];
            torque=torque+cross(x[a],out.force[a])+out.moment[a];
        }
        require(dot(f,f)+dot(torque,torque)<1.e-8,"shell resultant force or moment");
        for (int j=0; j<dofs; ++j) {
            k[i][j]=dt*dt*component(out.force,out.moment,j)/std::sqrt(j%6<3 ? mass : inertia);
            if (i>j) require(std::abs(k[i][j]-k[j][i])<1.e-11,"shell virtual work symmetry");
            margin[i][j]=(i==j ? 4. : 0.)-k[i][j];
        }
    }
    require(rank(k,dofs)==dofs-6,"shell drill or hourglass mechanism");
    require(rank(margin,dofs)==dofs,"shell CFL stability");
}

// MacNeal & Harder (1985) thick twisted cantilever, inch/lbf. Unit
// distributed loads on the free end, as in Altair verification OS-V:0700.
// Solve the initial tangent directly to exclude ramp and inertia effects.
inline void twisted_beam(int n) {
    ShellElement<double> e;
    e.h=.32; e.mat.E=29.e6; e.mat.nu=.22; e.count=n;
    constexpr int nx=36, ny=3, strip=ny+1, size=nx*strip*6, band=(strip+2)*6;
    std::vector<std::array<double,band>> a(size);
    std::vector<std::array<double,2>> rhs(size);
    const auto position=[&](int i) {
        const double u=double(i/strip)/nx, y=1.1*(double(i%strip)/ny-.5);
        const double angle=.5*std::acos(-1.)*u;
        return Vec<double>{12*u,y*std::cos(angle),y*std::sin(angle)};
    };
    const int corner[]={0,strip,strip+1,1};
    for (int k=0; k<nx*strip; ++k) {
        if (k%strip==ny) continue;
        for (int side=0; side<(n==3 ? 2 : 1); ++side) {
            int id[4]{};
            Vec<double> x[4]{};
            for (int i=0; i<n; ++i) {
                id[i]=k+corner[(i+2*side)%4];
                x[i]=position(id[i]);
            }
            // Remove the six locked DOFs at each node of the root.
            const auto dof=[&](int i){return (id[i/6]-strip)*6+i%6;};
            for (int i=0; i<6*n; ++i) {
                const int row=dof(i);
                if (row<0) continue;
                auto s=make_shell_state(e,x);
                Vec<double> v[4]{}, w[4]{};
                component(v,w,i)=1;
                unsigned char alive=1;
                ShellForces<double> out;
                advance_shell(e,x,v,w,1.,s,alive,out);
                for (int j=0; j<6*n; ++j)
                    if (dof(j)>=row) a[row][dof(j)-row]+=component(out.force,out.moment,j);
            }
        }
    }
    const auto tip=[&](int j,int p){ return size-6*strip+6*j+p+1; };
    const auto weight=[&](int j){ return (j==0 || j==ny ? .5 : 1.)/ny; };
    for (int j=0; j<strip; ++j)
        for (int p=0; p<2; ++p) rhs[tip(j,p)][p]=weight(j);
    // Eliminate both right hand sides with a single upper-band factorization.
    for (int i=0; i<size; ++i) {
        require(a[i][0]>0,"twisted strip mechanism");
        const int end=std::min(size,i+band);
        for (int j=i+1; j<end; ++j) {
            const double r=a[i][j-i]/a[i][0];
            for (int k=j; k<end; ++k) a[j][k-j]-=r*a[i][k-i];
            for (int p=0; p<2; ++p) rhs[j][p]-=r*rhs[i][p];
        }
    }
    const double reference[]={.001754,.005424};
    for (int p=0; p<2; ++p) {
        for (int i=size-1; i>=0; --i) {
            for (int j=i+1; j<std::min(size,i+band); ++j) rhs[i][p]-=a[i][j-i]*rhs[j][p];
            rhs[i][p]/=a[i][0];
        }
        double displacement=0;
        for (int j=0; j<strip; ++j) displacement+=weight(j)*rhs[tip(j,p)][p];
        require(std::abs(displacement/reference[p]-1)<.06,"twisted cantilever tip compliance");
    }
}

inline void patch(int n, const Vec<double>* x, bool lobatto) {
    ShellElement<double> e;
    e.count=n;
    e.lobatto=lobatto;
    e.h=.02;
    const auto base=make_shell_state(e,x);
    const shell_detail::Geometry<double> g(x,n);
    const double rate=.012;
    const Vec<double> spin{.07,-.04,.03}, drift{.42,.03,.02};
    // Constant curvature superposed on rigid motion. The velocity offset
    // through the signed warp arm keeps the center plane in pure bending.
    Vec<double> v[4]{}, w[4]{};
    for (int i=0; i<n; ++i) {
        const auto r=g.pos[i];
        const double wy=rate*r.x;
        w[i]=spin+g.frame.global({0,wy,0});
        v[i]=drift+cross(spin,x[i])+g.frame.global({r.z*wy,0,-.5*r.x*wy});
    }
    for (int nip=2; nip<=9; ++nip) {
        e.nip=nip;
        auto s=base;
        ShellForces<double> out;
        unsigned char alive=1;
        advance_shell(e,x,v,w,1.,s,alive,out);
        double power=0;
        for (int i=0; i<n; ++i) power+=dot(v[i],out.force[i])+dot(w[i],out.moment[i]);
        const double bending=e.mat.E*e.h*e.h*e.h/(12*(1-e.mat.nu*e.mat.nu));
        require(std::abs(power/(rate*rate*bending*base.area)-1)<1.e-9,
                "shell warped bending patch and thickness quadrature");
        const double surface=6*bending*rate/(e.h*e.h);
        const double zeta=s.ip[nip-1].stress[0]/surface;
        require((lobatto && nip>2) ? std::abs(zeta-1)<1.e-9 : zeta>0 && zeta<1,
                "shell surface point selection");
        for (int i=0; i<nip; ++i)
            require(std::abs(s.ip[i].stress[4])+std::abs(s.ip[i].stress[5])<.001,
                    "Kirchhoff patch transverse shear");
    }
}

inline void hourglass(const Vec<double>* x,int ihq) {
    ShellElement<double> e;
    e.h=.02;
    e.ihq=ihq;
    const Vec<double> hg[4]={{1,0,0},{-1,0,0},{1,0,0},{-1,0,0}}, rest[4]{};
    auto s=make_shell_state(e,x);
    ShellForces<double> out;
    unsigned char alive=1;
    advance_shell(e,x,hg,rest,1.e-5,s,alive,out);
    const auto force=out.force[0].x;
    require(force>0 && out.force[1].x==-force && s.ip[0].stress[0]==0,
            "shell alternating velocity mode");
    advance_shell(e,x,rest,rest,1.e-5,s,alive,out);
    require(out.force[0].x==(ihq==4 ? force : 0),"shell stiffness and viscous hourglass laws");
}

inline void run() {
    material(false);
    material(true);
    const Vec<double> flat[4]={{0,0,0},{1,0,0},{1,1,0},{0,1,0}};
    const Vec<double> ribbon[4]={{0,0,0},{1.4,.2,.23},{1.2,1,-.18},{-.1,.9,0}};
    const Vec<double> thin[4]={{0,0,0},{24,0,0},{24,1,0},{0,1,0}};
    hourglass(flat,4);
    hourglass(flat,1);
    for (int n=3; n<=4; ++n) {
        modes(n,flat);
        modes(n,ribbon);
        modes(n,thin);
        patch(n,flat,false);
        patch(n,ribbon,false);
        patch(n,ribbon,true);
        twisted_beam(n);
    }
}

} // namespace m7_shell
