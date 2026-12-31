#pragma once

#include "cpu/structural_cpu.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>

namespace m14_rubber {
using namespace fhy;

inline void require(bool ok,const char* why) {
    if (!ok) throw std::runtime_error(why);
}
inline void close(double x,double expected,double tolerance,const char* why) {
    if (!(std::abs(x-expected)<=tolerance))
        throw std::runtime_error(std::string(why)+" expected "+std::to_string(expected)+
                                 " got "+std::to_string(x));
}

template<class T>
StructuralResult<T> solve(const StructuralModel<T>& m,bool gpu,StructuralOutput<T>* out=nullptr) {
#ifdef FHY_HAS_CUDA
    if (gpu) return solve_structural_gpu_stream<T>(m,nullptr,out);
#else
    (void)gpu;
#endif
    return solve_structural_cpu_stream<T>(m,nullptr,out);
}

inline RubberConfig rubber(bool ogden,double nu=.495) {
    RubberConfig r;
    if (ogden) {
        r.n=2;
        r.mu[0]=8.e5; r.alpha[0]=1.5;
        r.mu[1]=2.e5; r.alpha[1]=4.;
    } else {
        r.a=3.5e5; r.b=1.5e5;
    }
    r.bulk=(ogden ? 2. : 1.)*r.shear()*(1.+nu)/(3.*(1.-2.*nu));
    return r;
}

// Independent finite difference of P=J sigma F^-T with the current
// coordinates as reference. Remove the geometric term H*sigma.
inline void tangent(const RubberConfig& r) {
    const double states[][9]={{1,0,0,0,1,0,0,0,1},{1.3,.7,.2,.05,.9,.1,-.1,0,.8}};
    for (const auto& f:states) {
        double c[6][6]{},stress[6]{};
        require(rubber_tangent(r,f,c) && rubber_stress(r,f,stress),"Rubber tangent failed");
        const double s[][3]={{stress[0],stress[3],stress[5]},
                             {stress[3],stress[1],stress[4]},{stress[5],stress[4],stress[2]}};
        for (int a=0;a<6;++a) {
            const int i=a%3,j=a<3 ? i : (i+1)%3;
            double hi[6]{},lo[6]{};
            constexpr double step=1.e-6;
            for (int side:{1,-1}) {
                double g[9]{};
                std::copy_n(f,9,g);
                for (int k=0;k<3;++k) g[3*i+k]+=side*step*f[3*j+k];
                require(rubber_stress(r,g,side==1 ? hi : lo),"Stress derivative");
            }
            for (int b=0;b<6;++b) {
                const int k=b%3,l=b<3 ? k : (k+1)%3;
                const double value=(hi[b]-lo[b])/(2.*step)+(i==j ? s[k][l] : 0.)-
                    (i==k ? s[j][l] : 0.)-(i==l ? s[k][j] : 0.);
                close(c[b][a],value,1.e-8*r.bulk,"Push-forward material tangent");
                close(c[b][a],c[a][b],1.e-12*r.bulk,"Tangent symmetry");
            }
        }
    }
}

// Incompressible tensile stress relative to the free transverse traction.
inline double axial(const RubberConfig& r,double l) {
    if (!r.n) return 2.*(r.a+r.b/l)*(l*l-1./l);
    double sum=0.;
    for (int i=0;i<r.n;++i) sum+=r.mu[i]*(std::pow(l,r.alpha[i])-std::pow(l,-r.alpha[i]/2.));
    return sum;
}

// The pressure penalty gives sigma22=K(J-1)-axial(lambda/J^(1/3))/(3J).
// With genuinely free faces J differs from one, even for nu=.495.
inline double traction_free(const RubberConfig& r,double l) {
    double lo=.5,hi=1.5;
    for (int k=0;k<64;++k) {
        const double j=.5*(lo+hi);
        if (3.*r.bulk*j*(j-1.)<axial(r,l/std::cbrt(j))) lo=j;
        else hi=j;
    }
    return .5*(lo+hi);
}

enum class Lateral { isochoric, free, prescribed };

template<class T>
StructuralModel<T> patch(const RubberConfig& r,bool implicit,bool shear,Lateral mode=Lateral::isochoric) {
    const bool free_faces=mode==Lateral::free;
    StructuralModel<T> m;
    auto& c=m.cfg;
    c.material=r.n ? MaterialModel::Ogden : MaterialModel::MooneyRivlin;
    c.extended().rubber=r;
    c.rho=1100;
    c.poisson=(3.*r.bulk-2.*r.shear())/(6.*r.bulk+2.*r.shear());
    c.young=2.*(1.+c.poisson)*r.shear();
    c.dt=1.e-5; c.tend=4.*c.dt; c.steps=4;
    c.q1=c.q2=0.;
    if (implicit) {
        m.implicit.enabled=true; m.implicit.imflag=1; m.implicit.dt0=c.dt;
        m.implicit.rctol=sizeof(T)==4 ? .001 : 1.e-9;
    }
    const SolidForm forms[]={SolidForm::Hex8_1Pt,SolidForm::Hex8_8Pt,SolidForm::Tet4_1Pt,
                             SolidForm::Tet4_NodalPressure,SolidForm::Wedge6_2Pt};
    const Vec<T> pos[]={{0,0,0},{1,0,0},{1,1,0},{0,1,0},{0,0,1},{1,0,1},{1,1,1},{0,1,1}};
    const int simplex[]={0,1,3,4,5,7};
    auto& mesh=m.solid;
    const int count=free_faces ? 1 : shear ? 5 : 75;
    mesh.nodes.resize(8*count,-1);
    for (int e=0;e<count;++e) {
        const double l=(6+e/5)/10.;
        const double lateral=mode==Lateral::prescribed ? std::sqrt(traction_free(r,l)/l) : 1./std::sqrt(l);
        const auto form=free_faces ? SolidForm::Hex8_8Pt : forms[e%5];
        mesh.forms.push_back(form);
        for (int a=0;a<solid_corners(form);++a) {
            const auto x=pos[solid_corners(form)==8 ? a : simplex[a]];
            const int node=mesh.node_count();
            mesh.nodes[e+a*count]=node;
            mesh.X0.push_back(T(2*e)+x.x); mesh.Y0.push_back(x.y); mesh.Z0.push_back(x.z);
            mesh.bc.push_back(0);
            m.solid_bc.push_back(static_cast<unsigned char>(free_faces ? 1+(!x.y?2:0)+(!x.z?4:0) : 7));
            const double du[]={shear ? double(x.y) : (l-1.)*x.x,
                               shear ? 0. : (lateral-1.)*x.y,shear ? 0. : (lateral-1.)*x.z};
            for (int k=0;k<(free_faces?1:3);++k)
                if (du[k]) m.solid_motion.push_back({node,k,{{0,0},{c.tend,du[k]}}});
        }
    }
    mesh.build_adjacency();
    return m;
}

template<class T>
void sweep(bool gpu) {
    for (bool ogden:{false,true}) {
        const auto r=rubber(ogden);
        for (bool implicit:{false,true}) {
            const auto m=patch<T>(r,implicit,false);
            const auto end=solve(m,gpu).state;
            for (int e=0;e<m.solid.element_count();++e) {
                const double l=(6+e/5)/10., expected=axial(r,l);
                const auto* s=end.solid_state[e].stress;
                const double tol=sizeof(T)==4 ? 5.e-5 : 1.e-10;
                // Pressure is undetermined for the incompressible problem.
                // Compare its uniaxial traction and also the raw 3D stresses.
                close(double(s[0])-s[1],expected,.0149*std::abs(expected)+1.e-6,"Isochoric uniaxial traction");
                close(s[0],2.*expected/3.,tol*r.shear(),"Raw isochoric sigma11");
                close(s[1],-expected/3.,tol*r.shear(),"Raw isochoric sigma22");
                close(s[2],s[1],tol*r.shear(),"Transverse symmetry");
                close(end.ext_value(e,0,0),l,tol,"Stored F11");
            }
            if (!ogden) {
                const auto sh=solve(patch<T>(r,implicit,true),gpu).state;
                for (const auto& point:sh.solid_state) {
                    const double tol=sizeof(T)==4 ? 30. : 1.e-6;
                    close(point.stress[3],2.*(r.a+r.b),tol,"Finite shear");
                    close(point.stress[0]-point.stress[1],2.*(r.a+r.b),tol,"First Poynting difference");
                    close(point.stress[1]-point.stress[2],-2.*r.b,tol,"Second Poynting difference");
                    close(point.stress[0],(4.*r.a+2.*r.b)/3.,tol,"Poynting normal stress");
                }
            }
        }
    }
}

template<class T>
void lateral(bool gpu) {
    for (bool ogden:{false,true}) for (double nu:{.495,.4995}) {
        auto r=rubber(ogden,nu);
        // Prescribe the independently solved transverse stretch in the
        // explicit patch. The implicit solve below leaves these DOFs free.
        const auto end=solve(patch<T>(r,false,false,Lateral::prescribed),gpu).state;
        for (int e=0;e<int(end.solid_state.size());++e) {
            const double l=(6+e/5)/10., j=traction_free(r,l);
            const auto* stress=end.solid_state[e].stress;
            const double tol=(sizeof(T)==4 ? .0005 : 1.e-8)*r.shear();
            close(stress[0],axial(r,l/std::cbrt(j))/j,tol,"Explicit finite-K axial stress");
            close(stress[1],0.,tol,"Explicit transverse traction Y");
            close(stress[2],0.,tol,"Explicit transverse traction Z");
            if (nu>.499) close(stress[0],axial(r,l),.0149*std::abs(axial(r,l))+tol,
                               "Explicit incompressible limit");
        }
        auto m=patch<T>(r,true,false,Lateral::free);
        m.cfg.steps=15; m.cfg.tend=m.cfg.steps*m.cfg.dt;
        for (int k=0;k<15;++k) {
            const double l=(k+6)/10.;
            for (auto& motion:m.solid_motion) {
                if (!k) motion.displacement={{0.,0.}};
                motion.displacement.push_back({(k+1)*m.cfg.dt,l-1.});
            }
        }
        struct Check final : StructuralOutput<T> {
            const RubberConfig& r;
            double nu;
            Check(const RubberConfig& card,double poisson):r(card),nu(poisson) {
                this->schedule.enabled=OutputSchedule::plot;
                this->schedule.every[8]=1;
            }
            void append(const StructuralState<T>& s,const std::vector<SectionForce>&,unsigned) override {
                if (!s.step.step) return;
                const double l=(s.step.step+5.)/10., j=traction_free(r,l);
                const auto* stress=s.solid_state[0].stress;
                const double tol=(sizeof(T)==4 ? .001 : 1.e-7)*r.shear();
                close(stress[1],0.,tol,"Implicit free transverse traction");
                close(stress[0],axial(r,l/std::cbrt(j))/j,tol,"Implicit finite-K axial stress");
                if (nu>.499) close(stress[0],axial(r,l),.0149*std::abs(axial(r,l))+tol,
                                   "Free uniaxial incompressible limit");
            }
        } history(r,nu);
        solve<T>(m,gpu,&history);
    }
}

inline void cases(bool gpu) {
    for (bool ogden:{false,true}) tangent(rubber(ogden));
    sweep<double>(gpu); sweep<float>(gpu);
    lateral<double>(gpu); lateral<float>(gpu);
}
} // namespace m14_rubber
