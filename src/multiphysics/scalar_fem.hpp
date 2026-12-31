#pragma once

#include "common/structural_model.hpp"
#include "implicit/pcg_solver.hpp"

namespace fhy {
namespace scalar_fem {

using Field=std::vector<double>;
using Entries=std::vector<Triplet>;

template<class T>
Vec<double> position(const Mesh<T>& a,int i) { return {a.X0.at(i),a.Y0.at(i),a.Z0.at(i)}; }

// Reference-domain integration for a scalar Q1/P1 field. Reduced mechanical
// integration must not leave zero-energy diffusion modes. The wedge uses
// a degree-two triangle rule times two Gauss points along the prism axis.
struct Cell {
    int n,id[8]{};
    Vec<double> x[8]{};
    double volume=0,weight[8]{},k[8][8]{};
    template<class T>
    Cell(const Mesh<T>& a,int e,Vec<double> conductivity):n(a.corners(e)) {
        for (int i=0;i<n;++i) {
            id[i]=a.nodes[i*a.element_count()+e];
            x[i]=position(a,id[i]);
        }
        constexpr double gauss=0.57735026918962576451;
        for (int p=0;p<(n==4?1:n);++p) {
            double shape[8]{};
            Geometry<double> g{};
            if (n==4) {
                g=solid_detail::tet(x);
                for (int i=0;i<4;++i) shape[i]=.25;
            } else if (n==8) {
                g=solid_detail::hex_point(x,p);
                for (int i=0;i<n;++i) {
                    shape[i]=.125;
                    const int signs[]={0x66,0xcc,0xf0};
                    for (int j=0;j<3;++j)
                        shape[i]*=1+((((signs[j]>>i)^(p>>j))&1)?-gauss:gauss);
                }
            } else {
                for (int i=0;i<n;++i) {
                    const double z=p<3?-gauss:gauss, sign=i<3?-1.:1.;
                    const double l=(i%3==p%3?4.:1.)/6, d=.5*(1+sign*z);
                    shape[i]=l*d;
                    g.grad[i]={i%3==0?-d:i%3==1?d:0,i%3==0?-d:i%3==2?d:0,.5*l*sign};
                }
                solid_detail::transform<6>(x,g,1./6);
            }
            if (!(g.volume>0)) throw std::runtime_error("Invalid scalar element Jacobian");
            volume+=g.volume;
            for (int i=0;i<n;++i) {
                weight[i]+=shape[i]*g.volume;
                const auto u=g.grad[i];
                const Vec<double> flux{conductivity.x*u.x,conductivity.y*u.y,conductivity.z*u.z};
                for (int j=0;j<=i;++j) k[i][j]+=dot(flux,g.grad[j])*g.volume;
            }
        }
        for (int i=0;i<n;++i) for (int j=0;j<i;++j) k[j][i]=k[i][j];
    }
};

struct Boundary {
    std::vector<char> fixed;
    Field value;
    Boundary(const Field& capacity,const std::vector<ScalarNode>& bc,double end)
        :fixed(capacity.size()),value(capacity.size()) {
        // Dry regions or nodes orphaned by erosion have no scalar equation.
        for (std::size_t i=0;i<capacity.size();++i) fixed[i]=capacity[i]==0;
        for (const auto& node:bc) {
            fixed.at(node.node)=1;
            value.at(node.node)=scalar_value(node.value,end);
        }
    }
};

// Explicitly requested PCG and device auto-selection use M12's resident
// CUDA matrix product. A CPU direct factorization can be reused across
// every line search at the same consolidation time level.
class Factor {
    SparseLDLSolver direct;
    PcgSolver iterative;
    bool pcg=false;
    double tol=1.e-11;
public:
    void factorize(const CsrMatrix& a,int method,const ImplicitGpuOps* gpu,double tolerance=1.e-11) {
        pcg=method==2 || (method==0 && (gpu || a.n>18000));
        tol=tolerance;
        if (!pcg) direct.factorize(a);
        else iterative.factorize(a,a.n>18000?PcgPreconditioner::Aggregation:PcgPreconditioner::BlockJacobi,
                                 {},nullptr,gpu);
    }
    Field solve(const Field& b) const {
        Field x;
        if (pcg) iterative.solve(b,x,tol);
        else direct.solve(b,x);
        return x;
    }
};
} // namespace scalar_fem
} // namespace fhy
