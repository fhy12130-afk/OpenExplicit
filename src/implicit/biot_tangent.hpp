#pragma once

#include "dof_map.hpp"
#include "multiphysics/pore_fluid.hpp"

namespace fhy {
namespace implicit_detail {

// Tangent of the pressure-eliminated mechanical residual. A trial u
// already satisfies fluid balance. Its correction must solve
//   [ K  -G^T ] [du] = [r]     or   (K + G^T A^-1 G) du = r.
//   [-G   -A  ] [dp]   [0]
// Never form the dense Schur complement. Direct solves use the symmetric
// indefinite form, PCG applies the positive correction matrix-free.
class BiotTangent {
    Entries g;
    SparseLDLSolver direct;
    PcgSolver iterative;
    int extra=0;
    bool automatic=false;
    const PoreStep& pore;
public:
    BiotTangent(const PoreStep& step,const DofMap& d):pore(step) {
        pore.coupling([&](int r,int i,V v) {
            for (int k=0;k<3;++k) {
                const auto& q=d.projection[d(i,k)];
                for (int j=0;j<q.n;++j) if (axis(v,k)!=0)
                    g.push_back({r,q.col[j],axis(v,k)*q.value[j]});
            }
        });
    }
    bool uses_pcg() const { return !extra; }

    void factorize(const CsrMatrix& k,const std::string& method,
                   const ImplicitGpuOps* gpu,ThreadPool& pool) {
        automatic=method=="auto";
        if (method=="pcg" || (automatic && (gpu || k.n>18000))) {
            extra=0;
            auto device=gpu?gpu->prepare(k):ImplicitGpuProduct{};
            auto apply=[this,device,&pool](const Vector& x,Vector& y) {
                if (device) device(x,y);
                else iterative.matrix().matvec(x,y,&pool);
                Vector rhs(pore.matrix.n);
                for (const auto& e:g) rhs[e.row]+=e.value*x[e.col];
                const auto p=pore.apply_inverse(rhs);
                for (const auto& e:g) y[e.col]+=e.value*p[e.row];
            };
            try {
                iterative.factorize(k,PcgPreconditioner::BlockJacobi,apply,&pool);
                return;
            } catch (const PcgSolver::NotPositiveDefinite&) {
                if (!automatic) throw;
            }
        }
        factorize_direct(k);
    }

    void factorize_direct(const CsrMatrix& k) {
        extra=pore.matrix.n;
        Entries entries;
        auto append=[&](const CsrMatrix& a,int offset,double scale) {
            for (int i=0;i<a.n;++i) for (int j=a.row_ptr[i];j<a.row_ptr[i+1];++j)
                entries.push_back({i+offset,a.col_idx[j]+offset,scale*a.values[j]});
        };
        append(k,0,1);
        append(pore.matrix,k.n,-1);
        for (const auto& e:g) {
            entries.push_back({k.n+e.row,e.col,-e.value});
            entries.push_back({e.col,k.n+e.row,-e.value});
        }
        direct.factorize(CsrMatrix::from_triplets(k.n+extra,std::move(entries)));
    }

    void solve(const Vector& r,Vector& x) {
        if (uses_pcg()) {
            try {
                iterative.solve(r,x,1.e-9,0,true);
                return;
            } catch (const PcgSolver::NotPositiveDefinite&) {
                // As in M12, a geometric stiffness may become indefinite.
                if (!automatic) throw;
                factorize_direct(iterative.matrix());
            }
        }
        auto rhs=r;
        rhs.resize(r.size()+extra);
        direct.solve(rhs,x);
        x.resize(r.size());
    }
};
} // namespace implicit_detail
} // namespace fhy
