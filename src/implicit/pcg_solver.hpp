#pragma once

#include "gpu/implicit_gpu.hpp"
#include "implicit/ldl_solver.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fhy {

using MatVecFn=std::function<void(const std::vector<double>&,std::vector<double>&)>;
enum class PcgPreconditioner { BlockJacobi, Aggregation };

class PcgSolver {
public:
    struct NotPositiveDefinite : std::runtime_error {
        using std::runtime_error::runtime_error;
    };
    const CsrMatrix& matrix() const { return a_; }
private:
    CsrMatrix a_;
    MatVecFn custom_;
    ImplicitGpuProduct device_;
    std::unique_ptr<ThreadPool> owned_pool_;
    ThreadPool* pool_=nullptr;
    std::vector<MatrixBlock3> inv_;
    std::vector<int> aggregate_;
    int coarse_size_=0;
    SparseLDLSolver coarse_;

    static double inner(const std::vector<double>& x,const std::vector<double>& y) {
        double sum=0;
        for (std::size_t i=0; i<x.size(); ++i) sum+=x[i]*y[i];
        return sum;
    }

    // Symmetric 3x3 Cholesky, including a zero-padded partial last block.
    static MatrixBlock3 invert_block(MatrixBlock3 a,int size) {
        for (int i=size; i<3; ++i) a[4*i]=1;
        for (int i=0; i<3; ++i) {
            for (int j=0; j<=i; ++j) {
                double v=a[3*i+j];
                for (int k=0; k<j; ++k) v-=a[3*i+k]*a[3*j+k];
                if (i==j && !(v>0))
                    throw NotPositiveDefinite("PCG requires positive definite diagonal blocks");
                a[3*i+j]=i==j ? std::sqrt(v) : v/a[4*j];
            }
        }
        MatrixBlock3 b{};
        for (int j=0; j<3; ++j) {
            for (int i=0; i<3; ++i) {
                double v=i==j ? 1 : 0;
                for (int k=0; k<i; ++k) v-=a[3*i+k]*b[3*k+j];
                b[3*i+j]=v/a[4*i];
            }
            for (int i=2; i>=0; --i) {
                double v=b[3*i+j];
                for (int k=i+1; k<3; ++k) v-=a[3*k+i]*b[3*k+j];
                b[3*i+j]=v/a[4*i];
            }
        }
        return b;
    }

    // Unsmoothed aggregation on the block graph. Grow disjoint patches
    // through strong couplings, retaining the three translation directions
    // separately. P has one unit per fine row. P^T A P is SPD if A is SPD.
    void build_coarse_space() {
        const int nodes=int(inv_.size());
        const int target=std::max(8,(nodes+1999)/2000);
        std::vector<int> owner(nodes,-1), seen(nodes,-1), neighbors, patch;
        std::vector<double> strength(nodes);
        int groups=0;
        for (int seed=0; seed<nodes; ++seed) {
            if (owner[seed]>=0) continue;
            patch.assign(1,seed);
            owner[seed]=groups;
            for (int j=0; j<int(patch.size()) && int(patch.size())<target; ++j) {
                const int v=patch[j];
                neighbors.clear();
                const int end=a_.row_ptr[std::min(a_.n,3*v+3)];
                for (int k=a_.row_ptr[3*v]; k<end; ++k) {
                    const int c=a_.col_idx[k]/3;
                    if (owner[c]>=0) continue;
                    if (seen[c]!=v) {
                        seen[c]=v;
                        neighbors.push_back(c);
                        strength[c]=0;
                    }
                    strength[c]+=std::abs(a_.values[k]);
                }
                std::sort(neighbors.begin(),neighbors.end(),[&](int u,int w) {
                    return strength[u]>strength[w] || (strength[u]==strength[w] && u<w);
                });
                for (int u:neighbors) {
                    owner[u]=groups;
                    patch.push_back(u);
                    if (int(patch.size())==target) break;
                }
            }
            ++groups;
        }
        if (groups==nodes) return;
        std::vector<int> component(3*groups,-1);
        aggregate_.resize(a_.n);
        for (int i=0; i<a_.n; ++i) {
            int& id=component[3*owner[i/3]+i%3];
            if (id<0) id=coarse_size_++;
            aggregate_[i]=id;
        }
        // Accumulate one Galerkin row at a time to avoid another fine-sized
        // triplet array. Compress after summing all members' couplings.
        std::vector<int> heads(coarse_size_,-1), next(a_.n), stamp(coarse_size_,-1), columns;
        for (int i=0; i<a_.n; ++i) {
            next[i]=heads[aggregate_[i]];
            heads[aggregate_[i]]=i;
        }
        std::vector<double> sum(coarse_size_);
        std::vector<Triplet> entries;
        for (int i=0; i<coarse_size_; ++i) {
            columns.clear();
            for (int r=heads[i]; r!=-1; r=next[r]) {
                for (int k=a_.row_ptr[r]; k<a_.row_ptr[r+1]; ++k) {
                    const int c=aggregate_[a_.col_idx[k]];
                    if (c>i) continue;
                    if (stamp[c]!=i) {
                        stamp[c]=i;
                        columns.push_back(c);
                        sum[c]=0;
                    }
                    sum[c]+=a_.values[k];
                }
            }
            if (stamp[i]!=i || !(sum[i]>0))
                throw NotPositiveDefinite("PCG: nonpositive coarse diagonal");
            for (int c:columns) entries.push_back({i,c,sum[c]});
        }
        coarse_.factorize(CsrMatrix::from_triplets(coarse_size_,std::move(entries),true));
        if (!coarse_.positive_definite())
            throw NotPositiveDefinite("PCG: indefinite coarse matrix");
    }

    void precondition(const std::vector<double>& r,std::vector<double>& z,
                      std::vector<double>& coarse_rhs,std::vector<double>& correction) const {
        auto apply=[&](int b,int) {
            const int i=3*b;
            const auto& block=inv_[b];
            const double x=r[i], y=i+1<a_.n ? r[i+1] : 0, w=i+2<a_.n ? r[i+2] : 0;
            for (int j=0; j<3 && i+j<a_.n; ++j)
                z[i+j]=block[3*j]*x+block[3*j+1]*y+block[3*j+2]*w;
        };
        if (pool_ && a_.n>=8192) pool_->parallel_for(int(inv_.size()),apply);
        else for (int b=0; b<int(inv_.size()); ++b) apply(b,0);
        if (!coarse_size_) return;
        // Additive two-level correction D^-1 + P (P^T A P)^-1 P^T is
        // symmetric, including on the first and last PCG iterations.
        coarse_rhs.assign(coarse_size_,0);
        for (int i=0; i<a_.n; ++i) coarse_rhs[aggregate_[i]]+=r[i];
        coarse_.solve(coarse_rhs,correction);
        for (int i=0; i<a_.n; ++i) z[i]+=correction[aggregate_[i]];
    }

    double product(const std::vector<double>& p,std::vector<double>& ap) const {
        if (device_) return device_(p,ap);
        if (custom_) {
            custom_(p,ap);
            if (ap.size()!=p.size()) throw std::runtime_error("PCG matvec size mismatch");
        } else a_.matvec(p,ap,pool_);
        return inner(p,ap);
    }

public:
    void factorize(const CsrMatrix& a,
                   PcgPreconditioner preconditioner=PcgPreconditioner::BlockJacobi,
                   MatVecFn matvec={},ThreadPool* pool=nullptr,const ImplicitGpuOps* gpu=nullptr) {
        a_=a;
        custom_=std::move(matvec);
        device_={};
        if (gpu) device_=gpu->prepare(a_);
        owned_pool_.reset();
        if (!pool && a.n>=8192 && !device_ && !custom_) {
            owned_pool_=std::make_unique<ThreadPool>(std::min(ThreadPool::resolve(0),std::max(2,a.n/4096)));
            pool=owned_pool_.get();
        }
        pool_=pool;
        inv_=a.block_diagonal();
        for (int b=0; b<int(inv_.size()); ++b)
            inv_[b]=invert_block(inv_[b],std::min(3,a.n-3*b));
        coarse_size_=0;
        aggregate_.clear();
        coarse_=SparseLDLSolver{};
        if (preconditioner==PcgPreconditioner::Aggregation) build_coarse_space();
    }

    // Return iterations. Check the true residual on convergence and restart
    // if cancellation has separated it from the recursive residual.
    int solve(const std::vector<double>& rhs,std::vector<double>& x,
              double tolerance=1e-11,int max_iterations=0,bool matrix_free=false) const {
        if (rhs.size()!=std::size_t(a_.n) || !(tolerance>0))
            throw std::invalid_argument("Invalid PCG solve parameters");
        if (&rhs==&x) {
            const auto b=rhs;
            return solve(b,x,tolerance,max_iterations,matrix_free);
        }
        const int n=a_.n;
        if (max_iterations<=0) max_iterations=std::max(1000,std::min(n,20000));
        x.assign(n,0);
        const double norm_b=std::sqrt(inner(rhs,rhs));
        if (!std::isfinite(norm_b)) throw std::runtime_error("Nonfinite PCG RHS");
        if (!norm_b) return 0;
        std::vector<double> r=rhs,p(n),ap(n),z(n),coarse_rhs,correction;
        double previous=0;
        for (int it=1; it<=max_iterations; ++it) {
            precondition(r,z,coarse_rhs,correction);
            const double rz=inner(r,z);
            if (!(rz>0)) throw NotPositiveDefinite("PCG: indefinite preconditioner");
            const double beta=previous ? rz/previous : 0;
            for (int i=0; i<n; ++i) p[i]=z[i]+beta*p[i];
            const double curvature=product(p,ap);
            if (!(curvature>0) || !std::isfinite(curvature))
                throw NotPositiveDefinite("PCG requires SPD stiffness, use LDL for indefinite systems");
            const double alpha=rz/curvature;
            for (int i=0; i<n; ++i) {
                x[i]+=alpha*p[i];
                r[i]-=alpha*ap[i];
            }
            previous=rz;
            if (std::sqrt(inner(r,r))>tolerance*norm_b) continue;
            // For a Schur operator a_ supplies only the preconditioner.
            if (matrix_free) product(x,r);
            else a_.matvec(x,r,pool_);
            double rounding=0;
            for (int i=0; i<n; ++i) {
                r[i]=rhs[i]-r[i];
                double magnitude=0;
                for (int k=a_.row_ptr[i]; k<a_.row_ptr[i+1]; ++k)
                    magnitude+=std::abs(a_.values[k]*x[a_.col_idx[k]]);
                rounding+=magnitude*magnitude;
            }
            const double roundoff_bound=8*std::numeric_limits<double>::epsilon()*std::sqrt(rounding);
            if (std::sqrt(inner(r,r))<=tolerance*norm_b+roundoff_bound) return it;
            previous=0;
        }
        throw std::runtime_error("PCG failed to converge");
    }
};

class ImplicitLinearSolver {
    SparseLDLSolver direct_;
    PcgSolver iterative_;
    bool pcg_=false,automatic_=false;
public:
    bool uses_pcg() const { return pcg_; }

    void factorize(const CsrMatrix& a,const std::string& method="auto",
                   bool indefinite=false,bool rotational=false,
                   const ImplicitGpuOps* gpu=nullptr,ThreadPool* pool=nullptr) {
        if (method!="auto" && method!="ldl" && method!="pcg")
            throw std::invalid_argument("Unknown implicit solver: "+method);
        automatic_=method=="auto";
        pcg_=!indefinite && (method=="pcg" || (automatic_ && a.n>18000 && !rotational));
        if (pcg_) {
            const auto preconditioner=a.n>18000 ? PcgPreconditioner::Aggregation
                                                : PcgPreconditioner::BlockJacobi;
            try {
                iterative_.factorize(a,preconditioner,{},pool,gpu);
                return;
            } catch (const PcgSolver::NotPositiveDefinite&) {
                if (!automatic_) throw;
                pcg_=false;
            }
        }
        direct_.factorize(a);
    }

    void solve(const std::vector<double>& rhs,std::vector<double>& x) {
        if (&rhs==&x) {
            const auto b=rhs;
            solve(b,x);
            return;
        }
        if (pcg_) {
            try {
                iterative_.solve(rhs,x);
                return;
            } catch (const PcgSolver::NotPositiveDefinite&) {
                // A geometric tangent can become indefinite at a later
                // Newton iteration even if its diagonal blocks remain SPD.
                if (!automatic_) throw;
                direct_.factorize(iterative_.matrix());
                pcg_=false;
            }
        }
        direct_.solve(rhs,x);
    }
};

} // namespace fhy
