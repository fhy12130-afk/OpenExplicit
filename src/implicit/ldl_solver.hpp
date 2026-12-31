#pragma once

#include "implicit/sparse_matrix.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <array>
#include <type_traits>
#include <vector>

namespace fhy {

// Quotient graph approximate minimum degree. An eliminated vertex represents
// one clique (element). Count exterior degrees as an upper bound, without
// materializing the quadratic number of fill edges in a large separator.
// Dense displacement stencils are ordered in nodal triples.
inline std::vector<int> compute_amd_order(const CsrMatrix& a) {
    const int width=a.n%3==0 && a.values.size()>=std::size_t(a.n)*9 ? 3 : 1;
    const int n=a.n/width;
    std::vector<std::vector<int>> adj(n), elements(n);
    std::vector<int> degree(n), prev(n,-1), next(n,-1), first(n+1,-1), seen(n,-1);
    int smallest=n;
    const auto insert=[&](int v,int d) {
        degree[v]=d;
        prev[v]=-1;
        next[v]=first[d];
        if (next[v]>=0) prev[next[v]]=v;
        first[d]=v;
        smallest=std::min(smallest,d);
    };
    const auto erase=[&](int v) {
        if (prev[v]<0) first[degree[v]]=next[v];
        else next[prev[v]]=next[v];
        if (next[v]>=0) prev[next[v]]=prev[v];
    };
    // Form undirected edges explicitly. Roundoff may leave a structural
    // zero in only one triangle after assembly of a symmetric operator.
    for (int i=0; i<n; ++i) {
        for (int j=a.row_ptr[width*i]; j<a.row_ptr[width*(i+1)]; ++j) {
            const int v=a.col_idx[j]/width;
            if (v<i && seen[v]!=i) {
                adj[i].push_back(v);
                adj[v].push_back(i);
                seen[v]=i;
            }
        }
    }
    for (int i=n-1; i>=0; --i) insert(i,int(adj[i].size()));
    std::fill(seen.begin(),seen.end(),-1);
    std::vector<int> order, boundary, shared(n), last(n,-1);
    order.reserve(a.n);
    for (int step=0; step<n; ++step) {
        while (first[smallest]<0) ++smallest;
        const int p=first[smallest];
        erase(p);
        for (int k=0; k<width; ++k) order.push_back(width*p+k);
        boundary.clear();
        seen[p]=p;
        const auto visit=[&](int v) {
            if (seen[v]!=p) {
                seen[v]=p;
                boundary.push_back(v);
            }
        };
        for (int v:adj[p]) visit(v);
        for (int e:elements[p]) {
            for (int v:adj[e]) visit(v);
            adj[e].clear(); // clique subsumed by p
        }
        adj[p].swap(boundary);
        // Count intersections once. Subtract the shared part of each
        // incident clique so dense fronts are not counted repeatedly.
        for (int v:adj[p]) {
            for (int e:elements[v]) {
                if (last[e]!=p) { last[e]=p; shared[e]=0; }
                ++shared[e];
            }
        }
        for (int v:adj[p]) {
            erase(v);
            auto& direct=adj[v];
            // All direct edges internal to p are now represented by p.
            direct.erase(std::remove_if(direct.begin(),direct.end(),
                          [&](int j){ return seen[j]==p; }),direct.end());
            auto& incident=elements[v];
            incident.erase(std::remove_if(incident.begin(),incident.end(),
                            [&](int e){ return int(adj[e].size())<=shared[e]; }),incident.end());
            std::size_t d=direct.size()+adj[p].size()-1;
            for (int e:incident) d+=adj[e].size()-shared[e];
            incident.push_back(p);
            insert(v,int(std::min(d,std::size_t(n-step-2))));
        }
    }
    return order;
}

// P A P^T = L D L^T, unit diagonal L in CSC. Negative pivots are retained;
// only near-zero pivots are perturbed, with refinement on the original system.
class SparseLDLSolver {
    int n_=0, guarded_=0;
    std::vector<int> perm_, ptr_, index_;
    std::vector<double> l_, d_;
    CsrMatrix original_;
    bool ready_=false;

    void triangular_solve(const std::vector<double>& rhs,std::vector<double>& x) const {
        std::vector<double> w(n_);
        for (int i=0; i<n_; ++i) w[i]=rhs[perm_[i]];
        for (int i=0; i<n_; ++i) {
            const double t=w[i];
            for (int p=ptr_[i]; p<ptr_[i+1]; ++p) w[index_[p]]-=l_[p]*t;
        }
        for (int i=0; i<n_; ++i) w[i]/=d_[i];
        x.resize(n_);
        for (int i=n_-1; i>=0; --i) {
            double t=w[i];
            for (int p=ptr_[i]; p<ptr_[i+1]; ++p) t-=l_[p]*w[index_[p]];
            w[i]=t;
            x[perm_[i]]=t;
        }
    }

public:
    int regularized_pivots() const { return guarded_; }
    bool positive_definite() const {
        return ready_ && !guarded_ &&
               std::all_of(d_.begin(),d_.end(),[](double pivot){ return pivot>0; });
    }
    std::size_t factor_nnz() const { return l_.size()+d_.size(); }

    void factorize(const CsrMatrix& a) {
        ready_=false;
        n_=a.n;
        guarded_=0;
        original_=CsrMatrix{};
        perm_=compute_amd_order(a);
        std::vector<int> inverse(n_), parent(n_,-1), mark(n_,-1), count(n_);
        for (int i=0; i<n_; ++i) inverse[perm_[i]]=i;

        // Each path from a row nonzero to its first visited ancestor gives
        // precisely one entry in every reached column of L. Build the
        // elimination tree and size the CSC storage in one symbolic pass.
        for (int i=0; i<n_; ++i) {
            const int row=perm_[i];
            mark[i]=i;
            for (int k=a.row_ptr[row]; k<a.row_ptr[row+1]; ++k) {
                int j=inverse[a.col_idx[k]];
                if (j>=i) continue;
                while (mark[j]!=i) {
                    mark[j]=i;
                    if (parent[j]<0) parent[j]=i;
                    ++count[j];
                    j=parent[j];
                }
            }
        }
        ptr_.resize(n_+1);
        ptr_[0]=0;
        for (int i=0; i<n_; ++i) {
            if (count[i]>std::numeric_limits<int>::max()-ptr_[i])
                throw std::overflow_error("LDL fill exceeds index range");
            ptr_[i+1]=ptr_[i]+count[i];
            count[i]=ptr_[i];
        }
        index_.resize(ptr_[n_]);
        l_.resize(ptr_[n_]);
        d_.resize(n_);
        std::fill(mark.begin(),mark.end(),-1);
        std::vector<int> stack(n_), pattern(n_);
        using Tile=std::array<double,8>;
        std::vector<Tile> w(n_);
        // Up-looking factorization in panels of consecutive rows sharing
        // the same structural tail. Carry independent right-hand sides in
        // contiguous lanes, loading each scattered multiplier only once.
        const auto panel=[&](int i,auto width_tag) {
            constexpr int width=decltype(width_tag)::value;
            int top=n_;
            Tile scale{};
            for (int r=0; r<width; ++r) {
                const int row=perm_[i+r];
                for (int k=a.row_ptr[row]; k<a.row_ptr[row+1]; ++k) {
                    int j=inverse[a.col_idx[k]];
                    scale[r]=std::max(scale[r],std::abs(a.values[k]));
                    if (j>i+r) continue;
                    w[j][r]=a.values[k];
                    int depth=0;
                    while (j<i && mark[j]!=i) {
                        mark[j]=i;
                        stack[depth++]=j;
                        j=parent[j];
                    }
                    while (depth) pattern[--top]=stack[--depth];
                }
                if (!(scale[r]>0)) throw std::runtime_error("LDL: empty stiffness row");
            }
            // The union of reaches can contain structural zeros in individual
            // rows. Append only actual multipliers to each reached CSC column.
            for (; top<n_; ++top) {
                const int j=pattern[top];
                const Tile v=w[j];
                w[j]={};
                const int end=count[j];
                for (int p=ptr_[j]; p<end; ++p) {
                    auto& dest=w[index_[p]];
                    for (int r=0; r<width; ++r) dest[r]-=l_[p]*v[r];
                }
                for (int r=0; r<width; ++r) if (v[r]!=0) {
                    const int p=count[j]++;
                    index_[p]=i+r;
                    l_[p]=v[r]/d_[j];
                    for (int q=r; q<width; ++q) w[i+r][q]-=l_[p]*v[q];
                }
            }
            // Finish the dense lower triangle of the diagonal panel.
            for (int r=0; r<width; ++r) {
                const int j=i+r;
                const Tile v=w[j];
                w[j]={};
                double pivot=v[r];
                if (!std::isfinite(pivot)) throw std::runtime_error("LDL: nonfinite pivot");
                const double eps=std::numeric_limits<double>::epsilon();
                if (std::abs(pivot)<=64*eps*scale[r]) {
                    ++guarded_;
                    pivot=std::copysign(std::sqrt(eps)*scale[r],pivot);
                }
                d_[j]=pivot;
                for (int t=r+1; t<width; ++t) if (v[t]!=0) {
                    const int p=count[j]++;
                    index_[p]=i+t;
                    l_[p]=v[t]/pivot;
                    for (int q=t; q<width; ++q) w[i+t][q]-=l_[p]*v[q];
                }
            }
        };
        for (int i=0; i<n_;) {
            int span=1;
            while (span<8 && i+span<n_ && parent[i+span-1]==i+span &&
                   ptr_[i+span]-ptr_[i+span-1]==ptr_[i+span+1]-ptr_[i+span]+1) ++span;
            if (span>=8) { panel(i,std::integral_constant<int,8>{}); i+=8; }
            else if (span>=4) { panel(i,std::integral_constant<int,4>{}); i+=4; }
            else { panel(i,std::integral_constant<int,1>{}); ++i; }
        }
        int nnz=0;
        for (int i=0; i<n_; ++i) {
            const int start=ptr_[i];
            ptr_[i]=nnz;
            for (int j=start; j<count[i]; ++j) {
                index_[nnz]=index_[j];
                l_[nnz++]=l_[j];
            }
        }
        ptr_[n_]=nnz;
        l_.resize(nnz);
        index_.resize(nnz);
        if (guarded_) original_=a;
        ready_=true;
    }

    void solve(const std::vector<double>& rhs,std::vector<double>& x) const {
        if (!ready_ || rhs.size()!=std::size_t(n_))
            throw std::invalid_argument("LDL solve called without matching factorization");
        if (&rhs==&x) {
            const auto b=rhs;
            solve(b,x);
            return;
        }
        triangular_solve(rhs,x);
        if (!guarded_) return;
        std::vector<double> r, correction, best;
        double previous=std::numeric_limits<double>::infinity(), norm_b=0;
        for (double v:rhs) norm_b=std::max(norm_b,std::abs(v));
        for (int pass=0; pass<4; ++pass) {
            original_.matvec(x,r);
            double err=0,scale=0;
            for (int i=0; i<n_; ++i) {
                r[i]=rhs[i]-r[i];
                if (!std::isfinite(r[i])) throw std::runtime_error("LDL: nonfinite residual");
                err=std::max(err,std::abs(r[i]));
                double row=0;
                for (int k=original_.row_ptr[i]; k<original_.row_ptr[i+1]; ++k)
                    row+=std::abs(original_.values[k]*x[original_.col_idx[k]]);
                scale=std::max(scale,row);
            }
            const double eps=std::numeric_limits<double>::epsilon();
            if (err<=64*eps*(scale+norm_b)) return;
            if (err>=previous || pass==3) {
                if (err>=previous) x.swap(best);
                if (std::min(err,previous)>std::sqrt(eps)*norm_b)
                    throw std::runtime_error("LDL: inconsistent singular system");
                return;
            }
            previous=err;
            best=x;
            triangular_solve(r,correction);
            for (int i=0; i<n_; ++i) x[i]+=correction[i];
        }
    }
};

} // namespace fhy
