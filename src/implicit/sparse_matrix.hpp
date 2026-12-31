#pragma once

#include "cpu/thread_pool.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace fhy {

struct Triplet {
    int row, col;
    double value;
};

using MatrixBlock3 = std::array<double,9>; // row major

// Square, zero based. Even symmetric matrices store both triangles, so each
// SpMV worker owns its output rows and does not need scatter atomics.
struct CsrMatrix {
    int n = 0;
    std::vector<int> row_ptr{0}, col_idx;
    std::vector<double> values;

    static CsrMatrix from_triplets(int size, std::vector<Triplet> entries,
                                   bool mirror_lower=false) {
        if (size<0 || size==std::numeric_limits<int>::max())
            throw std::invalid_argument("Invalid CSR dimension");
        CsrMatrix a;
        a.n=size;
        a.row_ptr.assign(size+1,0);
        const std::size_t max_nnz=std::size_t(std::numeric_limits<int>::max());
        if (entries.size()>max_nnz) throw std::overflow_error("CSR index overflow");
        const std::size_t original=entries.size();
        for (std::size_t k=0; k<original; ++k) {
            const auto e=entries[k];
            if (e.row<0 || e.row>=size || e.col<0 || e.col>=size ||
                !std::isfinite(e.value) || (mirror_lower && e.col>e.row))
                throw std::invalid_argument("Invalid matrix triplet");
            ++a.row_ptr[e.row+1];
            if (mirror_lower && e.row!=e.col) {
                if (entries.size()==max_nnz) throw std::overflow_error("CSR index overflow");
                entries.push_back({e.col,e.row,e.value});
                ++a.row_ptr[e.col+1];
            }
        }
        for (int i=0; i<size; ++i) a.row_ptr[i+1]+=a.row_ptr[i];
        // In-place row buckets keep temporary assembly storage proportional to
        // the number of rows. Sort and coalesce repeated columns within a row.
        auto next=a.row_ptr;
        for (int i=0; i<size; ++i) {
            while (next[i]<a.row_ptr[i+1]) {
                auto& e=entries[next[i]];
                if (e.row==i) ++next[i];
                else {
                    const int dst=next[e.row]++;
                    std::swap(e,entries[dst]);
                }
            }
        }
        int count=0;
        for (int i=0; i<size; ++i) {
            const int begin=a.row_ptr[i], end=a.row_ptr[i+1];
            std::sort(entries.begin()+begin,entries.begin()+end,
                      [](const Triplet& x,const Triplet& y){return x.col<y.col;});
            a.row_ptr[i]=count;
            for (int j=begin; j<end;) {
                const int col=entries[j].col;
                double sum=0, correction=0;
                do {
                    const double v=entries[j++].value, t=sum+v;
                    correction+=std::abs(sum)>=std::abs(v) ? (sum-t)+v : (v-t)+sum;
                    sum=t;
                } while (j<end && entries[j].col==col);
                sum+=correction;
                if (!std::isfinite(sum)) throw std::overflow_error("CSR coefficient overflow");
                if (sum!=0) entries[count++]={i,col,sum};
            }
        }
        a.row_ptr[size]=count;
        a.col_idx.resize(count);
        a.values.resize(count);
        for (int k=0; k<count; ++k) {
            a.col_idx[k]=entries[k].col;
            a.values[k]=entries[k].value;
        }
        return a;
    }

    void matvec(const std::vector<double>& x,std::vector<double>& y,
                ThreadPool* pool=nullptr) const {
        if (x.size()!=std::size_t(n)) throw std::invalid_argument("CSR input size mismatch");
        if (&x==&y) {
            std::vector<double> temp;
            matvec(x,temp,pool);
            y.swap(temp);
            return;
        }
        y.resize(n);
        auto apply=[&](int i,int) {
            double sum=0;
            for (int k=row_ptr[i]; k<row_ptr[i+1]; ++k) sum+=values[k]*x[col_idx[k]];
            y[i]=sum;
        };
        if (pool && n>=1024) pool->parallel_for(n,apply);
        else for (int i=0; i<n; ++i) apply(i,0);
    }
    std::vector<double> matvec(const std::vector<double>& x,ThreadPool* pool=nullptr) const {
        std::vector<double> y;
        matvec(x,y,pool);
        return y;
    }

    std::vector<double> diagonal() const {
        std::vector<double> d(n);
        for (int i=0; i<n; ++i) {
            for (int j=row_ptr[i]; j<row_ptr[i+1]; ++j)
                if (col_idx[j]==i) { d[i]=values[j]; break; }
        }
        return d;
    }
    std::vector<MatrixBlock3> block_diagonal() const {
        std::vector<MatrixBlock3> d((n+2u)/3);
        for (int i=0; i<n; ++i) {
            for (int j=row_ptr[i]; j<row_ptr[i+1]; ++j)
                if (col_idx[j]/3==i/3) d[i/3][3*(i%3)+col_idx[j]%3]=values[j];
        }
        return d;
    }

    // Incorporate nonzero boundary values into the free RHS *before* deleting
    // columns. Preserve each constrained DOF's natural stiffness scale.
    void eliminate_dirichlet(const std::vector<char>& fixed,
                             const std::vector<double>& prescribed,
                             std::vector<double>& rhs) {
        if (fixed.size()!=std::size_t(n) || prescribed.size()!=fixed.size() ||
            rhs.size()!=fixed.size()) throw std::invalid_argument("Dirichlet size mismatch");
        CsrMatrix b;
        b.n=n;
        b.row_ptr.resize(n+1);
        b.col_idx.reserve(col_idx.size());
        b.values.reserve(values.size());
        for (int i=0; i<n; ++i) {
            if (fixed[i]) {
                double scale=0;
                for (int j=row_ptr[i]; j<row_ptr[i+1]; ++j)
                    scale=std::max(scale,std::abs(values[j]));
                if (scale==0) scale=1;
                b.col_idx.push_back(i);
                b.values.push_back(scale);
                rhs[i]=scale*prescribed[i];
            } else {
                for (int j=row_ptr[i]; j<row_ptr[i+1]; ++j) {
                    const int c=col_idx[j];
                    if (fixed[c]) rhs[i]-=values[j]*prescribed[c];
                    else {
                        b.col_idx.push_back(c);
                        b.values.push_back(values[j]);
                    }
                }
            }
            b.row_ptr[i+1]=int(b.values.size());
        }
        *this=std::move(b);
    }
};

// Three component elasticity blocks. A partial final block is zero padded.
struct Bsr3Matrix {
    int n = 0;
    std::vector<int> row_ptr{0}, col_idx;
    std::vector<MatrixBlock3> values;

    static Bsr3Matrix from_csr(const CsrMatrix& a) {
        Bsr3Matrix b;
        b.n=a.n;
        for (int first=0; first<b.n; first+=3) {
            const int m=std::min(3,b.n-first);
            int p[3]{};
            for (int r=0; r<m; ++r) p[r]=a.row_ptr[first+r];
            for (;;) {
                int column=b.n;
                for (int r=0; r<m; ++r)
                    if (p[r]<a.row_ptr[first+r+1]) column=std::min(column,a.col_idx[p[r]]/3);
                if (column==b.n) break;
                MatrixBlock3 block{};
                for (int r=0; r<m; ++r) {
                    while (p[r]<a.row_ptr[first+r+1] && a.col_idx[p[r]]/3==column) {
                        block[3*r+a.col_idx[p[r]]%3]=a.values[p[r]];
                        ++p[r];
                    }
                }
                b.col_idx.push_back(column);
                b.values.push_back(block);
            }
            b.row_ptr.push_back(int(b.col_idx.size()));
        }
        return b;
    }

    void matvec(const std::vector<double>& x,std::vector<double>& y,
                ThreadPool* pool=nullptr) const {
        if (x.size()!=std::size_t(n)) throw std::invalid_argument("BSR input size mismatch");
        if (&x==&y) {
            std::vector<double> temp;
            matvec(x,temp,pool);
            y.swap(temp);
            return;
        }
        y.resize(n);
        auto apply=[&](int i,int) {
            double z[3]{};
            for (int k=row_ptr[i]; k<row_ptr[i+1]; ++k) {
                const int j=3*col_idx[k];
                const auto& block=values[k];
                const double a=x[j], b=j+1<n ? x[j+1] : 0, c=j+2<n ? x[j+2] : 0;
                for (int r=0; r<3; ++r)
                    z[r]+=block[3*r]*a+block[3*r+1]*b+block[3*r+2]*c;
            }
            for (int r=0; r<3 && 3*i+r<n; ++r) y[3*i+r]=z[r];
        };
        const int count=int(row_ptr.size())-1;
        if (pool && n>=1024) pool->parallel_for(count,apply);
        else for (int i=0; i<count; ++i) apply(i,0);
    }
    std::vector<double> matvec(const std::vector<double>& x,ThreadPool* pool=nullptr) const {
        std::vector<double> y;
        matvec(x,y,pool);
        return y;
    }
};

} // namespace fhy
