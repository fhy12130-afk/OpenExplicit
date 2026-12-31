#pragma once

#include "eigen_mode.hpp"
#include "ldl_solver.hpp"
#include "sparse_matrix.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

namespace fhy {
namespace eigen_detail {

using Column=std::vector<double>;
using Columns=std::vector<Column>;
constexpr double two_pi=6.283185307179586476925286766559;
constexpr double eps=std::numeric_limits<double>::epsilon();

inline double inner(const Column& a,const Column& b) {
    return std::inner_product(a.begin(),a.end(),b.begin(),0.);
}

inline void add(Column& a,double scale,const Column& b) {
    for (std::size_t i=0; i<a.size(); ++i) a[i]+=scale*b[i];
}

inline double row_norm(const CsrMatrix& a) {
    double maximum=0.;
    for (int i=0; i<a.n; ++i) {
        double sum=0.;
        for (int j=a.row_ptr[i]; j<a.row_ptr[i+1]; ++j) sum+=std::abs(a.values[j]);
        maximum=std::max(maximum,sum);
    }
    return maximum;
}

// Componentwise matrix scale. Using max(|K|) here would classify a finite
// mode of a compliant spring as rigid just because a nearby element is stiff.
inline double roundoff_scale(const CsrMatrix& a,const Column& x) {
    double sum2=0.;
    for (int i=0; i<a.n; ++i) {
        double sum=0.;
        for (int j=a.row_ptr[i]; j<a.row_ptr[i+1]; ++j)
            sum+=std::abs(a.values[j]*x[a.col_idx[j]]);
        sum2+=sum*sum;
    }
    return 32*eps*std::sqrt(sum2);
}

inline CsrMatrix shifted(const CsrMatrix& k,const CsrMatrix& mass,double sigma) {
    std::vector<Triplet> triplets;
    triplets.reserve(k.values.size()+mass.values.size());
    const auto insert=[&](const CsrMatrix& a,double scale) {
        for (int i=0; i<a.n; ++i)
            for (int j=a.row_ptr[i]; j<a.row_ptr[i+1]; ++j)
                triplets.push_back({i,a.col_idx[j],scale*a.values[j]});
    };
    insert(k,1.);
    insert(mass,-sigma);
    return CsrMatrix::from_triplets(k.n,std::move(triplets));
}

// Jacobi rotations only on the small symmetric projection. Each row of
// 'vectors' stores the coordinates of one Ritz vector in the block basis.
inline Columns jacobi(Columns& a) {
    const auto n=a.size();
    Columns vectors(n,Column(n));
    for (std::size_t i=0; i<n; ++i) vectors[i][i]=1.;
    for (int sweep=0; sweep<64; ++sweep) {
        bool changed=false;
        for (std::size_t p=0; p<n; ++p) for (std::size_t q=p+1; q<n; ++q) {
            const double z=a[p][q], d=a[q][q]-a[p][p];
            if (std::abs(z)<=eps*(std::abs(a[p][p])+std::abs(a[q][q]))) continue;
            const double t=2*z/(d+std::copysign(std::hypot(d,2*z),d));
            const double c=1/std::sqrt(1+t*t), s=t*c;
            const auto rotate=[&](double& x,double& y) {
                const double u=c*x-s*y;
                y=s*x+c*y;
                x=u;
            };
            a[p][p]-=t*z;
            a[q][q]+=t*z;
            a[p][q]=a[q][p]=0.;
            for (std::size_t r=0; r<n; ++r) {
                if (r!=p && r!=q) {
                    rotate(a[p][r],a[q][r]);
                    a[r][p]=a[p][r];
                    a[r][q]=a[q][r];
                }
                rotate(vectors[p][r],vectors[q][r]);
            }
            changed=true;
        }
        if (!changed) return vectors;
    }
    throw std::runtime_error("Lanczos Ritz projection did not diagonalize");
}

// The stored metric products permit two full modified Gram-Schmidt passes
// without a sparse matvec per inner product. Reject dependent directions
// instead of normalizing roundoff and generating duplicate Ritz vectors.
struct Basis {
    const CsrMatrix& metric;
    Columns q,bq;

    explicit Basis(const CsrMatrix& b) : metric(b) {}

    bool insert(Column v) {
        auto product=metric.matvec(v);
        const double original=inner(v,product);
        if (!(original>0)) return false;
        if (!q.empty()) {
            for (int pass=0; pass<2; ++pass)
                for (std::size_t i=0; i<q.size(); ++i)
                    add(v,-inner(bq[i],v),q[i]);
            metric.matvec(v,product);
        }
        const double length2=inner(v,product);
        if (!(length2>1.e-24*original && std::isfinite(length2))) return false;
        const double scale=1/std::sqrt(length2);
        for (double& x : v) x*=scale;
        for (double& x : product) x*=scale;
        q.push_back(std::move(v));
        bq.push_back(std::move(product));
        return true;
    }

    Column combine(const Column& coefficients) const {
        Column v(metric.n);
        for (std::size_t i=0; i<q.size(); ++i) add(v,coefficients[i],q[i]);
        return v;
    }
};

// Vibration: A = (K - sigma M)^(-1) M, self-adjoint in the M product.
// Buckling:  A = K^(-1) (-Kg), self-adjoint in the K product even for
// singular or indefinite Kg. Never take a square root or inverse of Kg.
inline std::vector<EigenMode> lanczos(const CsrMatrix& k,const CsrMatrix& rhs,
                                      int count,bool buckling,double center_hz,
                                      double min_hz,double max_hz) {
    if (k.n!=rhs.n || count<1 || count>k.n)
        throw std::invalid_argument("Invalid eigenproblem size or number of requested modes");
    if (!std::isfinite(center_hz) || !std::isfinite(min_hz) || !std::isfinite(max_hz) ||
        min_hz<0 || max_hz<0 || (max_hz>0 && max_hz<min_hz))
        throw std::invalid_argument("Invalid frequency interval");
    const auto& metric=buckling ? k : rhs;
    const double norm_k=row_norm(k), norm_rhs=row_norm(rhs);
    if (!(norm_rhs>0)) throw std::invalid_argument(buckling ? "Zero buckling reference stress" :
                                                   "Modal analysis requires positive inertia");
    SparseLDLSolver factor;
    double sigma=0;
    if (buckling) factor.factorize(k);
    else {
        // Move the pole slightly below the search point. This also permits
        // free-free modes and CENTER exactly on a repeated eigenfrequency.
        const double center=std::max(min_hz,std::abs(center_hz));
        const double omega=two_pi*(max_hz>0 ? std::min(max_hz,center) : center);
        const double scale=norm_k>0 ? norm_k/norm_rhs : 1.;
        sigma=omega*omega-std::sqrt(eps)*std::max(scale,omega*omega);
        factor.factorize(shifted(k,rhs,sigma));
    }
    const auto transform=[&](const Column& v) {
        auto b=rhs.matvec(v);
        if (buckling) for (double& x : b) x=-x;
        Column y;
        factor.solve(b,y);
        return y;
    };

    const auto n=std::size_t(k.n), wanted=std::size_t(count);
    const auto block=std::min(n,std::max<std::size_t>(4,wanted));
    std::mt19937_64 random(0x435352);
    std::uniform_real_distribution<double> sample(-1.,1.);
    Columns restart;
    for (int cycle=0; cycle<32; ++cycle) {
        // A tensile region may generate many large negative Ritz values
        // before the first positive buckling factors are resolved. Allow a
        // longer recurrence after repeated restarts on such a spectrum.
        const auto capacity=std::min(n,3*block+32*std::min(5,1+cycle/4));
        Basis basis(metric);
        for (auto& v : restart) basis.insert(std::move(v));
        restart.clear();
        const auto seed=[&]() {
            Column v(n);
            for (double& x : v) x=sample(random);
            // Start in the range of the transform so that any massless
            // coordinates already satisfy the homogeneous static equations.
            return basis.insert(transform(v));
        };
        while (basis.q.size()<block && seed()) {}
        Columns projected(capacity,Column(capacity));
        for (std::size_t j=0; j<basis.q.size(); ++j) {
            auto next=transform(basis.q[j]);
            for (std::size_t i=0; i<=j; ++i)
                projected[i][j]=projected[j][i]=inner(basis.bq[i],next);
            if (basis.q.size()<capacity && !basis.insert(std::move(next)) &&
                j+1==basis.q.size())
                seed(); // exact invariant subspace or block breakdown
        }
        const auto rank=basis.q.size();
        projected.resize(rank);
        if (!rank) throw std::runtime_error("Empty Lanczos subspace");
        const auto vectors=jacobi(projected);
        std::vector<std::size_t> order(rank);
        std::iota(order.begin(),order.end(),std::size_t(0));
        const auto score=[&](std::size_t i) {
            const double mu=projected[i][i];
            return buckling ? mu : std::abs(mu);
        };
        std::sort(order.begin(),order.end(),[&](std::size_t i,std::size_t j) {
            return score(i)>score(j);
        });

        // Thick restart: retain the wanted Ritz subspace plus guard vectors
        // to separate a cluster crossing the last requested mode. Evaluate
        // the residual in the original pencil, not in the inverse problem.
        Basis refined(metric);
        std::vector<EigenMode> result;
        bool converged=true;
        for (auto index : order) {
            if (!(score(index)>0)) break;
            const double estimate=sigma+1/projected[index][index];
            if (!buckling && ((min_hz>0 && estimate<(two_pi*min_hz)*(two_pi*min_hz)*(1-1.e-8)) ||
                (max_hz>0 && estimate>(two_pi*max_hz)*(two_pi*max_hz)*(1+1.e-8)))) continue;
            auto ritz=basis.combine(vectors[index]);
            if (restart.size()<block+8) restart.push_back(ritz);
            if (result.size()==wanted) {
                if (restart.size()>=block+8) break;
                continue;
            }
            if (!refined.insert(transform(ritz))) continue;
            const auto& x=refined.q.back();
            auto f=k.matvec(x), g=rhs.matvec(x);
            if (buckling) for (double& value : g) value=-value;
            const double divisor=inner(x,g);
            if (!(divisor>0)) continue;
            double lambda=inner(x,f)/divisor;
            const double floor=roundoff_scale(k,x);
            const double noise=8*eps*norm_k*std::sqrt(inner(x,x));
            const double norm_g=std::sqrt(inner(g,g));
            if (!buckling && std::abs(lambda)*norm_g<=floor+eps*noise) lambda=0;
            if (lambda<0 || !std::isfinite(lambda)) continue;
            const double hz=buckling ? 0. : std::sqrt(lambda)/two_pi;
            if (hz<min_hz*(1-1.e-10) || (max_hz>0 && hz>max_hz*(1+1.e-10))) continue;
            const double scale=std::sqrt(inner(f,f))+lambda*norm_g;
            add(f,-lambda,g);
            if (std::sqrt(inner(f,f))>1.e-8*scale+floor+noise) converged=false;
            EigenMode mode;
            mode.shape=x;
            mode.eigenvalue=lambda;
            mode.frequency=hz;
            mode.radians=buckling ? 0. : std::sqrt(lambda);
            mode.period=hz>0 ? 1./hz : 0.;
            result.push_back(std::move(mode));
        }
        if (converged && result.size()==wanted) {
            std::sort(result.begin(),result.end(),[](const EigenMode& a,const EigenMode& b) {
                return a.eigenvalue<b.eigenvalue;
            });
            return result;
        }
        if (rank<capacity || rank==n) break;
    }
    throw std::runtime_error(buckling ? "Insufficient converged positive buckling factors" :
                              "Insufficient converged vibration modes in requested interval");
}

} // namespace eigen_detail

inline std::vector<EigenMode> solve_modal(const CsrMatrix& k,const CsrMatrix& mass,
                                         int count,double center_hz=0.,
                                         double min_hz=0.,double max_hz=0.) {
    return eigen_detail::lanczos(k,mass,count,false,center_hz,min_hz,max_hz);
}

inline std::vector<EigenMode> solve_buckling(const CsrMatrix& k,const CsrMatrix& kg,int count) {
    return eigen_detail::lanczos(k,kg,count,true,0.,0.,0.);
}

// R is expressed on the free DOFs, with translations followed by rotations.
// The mode shapes have unit modal mass, so Gamma = phi^T M R.
inline void modal_participation(std::vector<EigenMode>& modes,const CsrMatrix& mass,
                               const std::array<std::vector<double>,6>& influences) {
    for (std::size_t i=0; i<influences.size(); ++i) {
        auto load=mass.matvec(influences[i]);
        const double total=eigen_detail::inner(load,influences[i]);
        for (auto& mode : modes) {
            if (mode.shape.size()!=load.size()) throw std::invalid_argument("Modal shape size mismatch");
            const double gamma=eigen_detail::inner(mode.shape,load);
            mode.participation[i]=gamma;
            mode.effective_mass[i]=gamma*gamma;
            mode.total_mass[i]=total;
        }
    }
}

} // namespace fhy
