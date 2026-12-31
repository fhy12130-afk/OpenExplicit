#pragma once

#include "implicit/pcg_solver.hpp"
#ifdef FHY_HAS_CUDA
#include "gpu/structural_gpu.hpp"
#endif

#include <cmath>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fhy {

inline void test_m12_linalg_cases() {
    using Values=std::vector<double>;
    const auto check=[](bool ok,const char* detail) {
        if (!ok) throw std::runtime_error(std::string("M12 sparse linear algebra: ")+detail);
    };
    const auto compare_values=[&](const Values& x,const Values& expected,double tol=1.e-10) {
        check(x.size()==expected.size(),"output dimension");
        for (std::size_t i=0; i<x.size(); ++i) {
            if (!(std::abs(x[i]-expected[i])<=tol*(1+std::abs(expected[i]))))
                throw std::runtime_error("M12 sparse solve mismatch at row "+std::to_string(i));
        }
    };

    // Five rows exercise a partial final BSR block. Assemble the lower
    // triangle with repeated entries and nonzero prescribed values.
    CsrMatrix sample_matrix=CsrMatrix::from_triplets(5,{
        {0,0,4},{1,1,3},{2,2,5},{3,3,4},{4,4,2},{1,0,-1},{2,1,-2},
        {3,2,-1},{4,3,-1},{3,2,.25},{2,1,1},{4,1,-1},{4,1,1}},true);
    const Values exact={2,3,-1,4,5};
    Values rhs=sample_matrix.matvec(exact);
    compare_values(rhs,{5,8,-11,11.75,6});
    compare_values(Bsr3Matrix::from_csr(sample_matrix).matvec(exact),rhs);
    sample_matrix.eliminate_dirichlet({1,0,0,0,1},exact,rhs);
    compare_values(rhs,{8,10,-11,16.75,10});
    check(sample_matrix.values.size()==9,"Dirichlet sparsity");
    SparseLDLSolver direct;
    direct.factorize(sample_matrix);
    Values x;
    direct.solve(rhs,x);
    compare_values(x,exact);

    // Repeated positive and negative eigenvalues, with zero diagonal
    // pivots in both 2x2 exchange blocks. Exercise refinement and RHS aliasing.
    const auto exchange=CsrMatrix::from_triplets(4,{{1,0,2},{3,2,2}},true);
    direct.factorize(exchange);
    check(direct.regularized_pivots()==2,"zero-pivot guard");
    x={1,2,-3,4};
    direct.solve(x,x);
    compare_values(x,{1,.5,2,-1.5});
    direct.factorize(CsrMatrix::from_triplets(2,{{0,0,1},{1,0,1},{1,1,1}},true));
    bool rejected=false;
    try {
        direct.solve({1,-1},x);
    } catch (const std::runtime_error&) {
        rejected=true;
    }
    check(rejected,"singular load compatibility"); // a perturbation cannot equilibrate a loaded mechanism

    // Axial chain of coupled three-component springs, clamped on the left.
    // Uniform traction on the right gives constant relative displacement.
    constexpr int nodes=96;
    const double spring[3][3]={{4,1,0},{1,4,1},{0,1,4}};
    std::vector<Triplet> entries;
    Values displacement(3*nodes),load(3*nodes);
    for (int i=0; i<nodes; ++i) {
        for (int a=0; a<3; ++a) {
            const int row=3*i+a;
            displacement[row]=(a+1)*(i+1);
            for (int b=0; b<3; ++b) {
                const int col=3*i+b;
                const double k=spring[a][b];
                entries.push_back({row,col,k});
                if (i) {
                    entries.push_back({row-3,col-3,k});
                    entries.push_back({row-3,col,-k});
                    entries.push_back({row,col-3,-k});
                }
                if (i==nodes-1) load[row]+=k*(b+1);
            }
        }
    }
    const auto chain=CsrMatrix::from_triplets(3*nodes,std::move(entries));
#ifdef FHY_HAS_CUDA
    if (structural_gpu_available()) {
        const auto gpu=implicit_gpu_ops();
        const auto check_device=[&](const CsrMatrix& a,const Values& in,const Values& expected) {
            auto matvec=gpu.prepare(a);
            Values output;
            const double dot_value=matvec(in,output);
            compare_values(output,expected);
            check(dot_value==std::inner_product(in.begin(),in.end(),expected.begin(),0.),"CUDA reduction");
        };
        // These integer and binary-fraction inputs sum exactly on both paths.
        check_device(sample_matrix,exact,rhs); // scalar CSR
        check_device(chain,displacement,load); // 3x3 BSR
        check(gpu.device_bytes()>0,"CUDA allocation accounting");
    }
#endif
    PcgSolver pcg;
    int calls=0;
    pcg.factorize(chain,PcgPreconditioner::BlockJacobi,[&](const Values& p,Values& q) {
        chain.matvec(p,q);
        ++calls;
    });
    const int basic=pcg.solve(load,x);
    check(calls==basic,"PCG hook count");
    compare_values(x,displacement);
    pcg.factorize(chain,PcgPreconditioner::Aggregation);
    const int two_level=pcg.solve(load,x);
    check(two_level<basic,"two-level convergence");
    compare_values(x,displacement);

    // Cross the automatic threshold with O(n) storage. Compare parallel
    // products and check the policy exceptions for rotations and shifts.
    constexpr int large=18003;
    entries.clear();
    for (int i=0; i<large; ++i) entries.push_back({i,i,2});
    const auto diagonal=CsrMatrix::from_triplets(large,std::move(entries));
    ThreadPool pool(2);
    const Values ones(large,1);
    const auto twice=diagonal.matvec(ones,&pool);
    compare_values(Bsr3Matrix::from_csr(diagonal).matvec(ones,&pool),twice);
    ImplicitLinearSolver automatic;
    automatic.factorize(diagonal,"auto",false,false,nullptr,&pool);
    check(automatic.uses_pcg(),"large SPD selection");
    automatic.solve(twice,x);
    compare_values(x,ones);
    automatic.factorize(diagonal,"auto",false,true);
    check(!automatic.uses_pcg(),"rotational solver policy");
    // Indefinite tangent with a negative difference mode between two nodes.
    // All diagonal blocks and the aggregate translation remain positive.
    std::vector<Triplet> coupled;
    for (int i=0; i<large; ++i) coupled.push_back({i,i,2});
    coupled.push_back({0,3,3});
    coupled.push_back({3,0,3});
    const auto unstable=CsrMatrix::from_triplets(large,std::move(coupled));
    automatic.factorize(unstable,"auto",false,false,nullptr,&pool);
    Values negative_mode(large);
    negative_mode[0]=1;
    negative_mode[3]=-1;
    automatic.solve(unstable.matvec(negative_mode),x);
    compare_values(x,negative_mode);
    check(!automatic.uses_pcg(),"indefinite tangent fallback");
    automatic.factorize(exchange,"pcg",true);
    check(!automatic.uses_pcg(),"indefinite solver policy");
}

} // namespace fhy
