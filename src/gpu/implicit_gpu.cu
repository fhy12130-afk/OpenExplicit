#include "gpu/implicit_gpu.hpp"
#include "implicit/sparse_matrix.hpp"

#include <cuda_runtime.h>
#include <algorithm>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace fhy {
namespace {

constexpr int group_size=128;
constexpr int warps=group_size/32;

void check_status(cudaError_t code) {
    if (code!=cudaSuccess)
        throw std::runtime_error(std::string("Implicit CUDA: ")+cudaGetErrorString(code));
}

template<class U> struct Buffer {
    U* data=nullptr;
    explicit Buffer(std::size_t n) {
        if (n) check_status(cudaMalloc(&data,n*sizeof(U)));
    }
    ~Buffer() { if (data) cudaFree(data); }
    Buffer(const Buffer&)=delete;
    Buffer& operator=(const Buffer&)=delete;
    void upload(const std::vector<U>& v) {
        if (!v.empty()) check_status(cudaMemcpy(data,v.data(),v.size()*sizeof(U),cudaMemcpyHostToDevice));
    }
};

__device__ double warp_sum(double sum) {
    for (int stride=16; stride>0; stride/=2)
        sum+=__shfl_down_sync(0xffffffffu,sum,stride);
    return sum;
}

// One warp per scalar or block row. B=3 amortizes column indices and
// reads each displacement triple once for all three force components.
template<int B>
__global__ void sparse_product(int rows_count,const int* rows,const int* cols,const double* val,
                               const double* x,double* y,double* partial) {
    __shared__ double products[warps];
    const int warp=threadIdx.x/32, lane=threadIdx.x%32;
    const int i=blockIdx.x*warps+warp;
    double dot_value=0;
    if (i<rows_count) {
        double sum[B]{};
        for (int k=rows[i]+lane; k<rows[i+1]; k+=32) {
            for (int c=0; c<B; ++c) {
                const double u=x[B*cols[k]+c];
                for (int r=0; r<B; ++r) sum[r]+=val[std::size_t(k)*B*B+r*B+c]*u;
            }
        }
        for (int r=0; r<B; ++r) {
            const double result=warp_sum(sum[r]);
            if (!lane) {
                y[B*i+r]=result;
                dot_value+=result*x[B*i+r];
            }
        }
    }
    if (!lane) products[warp]=dot_value;
    __syncthreads();
    if (warp==0) {
        const double subtotal=warp_sum(lane<warps ? products[lane] : 0.0);
        if (!lane) partial[blockIdx.x]=subtotal;
    }
}

__global__ void finish_product(const double* partial,int count,double* result) {
    __shared__ double products[warps];
    const int t=threadIdx.x;
    double sum=0;
    for (int i=t; i<count; i+=group_size) sum+=partial[i];
    sum=warp_sum(sum);
    if (t%32==0) products[t/32]=sum;
    __syncthreads();
    if (t<32) {
        const double total=warp_sum(t<warps ? products[t] : 0.0);
        if (!t) *result=total;
    }
}

template<int B> class GpuSparseProduct {
    int n_, blocks_;
    Buffer<int> rows_, cols_;
    Buffer<double> values_, x_, y_, partial_;

public:
    template<class Matrix> GpuSparseProduct(const Matrix& a,std::size_t& peak_bytes)
        : n_(a.n),blocks_(n_ ? (n_/B-1)/warps+1 : 0),
          rows_(a.row_ptr.size()),cols_(a.col_idx.size()),values_(a.values.size()*B*B),
          x_(n_),y_(n_+1),partial_(blocks_) {
        static_assert(sizeof(a.values[0])==B*B*sizeof(double),"Unexpected block padding");
        rows_.upload(a.row_ptr);
        cols_.upload(a.col_idx);
        if (!a.values.empty())
            check_status(cudaMemcpy(values_.data,a.values.data(),a.values.size()*sizeof(a.values[0]),
                                    cudaMemcpyHostToDevice));
        const auto bytes=(a.row_ptr.size()+a.col_idx.size())*sizeof(int)
                         +(a.values.size()*B*B+2u*n_+1+blocks_)*sizeof(double);
        peak_bytes=std::max(peak_bytes,bytes);
    }
    double apply(const std::vector<double>& x,std::vector<double>& y) {
        if (x.size()!=std::size_t(n_)) throw std::invalid_argument("CUDA CSR size mismatch");
        y.resize(n_);
        if (!n_) return 0;
        x_.upload(x);
        sparse_product<B><<<blocks_,group_size>>>(n_/B,rows_.data,cols_.data,values_.data,
                                                  x_.data,y_.data,partial_.data);
        check_status(cudaGetLastError());
        finish_product<<<1,group_size>>>(partial_.data,blocks_,y_.data+n_);
        check_status(cudaGetLastError());
        y.resize(n_+1);
        check_status(cudaMemcpy(y.data(),y_.data,y.size()*sizeof(double),cudaMemcpyDeviceToHost));
        const double result=y.back();
        y.pop_back();
        return result;
    }
};

template<int B,class Matrix>
ImplicitGpuProduct bind_product(const Matrix& matrix,std::size_t& peak_bytes) {
    auto op=std::make_shared<GpuSparseProduct<B>>(matrix,peak_bytes);
    return [op](const std::vector<double>& x,std::vector<double>& y) {
        return op->apply(x,y);
    };
}

} // namespace

ImplicitGpuOps implicit_gpu_ops() {
    auto peak=std::make_shared<std::size_t>(0);
    return {[peak](const CsrMatrix& a) -> ImplicitGpuProduct {
        if (a.n%3==0 && a.values.size()>=std::size_t(a.n)*3) {
            const auto blocks=Bsr3Matrix::from_csr(a);
            if (blocks.values.size()*(sizeof(MatrixBlock3)+sizeof(int)) <
                a.values.size()*(sizeof(double)+sizeof(int))) return bind_product<3>(blocks,*peak);
        }
        return bind_product<1>(a,*peak);
    },[peak](){return *peak;}};
}

ImplicitGpuOps implicit_scalar_gpu_ops() {
    // The load changes every drift. Constant dt, mesh and boundary masks
    // often leave the entire diffusion matrix unchanged. Compare the actual
    // coefficients as well: radiation, cutbacks and deletion invalidate it.
    struct Cache {
        CsrMatrix matrix;
        ImplicitGpuProduct product;
    };
    const auto cache=std::make_shared<Cache>();
    const auto ops=implicit_gpu_ops();
    return {[cache,ops](const CsrMatrix& a) {
        const auto& old=cache->matrix;
        if (!cache->product || old.n!=a.n || old.row_ptr!=a.row_ptr ||
            old.col_idx!=a.col_idx || old.values!=a.values) {
            cache->product={};
            cache->matrix=a;
            cache->product=ops.prepare(a);
        }
        return cache->product;
    },ops.device_bytes};
}

} // namespace fhy
