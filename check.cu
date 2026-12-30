#include <cuda_runtime.h>
#include <cstdio>
#define CHECK(expr) do { auto e = (expr); if (e != cudaSuccess) { \
    std::fprintf(stderr, "%s: %s\n", #expr, cudaGetErrorString(e)); return 1; } } while (0)

__global__ void square(int* result) {
    int i = threadIdx.x;
    result[i] = i * i;
}

int main() {
    cudaDeviceProp gpu{};
    CHECK(cudaGetDeviceProperties(&gpu, 0));
    std::printf("%s sm_%d%d\n", gpu.name, gpu.major, gpu.minor);
    int host[32], *device = nullptr;
    CHECK(cudaMalloc(&device, sizeof(host)));
    square<<<1, 32>>>(device);
    CHECK(cudaGetLastError());
    CHECK(cudaMemcpy(host, device, sizeof(host), cudaMemcpyDeviceToHost));
    CHECK(cudaFree(device));
    for (int i = 0; i < 32; ++i) if (host[i] != i * i) return 2;
    return 0;
}
