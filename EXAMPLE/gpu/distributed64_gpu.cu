// GPU evaluators of Distributed64_Test_Driver.cpp (gpu_evaluators.h): its
// Gaussian kernel K(i, j) = exp(-|x_i - x_j|^2 / (2 l^2)) + nugget [i == j],
// the points in the unit cube from a hash of their 1-based id, as an
// entry-list evaluator (ids only: the points from the hash, so no table of
// them) and as a block evaluator (the coordinates the library passes).  The
// driver's C++ entry form is rbf3d_gpu.cu's, and its source-text form is in
// the driver.
#include "gpu_evaluators.h"

#include "bpack_gpu.h"

#include <cuda_runtime.h>

#include <cstdio>
#include <cstdlib>

namespace {

struct Gaussian {
    double length;
    double nugget;
};
Gaussian list_params, block_params;  // (the registrations' user data)

void check(cudaError_t status, const char* what) {
    if (status != cudaSuccess) {
        std::fprintf(stderr, "distributed64_gpu: %s: %s\n", what, cudaGetErrorString(status));
        std::abort();
    }
}

__device__ unsigned long long splitmix64(unsigned long long x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// the driver's Problem::point: coordinate d of the point of 1-based id
__device__ double coordinate(long long id, int d) {
    return static_cast<double>(splitmix64(static_cast<unsigned long long>(3 * id + d)) >> 11) *
           (1.0 / 9007199254740992.0);  // 2^-53
}

__device__ double gaussian(const Gaussian& g, long long i, long long j, double r2) {
    return exp(-r2 / (2.0 * g.length * g.length)) + (i == j ? g.nugget : 0.0);
}

__global__ void list_kernel(int64_t count, const int64_t* rows, const int64_t* cols, double* values, Gaussian g) {
    for (int64_t e = blockIdx.x * static_cast<int64_t>(blockDim.x) + threadIdx.x; e < count;
         e += static_cast<int64_t>(gridDim.x) * blockDim.x) {
        const long long i = rows[e] + 1, j = cols[e] + 1;  // (1-based, the driver's ids)
        double r2 = 0.0;
        for (int d = 0; d < 3; ++d) {
            const double t = coordinate(i, d) - coordinate(j, d);
            r2 += t * t;
        }
        values[e] = gaussian(g, i, j, r2);
    }
}

void evaluate_list(int64_t count, const int64_t* rows, const int64_t* cols, void* values, void* stream, void* user) {
    if (count <= 0) return;
    const Gaussian g = *static_cast<const Gaussian*>(user);
    const int threads = 256;
    const int64_t blocks = (count + threads - 1) / threads;
    list_kernel<<<static_cast<unsigned>(blocks < 65535 ? blocks : 65535), threads, 0,
                  static_cast<cudaStream_t>(stream)>>>(count, rows, cols, static_cast<double*>(values), g);
    check(cudaGetLastError(), "entry-list launch");
}

// one thread block per (block of the batch, slice of its entries)
__global__ void block_kernel(const bpack_gpu_block* blocks, int dim, Gaussian g) {
    const bpack_gpu_block b = blocks[blockIdx.x];
    const int64_t total = static_cast<int64_t>(b.m) * b.n;
    double* out = static_cast<double*>(b.out);
    for (int64_t e = blockIdx.y * static_cast<int64_t>(blockDim.x) + threadIdx.x; e < total;
         e += static_cast<int64_t>(gridDim.y) * blockDim.x) {
        const int r = static_cast<int>(e % b.m), c = static_cast<int>(e / b.m);
        const double* x = b.row_coords + static_cast<int64_t>(r) * dim;
        const double* y = b.col_coords + static_cast<int64_t>(c) * dim;
        double r2 = 0.0;
        for (int d = 0; d < dim; ++d) r2 += (x[d] - y[d]) * (x[d] - y[d]);
        out[r + static_cast<int64_t>(c) * b.ld] = gaussian(g, b.row_ids[r], b.col_ids[c], r2);
    }
}

void evaluate_blocks(const bpack_gpu_block_batch* batch, void* user) {
    if (batch->count <= 0) return;
    const Gaussian g = *static_cast<const Gaussian*>(user);
    const int64_t largest = static_cast<int64_t>(batch->max_m) * batch->max_n;
    const int threads = 256;
    int64_t slices = (largest + threads - 1) / threads;
    if (slices < 1) slices = 1;
    if (slices > 1024) slices = 1024;
    const dim3 grid(static_cast<unsigned>(batch->count), static_cast<unsigned>(slices));
    block_kernel<<<grid, threads, 0, static_cast<cudaStream_t>(batch->stream)>>>(batch->blocks_device, batch->dim, g);
    check(cudaGetLastError(), "block launch");
}

}  // namespace

extern "C" void distributed64_gpu_register_list(void** bmat, double length, double nugget) {
    list_params = Gaussian{length, nugget};
    const int flags = BPACK_GPU_SYMMETRIC;
    d_c_bpack_set_gpu_list_evaluator(bmat, &evaluate_list, &list_params, &flags);
}

extern "C" void distributed64_gpu_register_block(void** bmat, double length, double nugget) {
    block_params = Gaussian{length, nugget};
    const int flags = BPACK_GPU_SYMMETRIC | BPACK_GPU_COORDINATES;
    d_c_bpack_set_gpu_block_evaluator(bmat, &evaluate_blocks, &block_params, &flags);
}
