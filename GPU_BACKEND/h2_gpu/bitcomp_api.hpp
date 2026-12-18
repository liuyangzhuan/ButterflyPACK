#pragma once

// nvCOMP's native Bitcomp API as the H2 GPU backend uses it, in a build with
// nvCOMP (H2_HAVE_NVCOMP, which CMake sets from TPL_H2_NVCOMP_LIBRARIES and
// TPL_H2_NVCOMP_INCLUDE_DIRS) and in one without.
//
// nvCOMP is optional.  Without it the names below stand in for its own, and
// every call fails.  None is reached: whatever turns compression on asks
// factor_compression_built() first, so H2_compress_factors then acts as 0.
// The backend therefore needs no #ifdef around the code that handles
// compressed blocks, and both builds compile the same code.  (It had them,
// and stopped compiling without nvCOMP unnoticed.)

#ifdef H2_HAVE_NVCOMP

#include <nvcomp/native/bitcomp.h>

#else

#include <cuda_runtime.h>

#include <cstddef>

struct bitcompContext;
typedef bitcompContext* bitcompHandle_t;
enum bitcompResult_t { BITCOMP_SUCCESS = 0, BITCOMP_INVALID_PARAMETER = -1 };
enum bitcompDataType_t { BITCOMP_FP64_DATA };
enum bitcompMode_t { BITCOMP_LOSSY_FP_TO_SIGNED };
enum bitcompAlgorithm_t { BITCOMP_DEFAULT_ALGO };

inline size_t bitcompMaxBuflen(size_t nbytes) { return nbytes; }
inline bitcompResult_t bitcompCreateBatchPlan(bitcompHandle_t*, size_t, bitcompDataType_t, bitcompMode_t,
                                              bitcompAlgorithm_t) {
    return BITCOMP_INVALID_PARAMETER;
}
inline bitcompResult_t bitcompCreateBatchPlanFromCompressedData(bitcompHandle_t*, const void* const*, size_t,
                                                                void* = nullptr, cudaStream_t = nullptr) {
    return BITCOMP_INVALID_PARAMETER;
}
inline bitcompResult_t bitcompCreatePlanFromCompressedData(bitcompHandle_t*, const void*) {
    return BITCOMP_INVALID_PARAMETER;
}
inline bitcompResult_t bitcompDestroyPlan(bitcompHandle_t) { return BITCOMP_INVALID_PARAMETER; }
inline bitcompResult_t bitcompSetStream(bitcompHandle_t, cudaStream_t) { return BITCOMP_INVALID_PARAMETER; }
inline bitcompResult_t bitcompBatchCompressLossy_fp64(bitcompHandle_t, const double* const*, void* const*,
                                                      const size_t*, size_t*, double*) {
    return BITCOMP_INVALID_PARAMETER;
}
inline bitcompResult_t bitcompBatchUncompress(bitcompHandle_t, const void* const*, void* const*) {
    return BITCOMP_INVALID_PARAMETER;
}
inline bitcompResult_t bitcompUncompress(bitcompHandle_t, const void*, void*) { return BITCOMP_INVALID_PARAMETER; }
inline bitcompResult_t bitcompHostUncompress(bitcompHandle_t, const void*, void*) { return BITCOMP_INVALID_PARAMETER; }

#endif

namespace fmm {
namespace gpu {

// Whether the build has the compressor: asked by whatever turns compression on.
constexpr bool factor_compression_built() {
#ifdef H2_HAVE_NVCOMP
    return true;
#else
    return false;
#endif
}

}  // namespace gpu
}  // namespace fmm
