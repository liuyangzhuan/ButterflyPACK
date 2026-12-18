#pragma once

// H2 (format-7) integration: foundational traits, kernel, solver struct, options.

// C++ Standard Library
#include <cstdlib>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <cmath>
#include <iostream>
#include <type_traits>



// MPI
#include <mpi.h>
#include "collective_entries.hpp"

// FMM Verification
#include <iomanip>
#include <limits>
#include <chrono>
#include <cstdio>

// FMM
#include "phase_timer.hpp"
#include "factorization.hpp"
#include "runtime_thread_support.hpp"
#include "distributed_layout.hpp"
#include "solver.hpp"
#include "apply_mul.hpp"
#include "tree_impl.hpp"
//#include "kernel.hpp"
#include "id_decomposition.hpp"
#include "staged_halo.hpp"
#include "owner_mul.hpp"


// Extra

#include <array>
#include <atomic>
#include <mutex>
#include "omp_runtime.hpp"
#include <random>
#include <complex>
#include <sched.h>
#include <algorithm>
#include <cctype>
#include <thread>
#include <vector>
#include <unordered_set>
#include <unordered_map>


namespace butterfly {
using namespace fmm;

// C_DT (C built-in complex) → the std:: library type the FMM is written for
template<class T> struct fmm_data           { using type = T; };
template<>        struct fmm_data<_Complex double> { using type = std::complex<double>; };
template<>        struct fmm_data<_Complex float>  { using type = std::complex<float>;  };

// inverse: DataType → the C boundary type C_FuncZmn actually uses
template<class T> struct kernel_value_type                        { using type = T; };
template<>        struct kernel_value_type<std::complex<double>>  { using type = _Complex double; };
template<>        struct kernel_value_type<std::complex<float>>   { using type = _Complex float;  };

template <typename T> struct is_complex : std::false_type {};                 // (1) primary
template <typename T> struct is_complex<std::complex<T>> : std::true_type {}; // (2) specialization
template <typename T> inline constexpr bool is_complex_v = is_complex<T>::value; // (3) alias

// // in butterfly_h2/h2_quant.hpp — YOU define this, the user fills it
// struct H2QuantApp {
//     fmm::KernelKind kernel_kind = fmm::KernelKind::LAPLACE;  // default member initializers
//     double wave_divisor    = 32.0;   // Helmholtz only
//     double length_scale    = 0.1;    // Matérn only
//     double nugget          = 1e-6;   // Matérn only
//     double kappa           = 10.0;   // Yukawa only
//     int    num_proxy       = -1;     // -1 = auto (32 for 2D, 256 for 3D)
//     int64_t reduction_threshold = 0;
//     const double* locations = nullptr;
// };

enum class KernelKind {
    LAPLACE,
    HELMHOLTZ,
    MATERN52,
    YUKAWA
};

enum class NumberKind {
    REAL,
    COMPLEX
};

inline const char* kernel_kind_to_string(KernelKind kind) {
    switch (kind) {
        case KernelKind::LAPLACE:
            return "laplace";
        case KernelKind::HELMHOLTZ:
            return "helmholtz";
        case KernelKind::MATERN52:
            return "matern52";
        case KernelKind::YUKAWA:
            return "yukawa";
        default:
            return "unknown";
    }
}

inline const char* number_kind_to_string(NumberKind kind) {
    switch (kind) {
        case NumberKind::REAL:
            return "real";
        case NumberKind::COMPLEX:
            return "complex";
        default:
            return "unknown";
    }
}

struct ProgramOptions {
    int num_levels = 0;
    int64_t nmin_leaf = 0;      // Nmin_leaf (H2_unstructured: the depth also follows the occupied boxes)
    int64_t N = 0;
    int64_t grid_size = 0;
    double tolerance = 0.0;
    // H2_s_op: an ID keeps column k while |R_kk| > max(tol |R_11|, tol s_op),
    // tol s_op a global absolute tolerance (0: off, the relative rule only).
    // At most ||A|| for compression-only H2, at most 1/||A^-1|| for the
    // factorization (K + tau^2 I: tau^2).
    double s_op = 0.0;
    // H2_partial: the partial factorization (unstructured/PARTIAL_FACTORIZATION_PLAN.md):
    // the first partial_count points in input order (F11) are eliminated, the
    // rest (F22) retained; 0: the full factorization.
    int64_t partial_count = 0;
    //To DO:NumberKind and KernelKind are not used, probably can delete in future
    KernelKind kernel_kind = KernelKind::LAPLACE;
    NumberKind number_kind = NumberKind::REAL;
    int dimension = 3;
    int64_t reduction_threshold = 0;
    int unstructured = 0;       // 0: structured Color/CA, 1: color_unstructured
    int CA_level = 10000;       // First level using CA; values above the leaf preserve full color
    int use_sketch = 1;         // 0: full workspace, 1: materialized sketch, 2: streamed sketch
    int lazy_schur = 0;         // Color levels: 0 eager, 1 lazy far, 2 lazy far plus generated near
    // GPU: lossy compression (nvCOMP bitcomp) at tol_comp, 0 off or 1 on:
    // the factors kept on the device for the solve (X_NR, 86-88% of the
    // factor bytes; T, X_SR) and the factorization's own data - the fill
    // sources later waves and the level transition read, the near and
    // parent blocks held under memory pressure, the CA blocks on more than
    // one rank - so the factorization is lossy too, within the tolerance.
    // (A value 2, "also the fill sources", was planned; the fill sources
    // went in under 1, and 2 was never different.)  With H2_partial, the
    // F22 records instead (CPU and GPU): what the Schur complement's entries
    // and products read, kept on the host lossy at 0.02 tol_comp
    // (core/partial_record_codec.hpp); the factorization's own data and the
    // partial solves' factors stay uncompressed.
    int compress_factors = 0;
    int gemm_split = 16;        // Maximum task split for one Color work item; 0 disables splitting
    int xrr_factor = 0;         // X_RR pivot factorization: 0 Bunch-Kaufman, 1 LU with partial pivoting
    int use_gpu = 0;            // Color levels: 0 CPU, 1 GPU backend with FP64 tensor-core GEMMs for real data (needs H2_HAVE_GPU)
    int ca_staged_halo = 0;     // CA levels: 0 legacy gather, 2 staged/overlapped gather
    int ca_owner_component = 0; // CA levels: 0 replicated, 3 asynchronous component owners
    int ca_pack_shared = 0;     // GPU, replicated CA levels: blocks on more than one rank packed: 0 auto, 1 always, 2 never
    int ca_solve = 0;           // GPU, replicated CA levels: 0 replicated solve (ghost factors kept), 1 home (solved from home factors)
    int ca_owner_serial = 0;    // Serialize mode-3 events as a correctness oracle
    int id_neighborhood_radius = 2; // Diagnostic: append original-cloud rows through this box radius
    int id_proxy_mode = 0;          // 0: none, 1: geometric surface, 2: adaptive row sampling
    int id_proxy_points = 8;        // Geometric surface samples for mode 1
    int id_adaptive_batch = 64;     // Adaptive rows per spatial node for mode 2
    int num_proxy = -1;
    double wave_divisor = 32.0;
    double length_scale = 0.1;   // Matérn length scale ℓ
    double nugget = 1e-6;        // Matérn diagonal nugget σ_n²
    double kappa = 10.0;         // Yukawa screening parameter κ
    int cond_samples = 0;        // Power iteration samples for condition number estimate (0 = skip)
    int precon = 1;              // 1/3: RS-S factorization, 2: compression-only H2
    // option%sym: 1 transpose-symmetric (also complex symmetric); 0 general
    // (nonsymmetric: H2_unstructured=1 only, X_RR by LU, one skeleton and
    // interpolation per box for rows and columns from an ID of the stacked
    // [K(F,B); K(B,F)^T])
    bool symmetric = true;
    int verbosity = 0;           // -1: quiet, 0: summaries, 1+: detailed progress
};

inline void validate_h2_backend_selection(const ProgramOptions& options) {
    if (!(options.s_op >= 0.0 && std::isfinite(options.s_op))) {
        throw std::invalid_argument("H2_s_op must be finite and >= 0 (0: off)");
    }
    if (options.unstructured < 0 || options.unstructured > 1) {
        throw std::invalid_argument("H2_unstructured must be 0 or 1");
    }
    if (!options.symmetric) {
        if (options.unstructured != 1) {
            throw std::invalid_argument("a nonsymmetric H2 (option%sym=0) needs H2_unstructured=1");
        }
    }
    if (options.partial_count < 0 || options.partial_count > options.N) {
        throw std::invalid_argument("H2_partial must lie in [0, N]");
    }
    if (options.partial_count > 0) {
        // the production configuration only (the plan's decision)
        if (options.unstructured != 1) throw std::invalid_argument("H2_partial needs H2_unstructured=1");
        if (options.symmetric) throw std::invalid_argument("H2_partial needs a nonsymmetric factorization (sym=0)");
        if (options.use_sketch != 2 || options.lazy_schur != 2) {
            throw std::invalid_argument("H2_partial needs H2_use_sketch=2 and H2_lazy_schur=2");
        }
        if (options.xrr_factor != 1) throw std::invalid_argument("H2_partial needs H2_XRR_factor=1 (LU)");
        if (options.precon == 2) throw std::invalid_argument("H2_partial is a factorization (precon 1 or 3)");
    }
    if (options.unstructured == 0) return;

    if (options.lazy_schur != 0 && options.lazy_schur != 2) {
        throw std::invalid_argument(
            "color_unstructured supports H2_lazy_schur=0 or 2 only");
    }
    if (options.CA_level < options.num_levels) {
        throw std::invalid_argument(
            "color_unstructured is Color-only; CA_level must be at least the number of H2 levels");
    }
    // H2_CA_* values are inert when every level selects Color.
}

// Bunch-Kaufman reads the lower triangle of X_RR and LU reads the full square;
// X_RR is assembled with both triangles, so either serves the symmetric path.
// A nonsymmetric X_RR is always factored by LU.
inline fmm::FactorizationMethod h2_xrr_factorization_method(const ProgramOptions& options) {
    if (!options.symmetric) return fmm::FactorizationMethod::LU;
    switch (options.xrr_factor) {
        case 0: return fmm::FactorizationMethod::BUNCH_KAUFMAN;
        case 1: return fmm::FactorizationMethod::LU;
        default:
            throw std::invalid_argument(
                "H2_XRR_factor must be 0 (Bunch-Kaufman) or 1 (LU)");
    }
}

enum class H2BuildState {
    UNBUILT,
    H2_COMPRESSED,
    RS_FACTORIZED,
    RS_PARTIAL   ///< H2_partial: F11 factored, the Schur complement on F22 held (unstructured/partial.hpp)
};

template<typename CoordType, typename DataType>
struct H2Kernel {
    using kerData = typename kernel_value_type<DataType>::type;
    using BlockKernel = void (*)(
        int*, int*, int*, int64_t*, int*, int*, kerData*,
        int*, int*, int*, int*, int*, void*);
    using EntryKernel64 = void (*)(
        const int64_t*, const int64_t*, const CoordType*, const CoordType*,
        const int*, kerData*, void*);
    using BlockKernel64 = void (*)(
        const int64_t*, const int64_t*, const int64_t*, const int64_t*,
        const CoordType*, const CoordType*, const int*, kerData*,
        const int64_t*, void*);

    void (*kernel)(int*, int*, kerData*, void*) = nullptr;
    BlockKernel block_kernel = nullptr;
    EntryKernel64 kernel64 = nullptr;
    BlockKernel64 block_kernel64 = nullptr;
    void* quant = nullptr;
    int block_callback_pid = 0;
    int dimension = 0;
    // The application's evaluator of the entries on the device for the GPU
    // backend (H2_use_gpu), registered with c_bpack_set_gpu_*_evaluator or
    // bpack::gpu::set_entry_evaluator (GPU_INTERFACE/bpack_gpu.h,
    // doc/gpu_kernels.md): a fmm::gpu::Evaluator (h2_gpu/evaluator.hpp),
    // opaque here; null: none, and the GPU runs only the Schur-update pass.
    std::shared_ptr<void> gpu_evaluator;
    mutable std::vector<double> entryeval_time_per_thread;
    mutable std::unordered_map<int64_t, std::array<CoordType, 3>>
        coordinate_cache;
    // Entries through a collective block callback (elem_extract=1;
    // collective_entries.hpp): the blocks fetched in rounds, a request for
    // another one abandoning the item that made it.  Null: the callbacks
    // above, called when an entry is needed.
    std::shared_ptr<fmm::CollectiveEntries<DataType, kerData>> collective;
    // K(i, j) == K(j, i) (option%sym=1); false: a general matrix, both
    // orientations of a block evaluated (ProgramOptions::symmetric)
    bool symmetric = true;
    // The application's sketch callback (c_bpack_set_sketch_callback): with
    // collective entries, the ID's sketches of kernel rows are fetched
    // sketched (sketch_block_by_index).  Null: their entries are.  A
    // nonsymmetric matrix needs the transposed one too
    // (c_bpack_set_sketch_transpose_callback).
    typename fmm::CollectiveEntries<DataType, kerData>::SketchCallback sketch_callback = nullptr;
    typename fmm::CollectiveEntries<DataType, kerData>::SketchCallback sketch_transpose_callback = nullptr;
    // (c_bpack_set_sketch_device_callback) one that adds the sketches into
    // the device path's own outputs instead, tried first on one rank
    typename fmm::CollectiveEntries<DataType, kerData>::SketchDeviceCallback sketch_device_callback = nullptr;
    // (c_bpack_set_block_device_callback) the same for the blocks' entries
    typename fmm::CollectiveEntries<DataType, kerData>::BlockDeviceCallback block_device_callback = nullptr;


    H2Kernel() = default;

    H2Kernel(void (*kernel_)(int*, int*, kerData*, void*), void* quant_)
        : kernel(kernel_), quant(quant_) {}

    bool uses_distributed64_callbacks() const noexcept {
        return kernel64 != nullptr || block_kernel64 != nullptr;
    }

    void register_points(const std::vector<int64_t>& indices,
                         const std::vector<CoordType>& coords) {
        if (!uses_distributed64_callbacks()) return;
        if (dimension < 1 || dimension > 3 ||
            coords.size() != indices.size() * static_cast<size_t>(dimension)) {
            throw std::runtime_error(
                "H2Kernel::register_points: inconsistent point metadata");
        }
        // Grow geometrically, and only when needed: reserve(size() + n) per
        // call rehashes the whole cache whenever it changes the bucket count,
        // shrinking included (libstdc++), which made a few registrations per
        // transport cost seconds once the cache held millions of points.
        const size_t needed = coordinate_cache.size() + indices.size();
        if (static_cast<double>(needed) >
            static_cast<double>(coordinate_cache.bucket_count()) *
                coordinate_cache.max_load_factor()) {
            coordinate_cache.reserve(std::max(needed, 2 * coordinate_cache.size()));
        }
        for (size_t point = 0; point < indices.size(); ++point) {
            std::array<CoordType, 3> coordinate{CoordType(0), CoordType(0),
                                                CoordType(0)};
            for (int d = 0; d < dimension; ++d) {
                coordinate[static_cast<size_t>(d)] =
                    coords[point * static_cast<size_t>(dimension) + d];
            }
            coordinate_cache[indices[point]] = coordinate;
        }
    }

    template<typename LevelData>
    void register_level_coordinates(const LevelData& level) {
        if (!uses_distributed64_callbacks()) return;
        for (const auto& box : level.local_boxes) {
            register_points(box.point_indices, box.point_coords);
        }
        for (const auto& box : level.ghost_boxes) {
            register_points(box.point_indices, box.point_coords);
        }
        for (const auto& request : level.assisting_boxes) {
            if (!request.indices.empty()) {
                register_points(request.indices, request.coords);
            }
        }
    }

    // the assisting boxes `mortons` of the level, as a transport refreshes
    // them (its own and ghost boxes are registered at the level's start)
    template<typename LevelData>
    void register_assisting_coordinates(const LevelData& level, const std::vector<int64_t>& mortons) {
        if (!uses_distributed64_callbacks()) return;
        for (int64_t morton : mortons) {
            const auto it = level.assisting_box_points_for_kernel_evaluation.find(morton);
            if (it == level.assisting_box_points_for_kernel_evaluation.end()) continue;
            const auto& request = level.assisting_boxes[static_cast<size_t>(it->second)];
            if (!request.indices.empty()) {
                register_points(request.indices, request.coords);
            }
        }
    }

    void ensure_coordinates_collective(const std::vector<int64_t>& indices,
                                       MPI_Comm comm) const {
        if (!uses_distributed64_callbacks() || indices.empty()) return;
        std::vector<CoordType> sums(
            indices.size() * static_cast<size_t>(dimension), CoordType(0));
        std::vector<int> counts(indices.size(), 0);
        for (size_t point = 0; point < indices.size(); ++point) {
            const auto found = coordinate_cache.find(indices[point]);
            if (found == coordinate_cache.end()) continue;
            counts[point] = 1;
            for (int d = 0; d < dimension; ++d) {
                sums[point * static_cast<size_t>(dimension) + d] =
                    found->second[static_cast<size_t>(d)];
            }
        }

        MPI_Allreduce(MPI_IN_PLACE, counts.data(),
                      static_cast<int>(counts.size()), MPI_INT, MPI_SUM, comm);
        const MPI_Datatype coordinate_type =
            std::is_same_v<CoordType, float> ? MPI_FLOAT : MPI_DOUBLE;
        if (sums.size() > static_cast<size_t>(std::numeric_limits<int>::max())) {
            throw std::overflow_error(
                "H2Kernel::ensure_coordinates_collective: request too large");
        }
        MPI_Allreduce(MPI_IN_PLACE, sums.data(), static_cast<int>(sums.size()),
                      coordinate_type, MPI_SUM, comm);

        for (size_t point = 0; point < indices.size(); ++point) {
            if (counts[point] <= 0) {
                throw std::runtime_error(
                    "H2Kernel::ensure_coordinates_collective: global point ID " +
                    std::to_string(indices[point] + 1) + " was not found");
            }
            std::array<CoordType, 3> coordinate{CoordType(0), CoordType(0),
                                                CoordType(0)};
            for (int d = 0; d < dimension; ++d) {
                coordinate[static_cast<size_t>(d)] =
                    sums[point * static_cast<size_t>(dimension) + d] /
                    static_cast<CoordType>(counts[point]);
            }
            coordinate_cache[indices[point]] = coordinate;
        }
    }

    const CoordType* coordinate(int64_t index) const {
        const auto found = coordinate_cache.find(index);
        if (found == coordinate_cache.end()) {
            throw std::runtime_error(
                "H2Kernel: coordinates are unavailable for global point ID " +
                std::to_string(index + 1));
        }
        return found->second.data();
    }

    // Evaluate the single (i, j) entry into a column-major matrix A with leading dimension lda:
    //   A[i + j*lda] = K(i, j),  i = row, j = column (0-based global DOF indices).
    // Routes to the same C_FuncZmn callback as evaluate_block_by_index (1-based), so the entry
    // matches exactly what the H2 solver compressed/factored -- including the self/diagonal term
    // when i == j. This is what lets direct-verify test the true operator, not a built-in kernel.
    void evaluate_by_index(const int64_t i, const int64_t j, DataType* A, int64_t lda) const {
        if (kernel64 != nullptr) {
            const int64_t row = i + 1;
            const int64_t column = j + 1;
            kernel64(&row, &column, coordinate(i), coordinate(j), &dimension,
                     reinterpret_cast<kerData*>(&A[i + j * lda]), quant);
            return;
        }
        if (kernel == nullptr) {
            throw std::runtime_error("H2Kernel::evaluate_by_index: callback is null");
        }
        int m = static_cast<int>(i) + 1;   // 1-based row
        int n = static_cast<int>(j) + 1;   // 1-based column
        kernel(&m, &n, reinterpret_cast<kerData*>(&A[i + j * lda]), quant);
    }

    // Fill the x_size-by-y_size block A (column-major, leading dimension lda):
    //   A[i + j*lda] = K( x_indices[i], y_indices[j] )
    // x_indices index the rows, y_indices the columns. Indices are 0-based
    // global DOF indices (as in BoxData::point_indices); C_FuncZmn expects
    // 1-based, so we add 1.
    // Entries through a collective callback with a sketch callback: Y (d x
    // y_size, leading dimension ldy) = Omega K(x_indices, y_indices), Omega
    // (d x x_size) given by its nnz entries (orow: the position in x_indices,
    // odest: the row of Y, oval), fetched in rounds as the blocks are (an
    // item asking for one not fetched yet goes on with zeros, doomed); with
    // transposed, Y = Omega K(y_indices, x_indices)^T (a nonsymmetric
    // matrix's K(B, F)^T rows).  False, with Y untouched, without a sketch
    // callback: the caller sketches the rows' entries itself.
    bool sketch_block_by_index(const int64_t* x_indices, int64_t x_size, const int64_t* y_indices, int64_t y_size,
                               int d, int64_t nnz, const int* orow, const int* odest, const double* oval, DataType* Y,
                               int64_t ldy, bool transposed = false) const {
        if (!collective || !collective->has_sketch()) return false;
        const typename fmm::CollectiveEntries<DataType, kerData>::SketchKey key{
            x_indices, x_size, y_indices, y_size, d, nnz, orow, odest, oval, transposed};
        if (collective->lookup_sketch(key, Y, ldy)) return true;
        collective->record_sketch(key);
        fmm::entry_item_miss();  // (zeros: see collective_entries.hpp)
        for (int64_t j = 0; j < y_size; ++j) {
            for (int64_t i = 0; i < d; ++i) Y[i + j * ldy] = DataType{0};
        }
        return true;
    }
    bool sketches_kernel_rows() const { return collective && collective->has_sketch(); }

    void evaluate_block_by_index(const int64_t* x_indices, int64_t x_size,
                                 const int64_t* y_indices, int64_t y_size,
                                 DataType* A, int64_t lda) const {
        if (x_size < 0 || y_size < 0 || lda < x_size) {
            throw std::invalid_argument(
                "H2Kernel::evaluate_block_by_index: invalid block dimensions");
        }
        if (x_size == 0 || y_size == 0) return;

        if (collective) {
            if (collective->lookup(x_indices, x_size, y_indices, y_size, A, lda)) return;
            collective->record(x_indices, x_size, y_indices, y_size);
            fmm::entry_item_miss();  // (zeros: see collective_entries.hpp)
            for (int64_t j = 0; j < y_size; ++j) {
                for (int64_t i = 0; i < x_size; ++i) A[i + j * lda] = DataType{0};
            }
            return;
        }

        double t0 = MPI_Wtime();

        if (block_kernel64 != nullptr) {
            std::vector<int64_t> row_ids(static_cast<size_t>(x_size));
            std::vector<int64_t> column_ids(static_cast<size_t>(y_size));
            std::vector<CoordType> row_coords(
                static_cast<size_t>(x_size) * dimension);
            std::vector<CoordType> column_coords(
                static_cast<size_t>(y_size) * dimension);
            for (int64_t i = 0; i < x_size; ++i) {
                row_ids[static_cast<size_t>(i)] = x_indices[i] + 1;
                const CoordType* point = coordinate(x_indices[i]);
                std::copy_n(point, dimension,
                            row_coords.data() + i * dimension);
            }
            for (int64_t j = 0; j < y_size; ++j) {
                column_ids[static_cast<size_t>(j)] = y_indices[j] + 1;
                const CoordType* point = coordinate(y_indices[j]);
                std::copy_n(point, dimension,
                            column_coords.data() + j * dimension);
            }

            std::vector<DataType> packed;
            DataType* output = A;
            int64_t callback_lda = lda;
            if (lda != x_size) {
                packed.resize(static_cast<size_t>(x_size * y_size));
                output = packed.data();
                callback_lda = x_size;
            }
            block_kernel64(
                &x_size, &y_size, row_ids.data(), column_ids.data(),
                row_coords.data(), column_coords.data(), &dimension,
                reinterpret_cast<kerData*>(output), &callback_lda, quant);
            if (!packed.empty()) {
                for (int64_t j = 0; j < y_size; ++j) {
                    std::copy_n(packed.data() + j * x_size, x_size,
                                A + j * lda);
                }
            }
        } else if (block_kernel != nullptr) {
            if (x_size > std::numeric_limits<int>::max() ||
                y_size > std::numeric_limits<int>::max()) {
                throw std::overflow_error(
                    "H2Kernel::evaluate_block_by_index: callback block is too large");
            }

            std::vector<int> allrows(static_cast<size_t>(x_size));
            std::vector<int> allcols(static_cast<size_t>(y_size));
            for (int64_t i = 0; i < x_size; ++i) {
                allrows[static_cast<size_t>(i)] =
                    static_cast<int>(x_indices[i]) + 1;
            }
            for (int64_t j = 0; j < y_size; ++j) {
                allcols[static_cast<size_t>(j)] =
                    static_cast<int>(y_indices[j]) + 1;
            }

            int ninter = 1;
            int nallrows = static_cast<int>(x_size);
            int nallcols = static_cast<int>(y_size);
            int64_t nalldat_loc = x_size * y_size;
            int rowidx = nallrows;
            int colidx = nallcols;
            // The C block-callback interface uses zero-based process-group IDs.
            int pgidx = 0;
            int npmap = 1;
            int pmaps[3] = {1, 1, block_callback_pid};

            std::vector<DataType> packed;
            DataType* output = A;
            if (lda != x_size) {
                packed.resize(static_cast<size_t>(nalldat_loc));
                output = packed.data();
            }

            block_kernel(
                &ninter, &nallrows, &nallcols, &nalldat_loc,
                allrows.data(), allcols.data(),
                reinterpret_cast<kerData*>(output),
                &rowidx, &colidx, &pgidx, &npmap, pmaps, quant);

            if (!packed.empty()) {
                for (int64_t j = 0; j < y_size; ++j) {
                    std::copy_n(
                        packed.data() + j * x_size,
                        x_size,
                        A + j * lda);
                }
            }
        } else if (kernel64 != nullptr) {
            for (int64_t j = 0; j < y_size; ++j) {
                const int64_t column = y_indices[j] + 1;
                for (int64_t i = 0; i < x_size; ++i) {
                    const int64_t row = x_indices[i] + 1;
                    kernel64(
                        &row, &column, coordinate(x_indices[i]),
                        coordinate(y_indices[j]), &dimension,
                        reinterpret_cast<kerData*>(&A[i + j * lda]), quant);
                }
            }
        } else {
            if (kernel == nullptr) {
                throw std::runtime_error(
                    "H2Kernel::evaluate_block_by_index: callback is null");
            }
            for (int64_t j = 0; j < y_size; ++j) {
                int n = static_cast<int>(y_indices[j]) + 1;   // 1-based column
                for (int64_t i = 0; i < x_size; ++i) {
                    int m = static_cast<int>(x_indices[i]) + 1;   // 1-based row
                    kernel(&m, &n, reinterpret_cast<kerData*>(&A[i + j * lda]), quant);
                }
            }
        }

        double tf = MPI_Wtime() - t0;
        int tid = omp_get_thread_num();
        if (tid < static_cast<int>(entryeval_time_per_thread.size())) {
            entryeval_time_per_thread[tid] += tf;
        }
    }
};

// construct b_mat
template<typename CoordType, typename DataType>
struct H2 {
    //using CoordType = double;
    MPI_Comm comm;
    int64_t N;
    int dimension;
    //temporary comment
    //fmm::HierarchicalFactorization<CoordType, C_DT, KernelType> factorizer;
    
    H2Kernel<CoordType, DataType> kernel;
    std::unique_ptr<fmm::ParallelTree<CoordType, DataType>> tree;
    std::unique_ptr<DistributedLayout64> distributed_layout;
    ProgramOptions options;

    //temporary comment
    //RedistributionPlan redistribution;
    int64_t last_factor_rankmax = 0;
    size_t factorization_memory = 0;
    H2BuildState build_state = H2BuildState::UNBUILT;
    bool factorized = false;
};

// The sparse test vector x = sum_k weight[k] * e_{idx[k]}  (zero elsewhere).
template<typename DataType>
struct SparseTestVector {
    std::vector<int64_t>  idx;      // support: global column indices of the nonzeros
    std::vector<DataType> weight;   // value of x at each support index
};

// Wall time of the GPU warm-up of the current compression or factorization
// (its kernels before the first level of the process's first factorization,
// the application's evaluator before its first use), which their reported
// times leave out.
inline double& h2_warmup_seconds() {
    static double seconds = 0.0;
    return seconds;
}


// Wall time of the logdet and quick verification that end
// hierarchical_factorization_parallel (reported apart from the factorization).
inline double& h2_verification_seconds() {
    static double seconds = 0.0;
    return seconds;
}
} // namespace butterfly
