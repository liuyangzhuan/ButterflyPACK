#ifndef TREE_HPP
#define TREE_HPP

#include <vector>
#include <array>
#include <algorithm>
#include <cstdint>
#include <memory>
#include <functional>
#include <mutex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <mpi.h>
#include "morton.hpp"
#include "region_partition.hpp"
#include <unordered_map>
#include <unordered_set>
#include "omp_runtime.hpp"


namespace fmm {

enum class LazyFarFieldMode : int { OFF = 0, LAZY = 1 };

struct ColorFactorizationRuntimeOptions {
    bool streamed_sketch = false;
    LazyFarFieldMode lazy_far = LazyFarFieldMode::OFF;
    bool generator_near = false;
    int gemm_split = 16;
    bool use_gpu = false;  // run the supported Color phases on the GPU backend
};

struct CAFactorizationRuntimeOptions {
    int staged_halo = 0;
    int owner_component = 0;
    bool owner_serial = false;
    bool staged_prune = false;
};

inline CAFactorizationRuntimeOptions& ca_factorization_runtime_options() {
    static CAFactorizationRuntimeOptions options;
    return options;
}

inline void configure_ca_factorization_runtime(
    int staged_halo,
    int owner_component,
    bool owner_serial,
    bool staged_prune) {
    auto& options = ca_factorization_runtime_options();
    options.staged_halo = staged_halo;
    options.owner_component = owner_component;
    options.owner_serial = owner_serial;
    options.staged_prune = staged_prune;
}

inline int ca_staged_halo_mode() {
    return ca_factorization_runtime_options().staged_halo;
}

inline int ca_owner_component_mode() {
    return ca_factorization_runtime_options().owner_component;
}

inline bool ca_owner_serial_enabled() {
    return ca_factorization_runtime_options().owner_serial;
}

inline bool ca_staged_prune_enabled() {
    return ca_factorization_runtime_options().staged_prune;
}

inline ColorFactorizationRuntimeOptions& color_factorization_runtime_options() {
    static ColorFactorizationRuntimeOptions options;
    return options;
}

inline void configure_color_factorization_runtime(
    bool streamed_sketch,
    int lazy_schur,
    int gemm_split) {
    auto& options = color_factorization_runtime_options();
    options.streamed_sketch = streamed_sketch;
    options.lazy_far = lazy_schur > 0
        ? LazyFarFieldMode::LAZY
        : LazyFarFieldMode::OFF;
    options.generator_near = lazy_schur > 1;
    options.gemm_split = std::max(0, gemm_split);
}

inline bool stream_sketch_enabled() {
    return color_factorization_runtime_options().streamed_sketch;
}

inline LazyFarFieldMode lazy_far_field_mode() {
    return color_factorization_runtime_options().lazy_far;
}

inline bool generator_near_enabled() {
    return color_factorization_runtime_options().generator_near;
}

inline int color_gemm_split() {
    return color_factorization_runtime_options().gemm_split;
}

inline void configure_color_gpu(bool use_gpu) {
    color_factorization_runtime_options().use_gpu = use_gpu;
}

inline bool color_gpu_enabled() {
    return color_factorization_runtime_options().use_gpu;
}

// Forward declarations
template<typename CoordType, typename DataType> struct BoxData;
template<typename CoordType, typename DataType> struct SolveDataRequest;
template<typename CoordType, typename DataType> struct TreeLevel;
template<typename CoordType, typename DataType> struct ParallelTree;
template<typename DataType> struct PendingFactorUpdates;


enum class EdgeKind : uint8_t { Near, Far, Diag };

struct ReplaceKey {
    int64_t target_box;   // G (the box to be updated on its owner rank)
    int64_t neighbor_box; // B (the eliminated box whose skeleton interaction is stored)
    // the view of G it replaces: 0 its A_NS[B], 1 its A_SN[B] (a
    // nonsymmetric matrix; a symmetric one has A_NS only)
    uint8_t slot = 0;
    bool operator==(const ReplaceKey& o) const noexcept {
        return target_box == o.target_box && neighbor_box == o.neighbor_box && slot == o.slot;
    }
};

struct EdgeKey {
    int64_t lo;
    int64_t hi;
    EdgeKind kind;
    // the delta's orientation: 0 the block K(hi, lo) (n_hi x n_lo; a
    // symmetric matrix, and a diagonal one), 1 the block K(lo, hi) (a
    // nonsymmetric matrix holds both)
    uint8_t rows_lo = 0;
    bool operator==(const EdgeKey& o) const noexcept {
        return lo == o.lo && hi == o.hi && kind == o.kind && rows_lo == o.rows_lo;
    }
};

struct ReplaceKeyHash {
    size_t operator()(const ReplaceKey& k) const noexcept {
        // simple combine
        size_t h1 = std::hash<int64_t>{}(k.target_box);
        size_t h2 = std::hash<int64_t>{}(k.neighbor_box);
        return (h1 ^ (h2 + 0x9e3779b97f4a7c15ULL + (h1<<6) + (h1>>2))) + k.slot;
    }
};

struct EdgeKeyHash {
    size_t operator()(const EdgeKey& k) const noexcept {
        size_t h1 = std::hash<int64_t>{}(k.lo);
        size_t h2 = std::hash<int64_t>{}(k.hi);
        size_t h3 = std::hash<uint8_t>{}(static_cast<uint8_t>(k.kind));
        size_t h = h1 ^ (h2 + 0x9e3779b97f4a7c15ULL + (h1<<6) + (h1>>2));
        return (h ^ (h3 + 0x9e3779b97f4a7c15ULL + (h<<6) + (h>>2))) + k.rows_lo;
    }
};

template<typename DataType>
struct DenseBlock {
    int64_t rows = 0;
    int64_t cols = 0;
    std::vector<DataType> data; // column-major, size rows*cols
};

template<typename DataType>
struct GeneratorPayload {
    int32_t wave = 0;
    int64_t r = 0;
    int64_t total_rows = 0;
    std::vector<int64_t> one_hop;
    std::vector<int64_t> neighbor_point_counts;
    std::vector<DataType> temp2;
    std::vector<DataType> original_x_nr;
    std::vector<DataType> x_rr_full;
    int64_t k = 0;
    std::vector<int64_t> skeleton_indices;
    std::vector<DataType> x_rs;
    // a nonsymmetric matrix: temp4 = -X_RR^-1 X_RN (r x total_rows, the
    // column side of the source's fill), and for its near updates (lazy
    // Schur mode 2) the original X_RN and the solved X_SR (k x r)
    std::vector<DataType> temp4;
    std::vector<DataType> original_x_rn;
    std::vector<DataType> x_sr;
};


template<typename DataType>
struct PendingFactorUpdates {
    // Step 7: REPLACE blocks in near-field of target_box for neighbor_box
    std::unordered_map<ReplaceKey, DenseBlock<DataType>, ReplaceKeyHash> replace_blocks;

    // Step 9: ADD deltas for canonical edge (lo,hi). Stored as ΔM_{lo→hi} with dims (n_hi x n_lo)
    std::unordered_map<EdgeKey, DenseBlock<DataType>, EdgeKeyHash> accumulated_deltas;

    // Color lazy-Schur generators, shared while one source is routed to
    // several neighboring ranks.
    std::unordered_map<int64_t, std::shared_ptr<GeneratorPayload<DataType>>> generators;
};


/**
 * @brief Pending solve-phase updates destined for (possibly remote) neighbor boxes.
 *
 * We separate two cases to match your forward-elimination Step 3 semantics:
 *  - full_updates[morton]: add into neighbor.left_side[0..n-1]
 *  - skel_updates[morton]: add into neighbor.left_side at the neighbor's skeleton DOFs
 *                          in the neighbor's skeleton_indices order.
 *
 * NOTE: For skel_updates to be unambiguous, sender and receiver must agree on the
 * ordering of skeleton_indices for that box. (current code uses that ordering.)
 */
template <typename DataType>
struct PendingSolveUpdates {
    std::unordered_map<int64_t, std::vector<DataType>> full_updates;
    std::unordered_map<int64_t, std::vector<DataType>> skel_updates;
};

// What the adaptive ID training (H2_ID_proxy 2) did for one box: spatial
// nodes sampled, far rows evaluated (samples, then hold-out rows), rows
// added to the ID target, IDs of the target after the first, and IDs of
// residuals.
struct IDAdaptiveStats {
    int64_t frames = 0;
    int64_t sampled = 0;
    int64_t holdout = 0;
    int64_t appended = 0;
    int64_t recomputes = 0;
    int64_t extra_ids = 0;
    bool active = false;
};

template <typename CoordType, typename DataType>
struct FactorizationThreadScratch {
    std::vector<DataType> workspace;
    std::vector<DataType> x_nn_full;
    std::vector<DataType> sketch_storage;
    int64_t workspace_rows = 0;
    int64_t workspace_cols = 0;
    std::string id_trace;  // BPACK_TRACE=id: ID-target description of the current box
    IDAdaptiveStats id_adaptive;  // H2_ID_proxy 2: the adaptive rows of the current box

    std::vector<DataType> x_bb;
    std::vector<int64_t> neighbor_point_counts;
    std::vector<DataType> a_ns_all;
    std::vector<DataType> a_sn_all;

    std::vector<DataType> temp1;
    std::vector<DataType> temp2;
    std::vector<DataType> temp3;
    std::vector<DataType> temp4;
    std::vector<DataType> x_rs_original;
    std::vector<DataType> x_ns_update;
    std::vector<DataType> x_sn_update;
    std::vector<DataType> update_buffer;
    std::vector<DataType> eval_buffer;
    std::vector<CoordType> coord_buffer;
    std::vector<int64_t> index_buffer;

    int split_threads = 1;
    bool streamed_sketch_valid = false;
    int64_t streamed_sketch_rows = 0;
    std::vector<DataType> stream_block;
    std::vector<DataType> stream_sketch_acc;
    std::vector<DataType> stream_stored_tmp;
    std::vector<int64_t> stream_counts;
    std::vector<int64_t> stream_row_indices;
    std::vector<int64_t> stream_pair_source_mortons;
    std::vector<int64_t> stream_pair_source_offsets;
    std::vector<int64_t> stream_box_source_mortons;
    std::vector<BoxData<CoordType, DataType>*> stream_box_source_boxes;
    std::vector<int64_t> stream_box_source_r;
    std::vector<DataType> stream_P_all;
    std::vector<DataType> stream_Trow;
    std::vector<DataType> stream_TrowT;
    std::vector<DataType> stream_W;
    std::vector<int32_t> stream_row_idx;
    std::vector<int8_t> stream_row_sign;
    std::vector<int32_t> stream_blk_draw_idx;
    std::vector<int8_t> stream_blk_draw_sign;
    std::vector<int64_t> stream_blk_row_base;
    std::vector<int64_t> stream_blk_full_size;
    std::vector<const std::vector<int64_t>*> stream_blk_skeleton;
    std::vector<const std::vector<int64_t>*> stream_blk_wanted;
    std::vector<int64_t> stream_positions;
    // The fill pass over a box's sources in parallel (a small wave, with
    // split_threads > 1): each source's P_E, W_E, gather buffers and row
    // positions, one set a source, so phase 2 can fold them into the sketch
    // in source order.
    struct StreamFillSource {
        std::vector<DataType> P, W, Trow, TrowT;
        std::vector<int64_t> positions;
        bool any_rows = false;
    };
    std::vector<StreamFillSource> stream_fill_sources;
};


/**
 * @brief Cached phased pair schedule for process-neighbor communication at one level.
 *
 * Each phase is a deterministic matching on the spatial process-neighbor graph,
 * so a rank appears in at most one communicating pair per phase. This is used
 * to run robust pairwise MPI_Sendrecv-style exchanges without many-peer
 * progress assumptions.
 */
struct ProcessPairCommunicationSchedule {
    std::vector<std::vector<std::pair<int, int>>> phase_edges;
    std::vector<int> local_phase_peers;
    bool initialized;

    ProcessPairCommunicationSchedule() : initialized(false) {}

    void reset() {
        phase_edges.clear();
        local_phase_peers.clear();
        initialized = false;
    }
};

/**
 * @brief Matrix storage with format metadata (FMM3D.pdf Section 2.4)
 * 
 * Encapsulates matrix data with information about storage format.
 * Supports different matrix representations (full, Cholesky factored, etc.)
 * 
 * Memory Layout:
 * - Column-major (Fortran/BLAS style): A[i,j] = data[i + j*lda]
 * - lda = leading dimension (typically == rows, but can be larger for padding)
 */
template<typename DataType>
struct MatrixStorage {
    std::vector<DataType> data;   ///< Matrix data (column-major)
    int64_t rows;                 ///< Number of rows
    int64_t cols;                 ///< Number of columns
    int64_t lda;                  ///< Leading dimension (stride between columns)
    
    /**
     * @brief Matrix format enumeration
     * 
     * Tracks the current state/format of the matrix data:
     * - NONE: Not allocated
     * - FULL: General dense matrix (no special structure)
     * - CHOLESKY_L: Lower triangular Cholesky factor L (A = L*L^T or L*L^H)
     * - CHOLESKY_U: Upper triangular Cholesky factor U (A = U^T*U or U^H*U)
     * - LU_FACTORED: LU factorization with partial pivoting
     * - INVERSE: Matrix inverse (explicitly computed)
     */
    enum Format {
        NONE,                 ///< Not allocated
        FULL,                 ///< General dense matrix
        CHOLESKY_L,           ///< Lower triangular Cholesky factor
        CHOLESKY_U,           ///< Upper triangular Cholesky factor
        LU_FACTORED,          ///< LU factorization with pivoting
        BUNCH_KAUFMAN,        ///< Bunch-Kaufman symmetric factorization (A = P*L*D*L^T*P^T)
        INVERSE               ///< Explicit inverse
    };
    
    Format format;            ///< Current format of the matrix
    
    // Constructor
    MatrixStorage() : rows(0), cols(0), lda(0), format(NONE) {}
    
    // Destructor - no manual cleanup needed with vector
    ~MatrixStorage() = default;
    
    // Delete copy constructor and assignment
    MatrixStorage(const MatrixStorage&) = delete;
    MatrixStorage& operator=(const MatrixStorage&) = delete;

    // Add move constructor and move assignment
    MatrixStorage(MatrixStorage&&) = default;
    MatrixStorage& operator=(MatrixStorage&&) = default;
    
    /**
     * @brief Allocate matrix storage
     * @param nrows Number of rows
     * @param ncols Number of columns
     * @param fmt Initial format (default: FULL)
     * @param leading_dim Leading dimension (default: nrows)
     */
    void allocate(int64_t nrows, int64_t ncols, Format fmt = FULL, int64_t leading_dim = 0) {
        // rows = nrows;
        // cols = ncols;
        // lda = (leading_dim > 0) ? leading_dim : nrows;
        // format = fmt;
        
        // if (rows > 0 && cols > 0) {
        //     data.resize(lda * cols, DataType{});  // Zero-initialize
        //     data.shrink_to_fit();
        // } else {
        //     data.clear();
        // }
        rows = nrows;
        cols = ncols;
        lda = (leading_dim > 0) ? leading_dim : nrows;
        format = fmt;
        
        if (rows > 0 && cols > 0) {
            int64_t new_size = lda * cols;
            
            if (new_size < static_cast<int64_t>(data.size())) {
                // Shrinking: swap idiom guarantees memory is released
                std::vector<DataType>(new_size, DataType{}).swap(data);
            } else {
                // Growing or same size: resize is fine
                data.resize(new_size, DataType{});
            }
        } else {
            // Free everything
            std::vector<DataType>().swap(data);
        }
    }

    /**
     * @brief Take ownership of an already-built matrix buffer.
     * @param nrows Number of rows
     * @param ncols Number of columns
     * @param owned_data Matrix buffer to adopt
     * @param fmt Matrix format
     * @param leading_dim Leading dimension (default: nrows)
     */
    void set_owned(int64_t nrows,
                   int64_t ncols,
                   std::vector<DataType>&& owned_data,
                   Format fmt = FULL,
                   int64_t leading_dim = 0) {
        rows = nrows;
        cols = ncols;
        lda = (leading_dim > 0) ? leading_dim : nrows;
        format = fmt;

        const int64_t expected_size = lda * cols;
        if (static_cast<int64_t>(owned_data.size()) != expected_size) {
            throw std::runtime_error("MatrixStorage::set_owned size mismatch");
        }

        data = std::move(owned_data);
    }
    
    /**
     * @brief Check if matrix is allocated
     * @return true if data is allocated
     */
    bool is_allocated() const {
        return !data.empty() && rows > 0 && cols > 0;
    }
    
    /**
     * @brief Get matrix element (column-major indexing)
     * @param i Row index
     * @param j Column index
     * @return Reference to matrix element
     */
    DataType& operator()(int64_t i, int64_t j) {
        return data[i + j * lda];
    }
    
    const DataType& operator()(int64_t i, int64_t j) const {
        return data[i + j * lda];
    }
    
    /**
     * @brief Get total allocated memory size
     * @return Number of DataType elements allocated
     */
    int64_t size() const {
        return lda * cols;
    }
};
/**
 * @brief An allocator whose construct without arguments default-initializes:
 * a vector of scalars it allocates is not zero-filled by resize(n).
 */
template<typename T>
struct DefaultInitAllocator : std::allocator<T> {
    template<typename U>
    struct rebind { using other = DefaultInitAllocator<U>; };
    DefaultInitAllocator() noexcept = default;
    template<typename U>
    DefaultInitAllocator(const DefaultInitAllocator<U>&) noexcept {}
    template<typename U>
    void construct(U* p) noexcept(std::is_nothrow_default_constructible_v<U>) {
        ::new (static_cast<void*>(p)) U;
    }
    template<typename U, typename... Args>
    void construct(U* p, Args&&... args) {
        ::new (static_cast<void*>(p)) U(std::forward<Args>(args)...);
    }
};

/**
 * @brief A host buffer that resize(n) does not zero-fill, for values
 * written in full before they are read.
 */
template<typename T>
using HostBuffer = std::vector<T, DefaultInitAllocator<T>>;

/**
 * @brief A HostBuffer that a call site (Tag) keeps for the thread's later
 * calls (up to kKeep bytes), grown and never shrunk, so its pages stay mapped and
 * faulted in: the partial CB's results copied into a fresh buffer each call
 * ran at about half the speed of warm memory (Poisson 400^3, 64 ranks).
 * Its contents are not zeroed (as HostBuffer).  A nested use of the same
 * site on one thread, or a request above kKeep, gets a buffer of its own.
 */
template<typename T, typename Tag>
class KeptBuffer {
public:
    static constexpr size_t kKeep = size_t{1} << 30;  ///< bytes kept at most
    explicit KeptBuffer(size_t n) {
        Slot& s = slot();
        if (!s.busy && n * sizeof(T) <= kKeep) {
            s.busy = true;
            held_ = &s;
            s.buf.resize(n);
            data_ = s.buf.data();
        } else {
            own_.resize(n);
            data_ = own_.data();
        }
    }
    ~KeptBuffer() {
        if (held_ != nullptr) held_->busy = false;
    }
    KeptBuffer(const KeptBuffer&) = delete;
    KeptBuffer& operator=(const KeptBuffer&) = delete;
    T* data() const { return data_; }

private:
    struct Slot {
        HostBuffer<T> buf;
        bool busy = false;
    };
    static Slot& slot() {
        static thread_local Slot s;
        return s;
    }
    Slot* held_ = nullptr;
    HostBuffer<T> own_;
    T* data_ = nullptr;
};

/**
 * @brief Zero n values over the calling rank's threads (one thread when
 * called from a parallel region).  A large buffer is a fresh mapping whose
 * pages fault in as it is first written; one thread zeroed them at ~10 GB/s.
 */
template<typename T>
void parallel_zero(T* p, size_t n) {
    constexpr size_t kPiece = size_t{1} << 16;
    const int64_t pieces = static_cast<int64_t>((n + kPiece - 1) / kPiece);
#pragma omp parallel for schedule(static) if (pieces > 1 && !omp_in_parallel())
    for (int64_t i = 0; i < pieces; ++i) {
        const size_t a = static_cast<size_t>(i) * kPiece;
        std::fill(p + a, p + std::min(n, a + kPiece), T{});
    }
}

/**
 * @brief A dense column-major block of the partial factorization's F22
 * records (T22, X_RR, X_RS, X_SR, X_RN, X_NR; unstructured/partial.hpp).
 * Sizing it does not zero-fill it: the GPU path sizes a record and its
 * background copy writes it from many threads, the pages faulting in on
 * those threads (a zero-filled destination halved that copy, measured).
 */
template<typename DataType>
struct PartialRecord {
    std::vector<DataType, DefaultInitAllocator<DataType>> data;
    int64_t rows = 0;
    int64_t cols = 0;
    int64_t lda = 0;
    // H2_compress_factors: the entries as lossy Bitcomp chunks, data empty
    // (core/partial_record_codec.hpp): the chunks end to end, each padded to
    // its stride
    std::vector<char, DefaultInitAllocator<char>> packed;
    std::vector<uint32_t> strides;
    // kept on the device from the factorization (GPU_BACKEND/h2_gpu/
    // partial_device.hpp): the entries, or the chunks end to end; null: on
    // the host only.  With no host copy (device_only) the host paths fetch it
    // first (partial_records_to_host).
    const char* device = nullptr;
    bool compressed() const { return !strides.empty(); }
    bool device_only() const { return device != nullptr && data.empty() && packed.empty() && rows * cols > 0; }
    size_t bytes() const { return data.capacity() * sizeof(DataType) + packed.capacity(); }
    void allocate(int64_t nrows, int64_t ncols) {  // zero-filled
        rows = nrows;
        cols = ncols;
        lda = nrows;
        data.assign(static_cast<size_t>(std::max<int64_t>(nrows * ncols, 0)), DataType{});
        packed.clear();
        strides.clear();
    }
    void assign(int64_t nrows, int64_t ncols, const std::vector<DataType>& values) {
        rows = nrows;
        cols = ncols;
        lda = nrows;
        data.assign(values.begin(), values.end());
        packed.clear();
        strides.clear();
    }
};

/**
 * @brief One dense allocation shared by the two directed views of a symmetric edge.
 *
 * The physical orientation may follow either endpoint.  Replacing a block through
 * one view can therefore move the caller's contiguous buffer directly into this
 * object; the reciprocal view observes the transpose through its orientation bit.
 */
template<typename DataType>
struct SymmetricEdgeMatrixStorage {
    MatrixStorage<DataType> matrix;
    bool physical_orientation;

    SymmetricEdgeMatrixStorage() : physical_orientation(false) {}
};


/**
 * @brief Helper struct for MPI point data exchange
 */
template<typename CoordType>
struct PointDataRequest {
    int64_t morton_index;     ///< Box Morton index
    int source_rank;          ///< MPI rank to request from
    std::vector<CoordType> coords;  ///< Point coordinates (dim × num_points, column-major)
    std::vector<int64_t> indices; ///< Global point indices
    std::vector<int64_t> skel_indices; ///< Skeleton indices
    std::vector<int64_t> skel_before;  ///< H2_partial: the skeleton before the F22 phase (set by its owner's publish, not serialized)
    bool on_boundary; ///< if this box is on the boundary
    
    PointDataRequest() : morton_index(-1), source_rank(-1) {}
};

/**
 * @brief MPI solve data exchange for assisting boxes
 * 
 * Stores both vector data (right_side, left_side) and factorization matrices
 * for boxes on other processes needed during the solve phase.
 * 
 * For ghost boxes: All fields populated during factorization phase
 * For assisting boxes: Only needed fields populated on-demand during solve
 * 
 * This enables distributed solve where:
 * - V^{-1} sweep: Apply L^{-1}, U_T^{-1} using T, X_SR, X_NR, X_RR
 * - W^{-1} sweep: Apply U^{-1}, L_T^{-1} using T, X_RS, X_RN, X_RR
 * - Diagonal solve: Use schur_complement at coarsest level
 */
template<typename CoordType, typename DataType>
struct SolveDataRequest {
    // ===== Identification =====
    int64_t morton_index;              ///< Box Morton index
    int source_rank;                   ///< MPI rank to request from
    int64_t num_points;                ///< Leading dimension of each RHS column
    int64_t nrhs;                      ///< Number of column-major RHS vectors
    
    // ===== Vector Data (always needed for solve) =====
    std::vector<DataType> right_side;  ///< RHS vector (modified during V^{-1})
    std::vector<DataType> left_side;   ///< Solution vector (modified during W^{-1})

    std::vector<int64_t> redundant_indices;  ///< Redundant DOF indices R (local to box)
    std::vector<int64_t> skeleton_indices;   ///< Skeleton DOF indices S (local to box)
    std::vector<int64_t> one_hop; ///< One-hop neighbors
    std::vector<int64_t> use_full_set; ///< whether to use full set or skeleton
    
    // ===== Factorization Matrices (populated on-demand) =====
    
    MatrixStorage<DataType> interpolation_matrix;
    

    MatrixStorage<DataType> X_RR;
    std::vector<int> X_RR_pivots;
    
 
    MatrixStorage<DataType> X_RS;
    

    MatrixStorage<DataType> X_SR;
    

    MatrixStorage<DataType> schur_complement;
    

    MatrixStorage<DataType> X_RN;
    

    MatrixStorage<DataType> X_NR;
    
    // ===== Constructors =====
    SolveDataRequest()
        : morton_index(-1), source_rank(-1), num_points(0), nrhs(0) {}
    
    /**
     * @brief Initialize with vector data only (minimal mode)
     * @param box_morton Box Morton index
     * @param rank Source MPI rank
     * @param num_points Number of DOFs
     */
    void initialize(
        int64_t box_morton,
        int rank,
        int64_t point_count,
        int64_t num_rhs = 1) {
        if (point_count < 0 || num_rhs <= 0) {
            throw std::invalid_argument(
                "SolveDataRequest::initialize: invalid point or RHS count");
        }
        morton_index = box_morton;
        source_rank = rank;
        num_points = point_count;
        nrhs = num_rhs;
        const size_t value_count =
            static_cast<size_t>(num_points) * static_cast<size_t>(nrhs);
        right_side.assign(value_count, DataType{0.0});
        left_side.assign(value_count, DataType{0.0});
    }

    /**
    * @brief Used by assisting boxes, copy only the necessary info from BoxData
    * @param box Source box with factorization data
    * 
    * Used during solve phase as an assisting box when only partial data is needed.
    */
    void copy_minimal_from_box(const BoxData<CoordType, DataType>& box, const SolveDataRequest<CoordType, DataType>& rhs_info) {
        // Copy index vectors
        num_points = rhs_info.num_points;
        nrhs = rhs_info.nrhs;
        redundant_indices = box.redundant_indices;
        // the F11 factors' skeleton (H2_partial: before the F22 phase)
        skeleton_indices = box.skeleton_before_f22.empty() ? box.skeleton_indices : box.skeleton_before_f22;
        right_side = rhs_info.right_side;
        left_side = rhs_info.left_side;
        
        // No matrix data copied in minimal mode
    }
    
    /**
    * @brief Copy factorization matrices and index data from BoxData
    * @param box Source box with factorization data
    * 
    * Used when we need full factorization data for a remote box.
    * Typically called for ghost boxes or critical assisting boxes.
    */
    void copy_factorization_from_box(const BoxData<CoordType, DataType>& box, const SolveDataRequest<CoordType, DataType>& rhs_info) {
        // Copy index vectors
        num_points = rhs_info.num_points;
        nrhs = rhs_info.nrhs;
        redundant_indices = box.redundant_indices;
        // the F11 factors' skeleton (H2_partial: before the F22 phase)
        skeleton_indices = box.skeleton_before_f22.empty() ? box.skeleton_indices : box.skeleton_before_f22;
        one_hop = box.one_hop;
        use_full_set = box.use_full_set;
        right_side = rhs_info.right_side;
        left_side = rhs_info.left_side;
        
        // Copy all factorization matrices
        if (box.interpolation_matrix.is_allocated()) {
            interpolation_matrix.allocate(
                box.interpolation_matrix.rows,
                box.interpolation_matrix.cols,
                box.interpolation_matrix.format);
            interpolation_matrix.data = box.interpolation_matrix.data;
        }
        
        if (box.X_RR.is_allocated()) {
            X_RR.allocate(box.X_RR.rows, box.X_RR.cols, box.X_RR.format);
            X_RR.data = box.X_RR.data;
        }
        X_RR_pivots = box.X_RR_pivots;
        
        if (box.X_RS.is_allocated()) {
            X_RS.allocate(box.X_RS.rows, box.X_RS.cols, box.X_RS.format);
            X_RS.data = box.X_RS.data;
        }
        
        if (box.X_SR.is_allocated()) {
            X_SR.allocate(box.X_SR.rows, box.X_SR.cols, box.X_SR.format);
            X_SR.data = box.X_SR.data;
        }
        
        if (box.schur_complement.is_allocated()) {
            schur_complement.allocate(
                box.schur_complement.rows,
                box.schur_complement.cols,
                box.schur_complement.format);
            schur_complement.data = box.schur_complement.data;
        }
        
        if (box.X_RN.is_allocated()) {
            X_RN.allocate(box.X_RN.rows, box.X_RN.cols, box.X_RN.format);
            X_RN.data = box.X_RN.data;
        }
        
        if (box.X_NR.is_allocated()) {
            X_NR.allocate(box.X_NR.rows, box.X_NR.cols, box.X_NR.format);
            X_NR.data = box.X_NR.data;
        }
    }
    
    /**
     * @brief Get number of DOFs
     */
    int64_t size() const {
        return num_points;
    }
    
    /**
     * @brief Check if initialized (vector data allocated)
     */
    bool is_initialized() const {
        const size_t expected =
            static_cast<size_t>(num_points) * static_cast<size_t>(nrhs);
        return nrhs > 0 && right_side.size() == expected &&
            left_side.size() == expected;
    }
    
    /**
     * @brief Check if full factorization data is available
     */
    bool has_factorization_data() const {
        return X_RR.is_allocated();  // X_RR is required for all boxes
    }
};



/**
 * @brief Modified interaction block (FMM3D.pdf Section 2.4.4)
 * 
 * Stores the updated near-field interaction matrices after redundant DOF elimination.
 * These are the "tilda" matrices from equations (7), (8):
 * 
 *   tilda A_SN = A_SN - X_SR * X_RR^{-1} * X_RN     (if stored)
 *   tilda A_NS = A_NS - X_NR * X_RR^{-1} * X_RS     (default for symmetric)
 * 
 * Storage Convention (as per user specification):
 * - For symmetric matrices: Store A_NS only (A_SN = nullptr, use A_NS^T)
 * - For nonsymmetric matrices: Store both A_NS and A_SN
 * 
 * These modified blocks accumulate during the upward pass and are used
 * in the solve phase to compute interactions with reduced DOFs.
 */
template<typename DataType>
struct ModifiedBlock {
    int64_t neighbor_morton;           ///< Morton index of neighbor box
    bool reconstruct_A_NS_from_symmetric_pair;  ///< Halo-only transpose reconstruction flag
    MatrixStorage<DataType> A_SN;      ///< Skeleton-to-neighbor (k × n_neighbor), null if symmetric
    MatrixStorage<DataType> A_NS;      ///< Directed neighbor-to-skeleton storage (nonsymmetric path)
    std::shared_ptr<SymmetricEdgeMatrixStorage<DataType>> symmetric_A_NS;
    bool symmetric_A_NS_orientation;
    
    ModifiedBlock()
        : neighbor_morton(-1),
          reconstruct_A_NS_from_symmetric_pair(false),
          symmetric_A_NS_orientation(false) {}
    ~ModifiedBlock() = default;
    
    // Delete copy constructor and assignment
    ModifiedBlock(const ModifiedBlock&) = delete;
    ModifiedBlock& operator=(const ModifiedBlock&) = delete;

    // Add move constructor and move assignment
    ModifiedBlock(ModifiedBlock&&) = default;
    ModifiedBlock& operator=(ModifiedBlock&&) = default;

    bool a_ns_uses_symmetric_storage() const {
        return static_cast<bool>(symmetric_A_NS);
    }

    bool a_ns_view_is_transposed() const {
        return symmetric_A_NS &&
               symmetric_A_NS_orientation !=
                   symmetric_A_NS->physical_orientation;
    }

    const MatrixStorage<DataType>& a_ns_physical_storage() const {
        return symmetric_A_NS ? symmetric_A_NS->matrix : A_NS;
    }

    MatrixStorage<DataType>& a_ns_physical_storage() {
        return symmetric_A_NS ? symmetric_A_NS->matrix : A_NS;
    }

    bool a_ns_is_allocated() const {
        return a_ns_physical_storage().is_allocated();
    }

    bool a_ns_data_empty() const {
        return a_ns_physical_storage().data.empty();
    }

    int64_t a_ns_rows() const {
        const auto& storage = a_ns_physical_storage();
        return a_ns_view_is_transposed() ? storage.cols : storage.rows;
    }

    int64_t a_ns_cols() const {
        const auto& storage = a_ns_physical_storage();
        return a_ns_view_is_transposed() ? storage.rows : storage.cols;
    }

    typename MatrixStorage<DataType>::Format a_ns_format() const {
        return a_ns_physical_storage().format;
    }

    size_t a_ns_data_size() const {
        return a_ns_physical_storage().data.size();
    }

    size_t a_ns_heap_bytes() const {
        const size_t bytes =
            a_ns_physical_storage().data.capacity() * sizeof(DataType);
        if (!symmetric_A_NS) return bytes;

        const size_t references = symmetric_A_NS.use_count();
        return references > 0 ? bytes / references : bytes;
    }

    DataType& a_ns(int64_t row, int64_t col) {
        auto& storage = a_ns_physical_storage();
        return a_ns_view_is_transposed()
            ? storage(col, row)
            : storage(row, col);
    }

    const DataType& a_ns(int64_t row, int64_t col) const {
        const auto& storage = a_ns_physical_storage();
        return a_ns_view_is_transposed()
            ? storage(col, row)
            : storage(row, col);
    }

    std::vector<DataType> copy_a_ns_data() const {
        const int64_t rows = a_ns_rows();
        const int64_t cols = a_ns_cols();
        std::vector<DataType> result(static_cast<size_t>(rows * cols));
        for (int64_t col = 0; col < cols; ++col) {
            for (int64_t row = 0; row < rows; ++row) {
                result[static_cast<size_t>(row + col * rows)] =
                    a_ns(row, col);
            }
        }
        return result;
    }

    std::vector<DataType> copy_a_sn_data() const {
        std::vector<DataType> result(static_cast<size_t>(A_SN.rows * A_SN.cols));
        for (int64_t col = 0; col < A_SN.cols; ++col) {
            for (int64_t row = 0; row < A_SN.rows; ++row) {
                result[static_cast<size_t>(row + col * A_SN.rows)] = A_SN(row, col);
            }
        }
        return result;
    }

    void set_a_ns_owned(
        int64_t rows,
        int64_t cols,
        std::vector<DataType>&& data,
        typename MatrixStorage<DataType>::Format format =
            MatrixStorage<DataType>::FULL) {
        if (!symmetric_A_NS) {
            A_NS.set_owned(rows, cols, std::move(data), format);
            return;
        }

        symmetric_A_NS->matrix.set_owned(
            rows, cols, std::move(data), format);
        symmetric_A_NS->physical_orientation = symmetric_A_NS_orientation;
    }

    void allocate_a_ns(
        int64_t rows,
        int64_t cols,
        typename MatrixStorage<DataType>::Format format =
            MatrixStorage<DataType>::FULL) {
        if (!symmetric_A_NS) {
            A_NS.allocate(rows, cols, format);
            return;
        }

        symmetric_A_NS->matrix.allocate(rows, cols, format);
        symmetric_A_NS->physical_orientation = symmetric_A_NS_orientation;
    }

    void promote_a_ns_to_symmetric_storage() {
        if (symmetric_A_NS) return;

        symmetric_A_NS =
            std::make_shared<SymmetricEdgeMatrixStorage<DataType>>();
        symmetric_A_NS->matrix = std::move(A_NS);
        symmetric_A_NS->physical_orientation = false;
        symmetric_A_NS_orientation = false;
        A_NS = MatrixStorage<DataType>();
    }

    void share_transposed_a_ns_from(ModifiedBlock<DataType>& source) {
        if (&source == this) {
            throw std::runtime_error(
                "ModifiedBlock cannot share symmetric A_NS with itself");
        }

        const int64_t current_rows = a_ns_rows();
        const int64_t current_cols = a_ns_cols();
        source.promote_a_ns_to_symmetric_storage();
        if (symmetric_A_NS && symmetric_A_NS != source.symmetric_A_NS) {
            if (a_ns_is_allocated()) {
                throw std::runtime_error(
                    "ModifiedBlock symmetric A_NS already belongs to another edge");
            }
            symmetric_A_NS.reset();
            symmetric_A_NS_orientation = false;
        }

        const int64_t expected_rows = source.a_ns_cols();
        const int64_t expected_cols = source.a_ns_rows();
        if ((current_rows != 0 || current_cols != 0) &&
            (current_rows != expected_rows || current_cols != expected_cols)) {
            std::ostringstream oss;
            oss << "ModifiedBlock symmetric A_NS dimension mismatch"
                << " target_neighbor=" << neighbor_morton
                << " source_neighbor=" << source.neighbor_morton
                << " target=" << current_rows << "x" << current_cols
                << " source=" << source.a_ns_rows() << "x"
                << source.a_ns_cols()
                << " expected=" << expected_rows << "x" << expected_cols
                << " target_shared=" << static_cast<bool>(symmetric_A_NS)
                << " source_shared="
                << static_cast<bool>(source.symmetric_A_NS)
                << " target_transposed=" << a_ns_view_is_transposed()
                << " source_transposed=" << source.a_ns_view_is_transposed();
            throw std::runtime_error(oss.str());
        }

        symmetric_A_NS = source.symmetric_A_NS;
        symmetric_A_NS_orientation = !source.symmetric_A_NS_orientation;
        A_NS = MatrixStorage<DataType>();
    }
};

template<typename DataType>
bool share_symmetric_a_ns_pair(
    ModifiedBlock<DataType>& first,
    ModifiedBlock<DataType>& second) {
    if (first.A_SN.is_allocated() || second.A_SN.is_allocated()) {
        return false;
    }

    if (first.symmetric_A_NS && second.symmetric_A_NS) {
        if (first.symmetric_A_NS == second.symmetric_A_NS) {
            if (first.symmetric_A_NS_orientation ==
                second.symmetric_A_NS_orientation) {
                throw std::runtime_error(
                    "Reciprocal symmetric blocks have the same orientation");
            }
            return true;
        }

        const bool first_allocated = first.a_ns_is_allocated();
        const bool second_allocated = second.a_ns_is_allocated();
        if (first_allocated && second_allocated) {
            throw std::runtime_error(
                "Reciprocal symmetric blocks use different edge allocations");
        }
        if (first_allocated) {
            second.share_transposed_a_ns_from(first);
            return true;
        }
        if (second_allocated) {
            first.share_transposed_a_ns_from(second);
            return true;
        }
    }

    if (first.a_ns_is_allocated()) {
        second.share_transposed_a_ns_from(first);
        return true;
    }
    if (second.a_ns_is_allocated()) {
        first.share_transposed_a_ns_from(second);
        return true;
    }
    return false;
}

/**
 * @brief Target-owned block used by the compression-only H2 representation.
 *
 * The matrix has target-box rows and source-box columns. Coupling blocks use
 * skeleton coordinates on both sides; leaf near-field blocks use all leaf
 * points. Keeping these blocks separate from ModifiedBlock prevents the H2
 * matvec representation from being confused with Schur-updated RS-S blocks.
 */
template<typename DataType>
struct H2Block {
    int64_t source_morton;
    MatrixStorage<DataType> matrix;
    // H2_compress_factors (GPU compression, core/h2_block_codec.hpp): the
    // entries as lossy Bitcomp chunks end to end, each padded to its stride,
    // with matrix.data empty (its rows and cols kept); or, with a GPU entry
    // evaluator, not stored at all (the device matvec evaluates the block,
    // ParallelTree::h2_blocks_evaluated)
    std::vector<char> packed;
    std::vector<uint32_t> strides;
    bool compressed() const { return !strides.empty(); }

    H2Block() : source_morton(-1) {}
    ~H2Block() = default;

    H2Block(const H2Block&) = delete;
    H2Block& operator=(const H2Block&) = delete;
    H2Block(H2Block&&) = default;
    H2Block& operator=(H2Block&&) = default;
};

/**
 * @brief Box data structure (FMM3D.pdf Section 4.1)
 * 
 * Contains all geometric, hierarchical, and matrix data for a single box.
 * Supports both local boxes (owned by process) and ghost boxes (neighbors from other processes).
 * 
 * Data Organization (per FMM3D.pdf):
 * - Section 4.1: Basic box geometry and hierarchy
 * - Section 2.3: First-level elimination data (X blocks)
 * - Section 2.4: Second-level elimination data (Schur complement, modified blocks)
 * - Section 4.2: Ghost box data structure
 * 
 * @tparam CoordType Floating-point type for geometric data
 * @tparam DataType Type for matrix data (can be complex)
 */
template<typename CoordType, typename DataType = CoordType>
struct BoxData {
    // ===== Box Identification (Section 4.1) =====
    int64_t morton_index;        ///< Morton index (64-bit global identifier)
    int32_t level;               ///< Tree level (0 = root, L = leaf)
    int32_t grid_coords[3];      ///< Grid coordinates [x, y, z]
    
    // ===== Box Geometry =====
    CoordType bounds[6];         ///< Bounds [xmin, xmax, ymin, ymax, zmin, zmax]
    CoordType center[3];         ///< Box center coordinates
    CoordType size;              ///< Box size (same in all dimensions for cubic boxes)
    
    // ===== Hierarchical Information =====
    int64_t parent_morton;       ///< Parent box Morton index (-1 if root)
    int64_t children_morton[8];  ///< Children Morton indices (-1 if not present)
    int32_t num_children;        ///< Number of children (0 for leaf boxes)
    
    // ===== Point Information =====
    std::vector<int64_t> point_indices;  ///< Global indices of points (int64_t per Section 3.4.1)
    int64_t num_points;                  ///< Number of points in this box
    std::vector<CoordType> point_coords; ///< Point coordinates (column-major: dim × num_points)
    
    // ===== DOF Information (populated during compression) =====
    std::vector<int64_t> redundant_indices;  ///< Redundant DOF indices R (local to box)
    std::vector<int64_t> skeleton_indices;   ///< Skeleton DOF indices S (local to box)

    
    // ===== Neighbor Information =====
    std::vector<int64_t> one_hop; ///< Morton indices of 1-hop neighbors
    std::vector<int64_t> use_full_set; ///< whether to use full set or skeleton for each neighbor

    // ===== H2_partial: the F22 part (unstructured/partial.hpp) =====
    /// The live set the F11 factors (T, X_SR, X_RS, schur at elimination
    /// time) index: the skeleton before the level's F22 phase sparsified the
    /// box; empty when the box has no F22 part (then skeleton_indices).
    std::vector<int64_t> skeleton_before_f22;
    struct F22Part {
        bool sparsified = false;
        std::vector<int64_t> skeleton;     ///< S22 (box slots)
        std::vector<int64_t> redundant;    ///< R22 (box slots)
        PartialRecord<DataType> T;         ///< k' x r22 over skeleton_indices (S' = S11, S22), zero rows on S11
        PartialRecord<DataType> X_RR;      ///< r22 x r22 (the transformed R22 block)
        PartialRecord<DataType> X_RS;      ///< r22 x k'
        PartialRecord<DataType> X_SR;      ///< k' x r22
        PartialRecord<DataType> X_RN;      ///< r22 x (the neighbours' raw F22 points)
        /// per one_hop slot: (that neighbour's raw F22 points that stay live) x r22
        /// (the CB product and entries read it a neighbour at a time)
        std::vector<PartialRecord<DataType>> X_NR;
        std::vector<int64_t> neighbor_f22_counts;             ///< per one_hop slot: X_RN's columns
        std::vector<std::vector<int64_t>> neighbor_f22_slots; ///< per one_hop slot: those points as the neighbour's box slots
        /// per one_hop slot: X_NR's rows, the neighbour's raw F22 points it does
        /// not sparsify at this level (its R22 rows are not kept: those
        /// couplings are its X_RN's), and those points as its box slots
        std::vector<int64_t> neighbor_nr_counts;
        std::vector<std::vector<int64_t>> neighbor_nr_slots;
        bool released = false;
    } f22;
    std::vector<int64_t> two_hop; ///< Morton indices of 2-hop neighbors
    bool on_boundary; ///< if this box is on the boundary
    
    // ===== Matrix Data (Section 2.3-2.4) =====
    
    /**
     * Interpolation matrix T (Section 2.2):
     * Maps redundant DOFs to skeleton DOFs via proxy points
     * Size: k × |R|
     * Format: FULL (never factored)
     */
    MatrixStorage<DataType> interpolation_matrix;
    
    /**
     * X_RR block (Section 2.3.1):
     * Self-interaction of redundant DOFs
     * Size: |R| × |R|
     * Format: Initially FULL, then CHOLESKY_L after factorization
     * Usage: Solve X_RR^{-1} * b using the chosen factorization
     */
    MatrixStorage<DataType> X_RR;
    std::vector<int> X_RR_pivots;   ///< LAPACK pivots for LU or Bunch-Kaufman X_RR
    
    /**
     * X_RS block (Section 2.3.3):
     * Redundant-to-skeleton interaction
     * Size: |R| × k
     * Format: FULL
     * Note: nullptr if matrix is symmetric (use X_SR^T instead)
     */
    MatrixStorage<DataType> X_RS;
    
    /**
     * X_SR block (Section 2.3.3):
     * Skeleton-to-redundant interaction
     * Size: k × |R|
     * Format: FULL
     */
    MatrixStorage<DataType> X_SR;
    
    /**
     * Schur complement S (Equation 6):
     * S = A_SS - X_SR * X_RR^{-1} * X_RS
     * Size: k × k
     * Format: Initially FULL, then CHOLESKY_L at higher levels
     */
    MatrixStorage<DataType> schur_complement;
    
    /**
     * X_RN blocks (Section 2.3.3):
     * Redundant-to-neighbor interactions for each near neighbor
     * Array of size num_near_neighbors
     * Each block: |R| × |N_i| where |N_i| is neighbor's skeleton size
     * Format: FULL
     * Note: nullptr entries if symmetric (use X_NR^T instead)
     */
    MatrixStorage<DataType> X_RN;
    
    /**
     * X_NR blocks (Section 2.3.3):
     * Neighbor-to-redundant interactions for each near neighbor
     * Array of size num_near_neighbors
     * Each block: |N_i| × |R|
     * Format: FULL
     */
    MatrixStorage<DataType> X_NR;
    MatrixStorage<DataType> X_RR_full;
    MatrixStorage<DataType> X_RS_entry;
    std::vector<int64_t> deferred_xnn_neighbor_point_counts;
    std::vector<DataType> deferred_xnn_temp2;
    // (a nonsymmetric matrix: temp4 = -X_RR^-1 X_RN, held as temp2 is until
    // the source is finalized, when it replaces X_RN)
    std::vector<DataType> deferred_xnn_temp4;
    // Remote lazy generators keep the source-time one-hop coupling so mode 2
    // can reproduce eager near updates without reconstructing it through X_RR.
    std::vector<DataType> lazy_original_x_nr;
    std::vector<DataType> lazy_original_x_rn;  // (nonsymmetric)

    
    // ===== Near-Field and Far-Field Interactions =====
    
    // ===== Interaction Index Maps (for fast lookup) =====
    std::unordered_map<int64_t, int64_t> near_field_interaction_map;  ///< neighbor_morton → index in near_field_modified_interactions
    std::unordered_map<int64_t, int64_t> far_field_interaction_map;   ///< neighbor_morton → index in far_field_modified_interactions
    std::unordered_map<int64_t, int64_t> near_field_interaction_map_nonsymmetry; 
    std::unordered_map<int64_t, int64_t> far_field_interaction_map_nonsymmetry;   

    /**
     * Near-field blocks (Section 2.4.3):
     * Stores kernel evaluations with 1-hop neighbors
     * Initially contains unmodified A matrices, will be updated to Ã during elimination
     */
    std::vector<ModifiedBlock<DataType>> near_field_modified_interactions;
    int64_t num_near_field_interactions;  // Typically == num_near_neighbors
    
    /**
     * Far-field blocks (for proxy-based compression):
     * Stores kernel evaluations with 2-hop neighbors (used for ID computation)
     * Will be compressed via interpolative decomposition
     */
    std::vector<ModifiedBlock<DataType>> far_field_modified_interactions;
    int64_t num_far_field_interactions;

    // ===== Compression-only H2 representation =====
    // Directed, target-owned K(S_target, S_source) blocks for this level's
    // first-admissible interaction list.
    std::vector<H2Block<DataType>> h2_interaction_blocks;

    // Directed exact K(B_target, B_source) blocks. Populated only at leaves
    // for self and one-hop neighbors.
    std::vector<H2Block<DataType>> h2_near_blocks;
    
    // ===== Constructors and Destructor =====
    
    BoxData();
    ~BoxData() = default;  // Vector handles cleanup automatically
    
    // Delete copy constructor and assignment
    BoxData(const BoxData&) = delete;
    BoxData& operator=(const BoxData&) = delete;

    // Add move constructor and move assignment
    BoxData(BoxData&&) = default;
    BoxData& operator=(BoxData&&) = default;
};

/**
 * @brief Tree level data structure (FMM3D.pdf Section 4.4.1)
 * 
 * Each level contains local and ghost boxes, Morton range, and active processes.
 * 
 * @tparam CoordType Floating-point type for geometric data
 * @tparam DataType Type for matrix data
 */
template<typename CoordType, typename DataType = CoordType>
struct TreeLevel {
    int64_t partial_count = 0;  ///< H2_partial (ParallelTree::partial_count), set by the factorization
    int32_t level;                   ///< Level number (0 = root)
    int64_t num_boxes_global;        ///< Total number of boxes at this level (global)
    int64_t num_boxes_local;         ///< Number of boxes owned by this process
    int dimension;                   ///< Dimension of problem

    // ========== Ordering ==========
    std::vector<int64_t> blue;
    std::vector<int64_t> orange;
    std::vector<int64_t> purple;
    std::vector<int64_t> green;
    
    
    
    // ========== Box Storage (Section 4.4.1) ==========
    std::vector<int64_t> ghost_id;
    std::vector<int64_t> interior_id;
    std::vector<int64_t> boundary_id;

    std::unordered_map<int64_t, int64_t> assisting_box_points_for_kernel_evaluation;
    std::unordered_map<int64_t, int64_t> ghost_id_to_index;
    
    std::vector<BoxData<CoordType, DataType>> local_boxes;  ///< Local boxes (contiguous array)
    std::vector<std::vector<int64_t>> solve_neighbor_size; ///< solve neighbor size
    std::vector<BoxData<CoordType, DataType>> ghost_boxes;  ///< Ghost boxes (1-hop neighbors)
    std::vector<PointDataRequest<CoordType>> assisting_boxes;
    // The plan of the level's assisting gather: per peer (a rank of the
    // tree's communicator) the assisting boxes sent to it and received from
    // it, kept so that after the elimination only the skeletons move
    // (refresh_CA_assisting_skeletons).
    struct CAPeerPlan {
        bool valid = false;
        std::vector<int> peers;
        std::vector<std::vector<int64_t>> to_peer, from_peer;
    };
    CAPeerPlan assisting_plan;
    // A CA level with uniform regions: what each region around this one
    // needs from it at the level-entry halo gather (its ghosts and its
    // assisting boxes among this rank's boxes, sorted; halo_geometry.hpp),
    // computed with the tree (compute_assisting_boxes) so the gather only
    // serializes.  Regions that need nothing are left out.
    struct CAHaloSend {
        uint32_t region = 0;
        std::vector<int64_t> ghosts, assisting;
    };
    std::vector<CAHaloSend> ca_halo_sends;
    bool ca_halo_sends_valid = false;
    // A component-owner CA level factored on the device with its factors at
    // their home ranks (h2_gpu/ca_owner.hpp): the solves and multiplies run
    // it as a Color level (no replicated ghosts).
    bool ca_home_factors = false;
    std::unordered_map<int64_t, int32_t> ca_home_order;  ///< its local boxes' elimination sequence numbers

    // for shared memory sync
    std::unordered_map<int64_t, omp_lock_t*> box_locks;

    std::unordered_set<int64_t> eliminated_boxes;

    // Component-owner predicates are valid only while that level's owner
    // schedule is alive. They preserve canonical elimination visibility and
    // pair ownership while independently owned components make progress.
    const std::function<bool(int64_t)>* sketch_eliminated_filter = nullptr;
    const std::function<bool(int64_t)>* pair_interest_filter = nullptr;

    struct StagedPendingDelta {
        int64_t target_morton;
        int64_t neighbor_morton;
        bool is_schur;
        int64_t rows;
        int64_t cols;
        std::vector<DataType> delta;
    };

    struct StagedOverlapPending {
        std::mutex mutex;
        std::vector<StagedPendingDelta> deltas;
        std::set<std::pair<int64_t, int64_t>> mirrors;
    };

    bool staged_overlap_on = false;
    std::unique_ptr<StagedOverlapPending> staged_pending;
    std::unordered_map<int64_t, int> staged_stage_map;
    std::unordered_set<int64_t> staged_unarrived;

    std::unordered_map<int64_t, int32_t> elimination_wave;
    std::vector<BoxData<CoordType, DataType>> generator_boxes;
    std::unordered_map<int64_t, int64_t> generator_id_to_index;
    // Unstructured Color ranks that requested each remote box as assisting
    // state. These ranks can also need its lazy generator while assembling
    // the next level, even when they own none of its direct endpoints.
    std::unordered_map<int64_t, std::unordered_set<int>>
        lazy_generator_requesters;
    // The ranks that requested each local box as assisting state in this
    // level's assisting exchanges: an early generator exchange pushes them its
    // skeleton once it is eliminated (post_early_generators, serialization.hpp).
    std::unordered_map<int64_t, std::vector<int>> assisting_requesters;

    BoxData<CoordType, DataType>* find_generator_box(int64_t morton) {
        auto it = generator_id_to_index.find(morton);
        return it == generator_id_to_index.end()
            ? nullptr
            : &generator_boxes[static_cast<size_t>(it->second)];
    }

    /**
     * @brief Map from Morton index to assisting_boxes_for_solve index
     * 
     * Used to quickly find assisting box data during solve.
     * Similar to assisting_box_points_for_kernel_evaluation but for solve vectors.
     */
    std::unordered_map<int64_t, int64_t> ghost_and_assisting_box_points_for_solve_map;
     /**
     * @brief Assisting boxes for solve phase
     * 
     * Stores partial vector data (right_side, left_side) for boxes on other processes
     * that are needed for coupling during V^{-1} and W^{-1} sweeps.
     * 
     * Example: Box B eliminates redundant DOFs, which couples to neighbor N.
     * If N is on another process (ghost or assisting box) it goes here.
     */
    std::vector<SolveDataRequest<CoordType, DataType>> ghost_and_assisting_boxes_for_solve;
    /**
     * @brief indicate where it is a ghost box or an assisting box
     * 
     * 
     */
    std::vector<int> is_ghost_solve; // true for ghost, false for assisting box
    
    // ========== Morton Range (Section 4.4.2) ==========
    int64_t local_morton_start;      ///< Start of Morton range for this process
    int64_t local_morton_end;        ///< End of Morton range (inclusive)
    
    // ========== Process Reduction Support (Section 5.3) ==========
    int32_t num_active_processes;              ///< Number of active processes at this level
    std::vector<int32_t> active_process_ranks; ///< Array of active process ranks
    bool is_process_active;                    ///< Whether this process is active at this level
    
    // ========== Process Morton ID Mapping (Spatial Abstraction Layer) ==========
    std::unordered_map<int, int> morton_to_rank; ///< Morton region ID → MPI rank
    std::unordered_map<int, int> rank_to_morton; ///< MPI rank → Morton region ID
    int my_morton_id;                  ///< This process's Morton region (-1 if inactive)
    /// Region i holds boxes [region_start[i], region_start[i + 1]) of the level
    /// (num_active_processes + 1 entries, region_partition.hpp): equal cubes
    /// for a count of (2^dimension)^k, else (or where the unstructured path's
    /// points make the cubes uneven) Morton ranges of unequal length
    std::vector<int64_t> region_start;
    /// Whether the regions are equal cubes (bricks): a count of
    /// (2^dimension)^k and the equal ranges.  Else only the unstructured Color
    /// path runs the level.
    bool regions_cubic = true;
    /// The ranks this one exchanges with on the level: the owners of the
    /// boxes within three hops of its boundary boxes (compute_assisting_boxes;
    /// filled for a level whose regions are not cubes)
    std::vector<int> region_peers;
    ProcessPairCommunicationSchedule process_pair_schedule; ///< Cached one-peer-per-phase schedule for deterministic pairwise communication
    
    // ========== Inter-Level Communication for Reduction ==========
    int parent_level_owner;            ///< MPI rank that owns parent (if inactive at L-1)
    std::vector<int> children_senders; ///< MPI ranks sending child data (if active at L-1)
    
    // ========== Constructors and Destructor ==========
    TreeLevel();
    ~TreeLevel() = default;  // Vector handles cleanup automatically
    
    // Delete copy constructor and assignment
    TreeLevel(const TreeLevel&) = delete;
    TreeLevel& operator=(const TreeLevel&) = delete;

    // Add move constructor and move assignment
    TreeLevel(TreeLevel&&) = default;
    TreeLevel& operator=(TreeLevel&&) = default;
    
    // ========== Member Functions ==========
    
    /**
     * @brief Find local box by Morton index (O(1) lookup)
     * @param morton_index Global Morton index
     * @return Pointer to box, or nullptr if not found
     */
    BoxData<CoordType, DataType>* find_local_box(int64_t morton_index);
    
    /**
     * @brief Find ghost box by Morton index (O(n) search)
     * @param morton_index Global Morton index
     * @return Pointer to box, or nullptr if not found
     */
    BoxData<CoordType, DataType>* find_ghost_box(int64_t morton_index);

     /**
     * @brief check if the morton index is in process
     * @param morton_index Global Morton index
     * @return true if in process, else return false
     */
    bool is_box_on_process(int64_t morton_index)
    {
        return (morton_index >= local_morton_start && morton_index <= local_morton_end);
    }

    /// The region of box `morton` on this level, and the rank that holds it
    int32_t region_of(int64_t morton) const { return fmm::region_of_box(region_start, morton); }
    int owner_rank_of(int64_t morton) const { return morton_to_rank.at(region_of(morton)); }


};

/**
 * @brief Coalesce reciprocal A_NS blocks into one allocation on this rank.
 *
 * Blocks without a resident reciprocal (for example, a purely remote edge)
 * remain directed.  A_SN is used as the guard that keeps the future
 * nonsymmetric representation out of this path.
 */
template<typename CoordType, typename DataType>
void share_symmetric_level_edges(TreeLevel<CoordType, DataType>& level) {
    auto find_box = [&](int64_t morton) -> BoxData<CoordType, DataType>* {
        if (auto* box = level.find_local_box(morton)) return box;
        return level.find_ghost_box(morton);
    };

    auto share_blocks = [&](BoxData<CoordType, DataType>& box,
                            std::vector<ModifiedBlock<DataType>>& blocks,
                            bool near) {
        for (auto& block : blocks) {
            if (block.neighbor_morton < box.morton_index) continue;
            if (block.neighbor_morton == box.morton_index) continue;
            if (block.A_SN.is_allocated()) continue;

            auto* neighbor = find_box(block.neighbor_morton);
            if (neighbor == nullptr) continue;

            auto& reciprocal_map = near
                ? neighbor->near_field_interaction_map
                : neighbor->far_field_interaction_map;
            auto& reciprocal_blocks = near
                ? neighbor->near_field_modified_interactions
                : neighbor->far_field_modified_interactions;
            const auto reciprocal_it = reciprocal_map.find(box.morton_index);
            if (reciprocal_it == reciprocal_map.end()) continue;

            auto& reciprocal = reciprocal_blocks[static_cast<size_t>(
                reciprocal_it->second)];
            if (!block.a_ns_is_allocated() &&
                !reciprocal.a_ns_is_allocated()) {
                continue;
            }

            if (share_symmetric_a_ns_pair(block, reciprocal)) {
                block.reconstruct_A_NS_from_symmetric_pair = false;
                reciprocal.reconstruct_A_NS_from_symmetric_pair = false;
            }
        }
    };

    auto share_box = [&](BoxData<CoordType, DataType>& box) {
        share_blocks(box, box.near_field_modified_interactions, true);
        share_blocks(box, box.far_field_modified_interactions, false);
    };

    for (auto& box : level.local_boxes) share_box(box);
    for (auto& box : level.ghost_boxes) share_box(box);
}

/**
 * @brief Calculate the total memory usage of a BoxData instance in bytes.
 *
 * Accounts for all dynamically allocated storage (vectors, matrix data,
 * hash maps, modified blocks) as well as the fixed-size fields of the struct.
 *
 * @tparam CoordType Floating-point type for geometric data
 * @tparam DataType  Type for matrix data (can be complex)
 * @param box        The BoxData instance to measure
 * @return           Total estimated memory in bytes
 */
template<typename CoordType, typename DataType>
size_t calculate_box_data_size(const BoxData<CoordType, DataType>& box) {
    size_t total = 0;

    // ===== Fixed-size (inline) fields =====
    // morton_index, level, grid_coords, bounds, center, size,
    // parent_morton, children_morton, num_children, num_points,
    // num_near_field_interactions, num_far_field_interactions,
    // on_boundary, and the vector/map headers themselves.
    total += sizeof(BoxData<CoordType, DataType>);

    // ===== Helper lambdas =====

    // Heap memory used by a MatrixStorage (just the vector's heap allocation)
    auto matrix_heap = [](const MatrixStorage<DataType>& m) -> size_t {
        return m.data.capacity() * sizeof(DataType);
    };

    // Heap memory used by a ModifiedBlock
    auto modified_block_heap = [&matrix_heap](const ModifiedBlock<DataType>& mb) -> size_t {
        // sizeof(ModifiedBlock) is already counted when we account for the
        // vector<ModifiedBlock> capacity, so only count heap inside each block.
        return matrix_heap(mb.A_SN) + mb.a_ns_heap_bytes();
    };

    // Heap memory of a std::vector<T> (element storage only; header is inline)
    auto vec_heap = [](auto const& v) -> size_t {
        return v.capacity() * sizeof(typename std::remove_reference_t<decltype(v)>::value_type);
    };

    // Rough heap estimate for an unordered_map.
    // Each bucket is typically one pointer, and each element lives in a
    // separately allocated node containing the key-value pair plus a pointer.
    auto map_heap = [](auto const& m) -> size_t {
        using map_type = std::remove_reference_t<decltype(m)>;
        using value_type = typename map_type::value_type;
        // bucket array
        size_t bytes = m.bucket_count() * sizeof(void*);
        // per-element node overhead (pair + next pointer + possible padding)
        bytes += m.size() * (sizeof(value_type) + sizeof(void*) + sizeof(size_t));
        return bytes;
    };

    // ===== Vectors of indices / coordinates =====
    total += vec_heap(box.point_indices);
    total += vec_heap(box.point_coords);
    total += vec_heap(box.redundant_indices);
    total += vec_heap(box.skeleton_indices);
    total += vec_heap(box.one_hop);
    total += vec_heap(box.use_full_set);
    total += vec_heap(box.two_hop);
    total += vec_heap(box.X_RR_pivots);

    // ===== Matrix data =====
    total += matrix_heap(box.interpolation_matrix);
    total += matrix_heap(box.X_RR);
    total += matrix_heap(box.X_RS);
    total += matrix_heap(box.X_SR);
    total += matrix_heap(box.schur_complement);
    total += matrix_heap(box.X_RN);
    total += matrix_heap(box.X_NR);
    total += matrix_heap(box.X_RR_full);
    total += matrix_heap(box.X_RS_entry);
    total += vec_heap(box.deferred_xnn_temp4);
    total += vec_heap(box.lazy_original_x_rn);

    // ===== Interaction maps =====
    total += map_heap(box.near_field_interaction_map);
    total += map_heap(box.far_field_interaction_map);
    total += map_heap(box.near_field_interaction_map_nonsymmetry);
    total += map_heap(box.far_field_interaction_map_nonsymmetry);

    // ===== Modified interaction blocks =====
    // The vector stores ModifiedBlock objects inline; their sizeof is already
    // covered by vec_heap. We additionally need the heap inside each block.
    total += vec_heap(box.near_field_modified_interactions);
    for (const auto& mb : box.near_field_modified_interactions) {
        total += modified_block_heap(mb);
    }

    total += vec_heap(box.far_field_modified_interactions);
    for (const auto& mb : box.far_field_modified_interactions) {
        total += modified_block_heap(mb);
    }

    auto h2_block_heap = [&](const H2Block<DataType>& block) -> size_t {
        return matrix_heap(block.matrix);
    };

    total += vec_heap(box.h2_interaction_blocks);
    for (const auto& block : box.h2_interaction_blocks) {
        total += h2_block_heap(block);
    }

    total += vec_heap(box.h2_near_blocks);
    for (const auto& block : box.h2_near_blocks) {
        total += h2_block_heap(block);
    }

    return total;
}

/**
 * @brief Process reduction strategy (FMM3D.pdf Section 5.4)
 * 
 * Determines how processes are reduced at coarser tree levels:
 * - UNIFORM: Reduce by fixed factor at each level (default)
 * - ADAPTIVE: Reduce based on work vs communication cost
 * - WORK_PRESERVING: Maintain constant work per process
 * - AGGRESSIVE: Reduce to single process as soon as possible
 */
enum class ReductionPattern {
    UNIFORM,           ///< Fixed reduction factor 2^dimension
    ADAPTIVE,          ///< Dynamic based on profiling (not yet implemented)
    WORK_PRESERVING,   ///< Maintain boxes/process ratio (not yet implemented)
    AGGRESSIVE         ///< Reduce to 1 process ASAP (not yet implemented)
};

/**
 * @brief Main parallel tree structure (FMM3D.pdf Section 4.4.1)
 * 
 * Represents the complete FMM tree distributed across MPI processes.
 * Boxes are distributed in contiguous Morton-ordered ranges for load balance.
 * 
 * Domain Handling:
 * - Supports shifted domains (e.g., [0,1]×[1,2]) via bounds offset
 * - Uses SQUARE (2D) or CUBIC (3D) boxes for uniform geometry
 * - Box size = max(dimension ranges) / grid_size
 * - Rectangular domains waste some boxes but simplify proxy geometry
 */
/// The skeleton a box's F11 factors index (H2_partial: the skeleton before
/// the F22 phase; otherwise the skeleton).
template<typename CoordType, typename DataType>
const std::vector<int64_t>& factor_skeleton(const BoxData<CoordType, DataType>& box) {
    return box.skeleton_before_f22.empty() ? box.skeleton_indices : box.skeleton_before_f22;
}

/**
 * H2_partial: one box's F22 step as the device takes it
 * (unstructured/partial.hpp plans the box; LevelEliminator::f22_ids returns
 * the step's ID, f22_records, once the host has set q22_nr from the kept
 * sets, its records).  Positions are within the box's live slots before the
 * step (S_old), a neighbour's within its own.
 */
/// H2_partial: the boxes the F22 step sparsified (this rank's and the copies'),
/// by Morton index: the old live set's size and the kept positions in it
using PartialF22Kept = std::unordered_map<int64_t, std::pair<int64_t, std::vector<int64_t>>>;

template<typename DataType>
struct PartialF22Work {
    int64_t morton = -1;
    std::vector<int64_t> S_old;         ///< the box's live slots before the step
    std::vector<int64_t> pos11, pos22;  ///< the F11 / F22 positions of S_old
    struct Near {
        int64_t morton = -1;
        const std::vector<int64_t>* S_old = nullptr;  ///< the neighbour's live slots before the step
        std::vector<int64_t> q11, q22;                ///< its F11 / F22 positions
        std::vector<int64_t> q22_nr;                  ///< X_NR's rows: the F22 positions it keeps live
    };
    std::vector<Near> near;             ///< the box's one_hop order
    // ---- results
    bool done = false;                  ///< the device took the box (its ID)
    std::vector<int64_t> skel22, red22; ///< the ID's F22 skeleton and redundant columns (indices of pos22), sorted
    PartialRecord<DataType> T;          ///< k' x r22 over S' = S11, S22 (zero rows on S11)
    PartialRecord<DataType> X_SR, X_RS, X_RR, X_RN;
    std::vector<PartialRecord<DataType>> X_NR;  ///< per near: over its q22_nr rows
};

/**
 * @brief The partial factorization's root (H2_partial, unstructured/partial.hpp):
 * the root matrix split by point id, A11's LU in the root box's X_RR, and
 * W = A11^-1 A12, A21, CB = A22 - A21 W.
 */
template<typename DataType>
struct PartialRootFactor {
    bool active = false;                 ///< this rank holds the root
    int64_t n11 = 0, n22 = 0;            ///< root slots of F11 / F22 points
    int64_t n22_global = 0;              ///< N - partial_count
    std::vector<int64_t> slots11, slots22;
    std::vector<int64_t> ids22;          ///< point ids of slots22
    std::vector<int64_t> f22_slot;       ///< F22 index (id - partial_count) -> position in slots22
    MatrixStorage<DataType> w;           ///< A11^-1 A12 (n11 x n22)
    MatrixStorage<DataType> a21;         ///< n22 x n11
    MatrixStorage<DataType> cb;          ///< the Schur complement on the F22 points (n22 x n22)
    bool cb_released = false;
    std::vector<int64_t> leaf_box;       ///< F22 index -> local leaf box (the CB entries; built on first use)
    std::vector<int64_t> leaf_slot;      ///< F22 index -> slot in that leaf box
    std::vector<int64_t> leaf_morton;    ///< F22 index -> its leaf box's Morton index, every rank's (the CB sketches; built on first use)
};

template<typename CoordType, typename DataType = CoordType>
struct ParallelTree {
    int dimension;            ///< 1, 2, or 3
    int num_levels;           ///< Number of levels (L+1), leaf is at level L
    int64_t num_points;       ///< Total number of points globally (int64_t per Section 3.4.1)
    
    CoordType global_bounds[6];  ///< [xmin, xmax, ymin, ymax, zmin, zmax]
    
    std::vector<TreeLevel<CoordType, DataType>> levels;  ///< Array of levels [0..num_levels]
    
    // MPI information
    int mpi_rank;             ///< Current process rank
    int mpi_size;             ///< Total number of processes
    MPI_Comm comm;            ///< MPI communicator
    
    // Process reduction configuration (Section 5.3-5.4)
    ReductionPattern reduction_pattern;  ///< Reduction strategy
    int64_t reduction_threshold;         ///< Boxes/process threshold for reduction
    bool any_process_count = false;      ///< Any rank count (unstructured Color); else (2^dimension)^k
    bool factor_symmetric = true;        ///< The RS-S factor's matrix: symmetric (X_RS = X_SR^T), else general
    int CA_level;                        ///< First factorization level using CA
    int id_neighborhood_radius;          ///< Diagnostic ID row-neighborhood radius
    int id_proxy_mode;                   ///< 0: none, 1: geometric surface, 2: adaptive sampling
    int id_proxy_points;                 ///< Geometric surface samples for mode 1
    int id_adaptive_batch;               ///< Adaptive rows per spatial node for mode 2
    double id_s_op = 0.0;                ///< H2_s_op: the IDs' absolute floor is tol * id_s_op (0: off)
    int64_t partial_count = 0;           ///< H2_partial: points with id < partial_count are F11 (eliminated); 0: full factorization
    bool partial_compress_records = false;  ///< H2_compress_factors with H2_partial: the F22 records stored compressed
    bool compress_h2_blocks = false;        ///< H2_compress_factors: a compression-only H2's blocks evaluated or compressed (GPU)
    bool h2_blocks_evaluated = false;       ///< ... the blocks are not stored: the device matvec evaluates them
    bool partial_records_on_device = false;  ///< some F22 records kept on the device only (partial_device.hpp)
    bool gpu_exchanges_warmed = false;       ///< the GPU exchanges with this tree's peer ranks warmed up (warm_up_exchange)
    bool partial() const { return partial_count > 0; }
    bool partial_f11(int64_t point_id) const { return point_id < partial_count; }
    PartialRootFactor<DataType> partial_root;  ///< the root of a partial factorization
    /// the forward partial solve's swept vectors, for the backward one
    std::vector<std::vector<SolveDataRequest<CoordType, DataType>>> partial_solve_data;
    int partial_solve_nrhs = 0;
    std::vector<CoordType> id_source_point_coords; ///< Retained global coordinates only for ID diagnostics
    std::vector<int64_t> id_source_point_order; ///< Global point indices in spatial Morton order
    std::vector<int64_t> id_source_leaf_offsets; ///< Point offsets for every finest-level Morton box
    /// a compression-only H2's entry extraction (unstructured/extraction.hpp, plan_extraction): each local
    /// leaf point's leaf box and its position there, by point id (-1: not on this rank); built at the first
    /// extraction, as the leaf boxes do not change after the compression
    std::vector<int64_t> extraction_leaf_box;
    std::vector<int32_t> extraction_leaf_position;

    bool level_requests_CA(int level) const {
        return dimension != 1 &&
               level >= 2 && level >= CA_level && level < num_levels;
    }

    int64_t minimum_CA_boxes_per_active_process() const {
        return (dimension == 2) ? int64_t{25} : int64_t{343};
    }

    int64_t boxes_per_active_process(int level) const {
        if (level < 0 || level >= num_levels ||
            levels[level].num_active_processes <= 0) {
            return 0;
        }

        const int64_t global_boxes = levels[level].num_boxes_global;
        if (global_boxes <= 0) {
            return 0;
        }
        return global_boxes / levels[level].num_active_processes;
    }

    bool level_supports_CA_geometry(int level) const {
        if (dimension == 1) {
            return false;
        }
        if (level < 0 || level >= num_levels) {
            return false;
        }
        if (levels[level].num_active_processes <= 0) {
            return false;
        }
        if (levels[level].num_active_processes == 1) {
            return true;
        }
        return boxes_per_active_process(level) >=
               minimum_CA_boxes_per_active_process();
    }

    bool level_uses_CA(int level) const {
        return level_requests_CA(level) && level_supports_CA_geometry(level);
    }
    
    ParallelTree();
    ~ParallelTree() = default;  // Vector handles cleanup automatically
    
    ParallelTree(const ParallelTree&) = delete;
    ParallelTree& operator=(const ParallelTree&) = delete;

    // Add move constructor and move assignment
    ParallelTree(ParallelTree&&) = default;
    ParallelTree& operator=(ParallelTree&&) = default;


};



} // namespace fmm

#endif // TREE_HPP
