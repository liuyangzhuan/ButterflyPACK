#pragma once
// Device construction of the compression-only H2 (butterfly_compression.hpp,
// precon=2 with H2_use_gpu).  Per level:
//   ids     the ID of every local box: its two-hop ring (all points of every
//           ring box, as gather_id_workspace forms it when no box is
//           eliminated) and its static training rows (H2_ID_radius > 2,
//           H2_ID_proxy 1), sketched on the device with the host's sparse sign
//           draws (id_sketch: std::mt19937_64 seeded with morton + 1, 4 per
//           row, sketch size n + 4, or the rows themselves when there are no
//           more) and factored by the device pivoted QR.  Skeleton, redundant and T go to the box as
//           h2_skeletonize_box leaves them.  A box the device cannot sketch
//           (sketch too large for the packed lists) is left to the caller.
//           Adaptive rows (H2_ID_proxy 2 with H2_use_sketch 2) are selected
//           against the sketches on the device (adaptive_rows.hpp).
//   blocks  the coupling block K(skeleton t, skeleton s) of every local
//           target t and source s of its interaction list, and at the leaf
//           level the near block K(points t, points s), evaluated on the
//           device and copied into the boxes' h2 block lists in the host's
//           order (as build_h2_blocks_for_level forms them).
// The entries come from the application's evaluator (evaluator.hpp).  Empty
// boxes (unstructured trees) have no ID and no blocks.  The host keeps the
// metadata exchanges and the parent boxes.

#ifdef H2_HAVE_GPU

#include "adaptive_rows.hpp"
#include "device_heap.hpp"
#include "device_kernels.hpp"
#include "evaluator.hpp"
#include "factor_compress.hpp"   // WaveXnrCompressor (H2_compress_factors)
#include "solve_kernels.hpp"     // CopySpan
#include "core/h2_block_codec.hpp"
#include "gpu_runtime.hpp"
#include "h2_matvec_store.hpp"
#include "host_copier.hpp"

#include "core/omp_runtime.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <iomanip>
#include <limits>
#include <memory>
#include <mutex>
#include <numeric>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace fmm {
namespace gpu {

// Totals of the device construction (seconds and bytes, this rank).
struct CompressionStats {
    double ids = 0.0, id_plan = 0.0, id_device = 0.0, id_store = 0.0;
    double blocks = 0.0, blocks_plan = 0.0, blocks_device = 0.0, blocks_wait = 0.0;
    double bytes_up = 0.0, bytes_down = 0.0;
    int64_t id_boxes = 0, host_id_boxes = 0, interaction_blocks = 0, near_blocks = 0;
    size_t heap_peak = 0;
};

inline CompressionStats& compression_stats() {
    static CompressionStats stats;
    return stats;
}

// The device covers the compression of this tree: a registered device form
// of the kernel for the data type, and 3D.  Its IDs also need
// device_sketch_supported.
template<typename CoordType, typename DataType, typename KernelType>
bool compression_supported(const ParallelTree<CoordType, DataType>* tree, const KernelType* kernel,
                           std::string* reason) {
    auto fail = [&](const char* why) {
        if (reason) *reason = why;
        return false;
    };
    if constexpr (!gpu_data_type<DataType>) {
        return fail("single precision is not run on the GPU");
    } else {
        const char* why = nullptr;
        if (registered_evaluator<DataType>(kernel->gpu_evaluator, &why, kernel_symmetric(kernel, 0)) == nullptr) {
            return fail(why);
        }
        return true;
    }
}

// A new compression: device data of earlier factorizations or compressions
// of this operator is gone (the caller has released its stores; other
// operators' data stays).  The blocks are kept for the device matvec.
inline void begin_device_compression(int num_levels) {
    Context::instance().activate();
    DeviceMatvecStore& store = device_matvec_store();
    store.release();
    DeviceHeap& heap = DeviceHeap::instance();
    heap.ensure_initialized();
    // (a fresh heap only when nothing is allocated: the butterfly and HODLR
    // backends keep resident data here too, F12/F21 of a STRUMPACK front for
    // its solves, which no H2 store counts)
    if (heap.used() == 0) heap.reset();
    heap.reset_peak();
    compression_stats() = CompressionStats{};
    store.building = true;
    store.levels.assign(static_cast<size_t>(std::max(num_levels, 0)), H2MatvecLevel{});
}

namespace compression_detail {

// Points of a level on the device: every local box, then every remote box
// with point data (the assisting records the metadata exchanges filled),
// then the static training points of the level's IDs (global indices, with
// the tree's retained global coordinates when it has them: an evaluator that
// reads only the ids needs none).  Coordinates: dim per point.
template<typename CoordType, typename DataType>
class LevelPoints {
public:
    struct Entry {
        int slot = 0;
        int n = 0;
        const std::vector<int64_t>* skeleton = nullptr;  // positions in the box
    };

    LevelPoints() = default;
    LevelPoints(const LevelPoints&) = delete;
    LevelPoints& operator=(const LevelPoints&) = delete;
    ~LevelPoints() { release(); }

    void build(TreeLevel<CoordType, DataType>& level, int dim, cudaStream_t stream,
               const std::vector<int64_t>& training = {},
               const std::vector<CoordType>* global_coords = nullptr) {  // global_coords: dim per point, or none
        release();
        dim_ = dim;
        const size_t nd = static_cast<size_t>(dim);
        entries_.clear();
        int64_t slots = 0;
        for (const auto& box : level.local_boxes) {
            entries_[box.morton_index] = Entry{static_cast<int>(slots), static_cast<int>(box.num_points),
                                               &box.skeleton_indices};
            slots += box.num_points;
        }
        std::vector<std::pair<int64_t, int64_t>> remote(level.assisting_box_points_for_kernel_evaluation.begin(),
                                                         level.assisting_box_points_for_kernel_evaluation.end());
        std::sort(remote.begin(), remote.end());
        for (const auto& [morton, index] : remote) {
            if (entries_.count(morton)) continue;
            const auto& assist = level.assisting_boxes[static_cast<size_t>(index)];
            if (assist.indices.empty()) continue;
            if (assist.coords.size() != nd * assist.indices.size()) {
                throw std::runtime_error("device compression: remote box " + std::to_string(morton) +
                                         " has no coordinates");
            }
            entries_[morton] = Entry{static_cast<int>(slots), static_cast<int>(assist.indices.size()),
                                     &assist.skel_indices};
            slots += static_cast<int64_t>(assist.indices.size());
        }
        training_slot0_ = static_cast<int>(slots);
        slots += static_cast<int64_t>(training.size());
        if (slots >= std::numeric_limits<int>::max()) throw std::runtime_error("device compression: too many points");
        slots_ = slots;
        scratch_slot0_ = scratch_slots_ = 0;
        std::vector<double> xyz(nd * static_cast<size_t>(slots));
        std::vector<int64_t> ids(static_cast<size_t>(slots), 0);
        for (const auto& box : level.local_boxes) {
            const size_t at = static_cast<size_t>(entries_.at(box.morton_index).slot);
            for (int64_t i = 0; i < box.num_points; ++i) {
                for (size_t d = 0; d < nd; ++d) {
                    xyz[nd * (at + static_cast<size_t>(i)) + d] = static_cast<double>(box.point_coords[nd * i + d]);
                }
                ids[at + i] = box.point_indices[static_cast<size_t>(i)];
            }
        }
        for (const auto& [morton, index] : remote) {
            auto it = entries_.find(morton);
            if (it == entries_.end() || level.find_local_box(morton) != nullptr) continue;
            const auto& assist = level.assisting_boxes[static_cast<size_t>(index)];
            const size_t at = static_cast<size_t>(it->second.slot);
            for (size_t i = 0; i < assist.indices.size(); ++i) {
                for (size_t d = 0; d < nd; ++d) xyz[nd * (at + i) + d] = static_cast<double>(assist.coords[nd * i + d]);
                ids[at + i] = assist.indices[i];
            }
        }
        for (size_t t = 0; t < training.size(); ++t) {
            const size_t at = static_cast<size_t>(training_slot0_) + t;
            ids[at] = training[t];
            for (size_t d = 0; d < nd; ++d) {
                xyz[nd * at + d] = global_coords != nullptr
                                       ? static_cast<double>((*global_coords)[nd * static_cast<size_t>(training[t]) + d])
                                       : 0.0;
            }
        }
        DeviceHeap& heap = DeviceHeap::instance();
        xyz_ = heap.alloc_resident<double>(std::max<size_t>(xyz.size(), 1) * sizeof(double));
        d_ids_ = heap.alloc_resident<int64_t>(std::max<size_t>(ids.size(), 1) * sizeof(int64_t));
        if (!xyz.empty()) {
            check_cuda(cudaMemcpyAsync(xyz_, xyz.data(), xyz.size() * sizeof(double), cudaMemcpyHostToDevice, stream),
                       "compression points");
            check_cuda(cudaMemcpyAsync(d_ids_, ids.data(), ids.size() * sizeof(int64_t), cudaMemcpyHostToDevice, stream),
                       "compression ids");
            // pageable copies: staged before the calls return, so the host
            // vectors may go
        }
        bytes_ = static_cast<double>(xyz.size() * sizeof(double) + ids.size() * sizeof(int64_t));
    }

    // Scratch slots (consecutive, from the returned one) for the points with
    // these global indices, until the next call: the far points a round of
    // the adaptive ID rows samples.  A larger region is taken at the table's
    // end; the slots in use keep their places.
    int place(const std::vector<int64_t>& global_ids, const std::vector<CoordType>* global_coords,
              cudaStream_t stream) {
        const int64_t count = static_cast<int64_t>(global_ids.size());
        const int64_t nd = dim_;
        DeviceHeap& heap = DeviceHeap::instance();
        if (count > scratch_slots_) {
            const int64_t extra = count + count / 2, total = slots_ + extra;
            if (total >= std::numeric_limits<int>::max()) throw std::runtime_error("device compression: too many points");
            double* xyz_new = heap.alloc_resident<double>(static_cast<size_t>(std::max<int64_t>(nd * total, 1)) * sizeof(double));
            int64_t* ids_new = heap.alloc_resident<int64_t>(static_cast<size_t>(total) * sizeof(int64_t));
            check_cuda(cudaMemcpyAsync(xyz_new, xyz_, static_cast<size_t>(nd * slots_) * sizeof(double),
                                       cudaMemcpyDeviceToDevice, stream), "compression points");
            check_cuda(cudaMemcpyAsync(ids_new, d_ids_, static_cast<size_t>(slots_) * sizeof(int64_t),
                                       cudaMemcpyDeviceToDevice, stream), "compression ids");
            heap.free(xyz_);  // later launches are ordered after the copies
            heap.free(d_ids_);
            xyz_ = xyz_new;
            d_ids_ = ids_new;
            scratch_slot0_ = static_cast<int>(slots_);
            scratch_slots_ = static_cast<int>(extra);
            slots_ = total;
        }
        // (an evaluator that reads only the ids needs no coordinates)
        scratch_xyz_.assign(static_cast<size_t>(nd * count), 0.0);
        if (global_coords != nullptr) {
            for (int64_t i = 0; i < count; ++i) {
                for (int64_t d = 0; d < nd; ++d) {
                    scratch_xyz_[static_cast<size_t>(nd * i + d)] = static_cast<double>(
                        (*global_coords)[static_cast<size_t>(nd * global_ids[static_cast<size_t>(i)] + d)]);
                }
            }
        }
        check_cuda(cudaMemcpyAsync(xyz_ + nd * static_cast<int64_t>(scratch_slot0_), scratch_xyz_.data(),
                                   scratch_xyz_.size() * sizeof(double), cudaMemcpyHostToDevice, stream), "sampled points");
        check_cuda(cudaMemcpyAsync(d_ids_ + scratch_slot0_, global_ids.data(), global_ids.size() * sizeof(int64_t),
                                   cudaMemcpyHostToDevice, stream), "sampled ids");
        bytes_ += static_cast<double>(scratch_xyz_.size() * sizeof(double) + global_ids.size() * sizeof(int64_t));
        return scratch_slot0_;
    }

    const Entry* find(int64_t morton) const {
        auto it = entries_.find(morton);
        return it == entries_.end() ? nullptr : &it->second;
    }
    PointTable table() const { return PointTable{xyz_, d_ids_, dim_}; }
    // The table's device buffers handed to `owner` (an evaluated matvec store
    // keeps the level's points); this object then holds none.
    PointTable detach(std::vector<char*>& owner) {
        const PointTable t = table();
        owner.push_back(reinterpret_cast<char*>(xyz_));
        owner.push_back(reinterpret_cast<char*>(d_ids_));
        xyz_ = nullptr;
        d_ids_ = nullptr;
        return t;
    }
    int training_slot0() const { return training_slot0_; }
    double bytes() const { return bytes_; }

    void release() {
        DeviceHeap& heap = DeviceHeap::instance();
        heap.free(xyz_);
        heap.free(d_ids_);
        xyz_ = nullptr;
        d_ids_ = nullptr;
    }

private:
    std::unordered_map<int64_t, Entry> entries_;
    double* xyz_ = nullptr;
    int64_t* d_ids_ = nullptr;
    int training_slot0_ = 0;
    int dim_ = 3;
    int64_t slots_ = 0;
    int scratch_slot0_ = 0, scratch_slots_ = 0;
    std::vector<double> scratch_xyz_;  // (place's host coordinates, reused)
    double bytes_ = 0.0;
};

// Device memory a chunk may take: the free heap is shared with the level's
// other allocations and fragmented.
inline size_t chunk_budget() {
    DeviceHeap& heap = DeviceHeap::instance();
    return std::max<size_t>(size_t{64} << 20,
                            std::min({size_t{2} << 30, (heap.capacity() - heap.used()) / 4, heap.largest_free() / 2}));
}

}  // namespace compression_detail

// ---------------------------------------------------------------------------
// IDs of the local boxes of a level.  Returns the boxes left to the host
// (local indices).
// ---------------------------------------------------------------------------
template<typename CoordType, typename DataType, typename KernelType>
std::vector<int64_t> compress_level_ids(ParallelTree<CoordType, DataType>* tree, int level_number,
                                        KernelType* kernel, double tolerance) {
    using S = typename DeviceScalar<DataType>::type;
    using clock = std::chrono::steady_clock;
    const auto t0 = clock::now();
    auto& stats = compression_stats();
    auto& level = tree->levels[static_cast<size_t>(level_number)];
    std::vector<int64_t> host_boxes;
    if (!level.is_process_active) return host_boxes;
    Context& ctx = Context::instance();
    ctx.activate();
    cudaStream_t stream = ctx.stream();
    DeviceHeap& heap = DeviceHeap::instance();
    const Evaluator& evaluator = *evaluator_of(kernel->gpu_evaluator);
    const bool trace = h2_id_trace_enabled();
    // a nonsymmetric kernel: the stacked [K(F, B); K(B, F)^T; K(T, B); K(B,
    // T)^T] of gather_id_workspace, its K(F, B) and K(T, B) rows evaluated as
    // K(row, col) (the sketch items' swap ranges)
    const bool nonsym = !kernel_symmetric(kernel, 0);

    // ---- static training rows (H2_ID_radius > 2, H2_ID_proxy 1), as the
    // host selects them: their points after the level's, each once, and a
    // list of their slots per box
    const size_t nb = level.local_boxes.size();
    std::vector<std::vector<int64_t>> training(nb);
    std::vector<int64_t> training_points;  // global indices, in slot order
    std::vector<int> training_lists;       // per box, slots relative to the first training slot
    std::vector<size_t> training_at(nb, 0);
    if (tree->id_neighborhood_radius > 2 || tree->id_proxy_mode == 1) {
        std::exception_ptr failure;
        std::mutex failure_mutex;
        #pragma omp parallel for schedule(dynamic)
        for (int64_t b = 0; b < static_cast<int64_t>(nb); ++b) {
            const auto& box = level.local_boxes[static_cast<size_t>(b)];
            if (box.num_points <= 0) continue;
            try {
                training[static_cast<size_t>(b)] = select_static_id_training_indices(tree, &box);
            } catch (...) {
                std::lock_guard<std::mutex> lock(failure_mutex);
                if (!failure) failure = std::current_exception();
            }
        }
        if (failure) std::rethrow_exception(failure);
        std::unordered_map<int64_t, int> slot_of;
        for (size_t b = 0; b < nb; ++b) {
            training_at[b] = training_lists.size();
            for (int64_t index : training[b]) {
                auto it = slot_of.emplace(index, static_cast<int>(training_points.size())).first;
                if (it->second == static_cast<int>(training_points.size())) training_points.push_back(index);
                training_lists.push_back(it->second);
            }
        }
    }
    const bool have_coords =
        tree->id_source_point_coords.size() == static_cast<size_t>(tree->dimension) * static_cast<size_t>(tree->num_points);
    compression_detail::LevelPoints<CoordType, DataType> points;
    points.build(level, tree->dimension, stream, training_points, have_coords ? &tree->id_source_point_coords : nullptr);
    stats.bytes_up += points.bytes();
    int* d_training = nullptr;
    if (!training_lists.empty()) {
        d_training = heap.alloc_resident<int>(training_lists.size() * sizeof(int));
        check_cuda(cudaMemcpyAsync(d_training, training_lists.data(), training_lists.size() * sizeof(int),
                                   cudaMemcpyHostToDevice, stream), "compression training rows");
        stats.bytes_up += static_cast<double>(training_lists.size() * sizeof(int));
    }

    // ---- per box: its ring blocks (all points of each two-hop box, in
    // two_hop order), then its training rows, and the sketch shape
    // (id_sketch_shape); nonsym: each of the two again
    struct Plan {
        int64_t box = -1;
        int n = 0, d = 0, sk = 0, slot = 0;
        bool direct = false;  // the rows themselves (id_sketch_shape)
        int64_t rows = 0;
        double scale = 0.0;
        std::vector<RowBlockDesc> blocks;
        int swap_lo0 = 0, swap_hi0 = 0, swap_lo1 = 0, swap_hi1 = 0;
    };
    std::vector<Plan> plans;
    for (size_t b = 0; b < nb; ++b) {
        auto& box = level.local_boxes[b];
        box.h2_interaction_blocks.clear();
        box.h2_near_blocks.clear();
        if (box.num_points <= 0) {  // no columns: no skeleton (h2_skeletonize_box)
            box.skeleton_indices.clear();
            box.redundant_indices.clear();
            box.interpolation_matrix.allocate(0, 0, MatrixStorage<DataType>::NONE);
            continue;
        }
        Plan p;
        p.box = static_cast<int64_t>(b);
        p.n = static_cast<int>(box.num_points);
        p.slot = points.find(box.morton_index)->slot;
        int row_base = 0;
        for (int64_t rm : box.two_hop) {
            const auto* e = points.find(rm);
            if (e == nullptr || e->n == 0) {
                throw std::runtime_error("device compression: 2-hop neighbor box " + std::to_string(rm) +
                                         " not found or has no points");
            }
            p.blocks.push_back(RowBlockDesc{row_base, e->n, e->slot, nullptr});
            row_base += e->n;
        }
        if (nonsym && row_base > 0) {  // the ring again: its K(B, F)^T rows
            const int ring_rows = row_base;
            const size_t ring_blocks = p.blocks.size();
            for (size_t j = 0; j < ring_blocks; ++j) {
                RowBlockDesc rb = p.blocks[j];
                rb.row_base += ring_rows;
                p.blocks.push_back(rb);
            }
            row_base += ring_rows;
            p.swap_lo0 = 0;
            p.swap_hi0 = ring_rows;
        }
        // static training rows after the ring (their draws continue the box's stream, as on the host)
        if (!training[b].empty()) {
            const int nt = static_cast<int>(training[b].size());
            p.blocks.push_back(RowBlockDesc{row_base, nt, points.training_slot0(), d_training + training_at[b]});
            if (nonsym) {
                p.swap_lo1 = row_base;
                p.swap_hi1 = row_base + nt;
                p.blocks.push_back(RowBlockDesc{row_base + nt, nt, points.training_slot0(), d_training + training_at[b]});
                row_base += nt;
            }
            row_base += nt;
        }
        p.rows = row_base;
        if (p.rows == 0) {  // no ring rows: every point is a skeleton point (h2_skeletonize_box)
            box.skeleton_indices.resize(static_cast<size_t>(box.num_points));
            std::iota(box.skeleton_indices.begin(), box.skeleton_indices.end(), int64_t{0});
            box.redundant_indices.clear();
            box.interpolation_matrix.allocate(box.num_points, 0);
            if (trace) {
                h2_id_trace_write("L" + std::to_string(box.level) + " m=" + std::to_string(box.morton_index) +
                                  " local=1 ob=" + std::to_string(box.on_boundary) + " n=" +
                                  std::to_string(box.num_points) + " k=" + std::to_string(box.num_points) +
                                  " wave=-1 | rows=0 d=0 sketch_norm=0");
            }
            continue;
        }
        const IdSketchShape shape = id_sketch_shape(p.rows, p.n);
        p.d = static_cast<int>(shape.d);
        p.sk = shape.sk;
        p.direct = shape.direct;
        p.scale = 1.0 / std::sqrt(static_cast<double>(p.sk));
        if (p.rows > kEntryRowMask || p.d > kEntryDestMask ||
            static_cast<size_t>(p.rows) * p.sk > static_cast<size_t>(std::numeric_limits<int>::max())) {
            host_boxes.push_back(p.box);  // too large for the packed list entries
            continue;
        }
        plans.push_back(std::move(p));
    }
    stats.id_plan += std::chrono::duration<double>(clock::now() - t0).count();

    // ---- chunks of boxes: sketch lists, sketch, pivoted QR, then the
    // skeletons and T to the host
    const size_t D = sizeof(S), I = sizeof(int);
    auto lists_bytes = [&](const Plan& p) {
        const size_t draws = static_cast<size_t>(p.rows) * p.sk;
        return align_up(draws * I) + align_up(static_cast<size_t>(p.rows) * I) + align_up((kSketchOwners + 1) * I) +
               align_up(draws * sizeof(SketchEntry));
    };
    // adaptive ID rows (H2_ID_proxy 2): each sketch heads a taller block that
    // the selected far rows join, and the ID runs in a copy of it
    using Selector = AdaptiveRowSelector<CoordType, DataType>;
    const bool adaptive = tree->id_proxy_mode == 2;
    auto y_ld = [&](const Plan& p) { return adaptive ? Selector::first_capacity(tree, p.d, nonsym) : p.d; };
    auto y_bytes = [&](const Plan& p) {
        return (adaptive ? 2 : 1) * align_up(static_cast<size_t>(y_ld(p)) * p.n * D);
    };
    MetaBuilder& meta = pinned_pool().meta;
    DeviceBuffer meta_device;
    const size_t budget = compression_detail::chunk_budget();
    for (size_t c0 = 0; c0 < plans.size();) {
        const auto tc = clock::now();
        size_t c1 = c0, bytes = 0;
        while (c1 < plans.size() && (c1 == c0 || bytes + y_bytes(plans[c1]) + lists_bytes(plans[c1]) <= budget)) {
            bytes += y_bytes(plans[c1]) + lists_bytes(plans[c1]);
            ++c1;
        }
        const int count = static_cast<int>(c1 - c0);
        // one block: Y of every box, then its lists; id results in a small one
        std::vector<size_t> off_y(static_cast<size_t>(count)), off_lists(static_cast<size_t>(count));
        size_t total = 0;
        for (int i = 0; i < count; ++i) {
            off_y[static_cast<size_t>(i)] = total;
            total += y_bytes(plans[c0 + static_cast<size_t>(i)]);
        }
        for (int i = 0; i < count; ++i) {
            off_lists[static_cast<size_t>(i)] = total;
            total += lists_bytes(plans[c0 + static_cast<size_t>(i)]);
        }
        char* block = heap.alloc(std::max<size_t>(total, 1));
        size_t id_bytes = 0;
        const size_t id_rank = id_bytes; id_bytes = align_up(id_bytes + static_cast<size_t>(count) * I);
        const size_t id_flag = id_bytes; id_bytes = align_up(id_bytes + static_cast<size_t>(count) * I);
        const size_t id_norm = id_bytes; id_bytes = align_up(id_bytes + static_cast<size_t>(count) * sizeof(double));
        std::vector<size_t> id_jpvt(static_cast<size_t>(count));
        int max_n = 0, max_d = 0, max_blocks = 0;
        for (int i = 0; i < count; ++i) {
            const Plan& p = plans[c0 + static_cast<size_t>(i)];
            id_jpvt[static_cast<size_t>(i)] = id_bytes;
            id_bytes = align_up(id_bytes + static_cast<size_t>(p.n) * I);
            max_n = std::max(max_n, p.n);
            max_d = std::max(max_d, p.d);
            max_blocks = std::max(max_blocks, static_cast<int>(p.blocks.size()));
        }
        char* d_id = heap.alloc(std::max<size_t>(id_bytes, 1));

        meta.clear();
        std::vector<SketchListsItem> list_items(static_cast<size_t>(count));
        std::vector<OrderedSketchItemT<S>> row_items(static_cast<size_t>(count));
        std::vector<QrcpItemT<S>> id_items(static_cast<size_t>(count));
        for (int i = 0; i < count; ++i) {
            const Plan& p = plans[c0 + static_cast<size_t>(i)];
            const auto& box = level.local_boxes[static_cast<size_t>(p.box)];
            char* at = block + off_lists[static_cast<size_t>(i)];
            const size_t draws = static_cast<size_t>(p.rows) * p.sk;
            int* d_draws = reinterpret_cast<int*>(at);    at += align_up(draws * I);
            int* d_rows = reinterpret_cast<int*>(at);     at += align_up(static_cast<size_t>(p.rows) * I);
            int* d_ptr = reinterpret_cast<int*>(at);      at += align_up((kSketchOwners + 1) * I);
            SketchEntry* d_list = reinterpret_cast<SketchEntry*>(at);
            SketchListsItem& li = list_items[static_cast<size_t>(i)];
            li.seed = static_cast<uint64_t>(box.morton_index + 1);
            li.d = p.d;
            li.sk = p.sk;
            li.direct = p.direct ? 1 : 0;
            li.rows = static_cast<int>(p.rows);
            li.num_blocks = static_cast<int>(p.blocks.size());
            li.blocks_offset = static_cast<int64_t>(meta.append(p.blocks));
            li.draws = d_draws;
            li.rows_out = d_rows;
            li.ptr = d_ptr;
            li.entries = d_list;
            S* Y = reinterpret_cast<S*>(block + off_y[static_cast<size_t>(i)]);
            OrderedSketchItemT<S> item{};
            item.out = Y;
            item.ldo = y_ld(p);
            item.d = p.d;
            item.ncols = p.n;
            item.rows = static_cast<int>(p.rows);
            item.ptr = d_ptr;
            item.entries = d_list;
            item.scale = p.scale;
            item.row_slots = d_rows;
            item.col_base = p.slot;
            item.swap_lo0 = p.swap_lo0;
            item.swap_hi0 = p.swap_hi0;
            item.swap_lo1 = p.swap_lo1;
            item.swap_hi1 = p.swap_hi1;
            row_items[static_cast<size_t>(i)] = item;
            id_items[static_cast<size_t>(i)] =
                QrcpItemT<S>{Y, p.d, p.n, p.d, reinterpret_cast<int*>(d_id + id_jpvt[static_cast<size_t>(i)]),
                             reinterpret_cast<int*>(d_id + id_rank) + i, reinterpret_cast<double*>(d_id + id_norm) + i,
                             reinterpret_cast<int*>(d_id + id_flag) + i};
        }
        std::unique_ptr<Selector> selector;
        if (adaptive) {
            id_items.clear();  // the selector computes the IDs
            typename Selector::Hooks hooks;
            hooks.place_points = [&](const std::vector<int64_t>& ids, cudaStream_t s) {
                return points.place(ids, have_coords ? &tree->id_source_point_coords : nullptr, s);
            };
            // the rows of the sampled points (the application's evaluator)
            hooks.eval = [&](const std::vector<EvalItemT<S>>& items, MetaBuilder&, const char* image, size_t offset,
                             int max_m, int max_n_items, cudaStream_t s) {
                evaluator.eval<S>(items, reinterpret_cast<const EvalItemT<S>*>(image + offset), max_m, max_n_items,
                                  image, points.table(), s);
            };
            selector = std::make_unique<Selector>(tree, tolerance, heap, std::move(hooks), nonsym);
            std::vector<typename Selector::Target> targets(static_cast<size_t>(count));
            for (int i = 0; i < count; ++i) {
                const Plan& p = plans[c0 + static_cast<size_t>(i)];
                typename Selector::Target& target = targets[static_cast<size_t>(i)];
                target.box = &level.local_boxes[static_cast<size_t>(p.box)];
                target.n = p.n;
                target.d = p.d;
                target.cols.base = p.slot;
                target.w = reinterpret_cast<S*>(block + off_y[static_cast<size_t>(i)]);
                target.cap = y_ld(p);
                target.f = target.w + align_up(static_cast<size_t>(target.cap) * p.n * D) / D;
                target.jpvt = reinterpret_cast<int*>(d_id + id_jpvt[static_cast<size_t>(i)]);
                target.rank = reinterpret_cast<int*>(d_id + id_rank) + i;
                target.norm = reinterpret_cast<double*>(d_id + id_norm) + i;
                target.flag = reinterpret_cast<int*>(d_id + id_flag) + i;
            }
            selector->start(std::move(targets));
        }
        const size_t off_list_items = meta.append(list_items);
        const size_t off_rows = meta.append(row_items);
        const size_t off_id = meta.append(id_items);
        if (adaptive) selector->plan(meta);  // its first round: the IDs of the sketches, the root nodes
        stats.id_plan += std::chrono::duration<double>(clock::now() - tc).count();

        const auto td = clock::now();
        char* md = meta.upload(meta_device, stream);
        stats.bytes_up += static_cast<double>(meta.size());
        launch_sketch_lists(reinterpret_cast<const SketchListsItem*>(md + off_list_items), count, max_blocks, nullptr, 0,
                            md, stream);
        // (the row slots are the sketch lists' output: read on the device;
        // the boxes' row blocks, for an evaluator that asks a ring box at a
        // time)
        std::vector<std::vector<RowBlockDesc>> row_blocks(static_cast<size_t>(count));
        for (int i = 0; i < count; ++i) row_blocks[static_cast<size_t>(i)] = plans[c0 + static_cast<size_t>(i)].blocks;
        evaluator.sketch_rows<S>(row_items, reinterpret_cast<const OrderedSketchItemT<S>*>(md + off_rows), max_d, max_n,
                                 points.table(), stream, &row_blocks);
        std::vector<char> h_id(id_bytes);
        if (adaptive) {
            // rounds until every box has its rows and its final ID
            std::vector<char> h_status(std::max<size_t>(selector->status_bytes(), 1));
            for (bool first = true; first || selector->active(); first = false) {
                if (!first) {
                    meta.clear();
                    selector->plan(meta);
                    md = meta.upload(meta_device, stream);
                    stats.bytes_up += static_cast<double>(meta.size());
                }
                selector->launch(md, stream);
                check_cuda(cudaMemcpyAsync(h_status.data(), selector->status(), selector->status_bytes(),
                                           cudaMemcpyDeviceToHost, stream), "adaptive ID rows");
                check_cuda(cudaMemcpyAsync(h_id.data(), d_id, id_bytes, cudaMemcpyDeviceToHost, stream), "compression ids");
                check_cuda(cudaStreamSynchronize(stream), "adaptive ID rows");
                selector->finish(h_status.data());
            }
        } else {
            // Wider than the one-block kernel's shared memory reaches (its
            // launch would fail outright): the blocked kernel takes those,
            // with its panels in the work block.  Only boxes that could not
            // have been launched at all go this way.
            const bool wide = max_n > qrcp_max_shared_columns();
            char* d_qrcp_work = nullptr;
            const size_t w = wide ? qrcp_blocked_work_bytes<S>(count, max_d, max_n)
                                  : qrcp_work_bytes<S>(count, max_n);
            if (w) d_qrcp_work = heap.alloc(w);
            if (wide) {
                launch_qrcp_blocked(reinterpret_cast<const QrcpItemT<S>*>(md + off_id), count, max_d, max_n, tolerance,
                                    id_absolute_tolerance(tree, tolerance), d_qrcp_work, stream);
            } else {
                launch_qrcp(reinterpret_cast<const QrcpItemT<S>*>(md + off_id), count, max_n, tolerance,
                            id_absolute_tolerance(tree, tolerance), d_qrcp_work, stream);
            }
            heap.free(d_qrcp_work);
            check_cuda(cudaMemcpyAsync(h_id.data(), d_id, id_bytes, cudaMemcpyDeviceToHost, stream), "compression ids");
            check_cuda(cudaStreamSynchronize(stream), "compression ids");
        }
        const int* ranks = reinterpret_cast<const int*>(h_id.data() + id_rank);
        const int* flags = reinterpret_cast<const int*>(h_id.data() + id_flag);
        const double* norms = reinterpret_cast<const double*>(h_id.data() + id_norm);

        // T (K x (n - K), rows 0..K-1 of columns K.. of Y) of every box, packed
        std::vector<size_t> off_t(static_cast<size_t>(count));
        size_t t_bytes = 0;
        std::vector<GatherItemT<S>> gathers;
        int max_tm = 0, max_tn = 0;
        for (int i = 0; i < count; ++i) {
            const Plan& p = plans[c0 + static_cast<size_t>(i)];
            if (flags[i] == 1) {
                throw std::runtime_error("ID input contains NaN or Inf (box " +
                                         std::to_string(level.local_boxes[static_cast<size_t>(p.box)].morton_index) + ")");
            }
            if (flags[i] == 2) {
                throw std::runtime_error("Triangular solve produced a non-finite interpolation matrix (box " +
                                         std::to_string(level.local_boxes[static_cast<size_t>(p.box)].morton_index) + ")");
            }
            const int K = ranks[i] == 0 ? 1 : ranks[i];  // rank 0 keeps column 0 with a zero row of T
            const int R = p.n - K;
            off_t[static_cast<size_t>(i)] = t_bytes;
            t_bytes = align_up(t_bytes + static_cast<size_t>(K) * R * D);
            if (R > 0) {
                // (adaptive rows: T is in the block of the box's last ID)
                const S* Y = adaptive ? selector->id_factor(static_cast<size_t>(i))
                                      : reinterpret_cast<const S*>(block + off_y[static_cast<size_t>(i)]);
                const int ld = adaptive ? selector->id_ld(static_cast<size_t>(i)) : p.d;
                gathers.push_back(GatherItemT<S>{nullptr, K, K, R, Y + static_cast<size_t>(K) * ld, 1, ld,
                                                 IndexList{}, IndexList{}});
                max_tm = std::max(max_tm, K);
                max_tn = std::max(max_tn, R);
            }
        }
        char* d_t = heap.alloc(std::max<size_t>(t_bytes, 1));
        {
            size_t g = 0;
            for (int i = 0; i < count; ++i) {
                const Plan& p = plans[c0 + static_cast<size_t>(i)];
                const int K = ranks[i] == 0 ? 1 : ranks[i];
                if (p.n - K > 0) gathers[g++].out = reinterpret_cast<S*>(d_t + off_t[static_cast<size_t>(i)]);
            }
        }
        meta.clear();
        const size_t off_g = meta.append(gathers);
        md = meta.upload(meta_device, stream);
        launch_gather(reinterpret_cast<const GatherItemT<S>*>(md + off_g), static_cast<int>(gathers.size()), max_tm, max_tn,
                      md, stream);
        std::vector<char> h_t(std::max<size_t>(t_bytes, 1));
        check_cuda(cudaMemcpyAsync(h_t.data(), d_t, t_bytes, cudaMemcpyDeviceToHost, stream), "compression T");
        check_cuda(cudaStreamSynchronize(stream), "compression T");
        stats.bytes_down += static_cast<double>(id_bytes + t_bytes);
        heap.free(d_t);
        heap.free(d_id);
        heap.free(block);
        stats.heap_peak = std::max(stats.heap_peak, heap.peak());
        stats.id_device += std::chrono::duration<double>(clock::now() - td).count();

        // ---- the boxes (compute_id_complex's conventions: full rank keeps the
        // natural order; rank 0 keeps column 0 with a zero T)
        const auto ts = clock::now();
        #pragma omp parallel for schedule(dynamic, 8)
        for (int i = 0; i < count; ++i) {
            const Plan& p = plans[c0 + static_cast<size_t>(i)];
            auto& box = level.local_boxes[static_cast<size_t>(p.box)];
            const int n = p.n;
            const int rank = ranks[i];
            const int* jpvt = reinterpret_cast<const int*>(h_id.data() + id_jpvt[static_cast<size_t>(i)]);
            box.skeleton_indices.clear();
            box.redundant_indices.clear();
            const int K = rank == 0 ? 1 : rank;
            if (rank == n) {
                for (int j = 0; j < n; ++j) box.skeleton_indices.push_back(j);
            } else if (rank == 0) {
                box.skeleton_indices.push_back(0);
                for (int j = 1; j < n; ++j) box.redundant_indices.push_back(j);
            } else {
                box.skeleton_indices.assign(jpvt, jpvt + K);
                box.redundant_indices.assign(jpvt + K, jpvt + n);
            }
            const int R = n - K;
            std::vector<DataType> t(static_cast<size_t>(K) * R);
            if (!t.empty()) std::memcpy(t.data(), h_t.data() + off_t[static_cast<size_t>(i)], t.size() * sizeof(DataType));
            box.interpolation_matrix.set_owned(K, R, std::move(t), MatrixStorage<DataType>::FULL);
            if (trace) {
                std::ostringstream tail;
                tail << std::setprecision(10) << " | rows=" << p.rows << " d=" << p.d << " sketch_norm=" << norms[i];
                if (adaptive) tail << h2_id_adaptive_trace(selector->stats(static_cast<size_t>(i)));
                h2_id_trace_write("L" + std::to_string(box.level) + " m=" + std::to_string(box.morton_index) +
                                  " local=1 ob=" + std::to_string(box.on_boundary) + " n=" + std::to_string(n) +
                                  " k=" + std::to_string(K) + " wave=-1" + tail.str());
            }
        }
        stats.id_store += std::chrono::duration<double>(clock::now() - ts).count();
        stats.id_boxes += count;
        c0 = c1;
    }
    heap.free(d_training);  // later launches are ordered after the sketches
    stats.host_id_boxes += static_cast<int64_t>(host_boxes.size());
    stats.ids += std::chrono::duration<double>(clock::now() - t0).count();
    return host_boxes;
}

// ---------------------------------------------------------------------------
// The tables of a level's device matvec (kept blocks in their host order per
// box): vector and compact skeleton offsets of the local boxes, their
// skeleton and redundant lists and T, and the sources of every block (local
// boxes, or remote ones in the ghost areas).
// ---------------------------------------------------------------------------
template<typename S, typename CoordType, typename DataType, typename BoxOf, typename NearOf, typename SourceOf,
         typename ColsOf>
void register_matvec_level(TreeLevel<CoordType, DataType>& level, H2MatvecLevel& lv, BoxOf box_of, NearOf near_of,
                           SourceOf source_of, ColsOf cols_of, const std::vector<const void*>& block_ptr,
                           bool symmetric, cudaStream_t stream) {
    const size_t nb = level.local_boxes.size();
    lv.active = true;
    lv.boxes.assign(nb, H2Box{});
    // offsets, and the lists and T packed into one block
    size_t bytes = 0;
    std::vector<size_t> off_skel(nb), off_red(nb), off_t(nb);
    for (size_t b = 0; b < nb; ++b) {
        const auto& box = level.local_boxes[b];
        H2Box& hb = lv.boxes[b];
        hb.vec = lv.points;
        hb.q = lv.q_points;
        hb.n = static_cast<int>(box.num_points);
        hb.k = static_cast<int>(box.skeleton_indices.size());
        hb.r = static_cast<int>(box.redundant_indices.size());
        lv.points += hb.n;
        lv.q_points += hb.k;
        lv.max_n = std::max(lv.max_n, hb.n);
        lv.max_k = std::max(lv.max_k, hb.k);
        lv.max_r = std::max(lv.max_r, hb.r);
        off_skel[b] = bytes; bytes = align_up(bytes + static_cast<size_t>(hb.k) * sizeof(int));
        off_red[b] = bytes;  bytes = align_up(bytes + static_cast<size_t>(hb.r) * sizeof(int));
        off_t[b] = bytes;
        if (hb.r > 0) {
            const auto& T = box.interpolation_matrix;
            if (T.rows != hb.k || T.cols != hb.r || T.lda != hb.k) {
                throw std::runtime_error("device matvec: unexpected T shape for box " + std::to_string(box.morton_index));
            }
            bytes = align_up(bytes + static_cast<size_t>(hb.k) * hb.r * sizeof(S));
        }
    }
    // blocks: coupling blocks of every box in order, then near blocks (they
    // were planned box by box, so each box's blocks are contiguous).  With a
    // symmetric kernel, the near block of local boxes t > s is kept once and
    // serves both through the partial vectors of their pair.
    std::unordered_map<int64_t, size_t> local_index;
    for (size_t b = 0; b < nb; ++b) local_index.emplace(level.local_boxes[b].morton_index, b);
    struct PairKey {
        int64_t t, s;
        bool operator==(const PairKey& o) const { return t == o.t && s == o.s; }
    };
    struct PairHash {
        size_t operator()(const PairKey& k) const { return std::hash<int64_t>()(k.t * 1000003 + k.s); }
    };
    std::unordered_map<PairKey, size_t, PairHash> pair_of;
    auto local_pair = [&](size_t i) {
        return symmetric && near_of(i) && local_index.count(source_of(i)) &&
               source_of(i) != level.local_boxes[box_of(i)].morton_index;
    };
    if (symmetric) {  // the pairs, from their kept blocks (t > s)
        for (size_t i = 0; i < block_ptr.size(); ++i) {
            if (!local_pair(i)) continue;
            const auto& t = level.local_boxes[box_of(i)];
            const int64_t sm = source_of(i);
            if (sm > t.morton_index) continue;
            const H2Box& tb = lv.boxes[box_of(i)];
            const H2Box& sb = lv.boxes[local_index.at(sm)];
            H2Pair pr{block_ptr[i], tb.n, sb.n, tb.vec, sb.vec, 0, 0};
            if (pr.K == nullptr) throw std::runtime_error("device matvec: kept near block missing");
            pr.pa = lv.partial_points;
            lv.partial_points += pr.rows;
            pr.pb = lv.partial_points;
            lv.partial_points += pr.cols;
            lv.max_pair_cols = std::max(lv.max_pair_cols, pr.cols);
            pair_of.emplace(PairKey{t.morton_index, sm}, lv.pairs.size());
            lv.pairs.push_back(pr);
        }
    }
    std::vector<int> ncoupling(nb, 0), nnear(nb, 0);
    for (int pass = 0; pass < 2; ++pass) {
        for (size_t i = 0; i < block_ptr.size(); ++i) {
            if (near_of(i) != (pass == 1)) continue;
            int64_t partial = -1;
            const void* K = block_ptr[i];
            if (local_pair(i)) {
                const int64_t tm = level.local_boxes[box_of(i)].morton_index, sm = source_of(i);
                const H2Pair& pr = lv.pairs.at(tm > sm ? pair_of.at(PairKey{tm, sm}) : pair_of.at(PairKey{sm, tm}));
                partial = tm > sm ? pr.pa : pr.pb;
                K = nullptr;
            } else if (K == nullptr) {
                throw std::runtime_error("device matvec: kept block missing");
            }
            lv.block_K.push_back(K);
            lv.block_cols.push_back(cols_of(i));
            lv.block_source.push_back(source_of(i));
            lv.block_partial.push_back(partial);
            ++(pass == 0 ? ncoupling : nnear)[box_of(i)];
            if (pass == 0) {
                lv.max_q_cols = std::max(lv.max_q_cols, cols_of(i));
            } else if (partial < 0) {
                lv.max_near_cols = std::max(lv.max_near_cols, cols_of(i));
            }
        }
        if (pass == 0) lv.ncoupling = static_cast<int>(lv.block_K.size());
    }
    int at_c = 0, at_n = lv.ncoupling;
    for (size_t b = 0; b < nb; ++b) {
        lv.boxes[b].block0 = at_c;
        lv.boxes[b].nblocks = ncoupling[b];
        lv.boxes[b].near0 = at_n;
        lv.boxes[b].nnear = nnear[b];
        at_c += ncoupling[b];
        at_n += nnear[b];
    }
    const size_t off_boxes = bytes;  bytes = align_up(bytes + nb * sizeof(H2Box));
    char* d = DeviceHeap::instance().alloc_resident(std::max<size_t>(bytes, 1));
    lv.allocations.push_back(d);
    std::vector<char> image(bytes, 0);
    for (size_t b = 0; b < nb; ++b) {
        const auto& box = level.local_boxes[b];
        H2Box& hb = lv.boxes[b];
        int* skel = reinterpret_cast<int*>(image.data() + off_skel[b]);
        for (int i = 0; i < hb.k; ++i) skel[i] = static_cast<int>(box.skeleton_indices[static_cast<size_t>(i)]);
        int* red = reinterpret_cast<int*>(image.data() + off_red[b]);
        for (int i = 0; i < hb.r; ++i) red[i] = static_cast<int>(box.redundant_indices[static_cast<size_t>(i)]);
        hb.skel = reinterpret_cast<const int*>(d + off_skel[b]);
        hb.red = reinterpret_cast<const int*>(d + off_red[b]);
        hb.T = nullptr;
        if (hb.r > 0) {
            std::memcpy(image.data() + off_t[b], box.interpolation_matrix.data.data(),
                        static_cast<size_t>(hb.k) * hb.r * sizeof(S));
            hb.T = d + off_t[b];
        }
    }
    std::memcpy(image.data() + off_boxes, lv.boxes.data(), nb * sizeof(H2Box));
    check_cuda(cudaMemcpyAsync(d, image.data(), bytes, cudaMemcpyHostToDevice, stream), "matvec tables");
    check_cuda(cudaStreamSynchronize(stream), "matvec tables");
    lv.d_boxes = reinterpret_cast<const H2Box*>(d + off_boxes);
    lv.bytes += static_cast<double>(bytes);
}

// ---------------------------------------------------------------------------
// Coupling blocks (sources[b]: the interaction list of local box b, as
// h2_interaction_list forms it) and, when `near`, the leaf near blocks of
// the local boxes of a level.
// ---------------------------------------------------------------------------
template<typename CoordType, typename DataType, typename KernelType>
void build_level_blocks(ParallelTree<CoordType, DataType>* tree, int level_number, KernelType* kernel,
                        const std::vector<std::vector<int64_t>>& sources, bool near, double tolerance = 0.0) {
    using S = typename DeviceScalar<DataType>::type;
    using clock = std::chrono::steady_clock;
    const auto t0 = clock::now();
    auto& stats = compression_stats();
    auto& level = tree->levels[static_cast<size_t>(level_number)];
    if (!level.is_process_active) return;
    Context& ctx = Context::instance();
    ctx.activate();
    cudaStream_t stream = ctx.stream();
    DeviceHeap& heap = DeviceHeap::instance();
    const Evaluator& evaluator = *evaluator_of(kernel->gpu_evaluator);
    const size_t nb = level.local_boxes.size();
    if (sources.size() != nb) throw std::runtime_error("build_level_blocks: one interaction list per local box expected");

    compression_detail::LevelPoints<CoordType, DataType> points;
    points.build(level, tree->dimension, stream);
    stats.bytes_up += points.bytes();

    // Every block: its box, rows (skeleton or all points of the target) and
    // columns (of the source), in the host's order per box.
    MetaBuilder& meta = pinned_pool().meta;
    meta.clear();
    std::unordered_map<int64_t, int64_t> skeleton_offset;  // morton -> int32 list in the image
    auto skeleton_list = [&](int64_t morton, const std::vector<int64_t>& skeleton) {
        auto it = skeleton_offset.find(morton);
        if (it != skeleton_offset.end()) return it->second;
        std::vector<int> list(skeleton.begin(), skeleton.end());
        const int64_t offset = static_cast<int64_t>(meta.append(list));
        skeleton_offset.emplace(morton, offset);
        return offset;
    };
    struct Block {
        size_t box;
        bool near;
        size_t index;  // in the box's block list
        int m, n;
        IndexList rows, cols;
        int64_t source;
    };
    std::vector<Block> blocks;
    for (size_t b = 0; b < nb; ++b) {
        auto& target = level.local_boxes[b];
        target.h2_interaction_blocks.clear();
        target.h2_near_blocks.clear();
        const auto* te = points.find(target.morton_index);
        const int kt = static_cast<int>(target.skeleton_indices.size());
        if (kt > 0) {
            std::vector<int64_t> kept;
            for (int64_t sm : sources[b]) {
                const auto* se = points.find(sm);
                if (se == nullptr) {
                    throw std::runtime_error("device compression: missing remote box " + std::to_string(sm));
                }
                if (se->skeleton->empty()) continue;  // (h2_box_global_indices is empty)
                kept.push_back(sm);
                blocks.push_back(Block{b, false, kept.size() - 1, kt, static_cast<int>(se->skeleton->size()),
                                       IndexList{skeleton_list(target.morton_index, target.skeleton_indices), te->slot},
                                       IndexList{skeleton_list(sm, *se->skeleton), se->slot}, sm});
            }
            target.h2_interaction_blocks.resize(kept.size());
            for (size_t j = 0; j < kept.size(); ++j) target.h2_interaction_blocks[j].source_morton = kept[j];
        }
        if (near && target.num_points > 0) {
            std::vector<int64_t> list = target.one_hop;
            list.push_back(target.morton_index);
            std::sort(list.begin(), list.end());
            list.erase(std::unique(list.begin(), list.end()), list.end());
            std::vector<int64_t> kept;
            for (int64_t sm : list) {
                const auto* se = points.find(sm);
                if (se == nullptr) throw std::runtime_error("device compression: missing near box " + std::to_string(sm));
                if (se->n == 0) continue;
                kept.push_back(sm);
                blocks.push_back(Block{b, true, kept.size() - 1, static_cast<int>(target.num_points), se->n,
                                       IndexList{-1, te->slot, nullptr}, IndexList{-1, se->slot, nullptr}, sm});
            }
            target.h2_near_blocks.resize(kept.size());
            for (size_t j = 0; j < kept.size(); ++j) target.h2_near_blocks[j].source_morton = kept[j];
        }
    }
    const size_t lists_end = meta.size();  // the skeleton lists stay in every chunk's image
    stats.blocks_plan += std::chrono::duration<double>(clock::now() - t0).count();

    // ---- chunks: evaluate on the device, copy to the host in the background;
    // for the device matvec, the chunks stay while the heap has room
    const auto td = clock::now();
    const size_t D = sizeof(S);
    auto copier = std::make_unique<HostCopier>(ctx.device());
    std::vector<char*> in_flight;
    DeviceMatvecStore& store = device_matvec_store();
    bool keep = store.building && !store.failed && level_number < static_cast<int>(store.levels.size());
    std::unordered_set<char*> keep_set;   // chunks retained for the matvec
    std::vector<char*> kept_done;         // ... whose host copies are complete
    std::vector<const void*> block_ptr(blocks.size(), nullptr);
    auto reclaim = [&](std::vector<char*>&& done) {
        for (char* p : done) {
            in_flight.erase(std::find(in_flight.begin(), in_flight.end(), p));
            if (keep_set.count(p)) {
                kept_done.push_back(p);
            } else {
                heap.free(p);
            }
        }
    };
    // this rank cannot keep everything: nothing is kept (the matvec runs on
    // the host on every rank, decided at the end of the compression)
    auto give_up = [&] {
        keep = false;
        store.failed = true;
        for (char* p : kept_done) heap.free(p);
        kept_done.clear();
        keep_set.clear();  // chunks still being copied are freed when released
        for (auto& lv : store.levels) {
            for (char* p : lv.allocations) heap.free(p);
            lv = H2MatvecLevel{};
        }
    };
    const double keep_limit = kMatvecKeepFraction * static_cast<double>(heap.capacity());
    // With an entry evaluator of a symmetric kernel, the near block of local
    // boxes t < s is not kept (the block of s, t serves both): such blocks
    // go in chunks of their own after the others, and those chunks only go
    // to the host.  A block or list evaluator keeps every block: its blocks
    // may be symmetric only approximately (the EMSURF example's near field,
    // to about 1e-6), and the host matvec applies each block as evaluated.
    // A nonsymmetric kernel keeps every block too.
    const bool symmetric = keep && near && evaluator.inline_entries() && kernel_symmetric(kernel, 0);
    std::vector<size_t> order(blocks.size());
    std::iota(order.begin(), order.end(), size_t{0});
    size_t split = blocks.size();  // order[0, split): blocks the matvec keeps
    if (symmetric) {
        auto kept = [&](const Block& bl) {
            if (!bl.near) return true;
            const int64_t tm = level.local_boxes[bl.box].morton_index;
            return bl.source == tm || level.find_local_box(bl.source) == nullptr || bl.source < tm;
        };
        auto mid = std::stable_partition(order.begin(), order.end(), [&](size_t i) { return kept(blocks[i]); });
        split = static_cast<size_t>(mid - order.begin());
        for (size_t i = split; i < order.size(); ++i) {
            if (blocks[order[i]].n > kH2PairMaxCols) throw std::runtime_error("device matvec: near block too wide");
        }
    }

    // ---- H2_compress_factors (core/h2_block_codec.hpp): the blocks not kept
    // as such.  A GPU entry evaluator: none evaluated here - the matvec
    // evaluates each chunk where it reads it (evaluated); otherwise they are
    // evaluated, compressed, and kept compressed on the device and the host
    // (compressed; without nvCOMP they stay raw).  A symmetric kernel only
    // (the transposed products read the blocks where they are stored), on
    // every rank and level alike.
    H2BlockStorage storage = H2BlockStorage::raw;
    if (tree->compress_h2_blocks && keep && kernel_symmetric(kernel, 0)) {
        if (evaluator.inline_entries() && !evaluator.collective()) {
            storage = H2BlockStorage::evaluated;
        } else if (factor_compression_built() && tolerance > 0.0) {
            storage = H2BlockStorage::compressed;
        }
    }
    if (storage != H2BlockStorage::raw) {
        if (store.storage != H2BlockStorage::raw && store.storage != storage) {
            throw std::logic_error("device compression: levels with different block storage");
        }
        store.storage = storage;
        if (storage == H2BlockStorage::evaluated) store.evaluator = kernel->gpu_evaluator;
        tree->h2_blocks_evaluated = storage == H2BlockStorage::evaluated;
        H2MatvecLevel& lv = store.levels[static_cast<size_t>(level_number)];
        // the host blocks: their shapes; the entries compressed below, or none
        for (const Block& bl : blocks) {
            auto& target = level.local_boxes[bl.box];
            auto& storage_m = bl.near ? target.h2_near_blocks[bl.index].matrix : target.h2_interaction_blocks[bl.index].matrix;
            storage_m.data.clear();
            storage_m.rows = bl.m;
            storage_m.cols = bl.n;
            storage_m.lda = bl.m;
            storage_m.format = MatrixStorage<DataType>::FULL;
            (bl.near ? stats.near_blocks : stats.interaction_blocks) += 1;
        }
        // The chunks: the coupling blocks of consecutive boxes, the pairs'
        // blocks, the other near blocks of consecutive boxes (each launch
        // group's), at most kChunk bytes unless one box (or pair) alone takes
        // more; each chunk's blocks from the scratch's start.
        constexpr size_t kChunk = size_t{256} << 20;
        const size_t D = sizeof(S);
        std::vector<char> kept_block(blocks.size(), 0);
        for (size_t o = 0; o < split; ++o) kept_block[order[o]] = 1;
        std::unordered_map<int64_t, size_t> local_index;
        for (size_t b = 0; b < nb; ++b) local_index.emplace(level.local_boxes[b].morton_index, b);
        auto local_pair = [&](size_t i) {   // (register_matvec_level's rule)
            return symmetric && blocks[i].near && local_index.count(blocks[i].source) &&
                   blocks[i].source != level.local_boxes[blocks[i].box].morton_index;
        };
        std::vector<int64_t> mat_of(blocks.size(), -1);
        std::vector<const void*> block_ptr(blocks.size(), nullptr);
        // per box, its blocks in the matvec's order (register_matvec_level:
        // index order), all of them: the near lists hold the pairs' partial
        // references too, which need nothing put into the scratch
        std::vector<std::vector<size_t>> coupling_of(nb), near_of(nb);
        std::vector<size_t> pair_blocks;
        for (size_t i = 0; i < blocks.size(); ++i) {
            if (!blocks[i].near) {
                coupling_of[blocks[i].box].push_back(i);
            } else {
                near_of[blocks[i].box].push_back(i);
                if (kept_block[i] && local_pair(i) &&
                    blocks[i].source < level.local_boxes[blocks[i].box].morton_index) {
                    pair_blocks.push_back(i);
                }
            }
        }
        auto materialized_here = [&](size_t i) { return kept_block[i] && !(blocks[i].near && local_pair(i)); };
        size_t scratch_need = 0;
        auto add_chunks = [&](int phase, size_t count, auto&& items_of) {
            size_t at = 0;
            H2MatChunk c;
            c.phase = phase;
            c.i0 = 0;
            auto close = [&](size_t end) {
                c.i1 = static_cast<int>(end);
                c.bytes = at;
                scratch_need = std::max(scratch_need, at);
                lv.mat_chunks.push_back(std::move(c));
                c = H2MatChunk{};
                c.phase = phase;
                c.i0 = static_cast<int>(end);
                at = 0;
            };
            for (size_t u = 0; u < count; ++u) {
                size_t need = 0;
                for (size_t i : items_of(u)) need += align_up(static_cast<size_t>(blocks[i].m) * blocks[i].n * D);
                if (at > 0 && at + need > kChunk) close(u);
                for (size_t i : items_of(u)) {
                    H2MatBlock mb;
                    mb.off = at;
                    mb.m = blocks[i].m;
                    mb.n = blocks[i].n;
                    mb.rows = blocks[i].rows;
                    mb.cols = blocks[i].cols;
                    mat_of[i] = static_cast<int64_t>(lv.mat_blocks.size());
                    c.blocks.push_back(lv.mat_blocks.size());
                    lv.mat_blocks.push_back(std::move(mb));
                    block_ptr[i] = reinterpret_cast<const void*>(static_cast<uintptr_t>(at + 1));  // the commit points it
                    at += align_up(static_cast<size_t>(blocks[i].m) * blocks[i].n * D);
                }
            }
            if (count > 0) close(count);
        };
        // phases 0 and 2: K chunks, chunk c the c-th slice (by bytes) of every
        // box's list, so that each launch runs every box of the level
        auto sliced_chunks = [&](int phase, const std::vector<std::vector<size_t>>& list_of) {
            auto bytes_of = [&](size_t i) {
                return materialized_here(i) ? align_up(static_cast<size_t>(blocks[i].m) * blocks[i].n * D) : size_t{0};
            };
            size_t total = 0, any = 0;
            for (const auto& list : list_of) {
                any += list.size();
                for (size_t i : list) total += bytes_of(i);
            }
            if (any == 0) return;
            const size_t k = std::max<size_t>(1, (total + kChunk - 1) / kChunk);
            std::vector<H2MatChunk> chunks(k);
            std::vector<size_t> at(k, 0);
            for (size_t b = 0; b < list_of.size(); ++b) {
                const auto& list = list_of[b];
                if (list.empty()) continue;
                size_t box_bytes = 0;
                for (size_t i : list) box_bytes += bytes_of(i);
                // slice c: the blocks whose bytes before them fall in [c, c + 1) * box_bytes / k
                size_t before = 0, j = 0;
                for (size_t c = 0; c < k; ++c) {
                    const size_t first = j;
                    while (j < list.size() &&
                           (c + 1 == k || static_cast<double>(before) < static_cast<double>(box_bytes) * (c + 1) / k)) {
                        const size_t i = list[j];
                        if (materialized_here(i)) {
                            H2MatBlock mb;
                            mb.off = at[c];
                            mb.m = blocks[i].m;
                            mb.n = blocks[i].n;
                            mb.rows = blocks[i].rows;
                            mb.cols = blocks[i].cols;
                            mat_of[i] = static_cast<int64_t>(lv.mat_blocks.size());
                            chunks[c].blocks.push_back(lv.mat_blocks.size());
                            lv.mat_blocks.push_back(std::move(mb));
                            block_ptr[i] = reinterpret_cast<const void*>(static_cast<uintptr_t>(at[c] + 1));
                            at[c] += bytes_of(i);
                        }
                        before += bytes_of(i);
                        ++j;
                    }
                    if (j > first) {
                        chunks[c].slice_box.push_back(static_cast<int>(b));
                        chunks[c].slice_first.push_back(static_cast<int>(first));
                        chunks[c].slice_count.push_back(static_cast<int>(j - first));
                    }
                }
            }
            for (size_t c = 0; c < k; ++c) {
                chunks[c].phase = phase;
                chunks[c].bytes = at[c];
                scratch_need = std::max(scratch_need, at[c]);
                if (!chunks[c].slice_box.empty()) lv.mat_chunks.push_back(std::move(chunks[c]));
            }
        };
        sliced_chunks(0, coupling_of);
        if (near) {
            std::vector<std::vector<size_t>> one(pair_blocks.size());
            for (size_t p = 0; p < pair_blocks.size(); ++p) one[p] = {pair_blocks[p]};
            add_chunks(1, pair_blocks.size(), [&](size_t p) -> const std::vector<size_t>& { return one[p]; });
            sliced_chunks(2, near_of);
        }
        if (storage == H2BlockStorage::evaluated) {
            // the lists the items index, and the level's points, kept
            char* d_lists = heap.alloc_resident(std::max<size_t>(lists_end, 1));
            if (lists_end > 0) {
                check_cuda(cudaMemcpyAsync(d_lists, meta.host(0), lists_end, cudaMemcpyHostToDevice, stream),
                           "matvec lists");
            }
            lv.allocations.push_back(d_lists);
            lv.d_lists = d_lists;
            lv.point_table = points.detach(lv.allocations);
            lv.bytes += static_cast<double>(lists_end) + points.bytes();
        }
        if (storage == H2BlockStorage::compressed) {
            // every block evaluated a chunk at a time and compressed: the
            // packed chunks kept on the device (the kept blocks) and copied to
            // the host blocks (all of them)
            const size_t budget = compression_detail::chunk_budget();
            WaveXnrCompressor<S> compressor(heap);
            DeviceBuffer meta_device;
            std::vector<char> lists_image(meta.host(0), meta.host(0) + lists_end);
            for (size_t c0 = 0; c0 < blocks.size();) {
                size_t c1 = c0, bytes = 0;
                while (c1 < blocks.size() &&
                       (c1 == c0 || bytes + align_up(static_cast<size_t>(blocks[c1].m) * blocks[c1].n * D) <= budget)) {
                    bytes += align_up(static_cast<size_t>(blocks[c1].m) * blocks[c1].n * D);
                    ++c1;
                }
                char* out = heap.alloc(std::max<size_t>(bytes, 1));
                meta.clear();
                (void)meta.append(lists_image.data(), lists_image.size());
                std::vector<EvalItemT<S>> evals;
                std::vector<const S*> srcs;
                std::vector<size_t> elems;
                int max_m = 0, max_n = 0;
                size_t at = 0;
                for (size_t i = c0; i < c1; ++i) {
                    const Block& bl = blocks[i];
                    evals.push_back(EvalItemT<S>{reinterpret_cast<S*>(out + at), bl.m, bl.m, bl.n, bl.rows, bl.cols});
                    srcs.push_back(reinterpret_cast<const S*>(out + at));
                    elems.push_back(static_cast<size_t>(bl.m) * bl.n);
                    max_m = std::max(max_m, bl.m);
                    max_n = std::max(max_n, bl.n);
                    at += align_up(static_cast<size_t>(bl.m) * bl.n * D);
                }
                const size_t off_evals = meta.append(evals);
                char* md = meta.upload(meta_device, stream);
                stats.bytes_up += static_cast<double>(meta.size());
                evaluator.eval<S>(evals, reinterpret_cast<const EvalItemT<S>*>(md + off_evals), max_m, max_n, md,
                                  points.table(), stream);
                std::vector<CompressedXnr> comp;
                if (!compressor.compress(srcs, elems, tolerance * kH2BlockToleranceFraction, comp, stream)) {
                    throw std::runtime_error("device compression: compressing the blocks failed (no room for the "
                                             "compressor's staging)");
                }
                const auto& cks = compressor.chunks();
                size_t packed = 0;
                for (const auto& cb : comp) {
                    for (size_t k = 0; k < cb.nchunks; ++k) packed += cks[cb.chunk0 + k].stride;
                }
                // the kept blocks' chunks into one device run; every block's to the host
                char* run = heap.alloc_resident(std::max<size_t>(packed, 1));
                lv.allocations.push_back(run);
                std::vector<CopySpan> spans;
                int64_t max_words = 0;
                size_t run_at = 0;
                std::vector<size_t> block_at(c1 - c0);
                for (size_t i = c0; i < c1; ++i) {
                    const auto& cb = comp[i - c0];
                    block_at[i - c0] = run_at;
                    for (size_t k = 0; k < cb.nchunks; ++k) {
                        const auto& ck = cks[cb.chunk0 + k];
                        spans.push_back(CopySpan{compressor.staging() + ck.offset, run + run_at,
                                                 static_cast<int64_t>(ck.stride / 4)});
                        max_words = std::max(max_words, static_cast<int64_t>(ck.stride / 4));
                        run_at += ck.stride;
                    }
                }
                if (!spans.empty()) {
                    DeviceBuffer span_device;
                    auto* d_spans = static_cast<CopySpan*>(span_device.reserve(spans.size() * sizeof(CopySpan)));
                    check_cuda(cudaMemcpyAsync(d_spans, spans.data(), spans.size() * sizeof(CopySpan),
                                               cudaMemcpyHostToDevice, stream), "compressed blocks");
                    launch_copy_spans(d_spans, static_cast<int>(spans.size()), max_words, stream);
                    check_cuda(cudaStreamSynchronize(stream), "compressed blocks");
                }
                std::vector<char> host_run(run_at);
                if (run_at > 0) check_cuda(cudaMemcpy(host_run.data(), run, run_at, cudaMemcpyDeviceToHost), "compressed blocks");
                for (size_t i = c0; i < c1; ++i) {
                    const Block& bl = blocks[i];
                    const auto& cb = comp[i - c0];
                    auto& target = level.local_boxes[bl.box];
                    auto& hb = bl.near ? target.h2_near_blocks[bl.index] : target.h2_interaction_blocks[bl.index];
                    size_t len = 0;
                    hb.strides.clear();
                    for (size_t k = 0; k < cb.nchunks; ++k) {
                        hb.strides.push_back(static_cast<uint32_t>(cks[cb.chunk0 + k].stride));
                        len += cks[cb.chunk0 + k].stride;
                    }
                    hb.packed.assign(host_run.data() + block_at[i - c0], host_run.data() + block_at[i - c0] + len);
                    if (mat_of[i] >= 0) {
                        H2MatBlock& mb = lv.mat_blocks[static_cast<size_t>(mat_of[i])];
                        mb.packed = run + block_at[i - c0];
                        mb.strides = hb.strides;
                    }
                }
                lv.bytes += static_cast<double>(run_at);
                stats.bytes_down += static_cast<double>(run_at);
                compressor.release();
                heap.free(out);
                c0 = c1;
            }
        }
        register_matvec_level<S>(level, lv, [&](size_t i) { return blocks[i].box; },
                                 [&](size_t i) { return blocks[i].near; }, [&](size_t i) { return blocks[i].source; },
                                 [&](size_t i) { return blocks[i].n; }, block_ptr, symmetric, stream);
        store.scratch_bytes = std::max(store.scratch_bytes, scratch_need);
        stats.heap_peak = std::max(stats.heap_peak, heap.peak());
        stats.blocks_device += std::chrono::duration<double>(clock::now() - td).count();
        stats.blocks += std::chrono::duration<double>(clock::now() - t0).count();
        return;
    }
    const size_t budget = compression_detail::chunk_budget();
    DeviceBuffer meta_device;
    std::vector<char> lists_image(meta.host(0), meta.host(0) + lists_end);
    for (size_t c0 = 0; c0 < blocks.size();) {
        size_t c1 = c0, bytes = 0;
        const size_t limit = c0 < split ? split : blocks.size();  // a chunk is kept or not as a whole
        while (c1 < limit && (c1 == c0 || bytes + align_up(static_cast<size_t>(blocks[order[c1]].m) *
                                                           blocks[order[c1]].n * D) <= budget)) {
            bytes += align_up(static_cast<size_t>(blocks[order[c1]].m) * blocks[order[c1]].n * D);
            ++c1;
        }
        const bool keep_chunk = keep && c0 < split;
        reclaim(copier->take_finished());
        if (keep_chunk && static_cast<double>(heap.used() + bytes) > keep_limit) give_up();
        char* out = heap.try_alloc(std::max<size_t>(bytes, 1));
        while (out == nullptr && !in_flight.empty()) {  // wait for earlier chunks' host copies
            const auto tw = clock::now();
            reclaim(copier->wait_released());
            stats.blocks_wait += std::chrono::duration<double>(clock::now() - tw).count();
            out = heap.try_alloc(std::max<size_t>(bytes, 1));
        }
        if (out == nullptr && keep) {  // the kept blocks take the room: keep none
            give_up();
            out = heap.try_alloc(std::max<size_t>(bytes, 1));
        }
        if (out == nullptr) out = heap.alloc(std::max<size_t>(bytes, 1));
        in_flight.push_back(out);
        if (keep && keep_chunk) keep_set.insert(out);

        meta.clear();
        (void)meta.append(lists_image.data(), lists_image.size());
        std::vector<EvalItemT<S>> evals;
        HostCopier::Job job;
        job.device = out;
        job.bytes = bytes;
        struct Shape { MatrixStorage<DataType>* m; int rows, cols; };
        auto shapes = std::make_shared<std::vector<Shape>>();
        int max_m = 0, max_n = 0;
        size_t at = 0;
        for (size_t o = c0; o < c1; ++o) {
            const size_t i = order[o];
            const Block& bl = blocks[i];
            auto& target = level.local_boxes[bl.box];
            auto& storage = bl.near ? target.h2_near_blocks[bl.index].matrix : target.h2_interaction_blocks[bl.index].matrix;
            evals.push_back(EvalItemT<S>{reinterpret_cast<S*>(out + at), bl.m, bl.m, bl.n, bl.rows, bl.cols});
            if (keep_chunk) block_ptr[i] = out + at;
            job.segments.push_back(HostCopier::Segment{&storage.data, nullptr, at, static_cast<size_t>(bl.m) * bl.n * D});
            shapes->push_back(Shape{&storage, bl.m, bl.n});
            max_m = std::max(max_m, bl.m);
            max_n = std::max(max_n, bl.n);
            at += align_up(static_cast<size_t>(bl.m) * bl.n * D);
            (bl.near ? stats.near_blocks : stats.interaction_blocks) += 1;
        }
        {
            const size_t off_evals = meta.append(evals);
            char* md = meta.upload(meta_device, stream);
            stats.bytes_up += static_cast<double>(meta.size());
            evaluator.eval<S>(evals, reinterpret_cast<const EvalItemT<S>*>(md + off_evals), max_m, max_n, md,
                              points.table(), stream);
        }
        check_cuda(cudaEventCreateWithFlags(&job.ready, cudaEventDisableTiming), "cudaEventCreate");
        check_cuda(cudaEventRecord(job.ready, stream), "cudaEventRecord");
        job.finalize = [shapes] {
            for (const Shape& s : *shapes) {
                s.m->rows = s.rows;
                s.m->cols = s.cols;
                s.m->lda = s.rows;
                s.m->format = MatrixStorage<DataType>::FULL;
            }
        };
        copier->submit(std::move(job));
        stats.heap_peak = std::max(stats.heap_peak, heap.peak());
        c0 = c1;
    }
    {
        const auto tw = clock::now();
        reclaim(copier->wait_all());
        stats.blocks_wait += std::chrono::duration<double>(clock::now() - tw).count();
    }
    stats.bytes_down += copier->bytes();
    copier.reset();
    for (char* p : in_flight) heap.free(p);
    if (keep) {
        H2MatvecLevel& lv = store.levels[static_cast<size_t>(level_number)];
        lv.allocations = std::move(kept_done);
        for (size_t o = 0; o < split; ++o) lv.bytes += static_cast<double>(blocks[order[o]].m) * blocks[order[o]].n * D;
        register_matvec_level<S>(level, lv, [&](size_t i) { return blocks[i].box; },
                                 [&](size_t i) { return blocks[i].near; }, [&](size_t i) { return blocks[i].source; },
                                 [&](size_t i) { return blocks[i].n; }, block_ptr, symmetric, stream);
        stats.heap_peak = std::max(stats.heap_peak, heap.peak());
    }
    stats.blocks_device += std::chrono::duration<double>(clock::now() - td).count();
    stats.blocks += std::chrono::duration<double>(clock::now() - t0).count();
}

}  // namespace gpu
}  // namespace fmm

#endif  // H2_HAVE_GPU
