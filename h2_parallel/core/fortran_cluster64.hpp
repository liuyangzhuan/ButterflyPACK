#pragma once

// ButterflyPACK's Cluster_partition (SRC/BPACK_structure.f90) for formats 1, 2,
// 3 and 5, computed by the ranks holding the points instead of rank 0 holding
// them all (c_bpack_construct_init_distributed64).
//
// The Fortran, on rank 0, for each level 0 .. Maxlevel and each group g of it
// (its points in the order the parent level left them):
//   - center: the mean of the points (summed in that order); radius: the
//     largest distance to it; center_edge: the first point at that distance;
//   - a key per point: natural (0) its position; CKD (1) its coordinate along
//     the longest side of the group's bounding box; TM (2, the default) its
//     squared distance to center_edge;
//   - quick_sort by key, ascending; below Maxlevel, the first
//     int((head+tail)/2)-head+1 points are child 2g, the rest child 2g+1.
// The group ranges (head, tail) are the halvings of 1..N: they do not depend
// on the points.  Neither do the ranks' final ranges of the tree order (the
// format's structuring sets them; the Fortran's plan gives them), so here
// each point is sent, level by level, towards the ranks whose final range
// meets its group's range, in the counts those ranges take:
//   - a group inside one rank's range is clustered there, as the Fortran
//     does (same order of summation: its points sorted by the parent's key,
//     then id);
//   - a group shared by several ranks: center by an all-reduce, center_edge
//     by a max-location, the split by a distributed selection of the k-th
//     smallest key (64 bisection rounds on the key's bits, then on the ids
//     among equal keys); then each child's points go to the child's ranks.
// With distinct keys the tree is the Fortran's; on equal keys (lattices) the
// order of the ties can differ from quick_sort's (not a stable sort), which
// gives a different but equally valid tree.  The centers of shared groups are
// sums in another order, so they can differ in the last bits.

#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace butterfly {

struct FortranClusterInput {
  MPI_Comm comm = MPI_COMM_NULL;
  int64_t n = 0;          // points, < 2^31
  int dimension = 0;      // 0: no coordinates (natural order only)
  int sort = 2;           // xyzsort: 0 natural, 1 CKD, 2 TM
  int maxlevel = 0;
  std::vector<int64_t> starts, ends;  // per rank: its final range (start > end: none)
  int64_t input_count = 0;
  const int64_t* input_ids = nullptr;       // 1-based global ids
  const double* input_coordinates = nullptr;  // point-major
};

struct FortranClusterResult {
  // this rank's range of the tree order, in order
  std::vector<int64_t> ids;
  std::vector<double> coordinates;  // point-major
  std::vector<int> origin_rank;     // the input owner of each
  std::vector<int64_t> origin_index;  // its index in that owner's input
  // every group's geometry, replicated (group g at g-1; centers dimension per
  // group; boundaries the CKD dimension, 1-based, and separator)
  std::vector<double> centers, radii, boundaries;
};

namespace fortran_cluster_detail {

inline uint64_t order_bits(double d) {
  uint64_t u = 0;
  std::memcpy(&u, &d, sizeof(u));
  return (u >> 63) != 0 ? ~u : (u | 0x8000000000000000ULL);
}

// the candidates for a shared group's center_edge: [radius, parent key, id,
// coordinates]; the larger radius wins, then the smaller parent key, then the
// smaller id (the Fortran's first point at the largest radius)
inline void farthest_op(void* in, void* inout, int* len, MPI_Datatype* type) {
  int bytes = 0;
  MPI_Type_size(*type, &bytes);
  const int width = bytes / static_cast<int>(sizeof(double));
  const double* a = static_cast<const double*>(in);
  double* b = static_cast<double*>(inout);
  for (int i = 0; i < *len; ++i, a += width, b += width) {
    bool take = a[0] > b[0];
    if (a[0] == b[0]) take = a[1] < b[1] || (a[1] == b[1] && a[2] < b[2]);
    if (take) std::copy(a, a + width, b);
  }
}

}  // namespace fortran_cluster_detail

class FortranCluster {
 public:
  explicit FortranCluster(const FortranClusterInput& in) : in_(in) {}

  FortranClusterResult run() {
    setup();
    distribute_by_id();
    for (int level = 0; level <= in_.maxlevel; ++level) cluster_level(level);
    return finish();
  }

 private:
  // record fields (doubles; the integers are below 2^53)
  int X() const { return 0; }
  int KEY() const { return dim_; }
  int PKEY() const { return dim_ + 1; }
  int ID() const { return dim_ + 2; }
  int ORANK() const { return dim_ + 3; }
  int OINDEX() const { return dim_ + 4; }
  int GROUP() const { return dim_ + 5; }

  double* rec(int64_t i) { return records_.data() + i * stride_; }
  const double* rec(int64_t i) const { return records_.data() + i * stride_; }
  int64_t count() const { return static_cast<int64_t>(records_.size()) / stride_; }

  void fail(const std::string& what) const {
    throw std::runtime_error("c_bpack_construct_init_distributed64 (clustering): " + what);
  }

  void setup() {
    MPI_Comm_rank(in_.comm, &rank_);
    MPI_Comm_size(in_.comm, &size_);
    dim_ = in_.dimension;
    stride_ = dim_ + 6;
    if (static_cast<int>(in_.starts.size()) != size_ || static_cast<int>(in_.ends.size()) != size_) {
      fail("a range per rank is needed");
    }
    if (in_.sort < 0 || in_.sort > 2) fail("xyzsort must be 0 (natural), 1 (CKD) or 2 (TM)");
    if (dim_ == 0 && in_.sort != 0) fail("without coordinates only the natural order (xyzsort 0) clusters");
    // the group ranges, as BPACK_Tree_Group_Ranges
    const int64_t groups = (int64_t{1} << (in_.maxlevel + 1)) - 1;
    heads_.assign(static_cast<size_t>(groups + 1), 0);
    tails_.assign(static_cast<size_t>(groups + 1), 0);
    heads_[1] = 1;
    tails_[1] = in_.n;
    for (int64_t g = 1; g < (int64_t{1} << in_.maxlevel); ++g) {
      if (tails_[g] == heads_[g]) fail("detected zero-sized group, try larger leafsizes or smaller MPI counts");
      heads_[2 * g] = heads_[g];
      tails_[2 * g] = (heads_[g] + tails_[g]) / 2;
      heads_[2 * g + 1] = tails_[2 * g] + 1;
      tails_[2 * g + 1] = tails_[g];
    }
    // the ranks with indices, by their first; they must partition 1..n
    for (int p = 0; p < size_; ++p) {
      if (in_.starts[p] <= in_.ends[p]) by_start_.push_back(p);
    }
    std::sort(by_start_.begin(), by_start_.end(),
              [&](int a, int b) { return in_.starts[a] < in_.starts[b]; });
    int64_t next = 1;
    for (int p : by_start_) {
      if (in_.starts[p] != next) fail("the ranks' ranges do not partition the tree order");
      next = in_.ends[p] + 1;
    }
    if (next != in_.n + 1) fail("the ranks' ranges do not cover the tree order");
    quota_ = std::max<int64_t>(0, in_.ends[rank_] - in_.starts[rank_] + 1);
    centers_.assign(static_cast<size_t>(groups) * dim_, 0.0);
    radii_.assign(static_cast<size_t>(dim_ > 0 ? groups : 0), 0.0);
    boundaries_.assign(static_cast<size_t>(2 * groups), 0.0);
    sort_dim_.assign(static_cast<size_t>(in_.sort == 1 ? groups + 1 : 0), 0);
  }

  int owner(int64_t position) const {
    auto it = std::upper_bound(by_start_.begin(), by_start_.end(), position,
                               [&](int64_t value, int p) { return value < in_.starts[p]; });
    return *(it - 1);
  }
  int64_t group_at(int level, int64_t position) const {
    int64_t g = 1;
    for (int l = 0; l < level; ++l) g = position <= tails_[2 * g] ? 2 * g : 2 * g + 1;
    return g;
  }

  // the groups of a level that span several ranks (each contains a boundary
  // between two ranks' ranges), ascending: the same list on every rank
  std::vector<int64_t> shared_groups(int level) const {
    std::vector<int64_t> list;
    for (size_t k = 1; k < by_start_.size(); ++k) {
      const int64_t b = in_.starts[by_start_[k]];
      const int64_t g = group_at(level, b);
      if (heads_[g] < b) list.push_back(g);
    }
    std::sort(list.begin(), list.end());
    list.erase(std::unique(list.begin(), list.end()), list.end());
    return list;
  }

  // moves the records to send[i] (a rank per record)
  void exchange(const std::vector<int>& target) {
    const int64_t n = count();
    std::vector<int> send_counts(size_, 0), recv_counts(size_, 0);
    for (int64_t i = 0; i < n; ++i) ++send_counts[target[i]];
    MPI_Alltoall(send_counts.data(), 1, MPI_INT, recv_counts.data(), 1, MPI_INT, in_.comm);
    std::vector<int> send_displs(size_, 0), recv_displs(size_, 0);
    int64_t total_send = 0, total_recv = 0;
    for (int p = 0; p < size_; ++p) {
      send_displs[p] = static_cast<int>(total_send);
      recv_displs[p] = static_cast<int>(total_recv);
      total_send += send_counts[p];
      total_recv += recv_counts[p];
      if (total_send > std::numeric_limits<int>::max() || total_recv > std::numeric_limits<int>::max()) {
        fail("more than 2^31 - 1 points on one rank");
      }
    }
    std::vector<double> send(static_cast<size_t>(n) * stride_);
    {
      std::vector<int> fill = send_displs;
      for (int64_t i = 0; i < n; ++i) {
        const int slot = fill[target[i]]++;
        std::copy_n(rec(i), stride_, send.data() + static_cast<size_t>(slot) * stride_);
      }
    }
    std::vector<double>().swap(records_);
    records_.assign(static_cast<size_t>(total_recv) * stride_, 0.0);
    MPI_Datatype record;
    MPI_Type_contiguous(stride_, MPI_DOUBLE, &record);
    MPI_Type_commit(&record);
    MPI_Alltoallv(send.data(), send_counts.data(), send_displs.data(), record, records_.data(),
                  recv_counts.data(), recv_displs.data(), record, in_.comm);
    MPI_Type_free(&record);
  }

  // each point to the owner of the position equal to its id: every rank then
  // holds as many points as its range, and the ids are checked to be a
  // permutation of 1..n
  void distribute_by_id() {
    const int64_t n = in_.input_count;
    records_.assign(static_cast<size_t>(n) * stride_, 0.0);
    std::vector<int> target(static_cast<size_t>(n));
    int bad = 0;
    for (int64_t k = 0; k < n; ++k) {
      const int64_t id = in_.input_ids[k];
      double* r = rec(k);
      if (dim_ > 0) std::copy_n(in_.input_coordinates + k * dim_, dim_, r + X());
      r[ID()] = static_cast<double>(id);
      r[ORANK()] = rank_;
      r[OINDEX()] = static_cast<double>(k);
      r[GROUP()] = 1;
      if (id < 1 || id > in_.n) {
        bad = 1;
        target[k] = rank_;
      } else {
        target[k] = owner(id);
      }
    }
    MPI_Allreduce(MPI_IN_PLACE, &bad, 1, MPI_INT, MPI_MAX, in_.comm);
    if (bad) fail("a global id outside [1, N_global]");
    exchange(target);
    // exactly the ids start..end, once each
    std::vector<int64_t> ids(static_cast<size_t>(count()));
    for (int64_t i = 0; i < count(); ++i) ids[i] = static_cast<int64_t>(rec(i)[ID()]);
    std::sort(ids.begin(), ids.end());
    bad = static_cast<int64_t>(ids.size()) != quota_;
    for (size_t i = 0; !bad && i < ids.size(); ++i) bad = ids[i] != in_.starts[rank_] + static_cast<int64_t>(i);
    MPI_Allreduce(MPI_IN_PLACE, &bad, 1, MPI_INT, MPI_MAX, in_.comm);
    if (bad) fail("the global IDs are not a permutation of [1, N_global]");
  }

  // the local records by group, then parent key, then id (the Fortran's order
  // of a group's points); returns the runs of equal group
  struct Run {
    int64_t group, begin, end;
  };
  std::vector<Run> sort_into_runs() {
    const int64_t n = count();
    std::vector<int64_t> order(static_cast<size_t>(n));
    std::iota(order.begin(), order.end(), 0);
    const int g = GROUP(), pk = PKEY(), id = ID();
    std::sort(order.begin(), order.end(), [&](int64_t a, int64_t b) {
      const double* ra = rec(a);
      const double* rb = rec(b);
      if (ra[g] != rb[g]) return ra[g] < rb[g];
      const uint64_t ka = fortran_cluster_detail::order_bits(ra[pk]);
      const uint64_t kb = fortran_cluster_detail::order_bits(rb[pk]);
      if (ka != kb) return ka < kb;
      return ra[id] < rb[id];
    });
    std::vector<double> sorted(records_.size());
    for (int64_t i = 0; i < n; ++i) std::copy_n(rec(order[i]), stride_, sorted.data() + i * stride_);
    records_.swap(sorted);
    std::vector<Run> runs;
    for (int64_t i = 0; i < n;) {
      int64_t j = i + 1;
      while (j < n && rec(j)[g] == rec(i)[g]) ++j;
      runs.push_back({static_cast<int64_t>(rec(i)[g]), i, j});
      i = j;
    }
    return runs;
  }

  int64_t slot_of(const std::vector<int64_t>& list, int64_t g) const {
    auto it = std::lower_bound(list.begin(), list.end(), g);
    return (it != list.end() && *it == g) ? static_cast<int64_t>(it - list.begin()) : -1;
  }

  void cluster_level(int level) {
    using fortran_cluster_detail::order_bits;
    const std::vector<int64_t> sharedg = shared_groups(level);
    const int64_t S = static_cast<int64_t>(sharedg.size());
    std::vector<Run> runs = sort_into_runs();
    if (count() != quota_) fail("a rank does not hold its share of the points");
    const bool leaf = level == in_.maxlevel;
    // every run is one group of this level; shared[r] its slot or -1
    std::vector<int64_t> slot(runs.size());
    for (size_t r = 0; r < runs.size(); ++r) {
      slot[r] = slot_of(sharedg, runs[r].group);
      if (slot[r] < 0 && runs[r].end - runs[r].begin != tails_[runs[r].group] - heads_[runs[r].group] + 1) {
        fail("a group held by one rank is incomplete");
      }
      if (leaf && slot[r] >= 0) fail("a leaf spans several ranks");
    }
    std::vector<double> center(runs.size() * static_cast<size_t>(dim_), 0.0);
    std::vector<double> edge(runs.size() * static_cast<size_t>(dim_), 0.0);  // center_edge's point
    std::vector<int> sort_dim(runs.size(), 0);                                // CKD (0-based)
    if (dim_ > 0) {
      // centers
      std::vector<double> sums(static_cast<size_t>(S) * dim_, 0.0);
      for (size_t r = 0; r < runs.size(); ++r) {
        double* c = center.data() + r * dim_;
        for (int64_t i = runs[r].begin; i < runs[r].end; ++i) {
          for (int d = 0; d < dim_; ++d) c[d] += rec(i)[X() + d];
        }
        if (slot[r] >= 0) std::copy_n(c, dim_, sums.data() + slot[r] * dim_);
      }
      if (S > 0) MPI_Allreduce(MPI_IN_PLACE, sums.data(), static_cast<int>(S * dim_), MPI_DOUBLE, MPI_SUM, in_.comm);
      for (size_t r = 0; r < runs.size(); ++r) {
        double* c = center.data() + r * dim_;
        if (slot[r] >= 0) std::copy_n(sums.data() + slot[r] * dim_, dim_, c);
        const double size = static_cast<double>(tails_[runs[r].group] - heads_[runs[r].group] + 1);
        for (int d = 0; d < dim_; ++d) c[d] = c[d] / size;
      }
      // radius and center_edge: the first point at the largest distance
      const int width = dim_ + 3;
      std::vector<double> cand(static_cast<size_t>(S) * width, 0.0);
      for (int64_t s = 0; s < S; ++s) cand[s * width] = -1.0;
      std::vector<double> radius(runs.size(), 0.0);
      for (size_t r = 0; r < runs.size(); ++r) {
        const double* c = center.data() + r * dim_;
        double best = 0.0;
        int64_t best_i = runs[r].begin;
        for (int64_t i = runs[r].begin; i < runs[r].end; ++i) {
          double dist = 0;
          for (int d = 0; d < dim_; ++d) dist = dist + (rec(i)[X() + d] - c[d]) * (rec(i)[X() + d] - c[d]);
          dist = std::sqrt(dist);
          if (dist > best) {
            best = dist;
            best_i = i;
          }
        }
        // (the Fortran starts at radiusmax 0 and takes a point only when
        // strictly farther: all at distance 0 leave center_edge unset; the
        // first point stands in, as every key is then the same)
        radius[r] = best;
        std::copy_n(rec(best_i) + X(), dim_, edge.data() + r * dim_);
        if (slot[r] >= 0) {
          double* w = cand.data() + slot[r] * width;
          w[0] = best;
          w[1] = rec(best_i)[PKEY()];
          w[2] = rec(best_i)[ID()];
          std::copy_n(rec(best_i) + X(), dim_, w + 3);
        }
      }
      if (S > 0) {
        MPI_Datatype ctype;
        MPI_Type_contiguous(width, MPI_DOUBLE, &ctype);
        MPI_Type_commit(&ctype);
        MPI_Op op;
        MPI_Op_create(&fortran_cluster_detail::farthest_op, 1, &op);
        MPI_Allreduce(MPI_IN_PLACE, cand.data(), static_cast<int>(S), ctype, op, in_.comm);
        MPI_Op_free(&op);
        MPI_Type_free(&ctype);
      }
      for (size_t r = 0; r < runs.size(); ++r) {
        if (slot[r] < 0) continue;
        const double* w = cand.data() + slot[r] * width;
        radius[r] = w[0];
        std::copy_n(w + 3, dim_, edge.data() + r * dim_);
      }
      // CKD: the longest side of the bounding box (the first, on equal sides)
      if (in_.sort == 1) {
        std::vector<double> box(static_cast<size_t>(S) * 2 * dim_, -std::numeric_limits<double>::infinity());
        std::vector<double> lbox(runs.size() * 2 * static_cast<size_t>(dim_));
        for (size_t r = 0; r < runs.size(); ++r) {
          double* b = lbox.data() + r * 2 * dim_;
          for (int d = 0; d < dim_; ++d) {
            b[d] = -1e300;           // max
            b[dim_ + d] = -1e300;    // -min
          }
          for (int64_t i = runs[r].begin; i < runs[r].end; ++i) {
            for (int d = 0; d < dim_; ++d) {
              b[d] = std::max(b[d], rec(i)[X() + d]);
              b[dim_ + d] = std::max(b[dim_ + d], -rec(i)[X() + d]);
            }
          }
          if (slot[r] >= 0) std::copy_n(b, 2 * dim_, box.data() + slot[r] * 2 * dim_);
        }
        if (S > 0) MPI_Allreduce(MPI_IN_PLACE, box.data(), static_cast<int>(S * 2 * dim_), MPI_DOUBLE, MPI_MAX, in_.comm);
        for (size_t r = 0; r < runs.size(); ++r) {
          const double* b = slot[r] >= 0 ? box.data() + slot[r] * 2 * dim_ : lbox.data() + r * 2 * dim_;
          int best = 0;
          double range = b[0] + b[dim_];
          for (int d = 1; d < dim_; ++d) {
            if (b[d] + b[dim_ + d] > range) {
              range = b[d] + b[dim_ + d];
              best = d;
            }
          }
          sort_dim[r] = best;
          sort_dim_[runs[r].group] = best + 1;
        }
      }
      // the groups' geometry, from the rank holding the group's first position
      for (size_t r = 0; r < runs.size(); ++r) {
        const int64_t g = runs[r].group;
        if (owner(heads_[g]) != rank_) continue;
        std::copy_n(center.data() + r * dim_, dim_, centers_.data() + (g - 1) * dim_);
        radii_[g - 1] = radius[r];
        if (in_.sort == 1) boundaries_[2 * (g - 1)] = sort_dim[r] + 1;
      }
    }
    // the keys
    for (size_t r = 0; r < runs.size(); ++r) {
      const double* e = edge.data() + r * dim_;
      for (int64_t i = runs[r].begin; i < runs[r].end; ++i) {
        double* p = rec(i);
        if (in_.sort == 0) {
          p[KEY()] = p[ID()];
        } else if (in_.sort == 1) {
          p[KEY()] = p[X() + sort_dim[r]];
        } else {
          double dist = 0;
          for (int d = 0; d < dim_; ++d) dist = dist + (p[X() + d] - e[d]) * (p[X() + d] - e[d]);
          p[KEY()] = dist;
        }
      }
    }
    // the groups of one rank: sorted by key (then id); a leaf's order is final
    for (size_t r = 0; r < runs.size(); ++r) {
      if (slot[r] >= 0) continue;
      sort_run_by_key(runs[r]);
      if (leaf) continue;
      const int64_t g = runs[r].group;
      const int64_t k = tails_[2 * g] - heads_[g] + 1;
      for (int64_t i = runs[r].begin; i < runs[r].end; ++i) {
        rec(i)[GROUP()] = static_cast<double>(i - runs[r].begin < k ? 2 * g : 2 * g + 1);
      }
    }
    if (leaf) return;
    // the shared groups: the k-th smallest (key, id), k the first child's size
    split_shared(runs, slot, sharedg);
    for (int64_t i = 0; i < count(); ++i) rec(i)[PKEY()] = rec(i)[KEY()];
    // each child's points to the child's ranks, as many as each rank's range
    // takes of the child's range (the points of a group of one rank stay)
    std::vector<int64_t> child_counts(static_cast<size_t>(2 * S), 0), before(static_cast<size_t>(2 * S), 0);
    for (int64_t i = 0; i < count(); ++i) {
      const int64_t c = static_cast<int64_t>(rec(i)[GROUP()]);
      const int64_t s = slot_of(sharedg, c / 2);
      if (s >= 0) ++child_counts[2 * s + (c & 1)];
    }
    if (S > 0) MPI_Exscan(child_counts.data(), before.data(), static_cast<int>(2 * S), MPI_INT64_T, MPI_SUM, in_.comm);
    if (rank_ == 0) std::fill(before.begin(), before.end(), 0);
    std::vector<int> target(static_cast<size_t>(count()), rank_);
    for (int64_t i = 0; i < count(); ++i) {
      const int64_t c = static_cast<int64_t>(rec(i)[GROUP()]);
      const int64_t s = slot_of(sharedg, c / 2);
      if (s < 0) continue;
      const int64_t position = heads_[c] + before[2 * s + (c & 1)]++;
      if (position > tails_[c]) fail("a child received more points than its size");
      target[i] = owner(position);
    }
    exchange(target);
  }

  void sort_run_by_key(const Run& run) {
    using fortran_cluster_detail::order_bits;
    const int64_t n = run.end - run.begin;
    std::vector<int64_t> order(static_cast<size_t>(n));
    std::iota(order.begin(), order.end(), run.begin);
    const int key = KEY(), id = ID();
    std::sort(order.begin(), order.end(), [&](int64_t a, int64_t b) {
      const uint64_t ka = order_bits(rec(a)[key]);
      const uint64_t kb = order_bits(rec(b)[key]);
      if (ka != kb) return ka < kb;
      return rec(a)[id] < rec(b)[id];
    });
    std::vector<double> sorted(static_cast<size_t>(n) * stride_);
    for (int64_t i = 0; i < n; ++i) std::copy_n(rec(order[i]), stride_, sorted.data() + i * stride_);
    std::copy(sorted.begin(), sorted.end(), records_.begin() + run.begin * stride_);
  }

  // the first child of each shared group: its k smallest (key, id), by
  // bisection on the keys' order bits (64 rounds), then on the ids among the
  // keys equal to the k-th (only when needed)
  void split_shared(const std::vector<Run>& runs, const std::vector<int64_t>& slot,
                    const std::vector<int64_t>& sharedg) {
    using fortran_cluster_detail::order_bits;
    const int64_t S = static_cast<int64_t>(sharedg.size());
    if (S == 0) return;
    std::vector<int64_t> k(static_cast<size_t>(S));
    for (int64_t s = 0; s < S; ++s) k[s] = tails_[2 * sharedg[s]] - heads_[sharedg[s]] + 1;
    // this rank's points of each shared group
    std::vector<std::vector<int64_t>> active(static_cast<size_t>(S));
    for (size_t r = 0; r < runs.size(); ++r) {
      if (slot[r] < 0) continue;
      for (int64_t i = runs[r].begin; i < runs[r].end; ++i) active[slot[r]].push_back(i);
    }
    std::vector<uint64_t> lo(static_cast<size_t>(S), 0), hi(static_cast<size_t>(S), ~uint64_t{0});
    std::vector<int64_t> below(static_cast<size_t>(S), 0), c(static_cast<size_t>(S));
    for (int round = 0; round < 64; ++round) {
      for (int64_t s = 0; s < S; ++s) {
        const uint64_t mid = lo[s] + (hi[s] - lo[s]) / 2;
        c[s] = 0;
        for (int64_t i : active[s]) c[s] += order_bits(rec(i)[KEY()]) <= mid;
      }
      MPI_Allreduce(MPI_IN_PLACE, c.data(), static_cast<int>(S), MPI_INT64_T, MPI_SUM, in_.comm);
      for (int64_t s = 0; s < S; ++s) {
        const uint64_t mid = lo[s] + (hi[s] - lo[s]) / 2;
        auto& a = active[s];
        if (below[s] + c[s] >= k[s]) {
          hi[s] = mid;
          a.erase(std::remove_if(a.begin(), a.end(), [&](int64_t i) { return order_bits(rec(i)[KEY()]) > mid; }), a.end());
        } else {
          below[s] += c[s];
          lo[s] = mid + 1;
          a.erase(std::remove_if(a.begin(), a.end(), [&](int64_t i) { return order_bits(rec(i)[KEY()]) <= mid; }), a.end());
        }
      }
    }
    // lo == hi: the k-th key; active holds this rank's points with that key
    std::vector<int64_t> equal(static_cast<size_t>(S));
    for (int64_t s = 0; s < S; ++s) equal[s] = static_cast<int64_t>(active[s].size());
    MPI_Allreduce(MPI_IN_PLACE, equal.data(), static_cast<int>(S), MPI_INT64_T, MPI_SUM, in_.comm);
    std::vector<int64_t> id_lo(static_cast<size_t>(S), 1), id_hi(static_cast<size_t>(S), in_.n);
    bool ties = false;
    for (int64_t s = 0; s < S; ++s) {
      const int64_t need = k[s] - below[s];
      if (need < 1 || need > equal[s]) fail("the distributed selection lost count");
      if (need == equal[s]) id_lo[s] = id_hi[s] = in_.n;  // all of them
      else ties = true;
    }
    if (ties) {
      int rounds = 0;
      while ((int64_t{1} << rounds) < in_.n) ++rounds;
      for (int round = 0; round <= rounds; ++round) {
        for (int64_t s = 0; s < S; ++s) {
          const int64_t mid = id_lo[s] + (id_hi[s] - id_lo[s]) / 2;
          c[s] = 0;
          for (int64_t i : active[s]) c[s] += static_cast<int64_t>(rec(i)[ID()]) <= mid;
        }
        MPI_Allreduce(MPI_IN_PLACE, c.data(), static_cast<int>(S), MPI_INT64_T, MPI_SUM, in_.comm);
        for (int64_t s = 0; s < S; ++s) {
          const int64_t mid = id_lo[s] + (id_hi[s] - id_lo[s]) / 2;
          if (c[s] >= k[s] - below[s]) id_hi[s] = mid;
          else id_lo[s] = mid + 1;
        }
      }
    }
    for (size_t r = 0; r < runs.size(); ++r) {
      if (slot[r] < 0) continue;
      const int64_t s = slot[r];
      const int64_t g = runs[r].group;
      for (int64_t i = runs[r].begin; i < runs[r].end; ++i) {
        const uint64_t key = order_bits(rec(i)[KEY()]);
        const bool first = key < lo[s] || (key == lo[s] && static_cast<int64_t>(rec(i)[ID()]) <= id_hi[s]);
        rec(i)[GROUP()] = static_cast<double>(first ? 2 * g : 2 * g + 1);
      }
    }
  }

  FortranClusterResult finish() {
    const int64_t groups = (int64_t{1} << (in_.maxlevel + 1)) - 1;
    const int64_t n = count();
    FortranClusterResult out;
    out.ids.resize(static_cast<size_t>(n));
    out.coordinates.resize(static_cast<size_t>(n) * dim_);
    out.origin_rank.resize(static_cast<size_t>(n));
    out.origin_index.resize(static_cast<size_t>(n));
    for (int64_t i = 0; i < n; ++i) {
      const double* p = rec(i);
      out.ids[i] = static_cast<int64_t>(p[ID()]);
      std::copy_n(p + X(), dim_, out.coordinates.data() + i * dim_);
      out.origin_rank[i] = static_cast<int>(p[ORANK()]);
      out.origin_index[i] = static_cast<int64_t>(p[OINDEX()]);
    }
    std::vector<double>().swap(records_);
    // CKD separators: the coordinate, along the group's dimension, of the
    // point at its position int((head+tail)/2) of the final order
    if (in_.sort == 1) {
      const int64_t first = in_.starts[rank_];
      for (int64_t g = 1; g <= groups; ++g) {
        const int64_t mid = (heads_[g] + tails_[g]) / 2;
        if (mid < first || mid > in_.ends[rank_]) continue;
        const int d = sort_dim_[g] - 1;
        if (d < 0) fail("a CKD group without its dimension");
        boundaries_[2 * (g - 1) + 1] = out.coordinates[(mid - first) * dim_ + d];
      }
    }
    // every group's geometry onto every rank (each from one rank)
    if (dim_ > 0) {
      std::vector<double> all(static_cast<size_t>(groups) * (dim_ + 3));
      for (int64_t g = 0; g < groups; ++g) {
        std::copy_n(centers_.data() + g * dim_, dim_, all.data() + g * (dim_ + 3));
        all[g * (dim_ + 3) + dim_] = radii_[g];
        all[g * (dim_ + 3) + dim_ + 1] = boundaries_[2 * g];
        all[g * (dim_ + 3) + dim_ + 2] = boundaries_[2 * g + 1];
      }
      std::vector<double>().swap(centers_);
      reduce_large(all);
      out.centers.resize(static_cast<size_t>(groups) * dim_);
      out.radii.resize(static_cast<size_t>(groups));
      out.boundaries.resize(static_cast<size_t>(2 * groups));
      for (int64_t g = 0; g < groups; ++g) {
        std::copy_n(all.data() + g * (dim_ + 3), dim_, out.centers.data() + g * dim_);
        out.radii[g] = all[g * (dim_ + 3) + dim_];
        out.boundaries[2 * g] = all[g * (dim_ + 3) + dim_ + 1];
        out.boundaries[2 * g + 1] = all[g * (dim_ + 3) + dim_ + 2];
      }
    } else {
      out.boundaries.assign(static_cast<size_t>(2 * groups), 0.0);
    }
    return out;
  }

  // an in-place sum of a vector that can exceed 2^31 - 1 entries
  void reduce_large(std::vector<double>& v) const {
    const size_t chunk = size_t{1} << 28;
    for (size_t at = 0; at < v.size(); at += chunk) {
      const int len = static_cast<int>(std::min(chunk, v.size() - at));
      MPI_Allreduce(MPI_IN_PLACE, v.data() + at, len, MPI_DOUBLE, MPI_SUM, in_.comm);
    }
  }

  FortranClusterInput in_;
  int rank_ = 0, size_ = 1, dim_ = 0, stride_ = 6;
  int64_t quota_ = 0;
  std::vector<int64_t> heads_, tails_;
  std::vector<int> by_start_;
  std::vector<double> records_;
  std::vector<double> centers_, radii_, boundaries_;
  std::vector<int> sort_dim_;
};

inline FortranClusterResult cluster_fortran_tree(const FortranClusterInput& in) {
  return FortranCluster(in).run();
}

}  // namespace butterfly
