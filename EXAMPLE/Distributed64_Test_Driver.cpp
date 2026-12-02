// The distributed 64-bit API (c_bpack_construct_init_distributed64) on the
// formats that cluster in Fortran: 1 (HODLR/HODBF, with --hodlr_use_gpu the
// GPU HODLR), 2 (H matrix), 3 (HSS-BF) and 5 (BLR).
//
// One matrix, built twice in one run: with c_bpack_construct_init (every
// point on every rank, vectors in the tree order) and with the distributed64
// calls (each rank its own scattered share of the points, vectors in that
// share's order).  The kernel is a Gaussian with a nugget on the diagonal,
// K(i, j) = exp(-|x_i - x_j|^2 / (2 l^2)) + nugget [i == j], the points in the
// unit cube from a hash of their 1-based id.
//
// Checks (rank 0 prints them):
//  - the same tree: the distributed64 matrix's internal ids against the
//    legacy permutation's range on every rank (exact);
//  - its vector maps: input -> internal lands every id where the tree puts
//    it, and back is the identity (exact);
//  - its product A v against the kernel summed exactly on sampled rows (to
//    the compression tolerance), before the factorization (a factored HODLR
//    keeps no forward blocks to multiply with);
//  - after it, the solve of A x = A v: x against v;
//  - the two matrices' product, solve and inverse product of the same
//    vectors, by id (identical when the construction draws no random
//    numbers; the seed is the clock's, so otherwise to the tolerance).
//
// Its own flags (the rest go to c_bpack_set_option_from_command_line, whose
// --tol_comp also sets tol_rand and tol_Rdetect; the defaults here: tol_comp
// and tol_rand 1e-6, tol_Rdetect 1e-7, elem_extract 2):
//   --points <N> (default 20000)  --kernel_length <l> (0.2)
//   --kernel_nugget <s> (1.0)     --rhs <count> (2)
//   --api both|dist|legacy (both): one API alone keeps no copy of every point
//     in the driver (dist), builds, multiplies, factors and solves, and prints
//     the peak resident memory per rank (a weak-scaling memory check)
//   --gpu_eval none|entry|source|list|block (none): with --hodlr_use_gpu 1,
//     the GPU evaluator of the kernel both matrices register (a build with
//     the GPU backends): entry, C++ (gpu/rbf3d_gpu.cu); source, the same as
//     CUDA source text (NVRTC); list, an entry-list evaluator, and block, a
//     block evaluator (gpu/distributed64_gpu.cu); none, the entries from the
//     host
// Exit code 1 when an exact check fails, the product is off by more than
// 100 x tol_comp, or the distributed64 solve's |x - v| / |v| exceeds 10x the
// legacy one's (+ 1e-12).

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>

#include <mpi.h>
#include <sys/resource.h>

#include "dBPACK_wrapper.h"
#ifdef BPACK_EXAMPLE_GPU
#include "gpu/gpu_evaluators.h"
#endif

namespace {

uint64_t splitmix64(uint64_t x) {
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}

struct Problem {
  int64_t n = 0;
  int rank = 0;
  double length = 0.2;
  double nugget = 1.0;
  std::vector<double> all;  // every point, in id order (the legacy API's)

  static void point(int64_t id, double* x) {
    for (int d = 0; d < 3; ++d) {
      x[d] = static_cast<double>(splitmix64(static_cast<uint64_t>(3 * id + d)) >> 11) * 0x1.0p-53;
    }
  }
  double kernel(int64_t i, int64_t j, const double* x, const double* y) const {
    double r2 = 0.0;
    for (int d = 0; d < 3; ++d) r2 += (x[d] - y[d]) * (x[d] - y[d]);
    return std::exp(-r2 / (2.0 * length * length)) + (i == j ? nugget : 0.0);
  }
  const double* stored(int64_t id) const { return all.data() + 3 * (id - 1); }
  // (from the table when there is one, else from the hash)
  void coordinates(int64_t id, double* x) const {
    if (!all.empty()) std::copy_n(stored(id), 3, x);
    else point(id, x);
  }
};

// --gpu_eval: the GPU evaluator of the kernel both matrices register
std::string gpu_eval = "none";

// the kernel as CUDA source text (--gpu_eval source): params l and nugget
const char* kGaussianSource = R"(
__device__ double bpack_entry(const double* x, long long i, const double* y, long long j,
                              const double* params, int dim) {
  double r2 = 0.0;
  for (int d = 0; d < dim; ++d) r2 += (x[d] - y[d]) * (x[d] - y[d]);
  return exp(-r2 / (2.0 * params[0] * params[0])) + (i == j ? params[1] : 0.0);
}
)";

bool known_gpu_eval() {
  return gpu_eval == "none" || gpu_eval == "entry" || gpu_eval == "source" || gpu_eval == "list" ||
         gpu_eval == "block";
}

// the GPU evaluator --gpu_eval names, registered with a matrix after its
// init and before its construction
void register_gpu_evaluator(F2Cptr* bmat, const Problem& p) {
  if (gpu_eval == "none") return;
#ifdef BPACK_EXAMPLE_GPU
  if (gpu_eval == "entry") {
    rbf3d_gpu_register(bmat, 1.0, 1.0 + p.nugget, p.length);  // (exp(0) + nugget on the diagonal)
  } else if (gpu_eval == "source") {
    const double params[2] = {p.length, p.nugget};
    const int nparams = 2, flags = BPACK_GPU_SYMMETRIC | BPACK_GPU_COORDINATES;
    d_c_bpack_set_gpu_entry_source(bmat, kGaussianSource, params, &nparams, &flags);
  } else if (gpu_eval == "list") {
    distributed64_gpu_register_list(bmat, p.length, p.nugget);
  } else if (gpu_eval == "block") {
    distributed64_gpu_register_block(bmat, p.length, p.nugget);
  }
#else
  (void)bmat;
  (void)p;
  std::cerr << "--gpu_eval " << gpu_eval << ": this build has no GPU evaluators (BPACK_EXAMPLE_GPU)" << std::endl;
  MPI_Abort(MPI_COMM_WORLD, 2);
#endif
}

// the rank that holds point `id` in the distributed64 input
int input_owner(int64_t id, int size) {
  return static_cast<int>(splitmix64(static_cast<uint64_t>(id) ^ 0x5bd1e995ULL) % static_cast<uint64_t>(size));
}

double rhs_value(int64_t id, int column) {
  return 1.0 + 0.125 * column + 0.001 * static_cast<double>(id % 97);
}

// the legacy callbacks (1-based ids; the library's own block requests put
// each block on one process)
void legacy_entry(int* m, int* n, double* value, C2Fptr quant) {
  const auto* p = static_cast<const Problem*>(quant);
  *value = p->kernel(*m, *n, p->stored(*m), p->stored(*n));
}

void legacy_block(int* ninter, int* nallrows, int* nallcols, int64_t* nalldat_loc,
                  int* allrows, int* allcols, double* alldat_loc, int* rowidx, int* colidx,
                  int* pgidx, int* npmap, int* pmaps, C2Fptr quant) {
  (void)nallrows;
  (void)nallcols;
  (void)nalldat_loc;
  const auto* p = static_cast<const Problem*>(quant);
  int64_t row_offset = 0, column_offset = 0, value_offset = 0;
  for (int k = 0; k < *ninter; ++k) {
    const int group = pgidx[k];
    if (pmaps[group] * pmaps[*npmap + group] != 1) {
      std::cerr << "legacy_block: a block over several processes" << std::endl;
      MPI_Abort(MPI_COMM_WORLD, 2);
    }
    const int nr = rowidx[k], nc = colidx[k];
    if (pmaps[2 * (*npmap) + group] == p->rank) {
      for (int j = 0; j < nc; ++j) {
        const int column = allcols[column_offset + j];
        for (int i = 0; i < nr; ++i) {
          const int row = allrows[row_offset + i];
          alldat_loc[value_offset + i + static_cast<int64_t>(j) * nr] =
              p->kernel(row, column, p->stored(row), p->stored(column));
        }
      }
      value_offset += static_cast<int64_t>(nr) * nc;
    }
    row_offset += nr;
    column_offset += nc;
  }
}

// the distributed64 callbacks: the points come with the ids
void entry64(const int64_t* i, const int64_t* j, const double* x, const double* y,
             const int* dimension, double* value, C2Fptr quant) {
  (void)dimension;
  *value = static_cast<const Problem*>(quant)->kernel(*i, *j, x, y);
}

void block64(const int64_t* rows, const int64_t* columns, const int64_t* row_ids,
             const int64_t* column_ids, const double* row_points, const double* column_points,
             const int* dimension, double* output, const int64_t* ld, C2Fptr quant) {
  const auto* p = static_cast<const Problem*>(quant);
  for (int64_t j = 0; j < *columns; ++j) {
    for (int64_t i = 0; i < *rows; ++i) {
      output[i + j * (*ld)] = p->kernel(row_ids[i], column_ids[j], row_points + i * (*dimension),
                                         column_points + j * (*dimension));
    }
  }
}

struct Handles {
  F2Cptr option = nullptr, stats = nullptr, ptree = nullptr, msh = nullptr, ker = nullptr, bmat = nullptr;
  ~Handles() {
    if (bmat != nullptr) d_c_bpack_delete(&bmat);
    if (ker != nullptr) d_c_bpack_deletekernelquant(&ker);
    if (msh != nullptr) d_c_bpack_deletemesh(&msh);
    if (stats != nullptr) d_c_bpack_deletestats(&stats);
    if (ptree != nullptr) d_c_bpack_deleteproctree(&ptree);
    if (option != nullptr) d_c_bpack_deleteoption(&option);
  }
};

void make_handles(Handles& h, int argc, char** argv) {
  int size = 1;
  MPI_Comm_size(MPI_COMM_WORLD, &size);
  std::vector<int> groups(static_cast<size_t>(size));
  std::iota(groups.begin(), groups.end(), 0);
  MPI_Fint fcomm = MPI_Comm_c2f(MPI_COMM_WORLD);
  d_c_bpack_createptree(&size, groups.data(), &fcomm, &h.ptree);
  d_c_bpack_createoption(&h.option);
  d_c_bpack_createstats(&h.stats);
  d_c_bpack_set_I_option(&h.option, "format", 1);
  d_c_bpack_set_I_option(&h.option, "nogeo", 0);
  d_c_bpack_set_I_option(&h.option, "ErrSol", 0);
  d_c_bpack_set_D_option(&h.option, "tol_comp", 1e-6);
  // (the factorization's tolerances with it, as --tol_comp sets them)
  d_c_bpack_set_D_option(&h.option, "tol_rand", 1e-6);
  d_c_bpack_set_D_option(&h.option, "tol_Rdetect", 1e-7);
  // (the distributed64 API takes its entries by blocks)
  d_c_bpack_set_I_option(&h.option, "elem_extract", 2);
  d_c_bpack_set_option_from_command_line(argc, argv, h.option);
  // formats 2 and 5 (H matrix, BLR) multiply with Local_blocks_copy, which
  // the construction fills only when ErrSol is 1 or precon > 1 (BPACK_constr's
  // "no need to save the forward operator"): without it c_bpack_mult reads
  // empty blocks, even before the factorization
  double format_d = 0.0;
  d_c_bpack_getoption(&h.option, "format", &format_d);
  if (format_d == 2.0 || format_d == 5.0) d_c_bpack_set_I_option(&h.option, "ErrSol", 1);
}

// the values of `count` rows (ids[r], column-major with ld = count) sent to
// their input owners and matched there with `local` (input order, ld =
// local_ids.size()): the largest difference and the largest value
void compare_by_id(const std::vector<int64_t>& ids, const std::vector<double>& values, int columns,
                   const std::vector<int64_t>& local_ids, const std::vector<double>& local,
                   double& max_difference, double& max_value, int size) {
  const size_t count = ids.size(), nlocal = local_ids.size();
  std::vector<int> send_counts(static_cast<size_t>(size), 0), recv_counts(static_cast<size_t>(size));
  for (int64_t id : ids) ++send_counts[static_cast<size_t>(input_owner(id, size))];
  MPI_Alltoall(send_counts.data(), 1, MPI_INT, recv_counts.data(), 1, MPI_INT, MPI_COMM_WORLD);
  std::vector<int> send_displs(static_cast<size_t>(size), 0), recv_displs(static_cast<size_t>(size), 0);
  for (int p = 1; p < size; ++p) {
    send_displs[static_cast<size_t>(p)] = send_displs[static_cast<size_t>(p - 1)] + send_counts[static_cast<size_t>(p - 1)];
    recv_displs[static_cast<size_t>(p)] = recv_displs[static_cast<size_t>(p - 1)] + recv_counts[static_cast<size_t>(p - 1)];
  }
  const int received = recv_displs.back() + recv_counts.back();
  const int record = 1 + columns;  // the id (as a double: ids < 2^31 here), then the values
  std::vector<double> send(count * static_cast<size_t>(record)), recv(static_cast<size_t>(received) * record);
  std::vector<int> fill = send_displs;
  for (size_t r = 0; r < count; ++r) {
    const int slot = fill[static_cast<size_t>(input_owner(ids[r], size))]++;
    send[static_cast<size_t>(slot) * record] = static_cast<double>(ids[r]);
    for (int c = 0; c < columns; ++c) send[static_cast<size_t>(slot) * record + 1 + c] = values[r + c * count];
  }
  MPI_Datatype record_type;
  MPI_Type_contiguous(record, MPI_DOUBLE, &record_type);
  MPI_Type_commit(&record_type);
  MPI_Alltoallv(send.data(), send_counts.data(), send_displs.data(), record_type, recv.data(),
                recv_counts.data(), recv_displs.data(), record_type, MPI_COMM_WORLD);
  MPI_Type_free(&record_type);
  std::unordered_map<int64_t, size_t> slot_of;
  for (size_t r = 0; r < nlocal; ++r) slot_of[local_ids[r]] = r;
  max_difference = 0.0;
  max_value = 0.0;
  for (int k = 0; k < received; ++k) {
    const int64_t id = static_cast<int64_t>(recv[static_cast<size_t>(k) * record]);
    const auto it = slot_of.find(id);
    if (it == slot_of.end()) {
      max_difference = INFINITY;
      continue;
    }
    for (int c = 0; c < columns; ++c) {
      const double mine = local[it->second + c * nlocal];
      const double theirs = recv[static_cast<size_t>(k) * record + 1 + c];
      max_difference = std::max(max_difference, std::abs(mine - theirs));
      max_value = std::max(max_value, std::abs(mine));
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, &max_difference, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &max_value, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
}

// the peak resident memory of this process (MB)
double peak_rss_mb() {
  struct rusage usage;
  getrusage(RUSAGE_SELF, &usage);
  return static_cast<double>(usage.ru_maxrss) / 1024.0;  // (KB on Linux)
}

// one API alone (--api dist or legacy): construction, the product against
// the kernel on sampled rows, factorization, the solve of A x = A v; then the
// peak resident memory per rank.  `dist` keeps no copy of every point: the
// points come from the hash of their ids.
int single_api_run(bool dist, Problem& problem, int nrhs, int argc, char** argv) {
  int rank = 0, size = 1;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);
  const int64_t n = problem.n;
  int dimension = 3;
  Handles h;
  make_handles(h, argc, argv);
  double format_d = 0.0, tol_comp = 0.0;
  d_c_bpack_getoption(&h.option, "format", &format_d);
  d_c_bpack_getoption(&h.option, "tol_comp", &tol_comp);
  if (rank == 0) {
    std::cout << "single-API run (" << (dist ? "distributed64" : "legacy") << "): format " << format_d
              << ", N " << n << ", " << size << " ranks, l " << problem.length << ", nugget "
              << problem.nugget << ", tol_comp " << tol_comp << ", GPU evaluator " << gpu_eval << std::endl;
  }
  d_c_bpack_printoption(&h.option, &h.ptree);
  const double rss_before = peak_rss_mb();
  std::vector<int64_t> ids;  // the rows this rank holds: input order (dist) or tree order (legacy)
  double t0 = MPI_Wtime();
  if (dist) {
    std::vector<double> points;
    for (int64_t id = 1; id <= n; ++id) {
      if (input_owner(id, size) != rank) continue;
      ids.push_back(id);
      points.resize(points.size() + 3);
      Problem::point(id, points.data() + points.size() - 3);
    }
    int64_t n64 = n, input_local = static_cast<int64_t>(ids.size()), internal_local = 0;
    int bounds_provided = 0;
    d_c_bpack_construct_init_distributed64(&n64, &input_local, &dimension, ids.data(), points.data(),
                                           &bounds_provided, nullptr, &internal_local, &h.bmat, &h.option,
                                           &h.stats, &h.msh, &h.ker, &h.ptree);
    std::vector<double>().swap(points);
    register_gpu_evaluator(&h.bmat, problem);
    d_c_bpack_construct_element_compute_distributed64(&h.bmat, &h.option, &h.stats, &h.msh, &h.ker,
                                                      &h.ptree, &entry64, &block64, &problem);
  } else {
    d_c_bpack_set_I_option(&h.option, "cpp", 1);
    int npo = static_cast<int>(n), nlevel = 0, tree = npo, local = 0;
    std::vector<int> permutation(static_cast<size_t>(n));
    d_c_bpack_construct_init(&npo, &dimension, problem.all.data(), nullptr, &nlevel, &tree,
                             permutation.data(), &local, &h.bmat, &h.option, &h.stats, &h.msh, &h.ker,
                             &h.ptree, nullptr, nullptr, &problem);
    register_gpu_evaluator(&h.bmat, problem);
    d_c_bpack_construct_element_compute(&h.bmat, &h.option, &h.stats, &h.msh, &h.ker, &h.ptree,
                                        &legacy_entry, &legacy_block, &problem);
    int first = 0, count = 0, global = 0;
    d_c_bpack_localindices(&h.msh, &first, &count, &global);
    for (int r = 0; r < count; ++r) ids.push_back(permutation[static_cast<size_t>(first - 1 + r)]);
  }
  const double t_construct = MPI_Wtime() - t0;
  const size_t nloc = ids.size();
  int nl = static_cast<int>(nloc);
  std::vector<double> v(nloc * nrhs), y(nloc * nrhs), x(nloc * nrhs);
  for (int c = 0; c < nrhs; ++c) {
    for (size_t r = 0; r < nloc; ++r) v[r + c * nloc] = rhs_value(ids[r], c);
  }
  const char trans = 'N';
  d_c_bpack_mult(&trans, v.data(), y.data(), &nl, &nl, &nrhs, &h.bmat, &h.option, &h.stats, &h.ptree);
  // the product against the kernel on sampled rows (column 0)
  const int samples = static_cast<int>(std::min<int64_t>(16, n));
  std::vector<double> exact(static_cast<size_t>(samples), 0.0), computed(static_cast<size_t>(samples), 0.0);
  std::unordered_map<int64_t, size_t> slot;
  for (size_t r = 0; r < nloc; ++r) slot[ids[r]] = r;
  for (int s = 0; s < samples; ++s) {
    const int64_t g = 1 + (static_cast<int64_t>(s) * 7919) % n;
    double xg[3], xr[3], sum = 0.0;
    problem.coordinates(g, xg);
    for (size_t r = 0; r < nloc; ++r) {
      problem.coordinates(ids[r], xr);
      sum += problem.kernel(g, ids[r], xg, xr) * v[r];
    }
    exact[static_cast<size_t>(s)] = sum;
    const auto it = slot.find(g);
    if (it != slot.end()) computed[static_cast<size_t>(s)] = y[it->second];
  }
  MPI_Allreduce(MPI_IN_PLACE, exact.data(), samples, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, computed.data(), samples, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  double product_error = 0.0, product_scale = 0.0;
  for (int s = 0; s < samples; ++s) {
    product_error = std::max(product_error, std::abs(computed[static_cast<size_t>(s)] - exact[static_cast<size_t>(s)]));
    product_scale = std::max(product_scale, std::abs(exact[static_cast<size_t>(s)]));
  }
  t0 = MPI_Wtime();
  d_c_bpack_factor(&h.bmat, &h.option, &h.stats, &h.ptree, &h.msh);
  const double t_factor = MPI_Wtime() - t0;
  d_c_bpack_solve(x.data(), y.data(), &nl, &nrhs, &h.bmat, &h.option, &h.stats, &h.ptree);
  double recovery[2] = {0.0, 0.0};
  for (size_t k = 0; k < nloc * nrhs; ++k) {
    recovery[0] += (x[k] - v[k]) * (x[k] - v[k]);
    recovery[1] += v[k] * v[k];
  }
  MPI_Allreduce(MPI_IN_PLACE, recovery, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  double rss[3] = {peak_rss_mb(), peak_rss_mb(), rss_before};
  MPI_Allreduce(MPI_IN_PLACE, &rss[0], 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &rss[1], 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &rss[2], 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  const double relative_product = product_error / std::max(product_scale, 1e-300);
  const int failures = relative_product <= 100.0 * tol_comp ? 0 : 1;
  if (rank == 0) {
    std::cout << std::setprecision(4)
              << "single-API check (" << (dist ? "distributed64" : "legacy") << "): construction "
              << t_construct << " s, factor " << t_factor << " s\n"
              << "  product A v vs the kernel on " << samples << " rows: " << relative_product
              << " (max, relative)\n"
              << "  solve of A x = A v: |x - v| / |v| = " << std::sqrt(recovery[0] / recovery[1]) << "\n"
              << "  peak resident memory per rank: max " << rss[0] << " MB, mean " << rss[1] / size
              << " MB (before the matrix: max " << rss[2] << " MB)\n"
              << "single-API test " << (failures == 0 ? "PASSED" : "FAILED") << std::endl;
  }
  return failures;
}

}  // namespace

int main(int argc, char** argv) {
  MPI_Init(&argc, &argv);
  int rank = 0, size = 1;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);

  Problem problem;
  problem.n = 20000;
  problem.rank = rank;
  int nrhs = 2;
  std::string api = "both";
  for (int a = 1; a + 1 < argc; ++a) {
    if (std::strcmp(argv[a], "--api") == 0) api = argv[a + 1];
    if (std::strcmp(argv[a], "--points") == 0) problem.n = std::atoll(argv[a + 1]);
    if (std::strcmp(argv[a], "--kernel_length") == 0) problem.length = std::atof(argv[a + 1]);
    if (std::strcmp(argv[a], "--kernel_nugget") == 0) problem.nugget = std::atof(argv[a + 1]);
    if (std::strcmp(argv[a], "--rhs") == 0) nrhs = std::atoi(argv[a + 1]);
    if (std::strcmp(argv[a], "--gpu_eval") == 0) gpu_eval = argv[a + 1];
  }
  if (!known_gpu_eval()) {
    if (rank == 0) std::cerr << "--gpu_eval: none, entry, source, list or block" << std::endl;
    MPI_Finalize();
    return 2;
  }
  const int n = static_cast<int>(problem.n);
  if (api != "dist") {  // (the legacy API's callbacks take ids only)
    problem.all.resize(static_cast<size_t>(n) * 3);
    for (int64_t id = 1; id <= n; ++id) Problem::point(id, problem.all.data() + 3 * (id - 1));
  }
  int dimension = 3;
  int failures = 0;
  if (api == "dist" || api == "legacy") {
    failures = single_api_run(api == "dist", problem, nrhs, argc, argv);
    MPI_Finalize();
    return failures;
  }
  if (api != "both") {
    if (rank == 0) std::cerr << "--api: both, dist or legacy" << std::endl;
    MPI_Finalize();
    return 2;
  }

  {
    Handles legacy, dist;
    make_handles(legacy, argc, argv);
    make_handles(dist, argc, argv);
    double format_d = 0.0, tol_comp = 0.0;
    d_c_bpack_getoption(&dist.option, "format", &format_d);
    d_c_bpack_getoption(&dist.option, "tol_comp", &tol_comp);
    if (rank == 0) {
      std::cout << "distributed64 test: format " << format_d << ", N " << n << ", " << size
                << " ranks, l " << problem.length << ", nugget " << problem.nugget << ", tol_comp "
                << tol_comp << ", " << nrhs << " right-hand sides, GPU evaluator " << gpu_eval << std::endl;
    }
    d_c_bpack_printoption(&dist.option, &dist.ptree);

    // the legacy API (whose C callers set cpp 1; the distributed64 init sets
    // it itself, so the dist handle is left at the default)
    d_c_bpack_set_I_option(&legacy.option, "cpp", 1);
    int npo = n, nlevel = 0, tree = n, legacy_local = 0;
    std::vector<int> permutation(static_cast<size_t>(n));
    double t0 = MPI_Wtime();
    d_c_bpack_construct_init(&npo, &dimension, problem.all.data(), nullptr, &nlevel, &tree,
                             permutation.data(), &legacy_local, &legacy.bmat, &legacy.option,
                             &legacy.stats, &legacy.msh, &legacy.ker, &legacy.ptree, nullptr, nullptr,
                             &problem);
    register_gpu_evaluator(&legacy.bmat, problem);
    d_c_bpack_construct_element_compute(&legacy.bmat, &legacy.option, &legacy.stats, &legacy.msh,
                                        &legacy.ker, &legacy.ptree, &legacy_entry, &legacy_block,
                                        &problem);
    const double t_legacy = MPI_Wtime() - t0;
    int legacy_first = 0, legacy_count = 0, legacy_global = 0;
    d_c_bpack_localindices(&legacy.msh, &legacy_first, &legacy_count, &legacy_global);
    std::vector<int64_t> legacy_ids(static_cast<size_t>(legacy_count));
    for (int r = 0; r < legacy_count; ++r) legacy_ids[static_cast<size_t>(r)] = permutation[static_cast<size_t>(legacy_first - 1 + r)];

    // the distributed64 API: this rank's scattered share
    std::vector<int64_t> my_ids;
    std::vector<double> my_points;
    for (int64_t id = 1; id <= n; ++id) {
      if (input_owner(id, size) != rank) continue;
      my_ids.push_back(id);
      my_points.insert(my_points.end(), problem.stored(id), problem.stored(id) + 3);
    }
    int64_t n64 = n, input_local = static_cast<int64_t>(my_ids.size()), internal_local = 0;
    int bounds_provided = 0;
    t0 = MPI_Wtime();
    d_c_bpack_construct_init_distributed64(&n64, &input_local, &dimension, my_ids.data(),
                                           my_points.data(), &bounds_provided, nullptr, &internal_local,
                                           &dist.bmat, &dist.option, &dist.stats, &dist.msh, &dist.ker,
                                           &dist.ptree);
    register_gpu_evaluator(&dist.bmat, problem);
    d_c_bpack_construct_element_compute_distributed64(&dist.bmat, &dist.option, &dist.stats, &dist.msh,
                                                      &dist.ker, &dist.ptree, &entry64, &block64,
                                                      &problem);
    const double t_dist = MPI_Wtime() - t0;

    // the same tree
    int64_t layout[4] = {0, 0, 0, 0};
    d_c_bpack_get_distributed_layout64(&dist.bmat, &layout[0], &layout[1], &layout[2], &layout[3]);
    long long tree_mismatches = 0;
    std::vector<int64_t> internal_ids(static_cast<size_t>(internal_local));
    if (layout[0] != n || layout[1] != input_local || layout[2] != legacy_count || layout[3] != legacy_first) {
      tree_mismatches += 1;
    } else if (internal_local > 0) {
      int64_t first = 1;
      d_c_bpack_get_internal_global_ids64(&dist.bmat, &first, &internal_local, internal_ids.data());
      for (int r = 0; r < legacy_count; ++r) {
        if (internal_ids[static_cast<size_t>(r)] != legacy_ids[static_cast<size_t>(r)]) ++tree_mismatches;
      }
    }
    MPI_Allreduce(MPI_IN_PLACE, &tree_mismatches, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);

    // the vector maps
    const size_t nin = my_ids.size(), nint = static_cast<size_t>(internal_local);
    std::vector<double> rhs_input(nin * nrhs), rhs_internal(nint * nrhs), back(nin * nrhs);
    for (int c = 0; c < nrhs; ++c) {
      for (size_t r = 0; r < nin; ++r) rhs_input[r + c * nin] = rhs_value(my_ids[r], c);
    }
    d_c_bpack_input_to_internal(&dist.bmat, &nrhs, rhs_input.data(), rhs_internal.data());
    d_c_bpack_internal_to_input(&dist.bmat, &nrhs, rhs_internal.data(), back.data());
    long long map_mismatches = 0;
    for (int c = 0; c < nrhs; ++c) {
      for (size_t r = 0; r < nint && tree_mismatches == 0; ++r) {
        if (rhs_internal[r + c * nint] != rhs_value(internal_ids[r], c)) ++map_mismatches;
      }
    }
    for (size_t k = 0; k < back.size(); ++k) {
      if (back[k] != rhs_input[k]) ++map_mismatches;
    }
    MPI_Allreduce(MPI_IN_PLACE, &map_mismatches, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);

    // the products of v (rhs_value, by id) with both matrices, before the
    // factorizations: a factored HODLR keeps no forward blocks to multiply with
    const size_t nleg = static_cast<size_t>(legacy_count);
    std::vector<double> v_legacy(nleg * nrhs);
    for (int c = 0; c < nrhs; ++c) {
      for (size_t r = 0; r < nleg; ++r) v_legacy[r + c * nleg] = rhs_value(legacy_ids[r], c);
    }
    const std::vector<double>& v_dist = rhs_input;
    std::vector<double> y_legacy(nleg * nrhs), x_legacy(nleg * nrhs), z_legacy(nleg * nrhs);
    std::vector<double> y_dist(nin * nrhs), x_dist(nin * nrhs), z_dist(nin * nrhs);
    int nl = legacy_count, nd = static_cast<int>(nin);
    const char trans = 'N';
    d_c_bpack_mult(&trans, v_legacy.data(), y_legacy.data(), &nl, &nl, &nrhs, &legacy.bmat,
                   &legacy.option, &legacy.stats, &legacy.ptree);
    d_c_bpack_mult(&trans, v_dist.data(), y_dist.data(), &nd, &nd, &nrhs, &dist.bmat, &dist.option,
                   &dist.stats, &dist.ptree);

    // the distributed64 product against the kernel on sampled rows (column 0)
    const int samples = std::min(16, n);
    std::vector<double> exact(static_cast<size_t>(samples), 0.0), computed(static_cast<size_t>(samples), 0.0);
    std::unordered_map<int64_t, size_t> my_slot;
    for (size_t r = 0; r < nin; ++r) my_slot[my_ids[r]] = r;
    for (int s = 0; s < samples; ++s) {
      const int64_t g = 1 + (static_cast<int64_t>(s) * 7919) % n;
      double sum = 0.0;
      for (size_t r = 0; r < nin; ++r) sum += problem.kernel(g, my_ids[r], problem.stored(g), problem.stored(my_ids[r])) * v_dist[r];
      exact[static_cast<size_t>(s)] = sum;
      const auto it = my_slot.find(g);
      if (it != my_slot.end()) computed[static_cast<size_t>(s)] = y_dist[it->second];
    }
    MPI_Allreduce(MPI_IN_PLACE, exact.data(), samples, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, computed.data(), samples, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    double product_error = 0.0, product_scale = 0.0;
    for (int s = 0; s < samples; ++s) {
      product_error = std::max(product_error, std::abs(computed[static_cast<size_t>(s)] - exact[static_cast<size_t>(s)]));
      product_scale = std::max(product_scale, std::abs(exact[static_cast<size_t>(s)]));
    }

    // factor both; solve and inverse product of y = A v (x should be v)
    t0 = MPI_Wtime();
    d_c_bpack_factor(&legacy.bmat, &legacy.option, &legacy.stats, &legacy.ptree, &legacy.msh);
    const double t_legacy_factor = MPI_Wtime() - t0;
    t0 = MPI_Wtime();
    d_c_bpack_factor(&dist.bmat, &dist.option, &dist.stats, &dist.ptree, &dist.msh);
    const double t_dist_factor = MPI_Wtime() - t0;
    d_c_bpack_solve(x_legacy.data(), y_legacy.data(), &nl, &nrhs, &legacy.bmat, &legacy.option,
                    &legacy.stats, &legacy.ptree);
    d_c_bpack_inv_mult(&trans, y_legacy.data(), z_legacy.data(), &nl, &nl, &nrhs, &legacy.bmat,
                       &legacy.option, &legacy.stats, &legacy.ptree);
    d_c_bpack_solve(x_dist.data(), y_dist.data(), &nd, &nrhs, &dist.bmat, &dist.option, &dist.stats,
                    &dist.ptree);
    d_c_bpack_inv_mult(&trans, y_dist.data(), z_dist.data(), &nd, &nd, &nrhs, &dist.bmat, &dist.option,
                       &dist.stats, &dist.ptree);
    // |x - v|^2 and |v|^2: distributed64, then legacy
    double recovery[4] = {0.0, 0.0, 0.0, 0.0};
    for (size_t k = 0; k < nin * nrhs; ++k) {
      recovery[0] += (x_dist[k] - v_dist[k]) * (x_dist[k] - v_dist[k]);
      recovery[1] += v_dist[k] * v_dist[k];
    }
    for (size_t k = 0; k < nleg * nrhs; ++k) {
      recovery[2] += (x_legacy[k] - v_legacy[k]) * (x_legacy[k] - v_legacy[k]);
      recovery[3] += v_legacy[k] * v_legacy[k];
    }
    MPI_Allreduce(MPI_IN_PLACE, recovery, 4, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

    double dx = 0, sx = 0, dy = 0, sy = 0, dz = 0, sz = 0;
    compare_by_id(legacy_ids, y_legacy, nrhs, my_ids, y_dist, dy, sy, size);
    compare_by_id(legacy_ids, x_legacy, nrhs, my_ids, x_dist, dx, sx, size);
    compare_by_id(legacy_ids, z_legacy, nrhs, my_ids, z_dist, dz, sz, size);

    const double relative_product = product_error / std::max(product_scale, 1e-300);
    const double recovery_dist = std::sqrt(recovery[0] / recovery[1]);
    const double recovery_legacy = std::sqrt(recovery[2] / recovery[3]);
    if (tree_mismatches != 0 || map_mismatches != 0 || !(relative_product <= 100.0 * tol_comp) ||
        !(recovery_dist <= 10.0 * recovery_legacy + 1e-12)) {
      failures = 1;
    }
    if (rank == 0) {
      auto rel = [](double d, double s) { return d / std::max(s, 1e-300); };
      std::cout << std::setprecision(4)
                << "distributed64 check: construction legacy " << t_legacy << " s, distributed64 "
                << t_dist << " s; factor legacy " << t_legacy_factor << " s, distributed64 "
                << t_dist_factor << " s\n"
                << "  same tree as the legacy API: " << (tree_mismatches == 0 ? "yes" : "NO") << " ("
                << tree_mismatches << " mismatches)\n"
                << "  input <-> internal maps exact: " << (map_mismatches == 0 ? "yes" : "NO") << " ("
                << map_mismatches << " mismatches)\n"
                << "  product A v vs the kernel on " << samples << " rows: " << relative_product
                << " (max, relative)\n"
                << "  solve of A x = A v: |x - v| / |v| = " << std::sqrt(recovery[0] / recovery[1])
                << " (the legacy matrix's: " << std::sqrt(recovery[2] / recovery[3]) << ")\n"
                << "  legacy vs distributed64 by id (max difference / max value): product " << rel(dy, sy)
                << ", solve " << rel(dx, sx) << ", inverse product " << rel(dz, sz)
                << ((dx == 0 && dy == 0 && dz == 0) ? " (identical)" : "") << "\n"
                << "distributed64 test " << (failures == 0 ? "PASSED" : "FAILED") << std::endl;
    }
  }
  MPI_Finalize();
  return failures;
}
