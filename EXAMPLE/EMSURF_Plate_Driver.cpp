/*
 * RWG EFIE / MFIE / augmented EFIE on a structured plate (EMSURF_Plate_Module.f90) in the matrix formats of
 * ButterflyPACK through the C interface: HODLR/HODBF (--format 1), H matrix (--format 2), H2 (--format 7).
 * The matrix is that of the H-TENSOR (Tucker) forest driver of the chebyshev branch (ie3dplatetensor), entry
 * for entry, so that the formats can be compared with the Tucker LU on one problem.
 *
 * Problem options: --L (cells per side) --freq (Hz) --h (cell side, m) --curv (arc radius, m; 0 flat)
 *   --quad (Gauss points per triangle) --aefie (1: augmented EFIE) --cfie_alpha --fast_entry
 *   --inc_theta --inc_phi --pol --nres (sampled rows of the exact residual; 0: none) --solve (0: no solve)
 *   --mask p --mask_cell c: a structure that covers part of the plate, as in the tensor driver (p = 1 patches, 2 crosses,
 *     3 Jerusalem crosses, 4 discs, 5 the four in turn; unit cells of c x c cells). --compact 1: the solver sees only the
 *     unknowns on the metal (no dummy unknowns of the rim or of the mask); 0 (default): all grid unknowns, with identity
 *     rows for the dummy ones, which is the matrix the tensor forest factors.
 *   --pctol t (format 7 only; 0: off): the H2 format as a preconditioner. Two H2 objects are built: the matrix,
 *     compressed only at tol_comp (precon 2), and its factorization at tolerance t. The system is solved by the
 *     library's iterative solver (GMRES by default, tol_itersol, n_iter) with the products of the first and the
 *     solves of the second (c_bpack_iter_usermatvec_precon), as precon 3 does for the formats 1 and 2.
 *   --use_parsec 1 (format 2): the task-graph factorization of the H matrix. The option parser of the C interface
 *     does not know this library option, so the driver sets it (until 2026-12-30 it was ignored without a message).
 * All other options are ButterflyPACK's (c_bpack_set_option_from_command_line).
 */
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <complex.h>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "zBPACK_wrapper.h"

namespace {

struct PlateOptions {
  int L = 64;
  double freq = 10e9;
  double h = 0.125e-3;
  double curv = 0.0;
  int quad = 7;
  int aefie = 0;
  double cfie_alpha = 1.0;
  int fast_entry = 1;
  double inc_theta = 0.0;
  double inc_phi = 0.0;
  int pol = 1;
  int nres = 256;
  int solve = 1;
  double pctol = 0.0;
  int use_parsec = 0;
  int mask = 0;
  int mask_cell = 32;
  int compact = 0;
};

PlateOptions parse_plate_options(int argc, char** argv) {
  PlateOptions o;
  for (int arg = 1; arg + 1 < argc; ++arg) {
    const std::string name(argv[arg]);
    // (Fortran exponents as in the options of the tensor driver, e.g. 9.6d10)
    std::string text(argv[arg + 1]);
    for (char& ch : text) if (ch == 'd' || ch == 'D') ch = 'e';
    const char* value = text.c_str();
    if (name == "--L") o.L = std::atoi(value);
    else if (name == "--freq") o.freq = std::atof(value);
    else if (name == "--h") o.h = std::atof(value);
    else if (name == "--curv") o.curv = std::atof(value);
    else if (name == "--quad") o.quad = std::atoi(value);
    else if (name == "--aefie") o.aefie = std::atoi(value);
    else if (name == "--cfie_alpha") o.cfie_alpha = std::atof(value);
    else if (name == "--fast_entry") o.fast_entry = std::atoi(value);
    else if (name == "--inc_theta") o.inc_theta = std::atof(value);
    else if (name == "--inc_phi") o.inc_phi = std::atof(value);
    else if (name == "--pol") o.pol = std::atoi(value);
    else if (name == "--nres") o.nres = std::atoi(value);
    else if (name == "--solve") o.solve = std::atoi(value);
    else if (name == "--pctol") o.pctol = std::atof(value);
    else if (name == "--use_parsec") o.use_parsec = std::atoi(value);
    else if (name == "--mask") o.mask = std::atoi(value);
    else if (name == "--mask_cell") o.mask_cell = std::atoi(value);
    else if (name == "--compact") o.compact = std::atoi(value);
  }
  return o;
}

extern "C" {
void plate_initialize_c(int, double, double, double, int, int, double, int, double, double, int, int, int, int, int);
void plate_get_problem_size_c(int*, int*);
void plate_get_scalars_c(double*, double*);
void plate_get_coordinates_c(double*);
void plate_entry_c(int*, int*, _Complex double*, C2Fptr);
void plate_block_c(int*, int*, int*, int64_t*, int*, int*, _Complex double*, int*, int*, int*, int*, int*, C2Fptr);
void plate_get_counts_c(int64_t*, int64_t*);
void plate_rhs_c(int, _Complex double*);
void plate_row_residuals_c(int, const int*, const _Complex double*, _Complex double*);
void plate_finalize_c();
#ifdef HAVE_MPI
void Cblacs_exit(int);
#endif
}

void distance_callback(int*, int*, double* value, C2Fptr) { *value = 0.0; }
void near_far_callback(int*, int*, int* value, C2Fptr) { *value = 0; }

double abs_squared(_Complex double value) {
  const double re = __real__ value, im = __imag__ value;
  return re * re + im * im;
}

// peak resident set of this process (GiB), from /proc/self/status
double peak_rss_gib() {
  std::ifstream status("/proc/self/status");
  std::string line;
  while (std::getline(status, line)) {
    if (line.compare(0, 6, "VmHWM:") == 0) return std::atof(line.c_str() + 6) / (1024.0 * 1024.0);
  }
  return 0.0;
}

void report_memory(int rank, const char* stage) {
  double local = peak_rss_gib(), sum = 0.0, max = 0.0;
  MPI_Allreduce(&local, &sum, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&local, &max, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  if (rank == 0) std::printf(" plate: peak resident memory after %s: %.2f GiB over all processes (largest process %.2f GiB)\n", stage, sum, max);
}

// the two H2 objects of --pctol and the time spent in their products and solves
struct IterationContext {
  F2Cptr* forward = nullptr;
  F2Cptr* forward_option = nullptr;
  F2Cptr* forward_statistics = nullptr;
  F2Cptr* preconditioner = nullptr;
  F2Cptr* preconditioner_option = nullptr;
  F2Cptr* preconditioner_statistics = nullptr;
  F2Cptr* process_tree = nullptr;
  double product_time = 0.0, solve_time = 0.0;
  int products = 0, solves = 0;
};

void forward_product(char const* trans, int* nin, int* nout, int* nvec, _Complex double const* in,
                     _Complex double* out, C2Fptr quant) {
  IterationContext* c = static_cast<IterationContext*>(quant);
  const double t = MPI_Wtime();
  z_c_bpack_mult(trans, in, out, nin, nout, nvec, c->forward, c->forward_option, c->forward_statistics,
                 c->process_tree);
  c->product_time += MPI_Wtime() - t;
  c->products += 1;
}

void preconditioner_solve(char const*, int* nin, int*, int* nvec, _Complex double const* in,
                          _Complex double* out, C2Fptr quant) {
  IterationContext* c = static_cast<IterationContext*>(quant);
  const double t = MPI_Wtime();
  z_c_bpack_solve(out, const_cast<_Complex double*>(in), nin, nvec, c->preconditioner, c->preconditioner_option,
                  c->preconditioner_statistics, c->process_tree);
  c->solve_time += MPI_Wtime() - t;
  c->solves += 1;
}

}  // namespace

int main(int argc, char** argv) {
  int provided = 0;
  MPI_Init_thread(&argc, &argv, MPI_THREAD_MULTIPLE, &provided);
  int rank = 0, process_count = 1;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &process_count);

  try {
    const PlateOptions po = parse_plate_options(argc, argv);
    const MPI_Fint fortran_communicator = MPI_Comm_c2f(MPI_COMM_WORLD);
    plate_initialize_c(po.L, po.freq, po.h, po.curv, po.quad, po.aefie, po.cfie_alpha, po.fast_entry,
                       po.inc_theta, po.inc_phi, po.pol, po.mask, po.mask_cell, po.compact, fortran_communicator);
    int nunk = 0, ncls = 0;
    plate_get_problem_size_c(&nunk, &ncls);
    std::vector<double> coordinates(3 * static_cast<std::size_t>(nunk));
    plate_get_coordinates_c(coordinates.data());

    std::vector<int> group_members(process_count);
    for (int process = 0; process < process_count; ++process) group_members[process] = process;

    F2Cptr matrix = nullptr, option = nullptr, statistics = nullptr, mesh = nullptr, kernel = nullptr,
           process_tree = nullptr;
    MPI_Fint mutable_communicator = fortran_communicator;
    z_c_bpack_createptree(&process_count, group_members.data(), &mutable_communicator, &process_tree);
    z_c_bpack_createoption(&option);
    z_c_bpack_createstats(&statistics);

    z_c_bpack_set_I_option(&option, "ErrSol", 1);
    z_c_bpack_set_I_option(&option, "format", 1);
    z_c_bpack_set_I_option(&option, "sym", 0);
    z_c_bpack_set_D_option(&option, "near_para", 2.01);
    z_c_bpack_set_I_option(&option, "verbosity", 1);
    z_c_bpack_set_I_option(&option, "LRlevel", 0);
    z_c_bpack_set_I_option(&option, "knn", 50);
    z_c_bpack_set_I_option(&option, "cpp", 1);
    z_c_bpack_set_option_from_command_line(argc, argv, option);
    if (po.use_parsec != 0) z_c_bpack_set_I_option(&option, "use_parsec", po.use_parsec);
    double format_value = 0.0;
    z_c_bpack_getoption(&option, "format", &format_value);
    const int matrix_format = static_cast<int>(std::llround(format_value));
    const bool h2_preconditioned = matrix_format == 7 && po.pctol > 0.0;
    if (po.pctol > 0.0 && matrix_format != 7) throw std::invalid_argument("--pctol needs --format 7");
    // the first H2 object is the compressed matrix only
    if (h2_preconditioned) z_c_bpack_set_I_option(&option, "precon", 2);
    double precon_value = 1.0;
    z_c_bpack_getoption(&option, "precon", &precon_value);
    const bool iterative = std::llround(precon_value) != 1;

    double minimum_edge_length = 0.0, wavenumber = 0.0;
    plate_get_scalars_c(&minimum_edge_length, &wavenumber);
    z_c_bpack_set_D_option(&option, "touch_para", 3.0 * minimum_edge_length);
    z_c_bpack_printoption(&option, &process_tree);

    int dimension = 3, nlevel = 0, tree[1] = {nunk}, dummy_nearest_neighbor = 0, local_size = 0, context = 0;
    std::vector<int> permutation(nunk);
    double t0 = MPI_Wtime();
    z_c_bpack_construct_init(&nunk, &dimension, coordinates.data(), &dummy_nearest_neighbor, &nlevel, tree,
                             permutation.data(), &local_size, &matrix, &option, &statistics, &mesh, &kernel,
                             &process_tree, distance_callback, near_far_callback, &context);
    double t1 = MPI_Wtime();
    z_c_bpack_construct_element_compute(&matrix, &option, &statistics, &mesh, &kernel, &process_tree,
                                        plate_entry_c, plate_block_c, &context);
    double t2 = MPI_Wtime();
    int64_t counts[2] = {0, 0}, counts_all[2] = {0, 0};
    plate_get_counts_c(&counts[0], &counts[1]);
    MPI_Allreduce(counts, counts_all, 2, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
    if (rank == 0) {
      std::printf(" plate: format %d, N = %d, %d processes\n", matrix_format, nunk, process_count);
      std::printf(" plate: wall time of the clustering %.2f s, of the construction %.2f s\n", t1 - t0, t2 - t1);
      std::printf(" plate: entries through the block callback during the construction: %.4e in %lld calls\n",
                  static_cast<double>(counts_all[0]), static_cast<long long>(counts_all[1]));
    }
    report_memory(rank, "the construction");

    z_c_bpack_factor(&matrix, &option, &statistics, &process_tree, &mesh);
    double t3 = MPI_Wtime();
    plate_get_counts_c(&counts[0], &counts[1]);
    int64_t counts_fac[2] = {0, 0};
    MPI_Allreduce(counts, counts_fac, 2, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
    if (rank == 0) {
      std::printf(" plate: wall time of the factorization call %.2f s\n", t3 - t2);
      std::printf(" plate: entries through the block callback during the factorization call: %.4e in %lld calls\n",
                  static_cast<double>(counts_fac[0] - counts_all[0]),
                  static_cast<long long>(counts_fac[1] - counts_all[1]));
    }
    report_memory(rank, "the factorization");

    // --pctol: the second H2 object, the factorization at the looser tolerance
    F2Cptr matrix2 = nullptr, option2 = nullptr, statistics2 = nullptr, mesh2 = nullptr, kernel2 = nullptr;
    if (h2_preconditioned) {
      z_c_bpack_copyoption(&option, &option2);
      z_c_bpack_set_I_option(&option2, "precon", 1);
      z_c_bpack_set_D_option(&option2, "tol_comp", po.pctol);
      z_c_bpack_set_D_option(&option2, "tol_rand", po.pctol);
      z_c_bpack_createstats(&statistics2);
      int nlevel2 = 0, tree2[1] = {nunk}, local_size2 = 0;
      std::vector<int> permutation2(nunk);
      const double s0 = MPI_Wtime();
      z_c_bpack_construct_init(&nunk, &dimension, coordinates.data(), &dummy_nearest_neighbor, &nlevel2, tree2,
                               permutation2.data(), &local_size2, &matrix2, &option2, &statistics2, &mesh2, &kernel2,
                               &process_tree, distance_callback, near_far_callback, &context);
      z_c_bpack_construct_element_compute(&matrix2, &option2, &statistics2, &mesh2, &kernel2, &process_tree,
                                          plate_entry_c, plate_block_c, &context);
      z_c_bpack_factor(&matrix2, &option2, &statistics2, &process_tree, &mesh2);
      const double s1 = MPI_Wtime();
      // both objects must number the unknowns alike: the vectors of the iteration go to both
      int mismatch = local_size2 != local_size ? 1 : 0, mismatch_all = 0;
      if (mismatch == 0) {
        for (int local_index = 0; local_index < local_size; ++local_index) {
          int new_index = local_index + 1, old1 = 0, old2 = 0;
          z_c_bpack_new2old(&mesh, &new_index, &old1);
          z_c_bpack_new2old(&mesh2, &new_index, &old2);
          if (old1 != old2) { mismatch = 1; break; }
        }
      }
      MPI_Allreduce(&mismatch, &mismatch_all, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
      if (mismatch_all != 0) throw std::runtime_error("--pctol: the two H2 objects number the unknowns differently");
      plate_get_counts_c(&counts[0], &counts[1]);
      int64_t counts_pc[2] = {0, 0};
      MPI_Allreduce(counts, counts_pc, 2, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
      if (rank == 0) {
        std::printf(" plate: preconditioner: H2 factorization at tolerance %.2e, wall time %.2f s\n", po.pctol, s1 - s0);
        std::printf(" plate: entries through the block callback for the preconditioner: %.4e in %lld calls\n",
                    static_cast<double>(counts_pc[0] - counts_fac[0]),
                    static_cast<long long>(counts_pc[1] - counts_fac[1]));
      }
      report_memory(rank, "the preconditioner");
    }

    if (po.solve != 0) {
      // plane-wave right-hand side in the library's order: local row i is the grid unknown new2old(i)
      std::vector<int> old_of(local_size);
      std::vector<_Complex double> right_hand_side(local_size), solution(local_size, 0.0);
#ifdef _OPENMP
#pragma omp parallel for
#endif
      for (int local_index = 0; local_index < local_size; ++local_index) {
        int new_index = local_index + 1, old_index = 0;
        z_c_bpack_new2old(&mesh, &new_index, &old_index);
        old_of[local_index] = old_index;
        plate_rhs_c(old_index, &right_hand_side[local_index]);
      }
      int nrhs = 1;
      double t4 = MPI_Wtime();
      IterationContext iteration;
      if (h2_preconditioned) {
        iteration.forward = &matrix;
        iteration.forward_option = &option;
        iteration.forward_statistics = &statistics;
        iteration.preconditioner = &matrix2;
        iteration.preconditioner_option = &option2;
        iteration.preconditioner_statistics = &statistics2;
        iteration.process_tree = &process_tree;
        F2Cptr iteration_kernel = nullptr;
        z_c_bpack_iter_usermatvec_precon(solution.data(), right_hand_side.data(), &local_size, &nrhs, &option,
                                         &statistics, &process_tree, &iteration_kernel, forward_product,
                                         preconditioner_solve, &iteration);
      } else {
        z_c_bpack_solve(solution.data(), right_hand_side.data(), &local_size, &nrhs, &matrix, &option,
                        &statistics, &process_tree);
      }
      double t5 = MPI_Wtime();
      if (h2_preconditioned && rank == 0) {
        std::printf(" plate: iteration: %d products of the compressed matrix in %.3f s, %d preconditioner solves in %.3f s\n",
                    iteration.products, iteration.product_time, iteration.solves, iteration.solve_time);
      }

      // norms; the solution in the numbering of the grid unknowns on every rank
      const long long sites = static_cast<long long>(po.L) * po.L;
      double local[3] = {0.0, 0.0, 0.0}, global[3] = {0.0, 0.0, 0.0};
      std::vector<double> x_local(2 * static_cast<std::size_t>(nunk), 0.0), x_global(2 * static_cast<std::size_t>(nunk), 0.0);
      for (int local_index = 0; local_index < local_size; ++local_index) {
        const int g = old_of[local_index];
        local[0] += abs_squared(right_hand_side[local_index]);
        local[1] += abs_squared(solution[local_index]);
        if ((g - 1) / sites + 1 <= 3) local[2] += abs_squared(solution[local_index]);
        x_local[2 * static_cast<std::size_t>(g - 1)] = __real__ solution[local_index];
        x_local[2 * static_cast<std::size_t>(g - 1) + 1] = __imag__ solution[local_index];
      }
      MPI_Allreduce(local, global, 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      // (in pieces: the count of MPI_Allreduce is an int)
      for (std::size_t off = 0; off < x_local.size(); off += (1u << 28)) {
        const int cnt = static_cast<int>(std::min<std::size_t>(1u << 28, x_local.size() - off));
        MPI_Allreduce(x_local.data() + off, x_global.data() + off, cnt, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      }
      if (rank == 0) {
        std::printf(" plate: wall time of the solve call %.3f s\n", t5 - t4);
        std::printf(" plate: 2-norm of the right-hand side %.8e, of the solution %.8e\n", std::sqrt(global[0]), std::sqrt(global[1]));
        std::printf(" 2-norm of the current coefficients: %.8e\n", std::sqrt(global[2]));
      }

      // residual of the solve on sampled rows of the exact matrix: rows 1 + mod(k*P, N), k = 1..nres
      if (po.nres > 0) {
        const int nres = std::min(po.nres, nunk);
        std::vector<int> rows;
        for (int k = 1; k <= nres; ++k) {
          if ((k - 1) % process_count != rank) continue;
          rows.push_back(1 + static_cast<int>((static_cast<long long>(k) * 2654435761LL) % nunk));
        }
        std::vector<_Complex double> res(rows.size() + 1);
        double t6 = MPI_Wtime();
        plate_row_residuals_c(static_cast<int>(rows.size()), rows.data(),
                              reinterpret_cast<const _Complex double*>(x_global.data()), res.data());
        double r2[2] = {0.0, 0.0}, r2g[2] = {0.0, 0.0};
        for (std::size_t k = 0; k < rows.size(); ++k) {
          r2[0] += abs_squared(res[k]);
          r2[1] = std::max(r2[1], abs_squared(res[k]));
        }
        double rmax = 0.0;
        MPI_Allreduce(&r2[0], &r2g[0], 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        MPI_Allreduce(&r2[1], &rmax, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        double t7 = MPI_Wtime();
        if (rank == 0) {
          // sum over the sample scaled to all rows: an estimate of |b - Z x| / |b| with the exact matrix
          std::printf(" plate: residual of the %s on %d sampled rows of the exact matrix: |b - Z x| / |b| estimated %.4e (largest row residual / rms right-hand side entry %.4e), %.1f s\n",
                      iterative ? "iterative solution" : "direct solve", nres, std::sqrt(r2g[0] * nunk / nres / global[0]), std::sqrt(rmax * nunk / global[0]), t7 - t6);
        }
      }
    }
    report_memory(rank, "the solve");

    if (rank == 0) std::cout << "Printing plate ButterflyPACK statistics\n";
    z_c_bpack_printstats(&statistics, &process_tree);
    if (h2_preconditioned) {
      if (rank == 0) std::cout << "Printing plate ButterflyPACK statistics of the preconditioner\n";
      z_c_bpack_printstats(&statistics2, &process_tree);
      z_c_bpack_deletestats(&statistics2);
      z_c_bpack_deletemesh(&mesh2);
      z_c_bpack_delete(&matrix2);
      z_c_bpack_deleteoption(&option2);
    }

    z_c_bpack_deletestats(&statistics);
    z_c_bpack_deletemesh(&mesh);
    if (matrix_format != 7 && kernel != nullptr) z_c_bpack_deletekernelquant(&kernel);
    z_c_bpack_delete(&matrix);
    z_c_bpack_deleteoption(&option);
    z_c_bpack_deleteproctree(&process_tree);
    plate_finalize_c();
  } catch (const std::exception& error) {
    std::cerr << "cplate (rank " << rank << "): " << error.what() << std::endl;
    MPI_Abort(MPI_COMM_WORLD, 1);
  }

#ifdef HAVE_MPI
  Cblacs_exit(1);
#endif
  MPI_Finalize();
  return 0;
}
