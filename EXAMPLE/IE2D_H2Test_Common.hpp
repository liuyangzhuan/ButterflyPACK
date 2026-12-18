// Shared implementation of the 2D volume integral equation H2 test drivers
// Laplace2D_H2Test_Driver.cpp and Helmholtz2D_H2Test_Driver.cpp.  The including
// file defines IE2D_KERNEL_LAPLACE or IE2D_KERNEL_HELMHOLTZ and calls
// ie2d::run(argc, argv).
//
// Both problems are the benchmarks of T. Liang, C. Chen, P.-G. Martinsson and
// G. Biros, "An O(N) distributed-memory parallel direct solver for planar
// integral equations" (IPDPS 2024, arXiv:2310.15458), discretized by
// piecewise-constant collocation on an n x n uniform grid of the unit square
// (N = n^2, h = 1/n, points at the cell centers):
//
//   Laplace (real, symmetric positive definite), first-kind volume IE:
//     A_ij = -h^2/(2 pi) log|x_i - x_j|,
//     A_ii = int_{[-h/2,h/2]^2} -1/(2 pi) log|x| dx
//          = -h^2/(2 pi) (log(h/sqrt 2) - 3/2 + pi/4).
//
//   Helmholtz (complex symmetric), Lippmann-Schwinger equation with the
//   scattering potential b(x) = exp(-32 |x - c|^2), c = (1/2, 1/2),
//   symmetrized by mu = sigma / sqrt(b):
//     A_ij = h^2 kappa^2 sqrt(b_i b_j) (i/4) H0^(1)(kappa |x_i - x_j|),
//     A_ii = 1 + kappa^2 b_i int_{[-h/2,h/2]^2} (i/4) H0^(1)(kappa |x|) dx.
//
// Both matrices have the form A = shift I + D G D with a translation-invariant
// G, so the exact matrix-vector product is a convolution on the grid.  The
// drivers apply it with a distributed FFT (MPI FFTW) on the zero-padded
// 2n x 2n grid; it defines the residuals they report and is the operator of
// the preconditioned iterations, as in the paper above.
//
// What a run does: builds the H2 factorization (format 7), solves A x = b for
// a uniform random b with one application of the factorization, reports the
// relative residual ||A x - b|| / ||b|| against the exact operator, and then
// counts the PCG (Laplace) or GMRES (Helmholtz) iterations that reach
// tol_itersol from a zero initial guess with the factorization as the
// preconditioner.

#ifndef IE2D_H2TEST_COMMON_HPP
#define IE2D_H2TEST_COMMON_HPP

#if defined(IE2D_KERNEL_LAPLACE) == defined(IE2D_KERNEL_HELMHOLTZ)
#error "define exactly one of IE2D_KERNEL_LAPLACE and IE2D_KERNEL_HELMHOLTZ"
#endif

#include <algorithm>
#include <cctype>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

#include <sys/resource.h>

#include <mpi.h>
#include <fftw3-mpi.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#ifdef IE2D_KERNEL_HELMHOLTZ
#include "zBPACK_wrapper.h"
#define IE2D_BPACK(name) z_c_bpack_##name
#else
#include "dBPACK_wrapper.h"
#define IE2D_BPACK(name) d_c_bpack_##name
#endif

extern "C" void Cblacs_exit(int);

namespace ie2d {

constexpr double kPi = 3.14159265358979323846264338327950288;

#ifdef IE2D_KERNEL_HELMHOLTZ
using Scalar = std::complex<double>;
using ApiScalar = _Complex double;
constexpr bool kComplex = true;
constexpr const char* kKernelName = "Helmholtz (Lippmann-Schwinger)";
constexpr const char* kDriverName = "Helmholtz2D_H2Test_Driver";
constexpr int kDefaultIterSolver = 2;   // GMRES
#else
using Scalar = double;
using ApiScalar = double;
constexpr bool kComplex = false;
constexpr const char* kKernelName = "Laplace";
constexpr const char* kDriverName = "Laplace2D_H2Test_Driver";
constexpr int kDefaultIterSolver = 4;   // CG
#endif

inline ApiScalar* api(Scalar* p) { return reinterpret_cast<ApiScalar*>(p); }
inline const ApiScalar* api(const Scalar* p) { return reinterpret_cast<const ApiScalar*>(p); }

// ------------------------------------------------------------------ options

struct Options {
  int64_t grid_size = 1024;
  int num_levels = 0;
  int64_t nmin_leaf = 64;
  bool nmin_leaf_set = false;
  double tol_comp = 1e-6;
  int64_t reduction_threshold = 4;
  int ca_level = 10000;        // 10000: Color on every level; smaller: CA from that level down
  int distributed64 = 1;
  int verbosity = 1;
  double kappa = 25.0;         // Helmholtz wavenumber
  int ppw = 0;                 // Helmholtz: > 0 sets kappa = 2 pi n / ppw
  int nsolve = 2;              // timed applications of the factorization
  int check_rows = 8;          // rows of the FFT operator checked against the entry formula
  int itersolve = 1;           // run the preconditioned iteration
  bool show_help = false;
};

inline std::string normalize_option_name(std::string name) {
  std::transform(name.begin(), name.end(), name.begin(), [](unsigned char c) {
    if (c == '-') return '_';
    return static_cast<char>(std::tolower(c));
  });
  return name;
}

inline int64_t parse_int64(const std::string& text, const char* name) {
  size_t used = 0;
  long long value = 0;
  try {
    value = std::stoll(text, &used);
  } catch (const std::exception&) {
    throw std::invalid_argument(std::string("invalid ") + name + ": " + text);
  }
  if (used != text.size()) throw std::invalid_argument(std::string("invalid ") + name + ": " + text);
  return static_cast<int64_t>(value);
}

inline double parse_double(const std::string& text, const char* name) {
  size_t used = 0;
  double value = 0.0;
  try {
    value = std::stod(text, &used);
  } catch (const std::exception&) {
    throw std::invalid_argument(std::string("invalid ") + name + ": " + text);
  }
  if (used != text.size() || !std::isfinite(value)) {
    throw std::invalid_argument(std::string("invalid ") + name + ": " + text);
  }
  return value;
}

// The driver's own options.  Every other "--name value" pair is left to
// c_bpack_set_option_from_command_line (tol_itersol, n_iter, iter_solver,
// gmres_restart, precon, elem_extract, the H2_* options, ...).
inline Options parse_options(int argc, char** argv) {
  Options o;
  for (int i = 1; i < argc; ++i) {
    std::string argument = argv[i];
    if (argument == "--help" || argument == "-h") {
      o.show_help = true;
      continue;
    }
    if (argument.rfind("--", 0) != 0) continue;   // a value of an option handled elsewhere
    argument.erase(0, 2);
    const size_t equals = argument.find('=');
    const std::string name = normalize_option_name(argument.substr(0, equals));
    std::string value;
    bool have_value = false;
    if (equals != std::string::npos) {
      value = argument.substr(equals + 1);
      have_value = true;
    } else if (i + 1 < argc && std::strncmp(argv[i + 1], "--", 2) != 0) {
      value = argv[i + 1];
      have_value = true;
    }
    auto need = [&]() -> const std::string& {
      if (!have_value) throw std::invalid_argument("missing value after --" + name);
      if (equals == std::string::npos) ++i;
      return value;
    };

    if (name == "grid_size" || name == "grid") {
      o.grid_size = parse_int64(need(), "grid_size");
    } else if (name == "num_levels" || name == "levels") {
      o.num_levels = static_cast<int>(parse_int64(need(), "num_levels"));
    } else if (name == "tol_comp" || name == "tolerance") {
      o.tol_comp = parse_double(need(), "tol_comp");
    } else if (name == "nmin_leaf") {
      o.nmin_leaf = parse_int64(need(), "Nmin_leaf");
      o.nmin_leaf_set = true;
    } else if (name == "reduction_threshold") {
      o.reduction_threshold = parse_int64(need(), "reduction_threshold");
    } else if (name == "ca_level") {
      o.ca_level = static_cast<int>(parse_int64(need(), "CA_level"));
    } else if (name == "distributed64") {
      o.distributed64 = static_cast<int>(parse_int64(need(), "distributed64"));
    } else if (name == "verbosity") {
      o.verbosity = static_cast<int>(parse_int64(need(), "verbosity"));
    } else if (name == "kappa") {
      o.kappa = parse_double(need(), "kappa");
    } else if (name == "ppw") {
      o.ppw = static_cast<int>(parse_int64(need(), "ppw"));
    } else if (name == "nsolve") {
      o.nsolve = static_cast<int>(parse_int64(need(), "nsolve"));
    } else if (name == "check_rows") {
      o.check_rows = static_cast<int>(parse_int64(need(), "check_rows"));
    } else if (name == "itersolve") {
      o.itersolve = static_cast<int>(parse_int64(need(), "itersolve"));
    }
  }

  if (o.grid_size < 2) throw std::invalid_argument("grid_size must be at least 2");
  if (o.grid_size > (int64_t{1} << 30)) throw std::invalid_argument("grid_size is too large");
  if (!(o.tol_comp > 0.0)) throw std::invalid_argument("tol_comp must be positive");
  if (o.distributed64 != 0 && o.distributed64 != 1) throw std::invalid_argument("distributed64 must be 0 or 1");
  if (o.nsolve < 1) throw std::invalid_argument("nsolve must be at least 1");
  if (o.check_rows < 0) throw std::invalid_argument("check_rows must be nonnegative");
  if (o.ppw < 0) throw std::invalid_argument("ppw must be nonnegative");
  if (o.ppw > 0) o.kappa = 2.0 * kPi * static_cast<double>(o.grid_size) / static_cast<double>(o.ppw);
  if (kComplex && !(o.kappa > 0.0)) throw std::invalid_argument("kappa must be positive");

  if (o.num_levels != 0) {
    if (o.num_levels < 2 || o.num_levels >= 31) throw std::invalid_argument("num_levels must be between 2 and 30");
    const int64_t boxes = int64_t{1} << (o.num_levels - 1);
    if (o.grid_size % boxes != 0) throw std::invalid_argument("grid_size must be divisible by 2^(num_levels-1)");
    const int64_t leaf = o.grid_size / boxes;
    if (o.nmin_leaf_set && o.nmin_leaf != leaf * leaf) {
      throw std::invalid_argument("Nmin_leaf conflicts with the requested num_levels and grid_size");
    }
    o.nmin_leaf = leaf * leaf;
  }
  const int64_t points = o.grid_size * o.grid_size;
  if (o.nmin_leaf <= 0 || o.nmin_leaf > points) throw std::invalid_argument("Nmin_leaf must lie in [1, N]");
  if (o.reduction_threshold <= 0) throw std::invalid_argument("reduction_threshold must be positive");
  if (o.distributed64 == 0 && points > std::numeric_limits<int>::max()) {
    throw std::invalid_argument("the legacy C API requires N <= INT_MAX; use --distributed64 1");
  }
  return o;
}

inline void print_usage(const char* executable) {
  std::cout
      << "Usage: " << executable << " [options]\n\n"
      << "H2 factorization (format 7) of the 2D " << kKernelName << " volume integral equation on an\n"
      << "n x n uniform grid of the unit square (benchmarks of arXiv:2310.15458).\n\n"
      << "Driver options:\n"
      << "  --grid-size <n>            grid points per dimension (N = n^2; default 1024)\n"
      << "  --tol-comp <eps>           compression tolerance (default 1e-6)\n"
      << "  --Nmin_leaf <count>        points per leaf box (default 64)\n"
      << "  --num-levels <count>       tree levels (sets Nmin_leaf instead)\n"
      << "  --reduction_threshold <c>  boxes per process below which processes are merged (default 4)\n"
      << "  --CA_level <level>         10000: Color on every level (default); 0: CA where eligible\n"
      << "  --distributed64 <0|1>      1: distributed 64-bit input (default); 0: legacy 32-bit API\n"
#ifdef IE2D_KERNEL_HELMHOLTZ
      << "  --kappa <k>                wavenumber (default 25)\n"
      << "  --ppw <count>              points per wavelength: kappa = 2 pi n / ppw (overrides --kappa)\n"
#endif
      << "  --nsolve <count>           timed applications of the factorization (default 2)\n"
      << "  --itersolve <0|1>          run the preconditioned " << (kComplex ? "GMRES" : "CG")
      << " iteration (default 1)\n"
      << "  --check_rows <count>       rows of the FFT operator checked against the entry formula (default 8)\n"
      << "  --verbosity <-1|0|1>\n\n"
      << "Every other option goes to the library, e.g. --tol_itersol (default 1e-12), --n_iter (default 200),\n"
      << "--iter_solver (1 TFQMR, 2 GMRES, 3 iterative refinement, 4 CG), --gmres_restart, --elem_extract,\n"
      << "--H2_use_sketch (default 2), --H2_lazy_schur (default 2), --H2_GEMM_split (default 16),\n"
      << "--H2_XRR_factor, --H2_ID_proxy and --H2_ID_radius (both need --distributed64 0), --H2_CA_*.\n";
}

// ------------------------------------------------------------------- kernel

// A_ij = shift delta_ij + d(x_i) d(x_j) G(|x_i - x_j|), G(0) = g_self.
class Kernel {
 public:
  Kernel(int64_t grid_size, double kappa)
      : n_(grid_size), h_(1.0 / static_cast<double>(grid_size)), kappa_(kappa) {
    const double h2 = h_ * h_;
#ifdef IE2D_KERNEL_HELMHOLTZ
    quarter_h2_ = 0.25 * h2;
    // int_{[-h/2,h/2]^2} (i/4) H0^(1)(kappa |x|) dx in polar coordinates over the
    // eight triangles of the cell: the radial integral is closed form,
    //   int_0^R H0^(1)(kappa r) r dr = R H1^(1)(kappa R)/kappa + 2i/(pi kappa^2),
    // and the remaining integrand is smooth in the angle.  The Y1 term cancels
    // against 2/(pi kappa^2) for small kappa R, hence the extended precision.
    static const int kNodes = 64;
    std::vector<long double> x(kNodes), w(kNodes);
    gauss_legendre(kNodes, x.data(), w.data());
    const long double k = kappa_;
    const long double quarter_pi = 0.785398163397448309615660845819875721L;
    const long double pi = 4.0L * quarter_pi;
    long double re = 0.0L, im = 0.0L;   // of int_0^{pi/4} int_0^{R(theta)} H0^(1)(kappa r) r dr dtheta
    for (int q = 0; q < kNodes; ++q) {
      const long double theta = 0.5L * quarter_pi * (x[q] + 1.0L);
      const long double weight = 0.5L * quarter_pi * w[q];
      const long double R = 0.5L * static_cast<long double>(h_) / cosl(theta);
      re += weight * (R * j1l(k * R) / k);
      im += weight * (R * y1l(k * R) / k + 2.0L / (pi * k * k));
    }
    // times 8 (i/4) = 2i
    g_self_ = Scalar(static_cast<double>(-2.0L * im), static_cast<double>(2.0L * re));
#else
    log_scale_ = h2 / (4.0 * kPi);     // -h^2/(2 pi) log r = -h^2/(4 pi) log r^2
    g_self_ = -(h2 / (2.0 * kPi)) * (std::log(h_ / std::sqrt(2.0)) - 1.5 + 0.25 * kPi);
#endif
  }

  int64_t grid_size() const { return n_; }
  double spacing() const { return h_; }
  double kappa() const { return kappa_; }
  Scalar g_self() const { return g_self_; }

  // zero-based global index -> grid indices and cell center
  void grid_index(int64_t index, int64_t& i, int64_t& j) const {
    i = index / n_;
    j = index % n_;
  }
  void coordinate(int64_t index, double* point) const {
    int64_t i, j;
    grid_index(index, i, j);
    point[0] = (static_cast<double>(i) + 0.5) * h_;
    point[1] = (static_cast<double>(j) + 0.5) * h_;
  }

  // G at squared distance r2 > 0
  Scalar g(double r2) const {
#ifdef IE2D_KERNEL_HELMHOLTZ
    const double z = kappa_ * std::sqrt(r2);
    return Scalar(-quarter_h2_ * ::y0(z), quarter_h2_ * ::j0(z));
#else
    return -log_scale_ * std::log(r2);
#endif
  }

#ifdef IE2D_KERNEL_HELMHOLTZ
  static constexpr double kShift = 1.0;
  // d(x) = kappa sqrt(b(x)), b(x) = exp(-32 |x - c|^2)
  double weight(const double* x) const {
    const double dx = x[0] - 0.5, dy = x[1] - 0.5;
    return kappa_ * std::exp(-16.0 * (dx * dx + dy * dy));
  }
#else
  static constexpr double kShift = 0.0;
  double weight(const double*) const { return 1.0; }
#endif

  Scalar entry(int64_t row_id, int64_t column_id, const double* x, const double* y) const {
    if (row_id == column_id) {
      const double d = weight(x);
      return Scalar(kShift) + (d * d) * g_self_;
    }
    const double dx = x[0] - y[0], dy = x[1] - y[1];
    return (weight(x) * weight(y)) * g(dx * dx + dy * dy);
  }

  // column-major rows x columns block from point-major coordinates
  void block(int64_t rows, int64_t columns, const int64_t* row_ids, const int64_t* column_ids,
             const double* row_coordinates, const double* column_coordinates, Scalar* output,
             int64_t leading_dimension) const {
#ifdef IE2D_KERNEL_HELMHOLTZ
    std::vector<double> row_weight(static_cast<size_t>(rows));
    for (int64_t r = 0; r < rows; ++r) row_weight[static_cast<size_t>(r)] = weight(row_coordinates + 2 * r);
#endif
    for (int64_t c = 0; c < columns; ++c) {
      const double* y = column_coordinates + 2 * c;
      const int64_t column_id = column_ids[c];
      Scalar* out = output + c * leading_dimension;
#ifdef IE2D_KERNEL_HELMHOLTZ
      const double column_weight = weight(y);
#endif
      for (int64_t r = 0; r < rows; ++r) {
        const double* x = row_coordinates + 2 * r;
        if (row_ids[r] == column_id) {
          out[r] = entry(row_ids[r], column_id, x, y);
          continue;
        }
        const double dx = x[0] - y[0], dy = x[1] - y[1];
#ifdef IE2D_KERNEL_HELMHOLTZ
        out[r] = (row_weight[static_cast<size_t>(r)] * column_weight) * g(dx * dx + dy * dy);
#else
        out[r] = g(dx * dx + dy * dy);
#endif
      }
    }
  }

 private:
  // Gauss-Legendre nodes and weights on [-1, 1] by Newton's iteration
  static void gauss_legendre(int count, long double* x, long double* w) {
    const long double pi = 3.14159265358979323846264338327950288L;
    for (int i = 0; i < (count + 1) / 2; ++i) {
      long double z = cosl(pi * (i + 0.75L) / (count + 0.5L));
      long double derivative = 0.0L;
      for (int iteration = 0; iteration < 100; ++iteration) {
        long double p1 = 1.0L, p2 = 0.0L;
        for (int j = 1; j <= count; ++j) {
          const long double p3 = p2;
          p2 = p1;
          p1 = ((2.0L * j - 1.0L) * z * p2 - (j - 1.0L) * p3) / j;
        }
        derivative = count * (z * p1 - p2) / (z * z - 1.0L);
        const long double step = p1 / derivative;
        z -= step;
        if (fabsl(step) < 1e-19L) break;
      }
      x[i] = -z;
      x[count - 1 - i] = z;
      w[i] = w[count - 1 - i] = 2.0L / ((1.0L - z * z) * derivative * derivative);
    }
  }

  int64_t n_;
  double h_;
  double kappa_;
  Scalar g_self_{};
#ifdef IE2D_KERNEL_HELMHOLTZ
  double quarter_h2_ = 0.0;
#else
  double log_scale_ = 0.0;
#endif
};

// ----------------------------------------------------- exact operator (FFT)

// y = A x for vectors distributed like the points: entry l of a rank's vector
// belongs to the grid point with zero-based global index local_ids[l].  The
// convolution with G runs on the zero-padded 2n x 2n grid in FFTW's slab
// decomposition; the vector entries are routed to the slabs and back.
class GridOperator {
 public:
  GridOperator(const Kernel& kernel, MPI_Comm comm, const std::vector<int64_t>& local_ids)
      : kernel_(kernel), comm_(comm), n_(kernel.grid_size()), m_(2 * kernel.grid_size()) {
    const double t0 = MPI_Wtime();
    int size = 1;
    MPI_Comm_size(comm_, &size);
    const size_t local_count = local_ids.size();

    ptrdiff_t local_n0 = 0, local_0_start = 0, local_1_start = 0;
    alloc_ = fftw_mpi_local_size_2d_transposed(m_, m_, comm_, &local_n0, &local_0_start, &local_n1_,
                                               &local_1_start);
    data_ = fftw_alloc_complex(static_cast<size_t>(alloc_));
    khat_ = fftw_alloc_complex(static_cast<size_t>(alloc_));
    if (data_ == nullptr || khat_ == nullptr) throw std::runtime_error("GridOperator: FFTW allocation failed");
    forward_ = fftw_mpi_plan_dft_2d(m_, m_, data_, data_, comm_, FFTW_FORWARD,
                                    FFTW_ESTIMATE | FFTW_MPI_TRANSPOSED_OUT);
    backward_ = fftw_mpi_plan_dft_2d(m_, m_, data_, data_, comm_, FFTW_BACKWARD,
                                     FFTW_ESTIMATE | FFTW_MPI_TRANSPOSED_IN);
    if (forward_ == nullptr || backward_ == nullptr) throw std::runtime_error("GridOperator: FFTW planning failed");

    // transform of the periodized kernel, in the transposed layout the
    // forward plan produces, scaled by the 1/(2n)^2 of the round trip
    std::complex<double>* data = reinterpret_cast<std::complex<double>*>(data_);
    std::fill(data, data + alloc_, std::complex<double>(0.0));
    const double h2 = kernel_.spacing() * kernel_.spacing();
    #pragma omp parallel for schedule(static)
    for (ptrdiff_t row = 0; row < local_n0; ++row) {
      const int64_t i = local_0_start + row;
      if (i == n_) continue;   // the offset -n never pairs two grid points
      const int64_t di = i < n_ ? i : i - m_;
      std::complex<double>* line = data + row * m_;
      for (int64_t j = 0; j < n_; ++j) {
        const std::complex<double> value =
            (di == 0 && j == 0) ? std::complex<double>(kernel_.g_self())
                                : std::complex<double>(kernel_.g(static_cast<double>(di * di + j * j) * h2));
        line[j] = value;
        if (j > 0) line[m_ - j] = value;
      }
    }
    fftw_execute(forward_);
    std::complex<double>* khat = reinterpret_cast<std::complex<double>*>(khat_);
    const double scale = 1.0 / (static_cast<double>(m_) * static_cast<double>(m_));
    for (ptrdiff_t q = 0; q < alloc_; ++q) khat[q] = scale * data[q];

    // routes: each vector entry goes to the rank owning its row of the grid
    std::vector<int64_t> slab_start(static_cast<size_t>(size)), slab_count(static_cast<size_t>(size));
    int64_t my_start = local_0_start, my_count = local_n0;
    MPI_Allgather(&my_start, 1, MPI_INT64_T, slab_start.data(), 1, MPI_INT64_T, comm_);
    MPI_Allgather(&my_count, 1, MPI_INT64_T, slab_count.data(), 1, MPI_INT64_T, comm_);
    std::vector<int> row_owner(static_cast<size_t>(n_), -1);
    for (int r = 0; r < size; ++r) {
      for (int64_t i = slab_start[static_cast<size_t>(r)];
           i < slab_start[static_cast<size_t>(r)] + slab_count[static_cast<size_t>(r)] && i < n_; ++i) {
        row_owner[static_cast<size_t>(i)] = r;
      }
    }
    send_counts_.assign(static_cast<size_t>(size), 0);
    std::vector<int> destination(local_count);
    for (size_t l = 0; l < local_count; ++l) {
      const int64_t i = local_ids[l] / n_;
      const int owner = row_owner[static_cast<size_t>(i)];
      if (owner < 0) throw std::runtime_error("GridOperator: a grid row has no owner");
      destination[l] = owner;
      if (send_counts_[static_cast<size_t>(owner)] == std::numeric_limits<int>::max()) {
        throw std::overflow_error("GridOperator: a message count exceeds INT_MAX");
      }
      ++send_counts_[static_cast<size_t>(owner)];
    }
    send_displs_.assign(static_cast<size_t>(size), 0);
    for (int r = 1; r < size; ++r) {
      const int64_t next = static_cast<int64_t>(send_displs_[static_cast<size_t>(r - 1)]) +
                           send_counts_[static_cast<size_t>(r - 1)];
      if (next > std::numeric_limits<int>::max()) throw std::overflow_error("GridOperator: local size exceeds INT_MAX");
      send_displs_[static_cast<size_t>(r)] = static_cast<int>(next);
    }
    send_order_.resize(local_count);
    std::vector<int64_t> send_position(local_count);
    {
      std::vector<int> cursor(send_displs_);
      for (size_t l = 0; l < local_count; ++l) {
        const int r = destination[l];
        const int k = cursor[static_cast<size_t>(r)]++;
        send_order_[static_cast<size_t>(k)] = static_cast<int>(l);
        const int64_t i = local_ids[l] / n_, j = local_ids[l] % n_;
        send_position[static_cast<size_t>(k)] = (i - slab_start[static_cast<size_t>(r)]) * m_ + j;
      }
    }
    recv_counts_.assign(static_cast<size_t>(size), 0);
    MPI_Alltoall(send_counts_.data(), 1, MPI_INT, recv_counts_.data(), 1, MPI_INT, comm_);
    recv_displs_.assign(static_cast<size_t>(size), 0);
    int64_t received = recv_counts_.empty() ? 0 : recv_counts_[0];
    for (int r = 1; r < size; ++r) {
      if (received > std::numeric_limits<int>::max()) throw std::overflow_error("GridOperator: slab size exceeds INT_MAX");
      recv_displs_[static_cast<size_t>(r)] = static_cast<int>(received);
      received += recv_counts_[static_cast<size_t>(r)];
    }
    if (received > std::numeric_limits<int>::max()) throw std::overflow_error("GridOperator: slab size exceeds INT_MAX");
    recv_position_.resize(static_cast<size_t>(received));
    MPI_Alltoallv(send_position.data(), send_counts_.data(), send_displs_.data(), MPI_INT64_T,
                  recv_position_.data(), recv_counts_.data(), recv_displs_.data(), MPI_INT64_T, comm_);
    send_buffer_.resize(local_count);
    recv_buffer_.resize(static_cast<size_t>(received));

    weights_.resize(local_count);
    for (size_t l = 0; l < local_count; ++l) {
      double point[2];
      kernel_.coordinate(local_ids[l], point);
      weights_[l] = kernel_.weight(point);
    }
    setup_seconds_ = MPI_Wtime() - t0;
  }

  ~GridOperator() {
    if (forward_ != nullptr) fftw_destroy_plan(forward_);
    if (backward_ != nullptr) fftw_destroy_plan(backward_);
    if (data_ != nullptr) fftw_free(data_);
    if (khat_ != nullptr) fftw_free(khat_);
  }
  GridOperator(const GridOperator&) = delete;
  GridOperator& operator=(const GridOperator&) = delete;

  void apply(const Scalar* x, Scalar* y) {
    const double t0 = MPI_Wtime();
    const size_t local_count = send_order_.size();
    for (size_t k = 0; k < local_count; ++k) {
      const size_t l = static_cast<size_t>(send_order_[k]);
      send_buffer_[k] = weights_[l] * std::complex<double>(x[l]);
    }
    MPI_Alltoallv(send_buffer_.data(), send_counts_.data(), send_displs_.data(), MPI_C_DOUBLE_COMPLEX,
                  recv_buffer_.data(), recv_counts_.data(), recv_displs_.data(), MPI_C_DOUBLE_COMPLEX, comm_);
    std::complex<double>* data = reinterpret_cast<std::complex<double>*>(data_);
    const std::complex<double>* khat = reinterpret_cast<const std::complex<double>*>(khat_);
    std::fill(data, data + alloc_, std::complex<double>(0.0));
    for (size_t k = 0; k < recv_buffer_.size(); ++k) data[recv_position_[k]] = recv_buffer_[k];
    fftw_execute(forward_);
    const ptrdiff_t transformed = local_n1_ * m_;
    for (ptrdiff_t q = 0; q < transformed; ++q) data[q] *= khat[q];
    fftw_execute(backward_);
    for (size_t k = 0; k < recv_buffer_.size(); ++k) recv_buffer_[k] = data[recv_position_[k]];
    MPI_Alltoallv(recv_buffer_.data(), recv_counts_.data(), recv_displs_.data(), MPI_C_DOUBLE_COMPLEX,
                  send_buffer_.data(), send_counts_.data(), send_displs_.data(), MPI_C_DOUBLE_COMPLEX, comm_);
    for (size_t k = 0; k < local_count; ++k) {
      const size_t l = static_cast<size_t>(send_order_[k]);
      const std::complex<double> value = Kernel::kShift * std::complex<double>(x[l]) + weights_[l] * send_buffer_[k];
#ifdef IE2D_KERNEL_HELMHOLTZ
      y[l] = value;
#else
      y[l] = value.real();
#endif
    }
    apply_seconds_ += MPI_Wtime() - t0;
    ++applications_;
  }

  double setup_seconds() const { return setup_seconds_; }
  double apply_seconds() const { return apply_seconds_; }
  int64_t applications() const { return applications_; }

 private:
  const Kernel& kernel_;
  MPI_Comm comm_;
  int64_t n_, m_;
  ptrdiff_t alloc_ = 0, local_n1_ = 0;
  fftw_complex* data_ = nullptr;
  fftw_complex* khat_ = nullptr;
  fftw_plan forward_ = nullptr, backward_ = nullptr;
  std::vector<int> send_counts_, send_displs_, recv_counts_, recv_displs_, send_order_;
  std::vector<int64_t> recv_position_;
  std::vector<std::complex<double>> send_buffer_, recv_buffer_;
  std::vector<double> weights_;
  double setup_seconds_ = 0.0, apply_seconds_ = 0.0;
  int64_t applications_ = 0;
};

// -------------------------------------------------------------- application

struct Resources {
  F2Cptr option = nullptr;
  F2Cptr stats = nullptr;
  F2Cptr process_tree = nullptr;
  F2Cptr matrix = nullptr;
  F2Cptr mesh = nullptr;
  F2Cptr construction_kernel = nullptr;
  F2Cptr iterative_kernel = nullptr;

  ~Resources() {
    if (stats != nullptr) IE2D_BPACK(deletestats)(&stats);
    if (process_tree != nullptr) IE2D_BPACK(deleteproctree)(&process_tree);
    if (mesh != nullptr) IE2D_BPACK(deletemesh)(&mesh);
    if (iterative_kernel != nullptr) IE2D_BPACK(deletekernelquant)(&iterative_kernel);
    if (construction_kernel != nullptr) IE2D_BPACK(deletekernelquant)(&construction_kernel);
    if (matrix != nullptr) IE2D_BPACK(delete)(&matrix);
    if (option != nullptr) IE2D_BPACK(deleteoption)(&option);
  }
};

struct Application {
  const Kernel* kernel = nullptr;
  GridOperator* grid_operator = nullptr;
  Resources* resources = nullptr;
  std::vector<double> locations;           // legacy API: all points, on every rank
  std::vector<int64_t> local_ids;          // zero-based global index of each local vector entry
  int local_points = 0;
  int verbosity = 1;
  int64_t operator_applications = 0;
  int64_t preconditioner_applications = 0;
  double preconditioner_seconds = 0.0;

  void apply_operator(const Scalar* input, Scalar* output) {
    grid_operator->apply(input, output);
    ++operator_applications;
  }

  // one application of the factorization: output = A_H2^{-1} input
  void apply_inverse(const Scalar* input, Scalar* output, bool quiet) {
    const double t0 = MPI_Wtime();
    int nrhs = 1;
    int count = local_points;
    if (quiet) IE2D_BPACK(set_I_option)(&resources->option, "verbosity", -1);
    IE2D_BPACK(solve)(api(output), const_cast<ApiScalar*>(api(input)), &count, &nrhs, &resources->matrix,
                      &resources->option, &resources->stats, &resources->process_tree);
    if (quiet) IE2D_BPACK(set_I_option)(&resources->option, "verbosity", verbosity);
    preconditioner_seconds += MPI_Wtime() - t0;
    ++preconditioner_applications;
  }
};

// legacy (32-bit) entry callbacks: one-based indices into the global point list
inline void entry_callback(int* row, int* column, ApiScalar* value, C2Fptr quant) {
  const auto* app = static_cast<Application*>(quant);
  const double* x = app->locations.data() + 2 * static_cast<size_t>(*row - 1);
  const double* y = app->locations.data() + 2 * static_cast<size_t>(*column - 1);
  *reinterpret_cast<Scalar*>(value) = app->kernel->entry(*row, *column, x, y);
}

inline void block_callback(int* ninter, int* nallrows, int* nallcols, int64_t* nalldat_loc, int* allrows,
                           int* allcols, ApiScalar* alldat_loc, int* rowidx, int* colidx, int* pgidx, int* npmap,
                           int* pmaps, C2Fptr quant) {
  const auto* app = static_cast<Application*>(quant);
  int world_rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &world_rank);
  Scalar* values = reinterpret_cast<Scalar*>(alldat_loc);
  int64_t row_offset = 0, column_offset = 0, value_offset = 0;
  for (int interaction = 0; interaction < *ninter; ++interaction) {
    const int group = pgidx[interaction];
    const int nprow = pmaps[group];
    const int npcol = pmaps[*npmap + group];
    const int owner = pmaps[2 * (*npmap) + group];
    const int rows = rowidx[interaction];
    const int columns = colidx[interaction];
    if (nprow * npcol != 1) {
      if (world_rank == 0) std::cerr << kDriverName << ": block callback supports single-process blocks only\n";
      MPI_Abort(MPI_COMM_WORLD, 2);
    }
    if (*npmap == 1 || world_rank == owner) {
      for (int c = 0; c < columns; ++c) {
        const int column = allcols[column_offset + c];
        const double* y = app->locations.data() + 2 * static_cast<size_t>(column - 1);
        for (int r = 0; r < rows; ++r) {
          const int row = allrows[row_offset + r];
          const double* x = app->locations.data() + 2 * static_cast<size_t>(row - 1);
          values[value_offset + r + static_cast<int64_t>(c) * rows] = app->kernel->entry(row, column, x, y);
        }
      }
      value_offset += static_cast<int64_t>(rows) * columns;
    }
    row_offset += rows;
    column_offset += columns;
  }
  (void)nallrows;
  (void)nallcols;
  (void)nalldat_loc;
}

// distributed 64-bit entry callbacks: one-based global IDs and coordinates
inline void entry_callback64(const int64_t* row, const int64_t* column, const double* row_coordinate,
                             const double* column_coordinate, const int* dimension, ApiScalar* value,
                             C2Fptr quant) {
  const auto* app = static_cast<Application*>(quant);
  if (*dimension != 2) throw std::invalid_argument("entry_callback64 requires dimension=2");
  *reinterpret_cast<Scalar*>(value) = app->kernel->entry(*row, *column, row_coordinate, column_coordinate);
}

inline void block_callback64(const int64_t* rows, const int64_t* columns, const int64_t* row_ids,
                             const int64_t* column_ids, const double* row_coordinates,
                             const double* column_coordinates, const int* dimension, ApiScalar* output,
                             const int64_t* leading_dimension, C2Fptr quant) {
  const auto* app = static_cast<Application*>(quant);
  if (*dimension != 2 || *leading_dimension < *rows) throw std::invalid_argument("invalid 2D distributed block metadata");
  app->kernel->block(*rows, *columns, row_ids, column_ids, row_coordinates, column_coordinates,
                     reinterpret_cast<Scalar*>(output), *leading_dimension);
}

inline void distance_callback(int*, int*, double* value, C2Fptr) { *value = 0.0; }
inline void near_far_callback(int*, int*, int* value, C2Fptr) { *value = 0; }

inline void operator_callback(const char* trans, int* input_local_size, int* output_local_size,
                              int* number_of_vectors, const ApiScalar* input, ApiScalar* output, C2Fptr quant) {
  auto* app = static_cast<Application*>(quant);
  // A is symmetric, so the transposed product is the same convolution
  if ((trans[0] != 'N' && trans[0] != 'n' && trans[0] != 'T' && trans[0] != 't') ||
      *input_local_size != app->local_points || *output_local_size != app->local_points ||
      *number_of_vectors != 1) {
    std::cerr << kDriverName << ": the exact operator takes one vector, not conjugated" << std::endl;
    MPI_Abort(MPI_COMM_WORLD, 3);
  }
  app->apply_operator(reinterpret_cast<const Scalar*>(input), reinterpret_cast<Scalar*>(output));
}

inline void preconditioner_callback(const char* trans, int* input_local_size, int* output_local_size,
                                    int* number_of_vectors, const ApiScalar* input, ApiScalar* output,
                                    C2Fptr quant) {
  auto* app = static_cast<Application*>(quant);
  if ((trans[0] != 'N' && trans[0] != 'n') || *input_local_size != app->local_points ||
      *output_local_size != app->local_points || *number_of_vectors != 1) {
    std::cerr << kDriverName << ": the H2 preconditioner takes one vector, not transposed" << std::endl;
    MPI_Abort(MPI_COMM_WORLD, 4);
  }
  try {
    app->apply_inverse(reinterpret_cast<const Scalar*>(input), reinterpret_cast<Scalar*>(output), true);
  } catch (const std::exception& error) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    std::cerr << kDriverName << ": H2 preconditioner failed on rank " << rank << ": " << error.what() << std::endl;
    MPI_Abort(MPI_COMM_WORLD, 4);
  }
}

// ------------------------------------------------------------------ helpers

inline uint64_t splitmix64(uint64_t value) {
  value += 0x9e3779b97f4a7c15ULL;
  value = (value ^ (value >> 30)) * 0xbf58476d1ce4e5b9ULL;
  value = (value ^ (value >> 27)) * 0x94d049bb133111ebULL;
  return value ^ (value >> 31);
}

// uniform in [0, 1), a function of the global index only (independent of the
// number of processes)
inline double uniform_from_hash(uint64_t key) {
  return static_cast<double>(splitmix64(key) >> 11) * (1.0 / 9007199254740992.0);
}

inline Scalar random_rhs_entry(int64_t global_index) {
  const uint64_t base = splitmix64(0x243f6a8885a308d3ULL ^ static_cast<uint64_t>(global_index));
#ifdef IE2D_KERNEL_HELMHOLTZ
  return Scalar(uniform_from_hash(base), uniform_from_hash(base ^ 0x13198a2e03707344ULL));
#else
  return uniform_from_hash(base);
#endif
}

inline double norm2(const std::vector<Scalar>& v, MPI_Comm comm) {
  double local = 0.0, global = 0.0;
  for (const Scalar& value : v) local += std::norm(value);
  MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_SUM, comm);
  return std::sqrt(global);
}

// ||A x - b|| / ||b|| with the exact operator
inline double relative_residual(Application& app, const std::vector<Scalar>& x, const std::vector<Scalar>& b,
                                MPI_Comm comm) {
  std::vector<Scalar> r(x.size());
  app.grid_operator->apply(x.data(), r.data());
  for (size_t l = 0; l < r.size(); ++l) r[l] -= b[l];
  return norm2(r, comm) / norm2(b, comm);
}

// The FFT operator against the entry formula on a few rows: the largest
// |(A x)_i (FFT) - sum_j A_ij x_j| / |sum_j A_ij x_j| over the sampled rows i.
inline double check_operator_rows(Application& app, int samples, MPI_Comm comm) {
  const Kernel& kernel = *app.kernel;
  const int64_t points = kernel.grid_size() * kernel.grid_size();
  std::vector<Scalar> x(app.local_ids.size()), y(app.local_ids.size());
  for (size_t l = 0; l < x.size(); ++l) x[l] = random_rhs_entry(app.local_ids[l] + points);
  app.grid_operator->apply(x.data(), y.data());

  std::vector<int64_t> rows(static_cast<size_t>(samples));
  for (int s = 0; s < samples; ++s) {
    rows[static_cast<size_t>(s)] =
        static_cast<int64_t>(splitmix64(0xa4093822299f31d0ULL + static_cast<uint64_t>(s)) % static_cast<uint64_t>(points));
  }
  // 2 * samples complex values: the direct sums, then the FFT values
  std::vector<std::complex<double>> local(2 * static_cast<size_t>(samples), 0.0), global(local.size(), 0.0);
  #pragma omp parallel for schedule(dynamic, 1)
  for (int s = 0; s < samples; ++s) {
    const int64_t row = rows[static_cast<size_t>(s)];
    double p[2];
    kernel.coordinate(row, p);
    std::complex<double> sum = 0.0, fft = 0.0;
    for (size_t l = 0; l < x.size(); ++l) {
      double q[2];
      kernel.coordinate(app.local_ids[l], q);
      sum += std::complex<double>(kernel.entry(row + 1, app.local_ids[l] + 1, p, q)) * std::complex<double>(x[l]);
      if (app.local_ids[l] == row) fft = y[l];
    }
    local[static_cast<size_t>(s)] = sum;
    local[static_cast<size_t>(samples + s)] = fft;
  }
  MPI_Allreduce(local.data(), global.data(), static_cast<int>(local.size()), MPI_C_DOUBLE_COMPLEX, MPI_SUM, comm);
  double worst = 0.0;
  for (int s = 0; s < samples; ++s) {
    const std::complex<double> direct = global[static_cast<size_t>(s)];
    const std::complex<double> fft = global[static_cast<size_t>(samples + s)];
    worst = std::max(worst, std::abs(fft - direct) / std::abs(direct));
  }
  return worst;
}

inline double stat(Resources& resources, const char* name) {
  double value = 0.0;
  IE2D_BPACK(getstats)(&resources.stats, name, &value);
  return value;
}

inline double option_value(Resources& resources, const char* name) {
  double value = 0.0;
  IE2D_BPACK(getoption)(&resources.option, name, &value);
  return value;
}

// --------------------------------------------------------------------- main

inline int run(int argc, char** argv) {
  MPI_Init(&argc, &argv);
  fftw_mpi_init();

  int rank = 0, mpi_size = 1;
  MPI_Comm comm = MPI_COMM_WORLD;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &mpi_size);

  int return_code = 0;
  try {
    const Options options = parse_options(argc, argv);
    if (options.show_help) {
      if (rank == 0) print_usage(argv[0]);
      fftw_mpi_cleanup();
      MPI_Finalize();
      return 0;
    }

    const int64_t n = options.grid_size;
    const int64_t points = n * n;
    int dimension = 2;
    Kernel kernel(n, options.kappa);
    Application app;
    app.kernel = &kernel;
    app.verbosity = options.verbosity;

    // ---- library options: the driver's defaults, then the command line
    Resources resources;
    app.resources = &resources;
    IE2D_BPACK(createoption)(&resources.option);
    IE2D_BPACK(createstats)(&resources.stats);
    std::vector<int> groups(static_cast<size_t>(mpi_size));
    std::iota(groups.begin(), groups.end(), 0);
    MPI_Fint fortran_comm = MPI_Comm_c2f(comm);
    IE2D_BPACK(createptree)(&mpi_size, groups.data(), &fortran_comm, &resources.process_tree);

    IE2D_BPACK(set_I_option)(&resources.option, "format", 7);
    IE2D_BPACK(set_I_option)(&resources.option, "sym", 1);
    IE2D_BPACK(set_I_option)(&resources.option, "precon", 1);
    IE2D_BPACK(set_I_option)(&resources.option, "elem_extract", 2);
    IE2D_BPACK(set_I_option)(&resources.option, "H2_use_sketch", 2);
    IE2D_BPACK(set_I_option)(&resources.option, "H2_lazy_schur", 2);
    IE2D_BPACK(set_I_option)(&resources.option, "H2_GEMM_split", 16);
    IE2D_BPACK(set_D_option)(&resources.option, "tol_itersol", 1e-12);
    IE2D_BPACK(set_I_option)(&resources.option, "n_iter", 200);
    IE2D_BPACK(set_I_option)(&resources.option, "iter_solver", kDefaultIterSolver);
    IE2D_BPACK(set_option_from_command_line)(argc, argv, resources.option);
    IE2D_BPACK(set_D_option)(&resources.option, "tol_comp", options.tol_comp);
    IE2D_BPACK(set_I_option)(&resources.option, "Nmin_leaf", static_cast<int>(options.nmin_leaf));
    IE2D_BPACK(set_I_option)(&resources.option, "reduction_threshold",
                             static_cast<int>(options.reduction_threshold));
    IE2D_BPACK(set_I_option)(&resources.option, "CA_level", options.ca_level);
    IE2D_BPACK(set_I_option)(&resources.option, "verbosity", options.verbosity);
    IE2D_BPACK(set_I_option)(&resources.option, "cpp", 1);
    IE2D_BPACK(set_I_option)(&resources.option, "nogeo", 0);
    if (std::llround(option_value(resources, "format")) != 7) {
      throw std::invalid_argument("this driver requires --format 7");
    }
    if (std::llround(option_value(resources, "precon")) == 2) {
      throw std::invalid_argument("this driver factorizes the matrix: use --precon 1 or 3");
    }
    const double tol_itersol = option_value(resources, "tol_itersol");
    const int iter_solver = static_cast<int>(std::llround(option_value(resources, "iter_solver")));
    int gmres_restart = static_cast<int>(std::llround(option_value(resources, "gmres_restart")));
    if (gmres_restart <= 0) gmres_restart = 30;

    if (rank == 0) {
      std::cout << "=== ButterflyPACK H2 2D " << kKernelName << " volume integral equation test ===\n"
                << "Grid size: " << n << " x " << n << "\n"
                << "Total points: " << points << "\n"
                << "MPI processes: " << mpi_size << "\n"
#ifdef _OPENMP
                << "OpenMP threads per process: " << omp_get_max_threads() << "\n"
#endif
                << "C API: " << (options.distributed64 == 1 ? "distributed 64-bit" : "legacy 32-bit") << "\n"
                << "Compression tolerance: " << options.tol_comp << "\n"
                << "Nmin_leaf: " << options.nmin_leaf << "\n"
                << "Reduction threshold: " << options.reduction_threshold << "\n"
                << "CA_level: " << options.ca_level << "\n";
#ifdef IE2D_KERNEL_HELMHOLTZ
      std::cout << "kappa: " << std::setprecision(15) << kernel.kappa() << std::setprecision(6) << "  ("
                << 2.0 * kPi * static_cast<double>(n) / kernel.kappa() << " points per wavelength, "
                << kernel.kappa() / (2.0 * kPi) << " wavelengths across)\n";
#endif
      std::cout << "Diagonal integral G(0): " << std::setprecision(15) << kernel.g_self() << std::setprecision(6)
                << std::endl;
    }

    // ---- points and the H2 tree
    MPI_Barrier(comm);
    double t0 = MPI_Wtime();
    std::vector<int64_t> input_ids;       // one-based, distributed64
    std::vector<double> input_coordinates;
    if (options.distributed64 == 1) {
      const int64_t base = points / mpi_size, remainder = points % mpi_size;
      const int64_t count = base + (rank < remainder ? 1 : 0);
      const int64_t first = static_cast<int64_t>(rank) * base + std::min<int64_t>(rank, remainder);
      if (count > std::numeric_limits<int>::max()) {
        throw std::overflow_error("the local point count exceeds the solve interface's INT_MAX limit");
      }
      input_ids.resize(static_cast<size_t>(count));
      input_coordinates.resize(static_cast<size_t>(count) * 2);
      app.local_ids.resize(static_cast<size_t>(count));
      for (int64_t l = 0; l < count; ++l) {
        input_ids[static_cast<size_t>(l)] = first + l + 1;
        app.local_ids[static_cast<size_t>(l)] = first + l;
        kernel.coordinate(first + l, input_coordinates.data() + 2 * static_cast<size_t>(l));
      }
      app.local_points = static_cast<int>(count);
      int bounds_provided = 1;
      const double bounds[4] = {0.0, 1.0, 0.0, 1.0};
      int64_t internal_points = 0;
      IE2D_BPACK(construct_init_distributed64)(
          &points, &count, &dimension, input_ids.data(), input_coordinates.data(), &bounds_provided, bounds,
          &internal_points, &resources.matrix, &resources.option, &resources.stats, &resources.mesh,
          &resources.construction_kernel, &resources.process_tree);
    } else {
      app.locations.resize(static_cast<size_t>(points) * 2);
      for (int64_t index = 0; index < points; ++index) {
        kernel.coordinate(index, app.locations.data() + 2 * static_cast<size_t>(index));
      }
      int point_count = static_cast<int>(points);
      int nlevel = 0;
      int user_tree = point_count;
      int local_points = 0;
      IE2D_BPACK(construct_init)(
          &point_count, &dimension, app.locations.data(), nullptr, &nlevel, &user_tree, nullptr, &local_points,
          &resources.matrix, &resources.option, &resources.stats, &resources.mesh,
          &resources.construction_kernel, &resources.process_tree, &distance_callback, &near_far_callback, &app);
      app.local_points = local_points;
      app.local_ids.resize(static_cast<size_t>(local_points));
      for (int l = 0; l < local_points; ++l) {
        int new_local = l + 1, old_global = 0;
        IE2D_BPACK(new2old)(&resources.mesh, &new_local, &old_global);
        if (old_global < 1 || old_global > points) throw std::runtime_error("ButterflyPACK permutation is invalid");
        app.local_ids[static_cast<size_t>(l)] = old_global - 1;
      }
    }
    MPI_Barrier(comm);
    const double t_init = MPI_Wtime() - t0;

    // ---- factorization
    IE2D_BPACK(printoption)(&resources.option, &resources.process_tree);
    t0 = MPI_Wtime();
    if (options.distributed64 == 1) {
      IE2D_BPACK(construct_element_compute_distributed64)(
          &resources.matrix, &resources.option, &resources.stats, &resources.mesh,
          &resources.construction_kernel, &resources.process_tree, &entry_callback64, &block_callback64, &app);
    } else {
      IE2D_BPACK(construct_element_compute)(
          &resources.matrix, &resources.option, &resources.stats, &resources.mesh,
          &resources.construction_kernel, &resources.process_tree, &entry_callback, &block_callback, &app);
    }
    IE2D_BPACK(factor)(&resources.matrix, &resources.option, &resources.stats, &resources.process_tree,
                       &resources.mesh);
    MPI_Barrier(comm);
    const double t_factor_call = MPI_Wtime() - t0;
    const double t_factor = stat(resources, "Time_Factor");
    const double t_entry = stat(resources, "Time_Entry");
    const double rank_max = stat(resources, "Rank_max");
    // Mem_Factor is this process's share
    double factor_memory_local = stat(resources, "Mem_Factor") * 1024.0e3 / 1.0e9;
    double factor_memory_sum = 0.0, factor_memory_max = 0.0;
    MPI_Allreduce(&factor_memory_local, &factor_memory_sum, 1, MPI_DOUBLE, MPI_SUM, comm);
    MPI_Allreduce(&factor_memory_local, &factor_memory_max, 1, MPI_DOUBLE, MPI_MAX, comm);

    // ---- exact operator
    GridOperator grid_operator(kernel, comm, app.local_ids);
    app.grid_operator = &grid_operator;
    double operator_check = -1.0;
    if (options.check_rows > 0) operator_check = check_operator_rows(app, options.check_rows, comm);
    if (rank == 0) {
      std::cout << "\nExact operator (FFT convolution on the " << 2 * n << " x " << 2 * n
                << " padded grid): setup " << std::fixed << std::setprecision(2) << grid_operator.setup_seconds()
                << " s" << std::defaultfloat;
      if (operator_check >= 0.0) {
        std::cout << ", largest relative difference from the entry formula on " << options.check_rows
                  << " rows: " << std::scientific << std::setprecision(3) << operator_check << std::defaultfloat;
      }
      std::cout << std::endl;
    }

    // ---- direct solve of A x = b, b uniform random
    const size_t local_count = static_cast<size_t>(app.local_points);
    std::vector<Scalar> rhs(local_count), solution(local_count);
    for (size_t l = 0; l < local_count; ++l) rhs[l] = random_rhs_entry(app.local_ids[l]);
    std::vector<double> solve_seconds;
    for (int s = 0; s < options.nsolve; ++s) {
      MPI_Barrier(comm);
      t0 = MPI_Wtime();
      app.apply_inverse(rhs.data(), solution.data(), s > 0 || options.verbosity < 1);
      MPI_Barrier(comm);
      solve_seconds.push_back(MPI_Wtime() - t0);
    }
    const double t_solve = *std::min_element(solve_seconds.begin(), solve_seconds.end());
    const double relres_direct = relative_residual(app, solution, rhs, comm);
    if (rank == 0) {
      std::cout << "\nDirect solve x = A_H2^{-1} b, b uniform random:\n  solve time:";
      for (double seconds : solve_seconds) std::cout << " " << std::fixed << std::setprecision(3) << seconds;
      std::cout << " s\n  relres ||A x - b|| / ||b||: " << std::scientific << std::setprecision(3) << relres_direct
                << std::defaultfloat << std::endl;
    }

    // ---- preconditioned iteration from a zero initial guess
    int iterations = -1;
    double relres_iter = -1.0, t_iter = 0.0;
    int64_t iteration_operator_applications = 0, iteration_preconditioner_applications = 0;
    if (options.itersolve != 0) {
      std::fill(solution.begin(), solution.end(), Scalar(0.0));
      int nrhs = 1;
      int count = app.local_points;
      const int64_t operator_before = app.operator_applications;
      const int64_t preconditioner_before = app.preconditioner_applications;
      if (rank == 0) {
        std::cout << "\nPreconditioned iteration (iter_solver " << iter_solver << ", tolerance " << tol_itersol
                  << ", zero initial guess):" << std::endl;
      }
      MPI_Barrier(comm);
      t0 = MPI_Wtime();
      IE2D_BPACK(iter_usermatvec_precon)(
          api(solution.data()), api(rhs.data()), &count, &nrhs, &resources.option, &resources.stats,
          &resources.process_tree, &resources.iterative_kernel, &operator_callback, &preconditioner_callback,
          &app);
      MPI_Barrier(comm);
      t_iter = MPI_Wtime() - t0;
      iteration_operator_applications = app.operator_applications - operator_before;
      iteration_preconditioner_applications = app.preconditioner_applications - preconditioner_before;
      // iterations from the operator applications: CG applies the operator
      // once per iteration; GMRES once per iteration and once per cycle
      if (iter_solver == 4) {
        iterations = static_cast<int>(iteration_operator_applications);
      } else if (iter_solver == 2) {
        for (int64_t cycles = 1; cycles <= iteration_operator_applications; ++cycles) {
          const int64_t candidate = iteration_operator_applications - cycles;
          if ((candidate + gmres_restart - 1) / gmres_restart == cycles || candidate == 0) {
            iterations = static_cast<int>(candidate);
            break;
          }
        }
      }
      relres_iter = relative_residual(app, solution, rhs, comm);
    }

    // ---- summary
    struct rusage usage;
    getrusage(RUSAGE_SELF, &usage);
    double rss_local = static_cast<double>(usage.ru_maxrss) * 1024.0 / 1.0e9, rss_sum = 0.0, rss_max = 0.0;
    MPI_Reduce(&rss_local, &rss_sum, 1, MPI_DOUBLE, MPI_SUM, 0, comm);
    MPI_Reduce(&rss_local, &rss_max, 1, MPI_DOUBLE, MPI_MAX, 0, comm);
    if (rank == 0) {
      std::cout << "\n=== Summary: 2D " << kKernelName << ", N = " << n << "^2 = " << points << ", p = " << mpi_size
                << ", tol_comp = " << options.tol_comp << " ===\n"
                << std::fixed << std::setprecision(3)
                << "t_init  (points, tree)              : " << t_init << " s\n"
                << "t_fact  (H2 factorization)          : " << t_factor << " s   (entry evaluation " << t_entry
                << " s; whole call with verification " << t_factor_call << " s)\n"
                << "t_solve (one application)           : " << t_solve << " s\n"
                << std::scientific
                << "relres  ||A x - b||/||b||, direct   : " << relres_direct << "\n";
      if (options.itersolve != 0) {
        std::cout << "n_it    (to " << std::setprecision(1) << tol_itersol << std::setprecision(3) << ")"
                  << "                  : ";
        if (iterations >= 0) std::cout << iterations; else std::cout << "see the log";
        std::cout << "   (" << iteration_operator_applications << " operator, "
                  << iteration_preconditioner_applications << " preconditioner applications, " << std::fixed
                  << t_iter << " s)\n"
                  << std::scientific
                  << "relres  after the iteration         : " << relres_iter << "\n";
      }
      std::cout << std::fixed << std::setprecision(2)
                << "maximum rank                        : " << std::setprecision(0) << rank_max << "\n"
                << std::setprecision(2)
                << "factor memory                       : " << factor_memory_sum << " GB over all processes, "
                << factor_memory_max << " GB largest process\n"
                << "peak resident memory                : " << rss_sum << " GB over all processes, " << rss_max
                << " GB largest process\n"
                << std::defaultfloat << std::endl;
    }
    IE2D_BPACK(printstats)(&resources.stats, &resources.process_tree);
  } catch (const std::exception& error) {
    std::cerr << kDriverName << " error on rank " << rank << ": " << error.what() << std::endl;
    return_code = 1;
    MPI_Abort(comm, return_code);
  }

  fftw_mpi_cleanup();
  Cblacs_exit(1);
  MPI_Finalize();
  return return_code;
}

}  // namespace ie2d

#endif  // IE2D_H2TEST_COMMON_HPP
