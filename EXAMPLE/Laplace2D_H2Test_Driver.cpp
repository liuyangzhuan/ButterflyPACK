// H2 (format 7) factorization of the first-kind volume integral equation of
// the 2D Laplace kernel -log|x - y| / (2 pi) on a uniform grid of the unit
// square, with the exact FFT matrix-vector product for the residual and the
// preconditioned CG iteration.  See IE2D_H2Test_Common.hpp.
#define IE2D_KERNEL_LAPLACE
#include "IE2D_H2Test_Common.hpp"

int main(int argc, char** argv) { return ie2d::run(argc, argv); }
