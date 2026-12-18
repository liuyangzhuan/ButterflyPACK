// H2 (format 7) factorization of the symmetrized Lippmann-Schwinger equation
// of the 2D Helmholtz kernel (i/4) H0^(1)(kappa |x - y|) with a Gaussian
// scattering potential on a uniform grid of the unit square, with the exact
// FFT matrix-vector product for the residual and the preconditioned GMRES
// iteration.  See IE2D_H2Test_Common.hpp.
#define IE2D_KERNEL_HELMHOLTZ
#include "IE2D_H2Test_Common.hpp"

int main(int argc, char** argv) { return ie2d::run(argc, argv); }
