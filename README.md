# ButterflyPACK
ButterflyPACK, Copyright (c) 2018, The Regents of the University of California, through Lawrence Berkeley National Laboratory (subject to receipt of any required approvals from the U.S. Dept. of Energy).  All rights reserved.


## Overview
ButterflyPACK is a mathematical software for rapidly solving large-scale dense linear systems that exhibit off-diagonal rank-deficiency. These systems arise frequently from boundary element methods, or factorization phases in finite-difference/finite-element methods. ButterflyPACK relies on low-rank or butterfly formats under Hierarchical matrix, HODLR or other hierarchically nested frameworks to compress, factor and solve the linear system in quasi-linear time. The computationally most intensive phase, factorization, is accelerated via randomized linear algebras. The butterfly format, originally inspired by the butterfly data flow in fast Fourier Transform, is a linear algebra tool well-suited for compressing matrices arising from high-frequency wave equations or highly oscillatory integral operators. ButterflyPACK also provides preconditioned TFQMR iterative solvers.

ButterflyPACK is written in Fortran 2003, it also has C++ interfaces. ButterflyPACK supports hybrid MPI/OpenMP programming models. In addition, ButterflyPACK can be readily invoked from the software STRUMPACK for solving dense and sparse linear systems.


## Installation
The installation uses CMake. You may need "bash" for the build process. The base MPI build requires BLAS, LAPACK and SCALAPACK; ARPACK is optional. Optional features are enabled with CMake switches and TPL variables:

- `-Denable_python=ON` builds the Python interface. This requires a working Python development environment and `pybind11`.
- `-Denable_parsec=ON` builds optional PaRSEC PTG support for Hmat factorization. This requires MPI, a PaRSEC installation with the CMake targets `PaRSEC::parsec` and `PaRSEC::parsec-ptgpp`, and usually `CMAKE_PREFIX_PATH` pointing to the PaRSEC prefix. 
- `-Denable_fftw=ON` enables FFTW support, used by the FFT-based circulant path for translational-invariant tensor blocks. CMake either finds FFTW through `find_package(FFTW)` or uses `TPL_FFTW_LIBRARIES`.
- ZFP support is enabled by providing `-DTPL_ZFP_LIBRARIES=...` and `-DTPL_ZFP_INCLUDE=...`. 
- PARPACK support is enabled by providing `-DTPL_ARPACK_LIBRARIES=...`. 
- `-Denable_examples=OFF` builds and installs only the library, without the examples in EXAMPLE (default ON).

### With MPI
For an installation with GNU compiliers, do:
```
git clone https://github.com/liuyangzhuan/ButterflyPACK.git
cd ButterflyPACK
export BLAS_LIB=<Lib of the BLAS installation>
export LAPACK_LIB=<Lib of the LAPACK installation>
export SCALAPACK_LIB=<Lib of the SCALAPACK installation>
export ARPACK_LIB=<Lib of the ARPACK installation>
mkdir build ; cd build;
cmake .. \
	-DCMAKE_Fortran_FLAGS="" \
	-DCMAKE_CXX_FLAGS="" \
	-DTPL_BLAS_LIBRARIES="${BLAS_LIB}" \
	-DTPL_LAPACK_LIBRARIES="${LAPACK_LIB}" \
	-DTPL_SCALAPACK_LIBRARIES="${SCALAPACK_LIB}" \
	-DBUILD_SHARED_LIBS=ON \
	-DCMAKE_Fortran_COMPILER=mpif90 \
	-DCMAKE_CXX_COMPILER=mpicxx \
	-DCMAKE_C_COMPILER=mpicc \
	-DCMAKE_INSTALL_PREFIX=. \
	-DCMAKE_BUILD_TYPE=Release
make install
( see example cmake script in example_scripts: run_cmake_build_gnu_ubuntu.sh, run_cmake_build_intel_ubuntu.sh, run_cmake_build_gnu_cori.sh, run_cmake_build_intel_cori.sh)
```

### Without MPI
For users that don't want to use MPI, ButterflyPACK can be built with only shared-memory parallelism. The installation uses CMake build system and requires BLAS and LAPACK. Fortran and CPP examples for kernel ridge regression can be found at https://github.com/liuyangzhuan/ButterflyPACK/blob/master/EXAMPLE/KERREG_Driver_seq.f90 and https://github.com/liuyangzhuan/ButterflyPACK/blob/master/EXAMPLE/InterfaceTest_simple_seq.cpp 

For an installation with GNU compiliers, do:
```
git clone https://github.com/liuyangzhuan/ButterflyPACK.git
cd ButterflyPACK
export BLAS_LIB=<Lib of the BLAS installation>
export LAPACK_LIB=<Lib of the LAPACK installation>
mkdir build ; cd build;
cmake .. \
	-DTPL_BLAS_LIBRARIES="${BLAS_LIB}" \
	-DTPL_LAPACK_LIBRARIES="${LAPACK_LIB}" \
	-DBUILD_SHARED_LIBS=ON \
	-Denable_openmp=ON \
	-Denable_mpi=OFF \
	-DCMAKE_Fortran_COMPILER=gfortran \
	-DCMAKE_CXX_COMPILER=g++ \
	-DCMAKE_C_COMPILER=gcc \
	-DCMAKE_INSTALL_PREFIX=. \
	-DCMAKE_BUILD_TYPE=Release
make install
( see example cmake script in example_scripts: run_cmake_build_gnu_ubuntu_mpi4_gcc910_sequential.sh)
```

## Website
   [http://portal.nersc.gov/project/sparse/butterflypack/](http://portal.nersc.gov/project/sparse/butterflypack/)

## Current developers
 - Yang Liu - liuyangzhuan@lbl.gov (Lawrence Berkeley National Laboratory)

## Other contributors
 - Wissam Sid-Lakhdar - wissam@lbl.gov (University of Tennessee)
 - Pieter Ghysels - pghysels@lbl.gov (Lawrence Berkeley National Laboratory)
 - Xiaoye S. Li - xsli@lbl.gov (Lawrence Berkeley National Laboratory)
 - Han Guo - hanguo@umich.edu (Cadence)
 - Eric Michielssen - emichiel@umich.edu (University of Michigan)
 - Haizhao Yang - matyh@nus.edu.sg (University of Maryland College Park)
 - Allen Qiang - allenqiang1@gmail.com (Stanford University)
 - Jianliang Qian - jqian@msu.edu (Michigan State University)
 - Tianyi Shi - tianyishi@lbl.gov (Lawrence Berkeley National Laboratory)
 - Hengrui Luo - hrluo@lbl.gov (Rice University)
 - Paul Michael Kielstra - pmkielstra@lbl.gov (University of California Berkeley)
 - Tianyu Liang - tianyul@berkeley.edu (University of California Berkeley)
 - Xiaomian Yang - xiaomian@mit.edu (Massachusetts Institute of Technology)
 - Chao Chen - chao_chen@ncsu.edu (North Carolina State University)

## References

### Methods implemented in ButterflyPACK

[1] E. Michielssen and A. Boag, "A multilevel matrix decomposition algorithm for analyzing scattering from large structures," IEEE Trans. Antennas Propag., vol. 44, no. 8, pp. 1086-1093, 1996. https://doi.org/10.1109/8.511816

[2] W. Hackbusch, "A sparse matrix arithmetic based on H-matrices. Part I: Introduction to H-matrices," Computing, vol. 62, no. 2, pp. 89-108, 1999. https://doi.org/10.1007/s006070050015

[3] S. Borm, L. Grasedyck, and W. Hackbusch, "Hierarchical matrices," Lecture Notes 21, Max Planck Institute for Mathematics in the Sciences, Leipzig, 2003.

[4] S. Ambikasaran and E. Darve, "An O(N log N) fast direct solver for partial hierarchically semi-separable matrices," J. Sci. Comput., vol. 57, no. 3, pp. 477-501, 2013. https://doi.org/10.1007/s10915-013-9714-z

[5] H. Guo, J. Hu, and E. Michielssen, "On MLMDA/butterfly compressibility of inverse integral operators," IEEE Antennas Wireless Propag. Lett., vol. 12, pp. 31-34, 2013. https://doi.org/10.1109/LAWP.2012.2234433

[6] P. Amestoy, C. Ashcraft, O. Boiteau, A. Buttari, J.-Y. L'Excellent, and C. Weisbecker, "Improving multifrontal methods by means of block low-rank representations," SIAM J. Sci. Comput., vol. 37, no. 3, pp. A1451-A1474, 2015. https://doi.org/10.1137/120903476

[7] Y. Li and H. Yang, "Interpolative butterfly factorization," SIAM J. Sci. Comput., vol. 39, no. 2, pp. A503-A531, 2017. https://doi.org/10.1137/16M1074941

[8] V. Minden, K. L. Ho, A. Damle, and L. Ying, "A recursive skeletonization factorization based on strong admissibility," Multiscale Model. Simul., vol. 15, no. 2, pp. 768-796, 2017. https://doi.org/10.1137/16M1095949

[9] T. Liang, C. Chen, P.-G. Martinsson, and G. Biros, "An O(N) distributed-memory parallel direct solver for planar integral equations," in Proc. IEEE International Parallel and Distributed Processing Symposium (IPDPS), pp. 440-452, 2024. https://doi.org/10.1109/IPDPS57955.2024.00046

[10] M. Bebendorf, "Approximation of boundary element matrices," Numer. Math., vol. 86, no. 4, pp. 565-589, 2000. https://doi.org/10.1007/PL00005410

[11] H. Cheng, Z. Gimbutas, P.-G. Martinsson, and V. Rokhlin, "On the compression of low rank matrices," SIAM J. Sci. Comput., vol. 26, no. 4, pp. 1389-1404, 2005. https://doi.org/10.1137/030602678

[12] E. Liberty, F. Woolfe, P.-G. Martinsson, V. Rokhlin, and M. Tygert, "Randomized algorithms for the low-rank approximation of matrices," Proc. Natl. Acad. Sci. USA, vol. 104, no. 51, pp. 20167-20172, 2007. https://doi.org/10.1073/pnas.0709640104

[13] N. Halko, P.-G. Martinsson, and J. A. Tropp, "Finding structure with randomness: probabilistic algorithms for constructing approximate matrix decompositions," SIAM Rev., vol. 53, no. 2, pp. 217-288, 2011. https://doi.org/10.1137/090771806

[14] L. Lin, J. Lu, and L. Ying, "Fast construction of hierarchical matrix representation from matrix-vector multiplication," J. Comput. Phys., vol. 230, no. 10, pp. 4071-4087, 2011. https://doi.org/10.1016/j.jcp.2011.02.033

[15] K. L. Clarkson and D. P. Woodruff, "Low-rank approximation and regression in input sparsity time," J. ACM, vol. 63, no. 6, 2017. https://doi.org/10.1145/3019134

[16] L. De Lathauwer, B. De Moor, and J. Vandewalle, "A multilinear singular value decomposition," SIAM J. Matrix Anal. Appl., vol. 21, no. 4, pp. 1253-1278, 2000. https://doi.org/10.1137/S0895479896305696

[17] I. V. Oseledets, "Tensor-train decomposition," SIAM J. Sci. Comput., vol. 33, no. 5, pp. 2295-2317, 2011. https://doi.org/10.1137/090752286

[18] B. N. Khoromskij, "O(d log N)-quantics approximation of N-d tensors in high-dimensional numerical modeling," Constr. Approx., vol. 34, no. 2, pp. 257-280, 2011. https://doi.org/10.1007/s00365-011-9131-1

[19] Y. Saad and M. H. Schultz, "GMRES: a generalized minimal residual algorithm for solving nonsymmetric linear systems," SIAM J. Sci. Stat. Comput., vol. 7, no. 3, pp. 856-869, 1986. https://doi.org/10.1137/0907058

[20] R. W. Freund, "A transpose-free quasi-minimal residual algorithm for non-Hermitian linear systems," SIAM J. Sci. Comput., vol. 14, no. 2, pp. 470-482, 1993. https://doi.org/10.1137/0914029

[21] P. Lindstrom, "Fixed-rate compressed floating-point arrays," IEEE Trans. Vis. Comput. Graph., vol. 20, no. 12, pp. 2674-2683, 2014. https://doi.org/10.1109/TVCG.2014.2346458

### Papers on ButterflyPACK, its algorithms and applications

[22] H. Guo, Y. Liu, J. Hu, and E. Michielssen, "A butterfly-based direct integral-equation solver using hierarchical LU factorization for analyzing scattering from electrically large conducting objects," IEEE Trans. Antennas Propag., vol. 65, no. 9, pp. 4742-4750, 2017. https://doi.org/10.1109/TAP.2017.2727511

[23] Y. Liu, H. Guo, and E. Michielssen, "An HSS matrix-inspired butterfly-based direct solver for analyzing scattering from two-dimensional objects," IEEE Antennas Wireless Propag. Lett., vol. 16, pp. 1179-1183, 2017. https://doi.org/10.1109/LAWP.2016.2626786

[24] E. Rebrova, G. Chavez, Y. Liu, P. Ghysels, and X. S. Li, "A study of clustering techniques and hierarchical matrix formats for kernel ridge regression," in Proc. IEEE International Parallel and Distributed Processing Symposium Workshops (IPDPSW), pp. 883-892, 2018. https://doi.org/10.1109/IPDPSW.2018.00140

[25] H. Guo, Y. Liu, J. Hu, and E. Michielssen, "A butterfly-based direct solver using hierarchical LU factorization for Poggio-Miller-Chang-Harrington-Wu-Tsai equations," Microw. Opt. Technol. Lett., vol. 60, no. 6, pp. 1381-1387, 2018. https://doi.org/10.1002/mop.31166

[26] Y. Liu and H. Yang, "A hierarchical butterfly LU preconditioner for two-dimensional electromagnetic scattering problems involving open surfaces," J. Comput. Phys., vol. 401, p. 109014, 2020. https://doi.org/10.1016/j.jcp.2019.109014

[27] G. Chavez, Y. Liu, P. Ghysels, X. S. Li, and E. Rebrova, "Scalable and memory-efficient kernel ridge regression," in Proc. IEEE International Parallel and Distributed Processing Symposium (IPDPS), pp. 956-965, 2020. https://doi.org/10.1109/IPDPS47924.2020.00102

[28] Y. Liu, W. Sid-Lakhdar, E. Rebrova, P. Ghysels, and X. S. Li, "A parallel hierarchical blocked adaptive cross approximation algorithm," Int. J. High Perform. Comput. Appl., vol. 34, no. 4, pp. 394-408, 2020. https://doi.org/10.1177/1094342020918305

[29] Y. Liu, X. Xing, H. Guo, E. Michielssen, P. Ghysels, and X. S. Li, "Butterfly factorization via randomized matrix-vector multiplications," SIAM J. Sci. Comput., vol. 43, no. 2, pp. A883-A907, 2021. https://doi.org/10.1137/20M1315853

[30] Y. Liu, P. Ghysels, L. Claus, and X. S. Li, "Sparse approximate multifrontal factorization with butterfly compression for high-frequency wave equations," SIAM J. Sci. Comput., vol. 43, no. 5, pp. S367-S391, 2021. https://doi.org/10.1137/20M1349667

[31] S. B. Sayed, Y. Liu, L. J. Gomez, and A. C. Yucel, "A butterfly-accelerated volume integral equation solver for broad permittivity and large-scale electromagnetic analysis," IEEE Trans. Antennas Propag., vol. 70, no. 5, pp. 3549-3559, 2022. https://doi.org/10.1109/TAP.2021.3137193

[32] Y. Liu, "A comparative study of butterfly-enhanced direct integral and differential equation solvers for high-frequency electromagnetic analysis involving inhomogeneous dielectrics," in Proc. 3rd URSI Atlantic and Asia Pacific Radio Science Meeting (AT-AP-RASC), 2022. https://doi.org/10.23919/AT-AP-RASC54737.2022.9814197

[33] Y. Liu, J. Song, R. Burridge, and J. Qian, "A fast butterfly-compressed Hadamard-Babich integrator for high-frequency Helmholtz equations in inhomogeneous media with arbitrary sources," Multiscale Model. Simul., vol. 21, no. 1, pp. 269-308, 2023. https://doi.org/10.1137/21M1450422

[34] W. Sheng, A. C. Yucel, Y. Liu, H. Guo, and E. Michielssen, "A domain-decomposition-based surface integral equation simulator for characterizing EM wave propagation in mine environments," IEEE Trans. Antennas Propag., vol. 71, no. 6, pp. 5133-5144, 2023. https://doi.org/10.1109/TAP.2023.3256579

[35] L. Claus, P. Ghysels, Y. Liu, T. A. Nhan, R. Thirumalaisamy, A. P. S. Bhalla, and X. S. Li, "Sparse approximate multifrontal factorization with composite compression methods," ACM Trans. Math. Softw., vol. 49, no. 3, 2023. https://doi.org/10.1145/3611662

[36] Y. Liu, T. Luo, A. Rani, H. Luo, and X. S. Li, "Detecting resonance of radio-frequency cavities using fast direct integral equation solvers and augmented Bayesian optimization," IEEE J. Multiscale Multiphys. Comput. Tech., vol. 8, pp. 361-371, 2023. https://doi.org/10.1109/JMMCT.2023.3311322

[37] D. Aibek Uulu, Y. Liu, A. C. Yucel, and H. Bagci, "Butterfly-accelerated solution of coupled volume integral and hydrodynamic equations," in Proc. IEEE INC-USNC-URSI Radio Science Meeting (Joint with AP-S Symposium), p. 163, 2024. https://doi.org/10.23919/INC-USNC-URSI61303.2024.10632302

[38] P. M. Kielstra, T. Shi, H. Luo, J. Qian, and Y. Liu, "A linear-complexity tensor butterfly algorithm for compressing high-dimensional oscillatory integral operators," Multiscale Model. Simul., vol. 23, no. 2, pp. 864-893, 2025. https://doi.org/10.1137/24M1707821

[39] Y. Liu, T. Shi, P. M. Kielstra, H. Luo, and J. Qian, "A block diagonal preconditioned and tensor butterfly accelerated volume integral equation solver for 3D high-frequency scattering analysis," in Proc. International Applied Computational Electromagnetics Society Symposium (ACES), 2025. https://doi.org/10.23919/ACES66556.2025.11052554

[40] W. H. Boukaram, Y. Liu, P. Ghysels, and X. S. Li, "Adaptive sketching based construction of H2 matrices on GPUs," arXiv:2506.16759, 2025. https://arxiv.org/abs/2506.16759

[41] W. Boukaram, D. Keyes, X. S. Li, Y. Liu, and G. Turkiyyah, "Linear complexity H2 direct solver for fine-grained parallel architectures," IMA J. Numer. Anal., 2026, advance article. https://doi.org/10.1093/imanum/drag030

[42] N. Singh, E. Solomonik, X. S. Li, and Y. Liu, "Efficient tensor completion algorithms for highly oscillatory operators," Numer. Linear Algebra Appl., vol. 33, no. 4, p. e70098, 2026. https://doi.org/10.1002/nla.70098

[43] X. Jia, Y. Liu, M. Wang, T. H. Gan, and A. C. Yucel, "An ID Tucker-FFT-accelerated volume integral equation solver for magneto-quasi-static analysis of multiscale voxelized geometries," IEEE Trans. Antennas Propag., vol. 74, no. 9, pp. 8647-8660, 2026. https://doi.org/10.1109/TAP.2026.3701224

[44] X. S. Li and Y. Liu, "Parallel sparse and data-sparse factorization-based linear solvers," in Lecture Notes in Computational Science and Engineering, Springer, pp. 253-308, 2026. https://doi.org/10.1007/978-3-032-33428-2_8

[45] T. Liang, C. Chen, J. Demmel, and Y. Liu, "Scaling H2 factorization to billion-unknown three-dimensional problems," in Proc. IEEE International Parallel and Distributed Processing Symposium (IPDPS), 2027, to appear. https://arxiv.org/abs/2610.30131
