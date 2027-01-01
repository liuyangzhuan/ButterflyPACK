include_directories(${ButterflyPACK_SOURCE_DIR}/CPP_INTERFACE)
include_directories(${ButterflyPACK_SOURCE_DIR}/SRC_DOUBLE)
include_directories(${ButterflyPACK_SOURCE_DIR}/SRC_DOUBLECOMPLEX)
include_directories(${ButterflyPACK_SOURCE_DIR}/SRC_SINGLE)
include_directories(${ButterflyPACK_SOURCE_DIR}/SRC_COMPLEX)
include_directories(${ButterflyPACK_SOURCE_DIR}/EXAMPLE)
if(NOT enable_mpi)
include_directories(${ButterflyPACK_SOURCE_DIR}/MPI_DUMMY)
endif()
include_directories( ${ButterflyPACK_BINARY_DIR}/CPP_INTERFACE)
include_directories( ${ButterflyPACK_BINARY_DIR}/SRC_DOUBLE)
include_directories( ${ButterflyPACK_BINARY_DIR}/SRC_DOUBLECOMPLEX)
include_directories( ${ButterflyPACK_BINARY_DIR}/SRC_SINGLE)
include_directories( ${ButterflyPACK_BINARY_DIR}/SRC_COMPLEX)
# Libs linked to all of the examples
if(enable_mpi)
set(all_link_libs_z butterflypack ${MPI_CXX_LIBRARIES} ${MPI_Fortran_LIBRARIES} ${ZFP_LIB} ${SCALAPACK_LIB} ${ARPACK_LIB} ${MAGMA_LIB} ${LAPACK_LIB} ${BLAS_LIB}  m)
set(all_link_libs_d butterflypack ${MPI_CXX_LIBRARIES} ${MPI_Fortran_LIBRARIES} ${ZFP_LIB} ${SCALAPACK_LIB} ${ARPACK_LIB} ${MAGMA_LIB} ${LAPACK_LIB} ${BLAS_LIB} m)
set(all_link_libs_c butterflypack ${MPI_CXX_LIBRARIES} ${MPI_Fortran_LIBRARIES} ${ZFP_LIB} ${SCALAPACK_LIB} ${ARPACK_LIB} ${MAGMA_LIB} ${LAPACK_LIB} ${BLAS_LIB} m)
set(all_link_libs_s butterflypack ${MPI_CXX_LIBRARIES} ${MPI_Fortran_LIBRARIES} ${ZFP_LIB} ${SCALAPACK_LIB} ${ARPACK_LIB} ${MAGMA_LIB} ${LAPACK_LIB} ${BLAS_LIB} m)
set(all_link_libs_cpp butterflypack ${MPI_CXX_LIBRARIES} ${MPI_Fortran_LIBRARIES} ${ZFP_LIB} ${SCALAPACK_LIB} ${ARPACK_LIB} ${MAGMA_LIB} ${LAPACK_LIB} ${BLAS_LIB} m)
else()
set(all_link_libs_z butterflypack mpi_dummy ${ZFP_LIB} ${MAGMA_LIB} ${LAPACK_LIB} ${BLAS_LIB}  m)
set(all_link_libs_d butterflypack mpi_dummy ${ZFP_LIB} ${MAGMA_LIB} ${LAPACK_LIB} ${BLAS_LIB} m)
set(all_link_libs_c butterflypack mpi_dummy ${ZFP_LIB} ${MAGMA_LIB} ${LAPACK_LIB} ${BLAS_LIB} m)
set(all_link_libs_s butterflypack mpi_dummy ${ZFP_LIB} ${MAGMA_LIB} ${LAPACK_LIB} ${BLAS_LIB} m)
set(all_link_libs_cpp butterflypack mpi_dummy ${ZFP_LIB} ${MAGMA_LIB} ${LAPACK_LIB} ${BLAS_LIB} m)
endif()

# GPU evaluators of the examples' matrices (gpu/gpu_evaluators.h,
# doc/gpu_kernels.md), compiled with the drivers that register them
# (BPACK_EXAMPLE_GPU) when ButterflyPACK has its GPU backends.  The
# drivers use the shared CUDA runtime, as the library does.
if (enable_h2_gpu)
  add_library(bpack_example_gpu OBJECT gpu/laplace3d_gpu.cu gpu/rbf3d_gpu.cu gpu/vie3d_gpu.cu gpu/emsurf_gpu.cu
                                       gpu/butterfly_gpu.cu gpu/distributed64_gpu.cu)
  set_target_properties(bpack_example_gpu PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON)
endif()
function(bpack_example_gpu_evaluators target)
  if (enable_h2_gpu)
    target_sources(${target} PRIVATE $<TARGET_OBJECTS:bpack_example_gpu>)
    target_compile_definitions(${target} PRIVATE BPACK_EXAMPLE_GPU)
    set_target_properties(${target} PROPERTIES CUDA_RUNTIME_LIBRARY Shared)
  endif()
endfunction()

########################################### single complex Fortran drivers

set(FCEXM1 EMSURF_Driver_sp.f90 EMSURF_Module_sp.f90)
add_executable(ie3d_sp ${FCEXM1})
target_link_libraries(ie3d_sp ${all_link_libs_c})

set(FCEXM1MP EMSURF_Driver_mp.f90 EMSURF_Module.f90)
add_executable(ie3d_mp ${FCEXM1MP})
target_link_libraries(ie3d_mp ${all_link_libs_c})
target_link_libraries(ie3d_mp ${all_link_libs_z})

########################################### double complex Fortran drivers

set(FZEXM1 EMCURV_Driver.f90 EMCURV_Module.f90)
add_executable(ie2d ${FZEXM1})
target_link_libraries(ie2d ${all_link_libs_z})
install(TARGETS ie2d RUNTIME DESTINATION "${CMAKE_INSTALL_LIBDIR}/EXAMPLE")
add_dependencies(ie2d ie3d_sp)

set(FZEXM2 EMCURV_Eigen_Driver.f90 EMCURV_Module.f90)
add_executable(ie2deigen ${FZEXM2})
target_link_libraries(ie2deigen ${all_link_libs_z})
add_dependencies(ie2deigen ie2d)

set(FZEXM3 EMSURF_Driver.f90 EMSURF_Module.f90)
add_executable(ie3d ${FZEXM3})
target_link_libraries(ie3d ${all_link_libs_z})
add_dependencies(ie3d ie2deigen)

# The C++ EMSURF driver drives MPI itself (mpi.h, MPI_Init_thread,
# MPI_Allreduce, MPI_Comm_c2f) and bpack_inv_mult_check.hpp includes mpi.h,
# so it only exists in an MPI build; MPI_DUMMY stubs the Fortran side only.
if(enable_mpi)
set(CZEXM3 EMSURF_Driver.cpp EMSURF_Module.f90 EMSURF_C_Bindings.f90)
add_executable(cie3d ${CZEXM3})
target_link_libraries(cie3d ${all_link_libs_z})
bpack_example_gpu_evaluators(cie3d)
set_target_properties(cie3d PROPERTIES
  Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/cie3d_modules")
install(TARGETS cie3d RUNTIME DESTINATION "${CMAKE_INSTALL_LIBDIR}/EXAMPLE")

# structured plate (EFIE / MFIE / augmented EFIE) in the matrix formats, for the comparison with the Tucker LU
set(CZEXMP EMSURF_Plate_Driver.cpp EMSURF_Module.f90 EMSURF_Plate_Module.f90 EMSURF_Plate_C_Bindings.f90)
add_executable(cplate ${CZEXMP})
target_link_libraries(cplate ${all_link_libs_z})
set_target_properties(cplate PROPERTIES
  Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/cplate_modules")
endif()

set(FZEXM4 EMSURF_Eigen_Driver.f90 EMSURF_Module.f90)
add_executable(ie3deigen ${FZEXM4})
target_link_libraries(ie3deigen ${all_link_libs_z})
add_dependencies(ie3deigen ie3d)
install(TARGETS ie3deigen RUNTIME DESTINATION "${CMAKE_INSTALL_LIBDIR}/EXAMPLE")

set(FZEXM5 SMAT_Driver.f90)
add_executable(smat ${FZEXM5})
target_link_libraries(smat ${all_link_libs_z})
add_dependencies(smat ie3deigen)

set(FZEXM6 FrontalDist_Driver.f90)
add_executable(frontaldist ${FZEXM6})
target_link_libraries(frontaldist ${all_link_libs_z})
add_dependencies(frontaldist smat)

set(FZEXM9 EMSURF_Port_Eigen_Driver.f90 EMSURF_Port_Module.f90 DoCubicInterp2D.c)
add_executable(ie3dporteigen ${FZEXM9})
target_link_libraries(ie3dporteigen ${all_link_libs_z})
add_dependencies(ie3dporteigen frontaldist)
install(TARGETS ie3dporteigen RUNTIME DESTINATION "${CMAKE_INSTALL_LIBDIR}/EXAMPLE")


set(FZEXM10 EMSURF_Port_Driver.f90 EMSURF_Port_Module.f90 DoCubicInterp2D.c)
add_executable(ie3dport ${FZEXM10})
target_link_libraries(ie3dport ${all_link_libs_z})
add_dependencies(ie3dport ie3dporteigen)
install(TARGETS ie3dport RUNTIME DESTINATION "${CMAKE_INSTALL_LIBDIR}/EXAMPLE")


set(FZEXM11 RankBenchmark_Driver.f90)
add_executable(frankben ${FZEXM11})
target_link_libraries(frankben ${all_link_libs_z})
add_dependencies(frankben ie3dport)
install(TARGETS frankben RUNTIME DESTINATION "${CMAKE_INSTALL_LIBDIR}/EXAMPLE")


set(FZEXM12 RankBenchmark_tensor_Driver.f90)
add_executable(frankben_t ${FZEXM12})
target_link_libraries(frankben_t ${all_link_libs_z})
add_dependencies(frankben_t frankben)
install(TARGETS frankben_t RUNTIME DESTINATION "${CMAKE_INSTALL_LIBDIR}/EXAMPLE")

set(FZEXM13 Test_TT_Driver.f90)
add_executable(testtt ${FZEXM13})
target_link_libraries(testtt ${all_link_libs_z})
add_dependencies(testtt frankben_t)
install(TARGETS testtt RUNTIME DESTINATION "${CMAKE_INSTALL_LIBDIR}/EXAMPLE")


set(FZEXM14 Test_QTT_Driver.f90)
add_executable(testqtt ${FZEXM14})
target_link_libraries(testqtt ${all_link_libs_z})
add_dependencies(testqtt testtt)
install(TARGETS testqtt RUNTIME DESTINATION "${CMAKE_INSTALL_LIBDIR}/EXAMPLE")

set(FZEXM15 Test_proxy_selection.f90)
add_executable(testproxy ${FZEXM15})
target_link_libraries(testproxy ${all_link_libs_z})
add_dependencies(testproxy testqtt)
install(TARGETS testproxy RUNTIME DESTINATION "${CMAKE_INSTALL_LIBDIR}/EXAMPLE")





########################################### double Fortran drivers
set(FDEXMSEQ1 KERREG_Driver_seq.f90)
add_executable(krr_seq ${FDEXMSEQ1})
target_link_libraries(krr_seq ${all_link_libs_d})

set(FDEXM1 FULLMAT_Driver.f90)
add_executable(full ${FDEXM1})
target_link_libraries(full ${all_link_libs_d})
target_link_libraries(full ${all_link_libs_z})
add_dependencies(full krr_seq)

set(FDEXM1-1 FULLMAT_Driver_simple.f90)
add_executable(full_simple ${FDEXM1-1})
target_link_libraries(full_simple ${all_link_libs_d})
target_link_libraries(full_simple ${all_link_libs_z})
add_dependencies(full_simple full)

set(FDEXM2 KERREG_Driver.f90)
add_executable(krr ${FDEXM2})
target_link_libraries(krr ${all_link_libs_d})
add_dependencies(krr full_simple)

set(FDEXM3 Frontal_Driver.f90)
add_executable(frontal ${FDEXM3})
target_link_libraries(frontal ${all_link_libs_d})
add_dependencies(frontal krr)

set(FDEXM4 FULLMATKERREG_Driver.f90)
add_executable(fullkrr ${FDEXM4})
target_link_libraries(fullkrr ${all_link_libs_d})
add_dependencies(fullkrr frontal)


########################################### non-MPI double C++ drivers
set(CDEXM_SEQ InterfaceTest_simple_seq.cpp)
add_executable(ctest_simple_seq ${CDEXM_SEQ})
target_link_libraries(ctest_simple_seq ${all_link_libs_d})

set(CDEXM_SEQ1 InterfaceTest_simple_seq_newapi.cpp)
add_executable(ctest_simple_seq_newapi ${CDEXM_SEQ1})
target_link_libraries(ctest_simple_seq_newapi ${all_link_libs_cpp})

if(enable_mpi)

########################################### double C++ drivers
set(CDEXM1 InterfaceTest.cpp)
add_executable(ctest ${CDEXM1})
target_link_libraries(ctest ${all_link_libs_d})

set(CDEXM2 InterfaceTest_simple.cpp)
add_executable(ctest_simple ${CDEXM2})
target_link_libraries(ctest_simple ${all_link_libs_d})
add_dependencies(ctest_simple ctest)

set(CDEXM3 InterfaceTest_simple_newapi.cpp)
add_executable(ctest_simple_newapi ${CDEXM3})
target_link_libraries(ctest_simple_newapi ${all_link_libs_cpp})


########################################### double complex C++ drivers

set(CZEXM1 Taylor2D.cpp G2D/G2D.cpp G2D/rtGetInf.cpp G2D/rtGetNaN.cpp G2D/rt_nonfinite.cpp G2D/bessel.cpp)
add_executable(go2d ${CZEXM1})
target_link_libraries(go2d ${all_link_libs_z})
add_dependencies(go2d ctest_simple)

set(CZEXM2 Taylor3D.cpp G3D/G3D.cpp G3D/rtGetInf.cpp G3D/rtGetNaN.cpp G3D/rt_nonfinite.cpp)
add_executable(go3d ${CZEXM2})
target_link_libraries(go3d ${all_link_libs_z})
add_dependencies(go3d go2d)

# exclude Clang as Clang<13 doesn't support creal
if ((CMAKE_CXX_COMPILER_ID STREQUAL "GNU") OR (CMAKE_CXX_COMPILER_ID STREQUAL "PGI") OR (CMAKE_CXX_COMPILER_ID STREQUAL "Intel"))
set(CZEXM3 FIO_Driver.cpp)
add_executable(cfio ${CZEXM3})
target_link_libraries(cfio ${all_link_libs_d})
target_link_libraries(cfio ${all_link_libs_z})
add_dependencies(cfio go3d)

set(CZEXM4 RankBenchmark_Driver.cpp)
add_executable(rankben ${CZEXM4})
target_link_libraries(rankben ${all_link_libs_d})
target_link_libraries(rankben ${all_link_libs_z})
add_dependencies(rankben cfio)
endif()

# exclude Clang as Clang<13 doesn't support cabs,conj
if ((CMAKE_CXX_COMPILER_ID STREQUAL "GNU") OR (CMAKE_CXX_COMPILER_ID STREQUAL "PGI") OR (CMAKE_CXX_COMPILER_ID STREQUAL "Intel"))
set(CIFEXM InverseFIO_Driver.cpp)
add_executable(cifio ${CIFEXM})
target_link_libraries(cifio ${all_link_libs_d})
target_link_libraries(cifio ${all_link_libs_z})
add_dependencies(cifio rankben)
endif()

if ((CMAKE_CXX_COMPILER_ID STREQUAL "GNU") OR (CMAKE_CXX_COMPILER_ID STREQUAL "PGI") OR (CMAKE_CXX_COMPILER_ID STREQUAL "Intel"))
set(CIFEXM2D InverseFIO2D_Driver.cpp)
add_executable(cifio2d ${CIFEXM2D})
target_link_libraries(cifio2d ${all_link_libs_d})
target_link_libraries(cifio2d ${all_link_libs_z})
add_dependencies(cifio2d cifio)
endif()

if ((CMAKE_CXX_COMPILER_ID STREQUAL "GNU") OR (CMAKE_CXX_COMPILER_ID STREQUAL "PGI") OR (CMAKE_CXX_COMPILER_ID STREQUAL "Intel"))
set(CIFEXM2D InverseFIO2D_SB_Driver.cpp)
add_executable(cifio2dsb ${CIFEXM2D})
target_link_libraries(cifio2dsb ${all_link_libs_d})
target_link_libraries(cifio2dsb ${all_link_libs_z})
add_dependencies(cifio2dsb cifio2d)
endif()

if ((CMAKE_CXX_COMPILER_ID STREQUAL "GNU") OR (CMAKE_CXX_COMPILER_ID STREQUAL "PGI") OR (CMAKE_CXX_COMPILER_ID STREQUAL "Intel"))
set(CVIE2D VIE2D_Driver.cpp G2D/bessel.cpp)
add_executable(cvie2d ${CVIE2D})
target_link_libraries(cvie2d ${all_link_libs_d})
target_link_libraries(cvie2d ${all_link_libs_z})
add_dependencies(cvie2d cifio2dsb)
endif()

if ((CMAKE_CXX_COMPILER_ID STREQUAL "GNU") OR (CMAKE_CXX_COMPILER_ID STREQUAL "PGI") OR (CMAKE_CXX_COMPILER_ID STREQUAL "Intel"))
set(CVIE2DT VIE2D_tensor_Driver.cpp G2D/bessel.cpp)
add_executable(cvie2d_t ${CVIE2DT})
target_link_libraries(cvie2d_t ${all_link_libs_d})
target_link_libraries(cvie2d_t ${all_link_libs_z})
add_dependencies(cvie2d_t cvie2d)
endif()


if ((CMAKE_CXX_COMPILER_ID STREQUAL "GNU") OR (CMAKE_CXX_COMPILER_ID STREQUAL "PGI") OR (CMAKE_CXX_COMPILER_ID STREQUAL "Intel"))
set(CVIE3D VIE3D_Driver.cpp G2D/bessel.cpp)
add_executable(cvie3d ${CVIE3D})
target_link_libraries(cvie3d ${all_link_libs_d})
target_link_libraries(cvie3d ${all_link_libs_z})
add_dependencies(cvie3d cvie2d_t)
endif()


if ((CMAKE_CXX_COMPILER_ID STREQUAL "GNU") OR (CMAKE_CXX_COMPILER_ID STREQUAL "PGI") OR (CMAKE_CXX_COMPILER_ID STREQUAL "Intel"))
set(CVIE3DH2 VIE3D_H2Test_Driver.cpp G2D/bessel.cpp)
add_executable(cvie3d_h2 ${CVIE3DH2})
target_link_libraries(cvie3d_h2 ${all_link_libs_d})
target_link_libraries(cvie3d_h2 ${all_link_libs_z})
add_dependencies(cvie3d_h2 cvie3d)
bpack_example_gpu_evaluators(cvie3d_h2)
endif()

if ((CMAKE_CXX_COMPILER_ID STREQUAL "GNU") OR (CMAKE_CXX_COMPILER_ID STREQUAL "PGI") OR (CMAKE_CXX_COMPILER_ID STREQUAL "Intel"))
set(CLAPLACE3DH2 Laplace3D_H2Test_Driver.cpp)
add_executable(claplace3d_h2 ${CLAPLACE3DH2})
target_link_libraries(claplace3d_h2 ${all_link_libs_d})
bpack_example_gpu_evaluators(claplace3d_h2)
# the distributed64 API on formats 1, 2, 3 and 5 against the legacy API
add_executable(cdistributed64_test Distributed64_Test_Driver.cpp)
target_link_libraries(cdistributed64_test ${all_link_libs_d})
bpack_example_gpu_evaluators(cdistributed64_test)
endif()

if ((CMAKE_CXX_COMPILER_ID STREQUAL "GNU") OR (CMAKE_CXX_COMPILER_ID STREQUAL "PGI") OR (CMAKE_CXX_COMPILER_ID STREQUAL "Intel"))
set(CBUTTERFLY Butterfly_Driver.cpp)
add_executable(cbutterfly ${CBUTTERFLY})
target_link_libraries(cbutterfly ${all_link_libs_d})
bpack_example_gpu_evaluators(cbutterfly)
endif()

if ((CMAKE_CXX_COMPILER_ID STREQUAL "GNU") OR (CMAKE_CXX_COMPILER_ID STREQUAL "PGI") OR (CMAKE_CXX_COMPILER_ID STREQUAL "Intel"))
set(CRBF3DH2 RBF3D_H2Test_Driver.cpp)
add_executable(crbf3d_h2 ${CRBF3DH2})
target_link_libraries(crbf3d_h2 ${all_link_libs_d})
bpack_example_gpu_evaluators(crbf3d_h2)
endif()

if ((CMAKE_CXX_COMPILER_ID STREQUAL "GNU") OR (CMAKE_CXX_COMPILER_ID STREQUAL "PGI") OR (CMAKE_CXX_COMPILER_ID STREQUAL "Intel"))
set(CMATERN1DH2 Matern1D_H2Test_Driver.cpp)
add_executable(cmatern1d_h2 ${CMATERN1DH2})
target_link_libraries(cmatern1d_h2 ${all_link_libs_d})
endif()

if ((CMAKE_CXX_COMPILER_ID STREQUAL "GNU") OR (CMAKE_CXX_COMPILER_ID STREQUAL "PGI") OR (CMAKE_CXX_COMPILER_ID STREQUAL "Intel"))
set(CMATERN2DH2 Matern2D_H2Test_Driver.cpp)
add_executable(cmatern2d_h2 ${CMATERN2DH2})
target_link_libraries(cmatern2d_h2 ${all_link_libs_d})
endif()

# 2D volume integral equation H2 tests (Laplace; Helmholtz/Lippmann-Schwinger).  Their exact
# matrix-vector product is an FFT convolution on the grid, so they need MPI FFTW (fftw3_mpi and
# fftw3-mpi.h beside the FFTW library the build uses).
if (enable_mpi AND enable_fftw AND ((CMAKE_CXX_COMPILER_ID STREQUAL "GNU") OR (CMAKE_CXX_COMPILER_ID STREQUAL "PGI") OR (CMAKE_CXX_COMPILER_ID STREQUAL "Intel")))
list(GET FFTW_LIB 0 IE2D_FFTW_FIRST)
get_filename_component(IE2D_FFTW_LIBDIR "${IE2D_FFTW_FIRST}" DIRECTORY)
find_library(IE2D_FFTW_MPI_LIB NAMES fftw3_mpi HINTS "${IE2D_FFTW_LIBDIR}")
find_path(IE2D_FFTW_MPI_INCLUDE NAMES fftw3-mpi.h HINTS "${IE2D_FFTW_LIBDIR}/../include")
if (IE2D_FFTW_MPI_LIB AND IE2D_FFTW_MPI_INCLUDE)
add_executable(claplace2d_h2 Laplace2D_H2Test_Driver.cpp)
target_include_directories(claplace2d_h2 PRIVATE ${IE2D_FFTW_MPI_INCLUDE})
target_link_libraries(claplace2d_h2 ${IE2D_FFTW_MPI_LIB} ${all_link_libs_d})
add_executable(chelmholtz2d_h2 Helmholtz2D_H2Test_Driver.cpp)
target_include_directories(chelmholtz2d_h2 PRIVATE ${IE2D_FFTW_MPI_INCLUDE})
target_link_libraries(chelmholtz2d_h2 ${IE2D_FFTW_MPI_LIB} ${all_link_libs_z})
else()
message(STATUS "claplace2d_h2 and chelmholtz2d_h2 are not built: fftw3_mpi or fftw3-mpi.h was not found")
endif()
endif()


if ((CMAKE_CXX_COMPILER_ID STREQUAL "GNU") OR (CMAKE_CXX_COMPILER_ID STREQUAL "PGI") OR (CMAKE_CXX_COMPILER_ID STREQUAL "Intel"))
set(CVIE3DT VIE3D_tensor_Driver.cpp G2D/bessel.cpp)
add_executable(cvie3d_t ${CVIE3DT})
target_link_libraries(cvie3d_t ${all_link_libs_d})
target_link_libraries(cvie3d_t ${all_link_libs_z})
add_dependencies(cvie3d_t cvie3d)
endif()

if ((CMAKE_CXX_COMPILER_ID STREQUAL "GNU") OR (CMAKE_CXX_COMPILER_ID STREQUAL "PGI") OR (CMAKE_CXX_COMPILER_ID STREQUAL "Intel"))
set(CVIE3DT VIE3D_tensor_Driver_scattereronly.cpp G2D/bessel.cpp)
add_executable(cvie3d_t_so ${CVIE3DT})
target_link_libraries(cvie3d_t_so ${all_link_libs_d})
target_link_libraries(cvie3d_t_so ${all_link_libs_z})
add_dependencies(cvie3d_t_so cvie3d_t)
bpack_example_gpu_evaluators(cvie3d_t_so)
endif()


endif()

# Optional standalone BP C-interface regressions; build these targets explicitly.
if(enable_mpi)
  foreach(bp_precision d z s c)
    add_executable(${bp_precision}bp_interface_test EXCLUDE_FROM_ALL InterfaceBPTest.cpp)
    target_link_libraries(${bp_precision}bp_interface_test ${all_link_libs_${bp_precision}})
    if(bp_precision STREQUAL "z" OR bp_precision STREQUAL "c")
      target_compile_definitions(${bp_precision}bp_interface_test PRIVATE BP_TEST_COMPLEX)
    endif()
    if(bp_precision STREQUAL "s" OR bp_precision STREQUAL "c")
      target_compile_definitions(${bp_precision}bp_interface_test PRIVATE BP_TEST_SINGLE)
    endif()
  endforeach()
endif()
