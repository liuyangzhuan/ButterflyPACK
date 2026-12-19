# Container of the artifact evaluation of
# "Scaling H^2 Factorization to Billion-Unknown Three-Dimensional Problems" (IPDPS 2027).
# Ubuntu 24.04 with the test drivers of ButterflyPACK used in the paper; all libraries come from the Ubuntu packages.
# Tested on x86-64; nothing here is specific to x86-64, but a build on arm64 (Apple silicon) has not been tested yet.
#   docker build -t h2-ae .
#   docker run --rm -v "$PWD/results:/ae/results" h2-ae
FROM ubuntu:24.04 AS build
RUN apt-get update && apt-get install -y --no-install-recommends \
      ca-certificates curl make cmake gcc g++ gfortran python3 dos2unix \
      openmpi-bin libopenmpi-dev libopenblas-pthread-dev libscalapack-openmpi-dev libfftw3-dev libfftw3-mpi-dev \
  && rm -rf /var/lib/apt/lists/*
# Version of ButterflyPACK: a commit, a tag or a branch
ARG BPACK_REF=b52927beec97ee52913d400f2b0ec362f7db7691
ARG JOBS=4
RUN mkdir -p /src && curl -fsSL https://github.com/liuyangzhuan/ButterflyPACK/archive/${BPACK_REF}.tar.gz \
  | tar -xz -C /src --strip-components=1
# OpenBLAS holds LAPACK. The H^2 code calls BLAS from its own OpenMP threads, so OpenBLAS runs on one thread
# (OPENBLAS_NUM_THREADS=1 below). Do not use Ubuntu's libopenblas0-serial: it is built without USE_LOCKING,
# so calls from several threads at the same time give wrong results.
RUN L=/usr/lib/$(gcc -dumpmachine) && mkdir /src/build && cd /src/build \
  && cmake .. -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON -Denable_mpi=ON -Denable_openmp=ON \
       -Denable_toplevel_openmp=OFF -Denable_fftw=ON -DCMAKE_Fortran_FLAGS=-DMPIMODULE \
       -DCMAKE_C_COMPILER=mpicc -DCMAKE_CXX_COMPILER=mpicxx -DCMAKE_Fortran_COMPILER=mpifort \
       -DTPL_BLAS_LIBRARIES=$L/openblas-pthread/libopenblas.so -DTPL_LAPACK_LIBRARIES=$L/openblas-pthread/libopenblas.so \
       -DTPL_SCALAPACK_LIBRARIES=$L/libscalapack-openmpi.so \
       -DTPL_FFTW_LIBRARIES="$L/libfftw3.so;$L/libfftw3f.so" -DCMAKE_INSTALL_PREFIX=/opt/butterflypack \
  && make -j ${JOBS} claplace3d_h2 cvie3d_h2 cmatern2d_h2 claplace2d_h2 chelmholtz2d_h2
# the drivers and the ButterflyPACK libraries they load
RUN mkdir -p /opt/ae/bin /opt/ae/lib && cd /src/build/EXAMPLE \
  && cp claplace3d_h2 cvie3d_h2 cmatern2d_h2 claplace2d_h2 chelmholtz2d_h2 /opt/ae/bin/ \
  && find /src/build -name 'lib*butterflypack*.so*' -exec cp -a {} /opt/ae/lib/ \; \
  && echo "ButterflyPACK ${BPACK_REF}" > /opt/ae/VERSION

FROM ubuntu:24.04
RUN apt-get update && apt-get install -y --no-install-recommends \
      openmpi-bin libopenmpi3t64 libopenblas0-pthread libscalapack-openmpi2.2 libfftw3-double3 libfftw3-single3 libfftw3-mpi3 \
      libgfortran5 libgomp1 libstdc++6 python3 time \
  && rm -rf /var/lib/apt/lists/*
COPY --from=build /opt/ae /opt/ae
COPY run_ae.sh check_ae.py /ae/
# Open MPI in a container: run as root; more processes than cores, where idle processes must give up their core;
# no cross-memory attach (ptrace is not allowed)
ENV OPENBLAS_NUM_THREADS=1 LD_LIBRARY_PATH=/opt/ae/lib BIN=/opt/ae/bin RESULTS=/ae/results \
    OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1 OMPI_MCA_rmaps_base_oversubscribe=1 OMPI_MCA_mpi_yield_when_idle=1 \
    OMPI_MCA_btl_vader_single_copy_mechanism=none OMPI_MCA_btl=self,vader OMPI_MCA_pml=ob1 OMPI_MCA_hwloc_base_binding_policy=none
WORKDIR /ae
CMD ["bash", "-c", "bash run_ae.sh && python3 check_ae.py"]
