#!/bin/bash
# Runs of the artifact evaluation of "Scaling H^2 Factorization to Billion-Unknown Three-Dimensional Problems".
# Made for a laptop or desktop: the paper's drivers and options on smaller grids (see the appendix for the sizes).
# Usage:  bash run_ae.sh [accuracy] [ablation] [parallel] [matern] [twod] [table2]     (default: all sets except table2)
# Every run writes <RESULTS>/<label>.log; afterwards: python3 check_ae.py <RESULTS>
# Settings (environment): BIN      folder of the test drivers                   (default: ../../build/EXAMPLE)
#                         RESULTS  folder of the logs                           (default: results)
#                         CORES    cores to use                                 (default: all)
#                         MPIRUN   MPI launcher up to the number of processes   (default: "mpirun -n")
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
BIN=${BIN:-$HERE/../../build/EXAMPLE}
RESULTS=${RESULTS:-results}
CORES=${CORES:-$(nproc 2>/dev/null || sysctl -n hw.ncpu)}
MPIRUN=${MPIRUN:-mpirun -n}
mkdir -p "$RESULTS"; RESULTS=$(cd "$RESULTS" && pwd)
T=$(( CORES < 8 ? CORES : 8 ))                          # threads of the runs with one process

ulimit -Sn 1024 2>/dev/null                             # mpirun is very slow to start with an unlimited number of open files
export OMP_DYNAMIC=FALSE OMP_MAX_ACTIVE_LEVELS=1 OMP_PROC_BIND=FALSE OMP_WAIT_POLICY=PASSIVE
export OPENBLAS_NUM_THREADS=1                           # the H^2 code calls BLAS from its own threads
TIME=""; [ -x /usr/bin/time ] && /usr/bin/time -f %M true >/dev/null 2>&1 && TIME="/usr/bin/time -f MaxRSS=%MKB"

DONE=" "
run() {   # run <label> <driver> <processes> <threads per process> <options>; a case that two sets share runs once
  case "$DONE" in *" $1 "*) return;; esac; DONE="$DONE$1 "
  local label=$1 exe=$2 np=$3 start=$SECONDS; export OMP_NUM_THREADS=$4; shift 4
  mkdir -p "$RESULTS/work/$label"                       # the drivers write small statistics files in the working folder
  ( cd "$RESULTS/work/$label" && $MPIRUN $np $TIME "$BIN/$exe" "$@" ) > "$RESULTS/$label.log" 2>&1 < /dev/null
  echo "  $label (P=$np, $OMP_NUM_THREADS threads): exit $?, $((SECONDS - start)) s"
}

COMMON="--reduction_threshold 8 --sym 1 --CA_level 10000 --elem_extract 2 --verbosity 1 --Nmin_leaf 216 --h2_gemm_split 16"
LAZY="--h2_use_sketch 2 --h2_lazy_schur 2"              # streamed sketch, on-demand Schur updates: the paper's algorithm
lap() { echo "--grid-size $1 --tol-comp $2 --distributed64 1 $COMMON"; }
helm() {                                                # h = 1/n; driver frequency 1.5 pi is the paper's omega = 3 pi
  local h=$(awk -v n=$1 'BEGIN{printf "%.17g", 1/n}')
  echo "--ivelo 9 --scaleGreen 0 --omega 4.71238898038469 --h $h --x0max 1 --y0max 1 --z0max 1 --L 1 --H 1 --W 1 --vs 1 --shape 4 --tol_comp $2 --tol_comp_s2s $2 --format_s2s 7 --precon 1 --lrlevel 0 $COMMON"
}
mat() {                                                 # Matern 3/2 covariance on n x n points, with PCG
  echo "--grid-size $1 --tol-comp $2 --Nmin_leaf 64 --reduction_threshold 4 --CA_level 10000 --length-scale 0.1 --nugget 1e-3 --cg-tol 1e-13 --cg-max-iterations 100 --precon 3 --iter_solver 4 --elem_extract 2 --verbosity 1 --h2_gemm_split 16"
}

accuracy() {   # Table II at N = 48^3
  run lap48_s2l2   claplace3d_h2 1 $T $(lap 48 1e-3) $LAZY
  run helm48_s2l2  cvie3d_h2     1 $T $(helm 48 1e-3) $LAZY
}
ablation() {   # Table IV at N = 48^3: use_sketch/lazy_schur of the paper = 0/0, 1/0 and 1/1
  run lap48_s0l0   claplace3d_h2 1 $T $(lap 48 1e-3) --h2_use_sketch 0 --h2_lazy_schur 0
  run lap48_s2l0   claplace3d_h2 1 $T $(lap 48 1e-3) --h2_use_sketch 2 --h2_lazy_schur 0
  run lap48_s2l2   claplace3d_h2 1 $T $(lap 48 1e-3) $LAZY
}
parallel() {   # Fig. 3, Tables V to VII: processes and threads (3D needs P = 1, 8, 64, ...; 2D P = 1, 4, 16, ...)
  run lap48_p1t1   claplace3d_h2 1 1 $(lap 48 1e-3) $LAZY
  run lap48_p1t2   claplace3d_h2 1 2 $(lap 48 1e-3) $LAZY
  run lap48_p8t1   claplace3d_h2 8 1 $(lap 48 1e-3) $LAZY
  run lap2d_p1     claplace2d_h2 1 1 --grid-size 512 --tol-comp 1e-6 --verbosity 0
  run lap2d_e6     claplace2d_h2 4 1 --grid-size 512 --tol-comp 1e-6 --verbosity 0
}
matern() {     # Table III at N = 256^2
  local e
  for e in 7 8 9; do run mat256_e$e cmatern2d_h2 1 $T $(mat 256 1e-$e) $LAZY; done
}
twod() {       # Table VII at N = 512^2, P = 4
  run lap2d_e6     claplace2d_h2   4 1 --grid-size 512 --tol-comp 1e-6 --verbosity 0
  run lap2d_e9     claplace2d_h2   4 1 --grid-size 512 --tol-comp 1e-9 --verbosity 0
  run helm2d_e6    chelmholtz2d_h2 4 1 --grid-size 512 --tol-comp 1e-6 --verbosity 0
}
table2() {     # optional, for a workstation: the entries of Table II with N = 96^3, P = 1, epsilon = 1e-3
  run lap96_e3     claplace3d_h2 1 $CORES $(lap 96 1e-3) $LAZY
  run helm96_e3    cvie3d_h2     1 $CORES $(helm 96 1e-3) $LAZY
}
START=$SECONDS
for s in ${@:-accuracy ablation parallel matern twod}; do echo "== $s"; $s; done
echo "total: $((SECONDS - START)) s with $CORES cores"
