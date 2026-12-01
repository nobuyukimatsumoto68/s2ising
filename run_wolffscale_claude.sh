#!/bin/bash -l
#
# Build + run the adaptive-Wolff scaling test at L=16,32,64,96,128 (uniform geom,
# exact coupling; universality -> arm-independent). Serial workload (update_block
# is not threaded), so OMP is irrelevant; OMP_NUM_THREADS capped at 4.
# Verifies <nwolff> ~ L^{1/4}, <cluster> ~ chi ~ L^{7/4}, <cluster>/N ~ L^{-1/4}.
# Output tee'd to wolffscale_claude.log.
set -u

REPO=/projectnb/qfe/nmatsum/s2ising
cd "$REPO"
source "$REPO/env.sh" 2>/dev/null

CXX=g++
if ! g++ --version 2>/dev/null | grep -qE ' 1[3-9]\.'
then
  CXX=/share/pkg.8/gcc/13.2.0/install/bin/g++
  export LD_LIBRARY_PATH=/share/pkg.8/gcc/13.2.0/install/lib64:${LD_LIBRARY_PATH:-}
fi
EIGEN=/projectnb/qfe/nmatsum/opt/eigen
GSL_DIR=/share/pkg.7/gsl/2.5/install

export OMP_NUM_THREADS=4

LVALS="${LVALS:-16 32 64 96 128}"
KFLIP="${KFLIP:-2.0}"
NHEAT="${NHEAT:-2}"
NTHERM="${NTHERM:-300}"
NMEAS="${NMEAS:-1000}"

LOG="$REPO/wolffscale_claude.log"
: > "$LOG"

echo "params: KFLIP=$KFLIP NHEAT=$NHEAT NTHERM=$NTHERM NMEAS=$NMEAS  LVALS=$LVALS" | tee -a "$LOG"

for L in $LVALS
do
  BIN=chunk5_wolffscale_L${L}.o
  echo "==================== build $BIN (L=$L) $(date) ====================" | tee -a "$LOG"
  $CXX -std=c++23 -O3 -w -fopenmp -Dnparallel=4 -DLL=$L \
       -I"$EIGEN" -I${GSL_DIR}/include \
       chunk5_wolffscale_claude.cc -o "$BIN" \
       -L${GSL_DIR}/lib -lgsl -lgslcblas -lm 2>&1 | tail -5 | tee -a "$LOG"
  if [ ! -f "$BIN" ]
  then
    echo "BUILD FAILED: $BIN" | tee -a "$LOG"
    exit 1
  fi
  echo "-- run L=$L $(date) --" | tee -a "$LOG"
  ./"$BIN" "$KFLIP" "$NHEAT" "$NTHERM" "$NMEAS" 2>&1 | tee -a "$LOG"
done
echo "==================== done $(date) ====================" | tee -a "$LOG"
