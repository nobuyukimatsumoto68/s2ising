#!/bin/bash
set -u
# S1 + S2 (s2ising_primal_opt_impl_plan_claude.md, "Symmetric arm"): I_h-symmetric primal area
# optimizer. Driver area_opt_symm_claude.cc + optimizer_symm_claude.h (fixed copy of optimizer_symm.h),
# cost = std of the dual site volumes (as optimizer.h:70), Nelder-Mead with restarts, obtuse stop.
#
# Each run first does the S1 checks (parameter count == N_DOF, uniform round trip); exit code 2 = a
# check failed. Exit code 3 = FAILURE (obtuse configuration reached; saved vertices = last all-acute
# best point). Otherwise the GSL status of the last pass (0 = converged).
#
# Targets: L=2 has 0 parameters (only the S1 checks run). L=4 (2 parameters) must reproduce the
# Python scan S0: rel spread 0.045366 at max angle 71.18 deg. Then L=8 (10 parameters), L=16 (42).
# Ctrl-C during L=16 is fine; L=2..8 should take seconds to minutes.

REPO=/mnt/barracuda22/s2ising
cd "$REPO"

LOG="$REPO/area_opt_symm_claude.log"
CXX=g++
CXXFLAGS="-Wall -Wextra -O3 -std=c++23"
INCLUDES="-I/mnt/hdd_barracuda/opt/eigen/"
LDFLAGS="-L/usr/lib/ -L/usr/local/lib/ -lgsl -lgslcblas -lm -Wl,-rpath,/usr/local/lib"

echo "==== S1/S2 build  $(date) ====" | tee "$LOG"
echo "git HEAD: $(git rev-parse --short HEAD)" | tee -a "$LOG"
echo "compiler: $($CXX --version | head -1)" | tee -a "$LOG"
for L in 2 4 8 16
do
  echo "---- build L=$L ----" | tee -a "$LOG"
  $CXX area_opt_symm_claude.cc -o area_opt_symm_claude_L${L}.o -DLL=$L $CXXFLAGS $INCLUDES $LDFLAGS 2>&1 | tee -a "$LOG"
  if [ "${PIPESTATUS[0]}" -ne 0 ]; then
    echo "==== BUILD FAILED (L=$L) ====" | tee -a "$LOG"
    exit 1
  fi
done
echo "==== build OK ====" | tee -a "$LOG"

for L in 2 4 8 16
do
  echo "==== run L=$L: nprint=1000 nrestart_max=20  $(date) ====" | tee -a "$LOG"
  { time ./area_opt_symm_claude_L${L}.o 1000 20 ; } 2>&1 | tee -a "$LOG"
  echo "==== L=$L finished  $(date)  exit status = ${PIPESTATUS[0]} ====" | tee -a "$LOG"
done
