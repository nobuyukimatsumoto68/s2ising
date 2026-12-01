#!/bin/bash
set -u
# M1 (s2ising_primal_opt_impl_plan_claude.md, "Minimal path"):
# area_opt2_claude.cc = area_opt2.cc + L from -DLL, sparse printing, Nelder-Mead restarts,
# and saving the uniform / best vertices. Cost and optimizer classes: optimizer.h, unchanged.
# (M0 = area_opt2.cc unchanged; its log area_opt2_claude.log is kept, not overwritten.)
#
# Outputs (per L): area_opt_vertices_uniform_L<L>_claude.dat, area_opt_vertices_L<L>_claude.dat
# Exit code of each run: 3 = FAILURE (obtuse configuration reached; the saved vertices are the last
# all-acute best point, the first obtuse one is in area_opt_vertices_obtuse_L<L>_claude.dat),
# otherwise the GSL status of the last pass (0 = converged).
#
# Phases: build L=2 and L=4, then run L=2 (up to 20 restarts), then L=4 (up to 5 restarts).
# L=4 has 322 parameters vs 82 at L=2 and may take much longer; Ctrl-C after the L=2 phase is fine.

REPO=/mnt/barracuda22/s2ising
cd "$REPO"

# LOG="$REPO/area_opt_m1_claude.log"   # run 1: L=2 aborted on GSL "contraction failed" (kept)
# LOG="$REPO/area_opt_m1_run2_claude.log"   # run 2: restarts went obtuse, cost exploited (kept)
LOG="$REPO/area_opt_m1_run3_claude.log"
# CXX=g++-13
CXX=g++
CXXFLAGS="-Wall -Wextra -O3 -std=c++23"
INCLUDES="-I/mnt/hdd_barracuda/opt/eigen/"
LDFLAGS="-L/usr/lib/ -L/usr/local/lib/ -lgsl -lgslcblas -lm -Wl,-rpath,/usr/local/lib"

echo "==== M1 build  $(date) ====" | tee "$LOG"
echo "git HEAD: $(git rev-parse --short HEAD)" | tee -a "$LOG"
echo "compiler: $($CXX --version | head -1)" | tee -a "$LOG"
for L in 2 4
do
  echo "---- build L=$L ----" | tee -a "$LOG"
  $CXX area_opt2_claude.cc -o area_opt2_claude_L${L}.o -DLL=$L $CXXFLAGS $INCLUDES $LDFLAGS 2>&1 | tee -a "$LOG"
  if [ "${PIPESTATUS[0]}" -ne 0 ]; then
    echo "==== BUILD FAILED (L=$L) ====" | tee -a "$LOG"
    exit 1
  fi
done
echo "==== build OK ====" | tee -a "$LOG"

echo "==== M1 run L=2: nprint=1000 nrestart_max=20  $(date) ====" | tee -a "$LOG"
{ time ./area_opt2_claude_L2.o 1000 20 ; } 2>&1 | tee -a "$LOG"
echo "==== L=2 finished  $(date)  exit status = ${PIPESTATUS[0]} ====" | tee -a "$LOG"

echo "==== M1 run L=4: nprint=10000 nrestart_max=5  $(date) ====" | tee -a "$LOG"
{ time ./area_opt2_claude_L4.o 10000 5 ; } 2>&1 | tee -a "$LOG"
echo "==== L=4 finished  $(date)  exit status = ${PIPESTATUS[0]} ====" | tee -a "$LOG"
