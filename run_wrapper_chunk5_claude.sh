#!/bin/bash -l
#
# Chunk 5 pilot/farming submitter. Builds one binary per L (direct compile with
# HighFive+HDF5, nparallel=8 - the repo Makefile lacks the HDF5 flags), then qsubs
# the 4 arms (geometry {uniform,optimized} x coupling {exact,affine}) per L via the
# self-chaining batch script run_chunk5_claude.sh.
#
# Pilot defaults: 1e4 configs at binsize 1e3 (NBIN=10), NO pre-thermalization
# (Ntherm=0) so the first bins show the cold-start thermalization; doubles as a
# timing benchmark. Chaining = qed3-style -hold_jid: N_CHAIN links per arm submitted
# up front (link k+1 holds on link k), all identical app (auto-resume); over-provision
# is safe (a link with all bins done is a no-op). Visible in qstat as hqw.
#
#   LVALS="16" bash run_wrapper_chunk5_claude.sh      # canary (1 L, defaults)
# PRODUCTION (3 geoms u/o/j x 2 couplings x 5 L = 28 ensembles; Rohan-L128 auto-skipped):
#   BINSIZE=100000 NBIN=30 NTHERM=2000 N_CHAIN=8 bash run_wrapper_chunk5_claude.sh
#   -> binsize=1e5 fits a 24h wall for L<=96; for L=128 use a smaller binsize (~5e4)
#      or farm multiple streams (a bin must finish within the wall - graceful stop is
#      only at bin boundaries). Disk ~150 GB at NBIN=30 (gzip); scales with NBIN.
set -u

REPO=/projectnb/qfe/nmatsum/s2ising
cd "$REPO"
source "$REPO/env.sh"

CXX=g++
if ! g++ --version 2>/dev/null | grep -qE ' 1[3-9]\.'; then
  CXX=/share/pkg.8/gcc/13.2.0/install/bin/g++
  export LD_LIBRARY_PATH=/share/pkg.8/gcc/13.2.0/install/lib64:${LD_LIBRARY_PATH:-}
fi

EIGEN=/projectnb/qfe/nmatsum/opt/eigen
GSL_DIR=/share/pkg.7/gsl/2.5/install
HF_INC=-I/projectnb/qfe/nmatsum/opt/highfive/include
HDF5ROOT=/share/pkg.8/hdf5/1.10.10/install   # gzip/shuffle-capable (opt static build lacks filters)
export LD_LIBRARY_PATH=${HDF5ROOT}/lib:${LD_LIBRARY_PATH:-}

LVALS="${LVALS:-16 32 64 96 128}"
GEOMS="${GEOMS:-uniform optimized optimized_jin}"   # optimized=Rohan, optimized_jin=Jin
SEED=${SEED:-1}
BINSIZE=${BINSIZE:-1000}
NBIN=${NBIN:-10}
NTHERM=${NTHERM:-0}
N_CHAIN=${N_CHAIN:-}   # explicit value applies to ALL L; empty -> per-L auto (nchain_for_L below)

# Per-L graceful-stop deadline (CHUNK5_MAXSEC, seconds) inside the 24h (86400s) h_rt.
# A bin must finish within (86400 - CHUNK5_MAXSEC); the fixed-sampler calibration
# (calib/, 2026-07-28) measured the production per-bin walltime at binsize=1e5:
#   L16 110s  L32 447s  L64 2809s  L96 8404s  L128 13415s.
# maxsec set to leave ~1.5x the bin walltime as headroom so a bin is never killed
# mid-write (graceful stop only fires at bin boundaries):
maxsec_for_L() {
  local L=$1
  case $L in
    16|24|32) echo 82800 ;;   # 23h; bin <8min, huge margin (L24 ~4min)
    12|20|28|36|40) echo 82800 ;;   # low-L uniform-only fill; bins <20min, huge margin
    48)    echo 82800 ;;   # bin ~23min << 1h margin
    64)    echo 81000 ;;   # bin 0.78h, margin 1.5h
    96)    echo 73800 ;;   # 20.5h; bin 2.33h, margin 3.5h
    128)   echo 66000 ;;   # 18.3h; bin 3.73h, margin 5.7h
    *)     echo 72000 ;;
  esac
}

# Per-L chain length so NBIN=100 bins finish given maxsec_for_L bins/link (calibrated
# 2026-07-28): L64 ~28/link -> 5 links; L96 ~9/link -> 13; L128 ~5/link -> 22. Over-
# provision is safe (a link with all bins done is an immediate no-op). Scales with NBIN.
nchain_for_L() {
  local L=$1
  case $L in
    16|24|32) echo 2 ;;   # L24 100 bins ~7h -> 1 link (2 = safety)
    12|20|28|36|40) echo 2 ;;   # low-L uniform-only fill; 100 bins well under a wall
    48)    echo 3 ;;       # L48 100 bins ~38h -> 2 links (3 = safety)
    64)    echo 5 ;;
    96)    echo 13 ;;
    128)   echo 22 ;;
    *)     echo 4 ;;
  esac
}
ENSROOT=${ENSROOT:-pilot}   # parent dir for the ensemble dirs (keeps pilot separate from tests/farming)
# SEED-FROM-CHECKPOINT: start each production arm from the LAST checkpoint of the 1e4
# thermalization pilot (already equilibrated) instead of a cold NTHERM re-thermalize.
# The driver (CHUNK5_SEED_CKPT, chunk5_meas_claude.cc:172) reads that config into a FRESH
# binsize=1e5 .h5 and skips NTHERM; only the FIRST (fresh) chain link uses it, resumes read
# their own latest checkpoint. Empty SEEDROOT disables seeding (cold thermalize via NTHERM).
SEEDROOT=${SEEDROOT-therm}       # pilot ENSROOT holding ckpoint_s0_<SEEDLABEL>.{lat,rng};
                                 # set SEEDROOT="" to force cold thermalize (no ':' -> empty honored)
SEEDLABEL=${SEEDLABEL:-b10}      # last pilot bin label (NBIN=10 pilot -> b10)

echo "LVALS=$LVALS  SEED=$SEED  BINSIZE=$BINSIZE  NBIN=$NBIN  NTHERM=$NTHERM  N_CHAIN=${N_CHAIN:-<per-L auto>}  ENSROOT=$ENSROOT  SEEDROOT=${SEEDROOT:-<none>}"

for L in $LVALS
do
  # chain length: explicit N_CHAIN applies to all L, else per-L auto.
  if [ -n "$N_CHAIN" ]; then
    NCHAIN_L=$N_CHAIN
  else
    NCHAIN_L=$(nchain_for_L "$L")
  fi
  echo "  L=$L -> N_CHAIN=$NCHAIN_L"
  BIN=chunk5_meas_L${L}.o
  echo "==================== build $BIN (L=$L) $(date) ===================="
  $CXX -std=c++23 -O3 -w -fopenmp -Dnparallel=8 -DLL=$L \
       -I"$EIGEN" -I${GSL_DIR}/include $HF_INC -I${HDF5ROOT}/include \
       chunk5_meas_claude.cc -o "$BIN" \
       -L${GSL_DIR}/lib -lgsl -lgslcblas -lm -L${HDF5ROOT}/lib -lhdf5 -ldl -lz -lm
  test -f "$BIN" || { echo "BUILD FAILED: $BIN"; exit 1; }

  for geom in $GEOMS
  do
    # Rohan's optimized xivec_128 is defective (non-Delaunay, dual 8pi off by ~8%);
    # skip it - Jin (optimized_jin) covers L=128 cleanly.
    if [ "$geom" = "optimized" ] && [ "$L" -eq 128 ]; then
      echo "  SKIP optimized L=128 (Rohan xivec_128 defective; use optimized_jin)"
      continue
    fi
    for coup in exact affine
    do
      app="$REPO/${BIN} ${SEED} 0 ${geom} ${coup} ${BINSIZE} ${NBIN} ${NTHERM}"
      # short job name tag: geom initial (u/o/j) + coupling initial (e/a)
      gtag=$( [ "$geom" = "optimized_jin" ] && echo j || echo "${geom:0:1}" )
      name="c5${gtag}${coup:0:1}L${L}"
      # seed this arm from the pilot's last checkpoint (fresh .h5 only; NTHERM fallback if absent).
      vlist="app=$app,CHUNK5_ENSROOT=$ENSROOT,CHUNK5_MAXSEC=$(maxsec_for_L $L)"
      if [ -n "$SEEDROOT" ]; then
        seedbase="$REPO/$SEEDROOT/ens_${geom}_${coup}_L${L}/ckpoint_s0_${SEEDLABEL}"
        if [ -f "${seedbase}.lat" ]; then
          vlist="$vlist,CHUNK5_SEED_CKPT=$seedbase"
          echo "  $name seed: $seedbase"
        else
          echo "  $name WARN: no seed ${seedbase}.lat -> cold thermalize (NTHERM=$NTHERM)"
        fi
      fi
      # qed3-style dependent chain: pre-submit N_CHAIN links, each -hold_jid on the
      # previous. Same app down the chain (resume is automatic from the .h5 bin count).
      prev=""
      for(( k=0; k<NCHAIN_L; k++ ))
      do
        if [ -z "$prev" ]; then
          jid=$(qsub -terse -N "$name" -v "$vlist" "$REPO/run_chunk5_claude.sh")
        else
          jid=$(qsub -terse -N "$name" -hold_jid "$prev" -v "$vlist" "$REPO/run_chunk5_claude.sh")
        fi
        echo "  $name link $k: jobid=$jid  hold_on=${prev:-none}"
        prev=$jid
      done
    done
  done
done
echo "==================== all submitted $(date) ===================="
