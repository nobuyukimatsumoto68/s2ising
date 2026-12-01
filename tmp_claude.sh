#!/bin/bash -l
set -u
# Low-L intercept extraction + fit, PARALLEL on this 8-thread interactive node.
#
# The extract loops 28 independent (arm x channel) scans serially in one process; the
# real parallelism is ACROSS scans. Here we fan out ONE process per L (7 total, uniform
# = exact+affine x {sigma,eps} inside each), each pinned to a SINGLE BLAS thread
# (OPENBLAS/OMP=1) so 7 procs use ~7 of the 8 cores with no oversubscription. Each proc
# writes its own part file (no write race). Then combine -> intercept fit + l=5 plot.
#
# Memory: streaming loader peaks ~7 GB at L36, smaller below; 7 concurrent ~25 GB total
# (node has ~187 GB) -> safe. Wall time ~10-15 min (dominated by the L36/L32 scans).

REPO=/projectnb/qfe/nmatsum/s2ising
cd "$REPO"
module load python3/3.10.5
export HDF5_USE_FILE_LOCKING=FALSE
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

LOG="$REPO/Lscaling_lowL_claude.log"
PARTS="$REPO/lscaling_lowL_parts_claude"
COMBINED="$REPO/Lscaling_lowL_claude.dat"
mkdir -p "$PARTS"

echo "==== low-L parallel extract  $(date) ====" | tee "$LOG"

# ---- fan out one process per L ----
pids=""
for L in 12 16 20 24 28 32 36
do
  part="$PARTS/part_L${L}_claude.dat"
  echo "  launch L=$L -> $part" | tee -a "$LOG"
  python3 "$REPO/Lscaling_extract_claude.py" "$L" --geom=uniform --out="$part" \
      >>"$LOG" 2>&1 &
  pids="$pids $!"
done

echo "  waiting on:$pids" | tee -a "$LOG"
fail=0
for p in $pids
do
  if ! wait "$p"
  then
    echo "  !! a scan process (pid $p) exited non-zero" | tee -a "$LOG"
    fail=1
  fi
done
if [ "$fail" -ne 0 ]
then
  echo "ABORT: at least one extract failed; see $LOG" | tee -a "$LOG"
  exit 1
fi

# ---- combine parts (sorted so each arm/channel/l series is contiguous vs L) ----
echo "==== combine -> $COMBINED ====" | tee -a "$LOG"
if [ -e "$COMBINED" ]
then
  echo "  NOTE: $COMBINED exists; writing to ${COMBINED}.new instead (merge/rename yourself)" | tee -a "$LOG"
  COMBINED="${COMBINED}.new"
fi
set -o noclobber
{
  echo "# L  invL2  channel  arm  l  tlFrob_full  tlFrob_BC  err"
  cat "$PARTS"/part_L*_claude.dat | grep -v '^#' | sort -k4,4 -k3,3 -k5,5n -k1,1n
} > "$COMBINED"
echo "  wrote $(grep -vc '^#' "$COMBINED") rows; L present: $(grep -v '^#' "$COMBINED" | awk '{print $1}' | sort -un | tr '\n' ' ')" | tee -a "$LOG"

# ---- intercept fit (ss uniform, bias-corrected) + l=5 money plot ----
echo "==== intercept fit: ss uniform, BC, L in [12,36] ====" | tee -a "$LOG"
python3 "$REPO/Lscaling_fit_claude.py" "$COMBINED" \
    --measure=tlFrob --use=BC --channel=sigma --arm=uniform \
    --lmin=12 --lmax=36 --ls=3,4,5,6,10,12 --plot=5 2>&1 | tee -a "$LOG"

echo "==== done  $(date) ====" | tee -a "$LOG"
echo "fit table + figures/Lscaling_intercept_tlFrob_sigma_uniform_l5_claude.png ready"
