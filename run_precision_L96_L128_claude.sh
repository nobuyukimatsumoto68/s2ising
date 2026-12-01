#!/bin/bash
# Run the Wigner-D Ylm precision analysis at L96 and L128 (all 4 arms each:
# uniform/optimized_jin x exact/affine). SEQUENTIAL to cap peak RAM (connected_reduced
# builds a few ~1.9GB nb x N arrays at L128). Per-run stdout -> scratch_ana/, ss V_l
# appended to the summary log. Uses the h5py-clean module python3/3.10.5.
# NOTE: no `set -u` - module/profile scripts reference unbound vars and would abort.
source /etc/profile 2>/dev/null
module purge 2>/dev/null
module load python3/3.10.5 2>/dev/null
cd /projectnb/qfe/nmatsum/s2ising
export OMP_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=4

mkdir -p scratch_ana 2>/dev/null
SUM=scratch_ana/precision_L96_L128_claude.log
: > "$SUM"

for L in 96 128
do
  for geom in uniform optimized_jin
  do
    for coup in exact affine
    do
      d=therm/ens_${geom}_${coup}_L${L}
      tag=${geom}_${coup}_L${L}
      out=scratch_ana/ana_${tag}.txt
      echo "==================== $tag $(date) ====================" | tee -a "$SUM"
      /usr/bin/time -v python3 ylm_jackknife_claude.py "$d/geom.h5" "$d/corr_s0.h5" \
          --lmax=6 --method=wignerD > "$out" 2>&1
      # ss-channel V_l block + peak RAM + wall
      awk '/sigma-sigma degeneracy/{s=1} /eps-eps/{s=0} s&&/^  +[1-6] /{print}' "$out" | tee -a "$SUM"
      grep -E "Maximum resident|Elapsed .wall" "$out" | tee -a "$SUM"
      echo "DONE $tag"
    done
  done
done
echo "ALL_PRECISION_DONE"
