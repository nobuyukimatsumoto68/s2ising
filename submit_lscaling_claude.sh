#!/bin/bash -l
set -u

# Submit the L-scaling tlFrob extraction as SGE batch jobs: ONE job per arm
# (geometry x coupling), both channels (sigma, eps) done inside each job. Each job
# writes its own partial .dat in lscaling_parts_claude/ (no write races). After all
# land, run combine_lscaling_claude.sh to append them to Lscaling_claude.dat.
#
# Usage:  bash submit_lscaling_claude.sh            # L=48 64 (default)
#         LS="48 64" bash submit_lscaling_claude.sh
#         LS="48"    bash submit_lscaling_claude.sh

REPO=/projectnb/qfe/nmatsum/s2ising
cd "$REPO"

LS="${LS:-48 64}"
GEOMS="uniform optimized optimized_jin"
COUPS="exact affine"
PARTS="$REPO/lscaling_parts_claude"
mkdir -p "$PARTS"

echo "submitting L-scaling jobs for L: $LS"
for L in $LS
do
  for g in $GEOMS
  do
    for c in $COUPS
    do
      d="$REPO/prod/ens_${g}_${c}_L${L}"
      if [ ! -e "$d"/corr_s0.h5 ]
      then
        echo "  SKIP $g $c L$L (no corr data)"
        continue
      fi
      part="$PARTS/part_L${L}_${g}_${c}_claude.dat"
      gtag=$( [ "$g" = "optimized_jin" ] && echo j || echo "${g:0:1}" )
      name="ls${gtag}${c:0:1}L${L}"
      app="python3 $REPO/Lscaling_extract_claude.py ${L} --geom=${g} --coup=${c} --out=${part}"
      qsub -N "$name" \
           -o "$PARTS/${name}.log" \
           -v app="$app" \
           "$REPO/run_lscaling_claude.sh"
    done
  done
done
echo "done submitting. watch: qstat | grep ls...L"
echo "when all finish: bash combine_lscaling_claude.sh"
