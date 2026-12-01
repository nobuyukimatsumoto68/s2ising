#!/bin/bash -l
#
# L=16 farming: 15 extra independent streams (s1..s15) per ensemble, to reach x16
# total statistics (with the existing production stream s0) -> ~4x S/N on the breaking
# measures, targeting the optimized-geometry (1)-(3). This is a one-off statistics
# boost for L16 (we are not committing to permanent per-L farming) -- but the OUTPUT
# is valid production data: KEEP every corr_s{k}.h5 and pool them; do NOT delete.
# Each new stream COLD-thermalizes (Ntherm=2000) with a DISTINCT seed (independent RNG;
# the driver's one-hop mt19937 reseed decorrelates them). stream index only names the
# files, so corr_s1.h5 .. corr_s15.h5 coexist with s0 in the same prod/ ensemble dir;
# the analysis pools all corr_s*.h5. L16 = ~1.8 min/bin -> 100 bins ~3h, single 24h link.
#
#   bash launch_farm_L16_claude.sh
# Override: GEOMS="optimized optimized_jin"  NSTREAM=15  bash launch_farm_L16_claude.sh
# Pool after: python3 breaking_sn_table_claude.py 16   (point it at all corr_s*.h5 -- see note)

REPO=/projectnb/qfe/nmatsum/s2ising
cd "$REPO" || exit 1
source "$REPO/env.sh"
set -u

GEOMS="${GEOMS:-uniform optimized optimized_jin}"
COUPS="${COUPS:-exact affine}"
NSTREAM="${NSTREAM:-15}"      # s1..s${NSTREAM}
BINSIZE=100000
NBIN=100
NTHERM=2000
L=16
BIN=chunk5_meas_L${L}.o

# build the L16 binary if the production build is not present
if [ ! -x "$REPO/$BIN" ]; then
  echo "== building $BIN =="
  CXX=g++
  g++ --version 2>/dev/null | grep -qE ' 1[3-9]\.' || CXX=/share/pkg.8/gcc/13.2.0/install/bin/g++
  EIGEN=/projectnb/qfe/nmatsum/opt/eigen
  GSL_DIR=/share/pkg.7/gsl/2.5/install
  HDF5ROOT=/share/pkg.8/hdf5/1.10.10/install
  $CXX -std=c++23 -O3 -w -fopenmp -Dnparallel=8 -DLL=$L \
       -I"$EIGEN" -I${GSL_DIR}/include -I/projectnb/qfe/nmatsum/opt/highfive/include -I${HDF5ROOT}/include \
       chunk5_meas_claude.cc -o "$BIN" \
       -L${GSL_DIR}/lib -lgsl -lgslcblas -lm -L${HDF5ROOT}/lib -lhdf5 -ldl -lz -lm \
    || { echo "BUILD FAILED"; exit 1; }
fi

echo "L=$L farming: GEOMS='$GEOMS' COUPS='$COUPS' streams s1..s$NSTREAM  ($(date))"
for geom in $GEOMS
do
  for coup in $COUPS
  do
    gtag=$( [ "$geom" = "optimized_jin" ] && echo j || echo "${geom:0:1}" )
    for (( k=1; k<=NSTREAM; k++ ))
    do
      # farmer index k -> stream arg k -> its OWN corr_s${k}.h5 (+ ckpoint_s${k}.*),
      # distinct seed (independent RNG). Files coexist with the s0 production stream.
      seed=$(( 1000 + k ))     # distinct from s0 (seed=1); one-hop reseed decorrelates
      app="$REPO/${BIN} ${seed} ${k} ${geom} ${coup} ${BINSIZE} ${NBIN} ${NTHERM}"
      vlist="app=$app,CHUNK5_ENSROOT=prod,CHUNK5_MAXSEC=82800"
      name="c5${gtag}${coup:0:1}L${L}s${k}"
      jid=$(qsub -terse -N "$name" -v "$vlist" "$REPO/run_chunk5_claude.sh")
      echo "  farmer $k: $name  seed=$seed  -> prod/ens_${geom}_${coup}_L${L}/corr_s${k}.h5  jobid=$jid"
    done
  done
done
echo "== submitted $(date).  watch: qstat -u $USER =="
