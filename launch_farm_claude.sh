#!/bin/bash -l
#
# Farming (fan-out) launcher, generalized over L. Spawns NSTREAM extra INDEPENDENT
# streams (farmer index k=1..NSTREAM) per ensemble -> x(NSTREAM+1) total stats with
# the existing production stream s0 -> ~sqrt(NSTREAM+1) x S/N on the breaking measures.
# The farmed streams are VALID production data: KEEP and POOL them (analysis globs
# corr_s*.h5). See farming mechanics in launch_farm_L16_claude.sh / farming-strategy.
#
# Each farmer: distinct seed=1000+k (independent RNG via the driver's one-hop mt19937
# reseed; the `stream` arg only names its own corr_s{k}.h5 + ckpoint_s{k}.*), COLD
# thermalize (Ntherm=2000), NBIN=100. Per-L graceful-stop deadline + chain length
# (mirrors run_wrapper_chunk5_claude.sh) so a bin is never killed mid-write.
#
#   bash launch_farm_claude.sh 32                    # all 6 arms, 15 farmers, L=32
#   GEOMS="optimized" NSTREAM=15 bash launch_farm_claude.sh 32
#
# No destructive commands. Stops on build failure.

REPO=/projectnb/qfe/nmatsum/s2ising
cd "$REPO" || exit 1
source "$REPO/env.sh"
set -u

L="${1:-16}"
GEOMS="${GEOMS:-uniform optimized optimized_jin}"
COUPS="${COUPS:-exact affine}"
NSTREAM="${NSTREAM:-15}"
KSTART="${KSTART:-1}"    # first farmer index; set >1 to ADD streams to an existing ensemble
BINSIZE=100000
NBIN=100
NTHERM=2000
BIN=chunk5_meas_L${L}.o

# per-L graceful-stop deadline + chain length (from run_wrapper_chunk5_claude.sh calibration)
maxsec_for_L() {
  case $1 in
    16|24|32|48) echo 82800 ;;
    12|20|28|36|40) echo 82800 ;;
    64)    echo 81000 ;;
    96)    echo 73800 ;;
    128)   echo 66000 ;;
    *)     echo 72000 ;;
  esac
}
nchain_for_L() {
  case $1 in
    16|24|32) echo 2 ;;
    12|20|28|36|40) echo 2 ;;
    48)    echo 3 ;;
    64)    echo 5 ;;
    96)    echo 13 ;;
    128)   echo 22 ;;
    *)     echo 4 ;;
  esac
}
MAXSEC=$(maxsec_for_L "$L")
NCHAIN=$(nchain_for_L "$L")

# build the L binary if the production build is not present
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

echo "L=$L farming: GEOMS='$GEOMS' COUPS='$COUPS' streams s${KSTART}..s$NSTREAM  MAXSEC=$MAXSEC N_CHAIN=$NCHAIN  ($(date))"
for geom in $GEOMS
do
  # Rohan optimized xivec_128 is defective -> skip optimized L=128 (Jin covers it)
  if [ "$geom" = "optimized" ] && [ "$L" -eq 128 ]; then
    echo "  SKIP optimized L=128 (Rohan xivec_128 defective; use optimized_jin)"
    continue
  fi
  for coup in $COUPS
  do
    gtag=$( [ "$geom" = "optimized_jin" ] && echo j || echo "${geom:0:1}" )
    for (( k=KSTART; k<=NSTREAM; k++ ))
    do
      seed=$(( 1000 + k ))
      app="$REPO/${BIN} ${seed} ${k} ${geom} ${coup} ${BINSIZE} ${NBIN} ${NTHERM}"
      vlist="app=$app,CHUNK5_ENSROOT=prod,CHUNK5_MAXSEC=$MAXSEC"
      name="c5${gtag}${coup:0:1}L${L}s${k}"
      prev=""
      for(( j=0; j<NCHAIN; j++ ))
      do
        if [ -z "$prev" ]; then
          jid=$(qsub -terse -N "$name" -v "$vlist" "$REPO/run_chunk5_claude.sh")
        else
          jid=$(qsub -terse -N "$name" -hold_jid "$prev" -v "$vlist" "$REPO/run_chunk5_claude.sh")
        fi
        prev=$jid
      done
      echo "  farmer $k: $name seed=$seed ${NCHAIN} links -> prod/ens_${geom}_${coup}_L${L}/corr_s${k}.h5"
    done
  done
done
echo "== submitted $(date).  watch: qstat -u $USER =="
