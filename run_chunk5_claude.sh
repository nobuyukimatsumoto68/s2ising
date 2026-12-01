#!/bin/bash -l
#
# Chunk 5 measurement batch job (SGE), 12h / 8-core, resumable.
# CHAINING is qed3-style -hold_jid PRE-SUBMISSION (done by the wrapper): N_CHAIN
# links are submitted up front, each held on the previous, all with the SAME app.
# The driver auto-resumes from the .h5 bin count + latest checkpoint; if all bins
# are already done a link is an immediate no-op (over-provisioning is safe). The
# driver also gracefully stops (checkpointed, exit 2) ~30min before h_rt so a link
# is never killed mid-write; the next held link then resumes.
#
# Submitted by run_wrapper_chunk5_claude.sh via:
#   qsub -N <name>            -v app="<binary + args>" run_chunk5_claude.sh   # link 0
#   qsub -N <name> -hold_jid <prev> -v app="<binary + args>" run_chunk5_claude.sh   # links 1..
#
#$ -P qfe
#$ -M nmatsum@bu.edu
#$ -l h_rt=24:00:00
#$ -j y
#$ -pe omp 8

REPO=/projectnb/qfe/nmatsum/s2ising
cd "$REPO" || exit 1
source "$REPO/env.sh"
# runtime libs: gcc13 (libstdc++/libgomp) + GSL (-lgsl) + HDF5 (shared, gzip-capable).
export LD_LIBRARY_PATH=/share/pkg.8/gcc/13.2.0/install/lib64:/share/pkg.7/gsl/2.5/install/lib:/share/pkg.8/hdf5/1.10.10/install/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=${NSLOTS:-8}
# graceful stop ~1h before the 24h h_rt kill (seconds); driver checkpoints then exits 2.
# NOTE: a bin must finish within the wall (graceful-stop only fires at bin boundaries),
# so choose binsize so 1 bin << wall at the largest L (else farm more streams).
export CHUNK5_MAXSEC=${CHUNK5_MAXSEC:-82800}

echo "=========================================================="
echo "start        : $(date)"
echo "host / slots : $HOSTNAME / $NSLOTS"
echo "job          : $JOB_NAME ($JOB_ID)"
echo "maxsec       : $CHUNK5_MAXSEC"
echo "app          : ${app}"
echo "=========================================================="

${app}
echo "app exit code: $?   $(date)"
echo "finished     : $(date)"
