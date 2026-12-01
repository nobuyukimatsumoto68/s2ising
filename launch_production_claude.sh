#!/bin/bash -l
#
# Chunk 5 PRODUCTION launch (fixed constant-Nwolff sampler; see update-block-bug-fix).
# Thin wrapper over run_wrapper_chunk5_claude.sh with the calibrated production knobs.
#
# 28 ensembles = 3 geoms {uniform, optimized(Rohan), optimized_jin(Jin)}
#              x 2 couplings {exact, affine} x 5 L {16,32,64,96,128}
#              (Rohan-L128 auto-skipped: defective xivec_128).
# Each ensemble: binsize=1e5, NBIN=100 (-> 1e7 configs; ~4 sigma for the refutation),
#   cold-thermalized (NTHERM=2000; the 1e4 seed pilot was deleted with the buggy data).
# Per-L CHUNK5_MAXSEC + N_CHAIN are set in run_wrapper_chunk5_claude.sh from the
# 2026-07-28 calibration (calib/): a bin never gets killed mid-write.
#
# Timing (per-bin at binsize=1e5): L16 1.8min, L32 7.4min, L64 47min, L96 2.33h, L128 3.73h.
# Disk: ~gzipped int-sums; NBIN=100 ~ a few hundred GB total (scales with NBIN).
#
#   bash launch_production_claude.sh
# Watch: qstat -u $USER   |   tail -f prod/ens_uniform_exact_L128/... (SGE .o files in repo)

REPO=/projectnb/qfe/nmatsum/s2ising

LVALS="16 32 64 96 128" \
GEOMS="uniform optimized optimized_jin" \
BINSIZE=100000 \
NBIN=100 \
NTHERM=2000 \
SEEDROOT="" \
ENSROOT=prod \
SEED=1 \
bash "$REPO/run_wrapper_chunk5_claude.sh"
