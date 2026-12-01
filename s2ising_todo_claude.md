# Chunk 5 TODO (s2ising affine-refutation)

## update_block BUG (2026-07-28): FOUND + FIXED + CLEAN PRODUCTION RELAUNCHED
- SpinTri::update_block adaptive Wolff stopping ("until cumulative flipped >= kflip*N")
  broke detailed balance -> biased ensemble -> ss-correlator off the analytic curve
  (exponent 0.17 vs 0.25). FIXED to a CONSTANT Nwolff per L (rounded up: L4=6,L16=8,L32=9,
  L64=10,L96=11,L128=12). Wired into chunk5_meas_claude.cc (CHUNK5_NWOLFF env; KFLIP
  removed). See [[update-block-bug-fix]].
- [x] Ill data DELETED (user ran rm on prod/ therm/ pilot/ test_l4*/ ~175G).
- [x] CALIBRATION (calib/, `tmp_claude.sh`): all-L timing + thermalization + ss-fix check.
      2Delta_sigma=0.253-0.260 (target 0.25) at L16/L32/L128; <E> flat -> Ntherm=2000 ample.
      Production bin (binsize=1e5): L16 1.8min ... L96 2.33h, L128 3.73h.
- [x] PRODUCTION RELAUNCHED 2026-07-28 ~02:20 via `launch_production_claude.sh` (cold
      thermalize NTHERM=2000, per-L graceful-stop margin, fixed sampler). See section A + [[farming-strategy]].
- [x] CLEAN L16 ANALYSIS done 2026-07-28 (see [[breaking-measures-sn]]): fixed connected_full
      int64->float64 overflow in ylm_jackknife_claude.py; nulls (l=1,2) ~0; 4 breaking measures
      (`breaking_sn_table_claude.py`, defs in `s2ising_breaking_measures_claude.md`) S/N tabulated.
      affine-exact l=3 separation ~0 at single L (old "3-15sig" was a noise-projection artifact).
- [x] L16 FARMING x16 (`launch_farm_L16_claude.sh`): 15 extra streams/ensemble, distinct seed,
      own corr_s{k}.h5, pooled (glob) -> ~4x S/N. Farmed data KEPT (valid production, not throwaway).
- [x] WIGNER-D full-M path BUILT+VALIDATED+INTEGRATED (2026-07-30) -> scales to L64/96/128 (dense
      NxN infeasible there). connected_reduced int64->float64 fixed; `full_M`/`zvec_self` in
      wignerD_claude.py; `--method=auto` (wignerD for N>4000) in breaking_sn_table; validated ==dense
      1e-13 (`validate_wignerD_claude.py`). L16 & L32 farmed x16 + tabled. See [[breaking-measures-sn]].
- [x] EPS CHANNEL (2026-07-30, `eps_breaking_sn_claude.py`): full <ee> decomposed like <ss>, Z_eps
      from simple antipodal <ee>. Resolves optimized-arm breaking at high invariant l (l=10,12) where
      ss was buried; restores with L. The durable observable alongside exFrob.
- [x] l-scan l=3..12 (`breaking_sn_scan_claude.py`): icosahedral-invariant l=6,10,12 enhanced (A-channel).

## CURRENT STATE (2026-08-01) + NEXT
- DATA (prod/): L16/L24/L32 x16 DONE (1600 bins ea; L24 tabled too). L48 & L64: 1e5 s0 done, farming
  x8 (NSTREAM=7) IN PROGRESS. L96 s0 ~60-85%, L128 s0 ~20-32% (4 arms). See [[farming-strategy]] status.
- L-SCALING STARTED (the core refutation analysis). USER DECISIONS: refute via ABSOLUTE scaling (NOT
  the affine-exact difference -- a difference doesn't test restoration); measure = tlFrob (~a^2~1/L^2
  linear); all l=3..12, both ss + full-<ee>. `Lscaling_extract_claude.py` -> `Lscaling_claude.dat`
  (tlFrob_full, tlFrob_BC, err). Plan: `s2ising_Lscaling_impl_plan_claude.md`.
  FIRST RAW RESULT (L16/24/32): ss uniform_exact ~linear ->~0 (restores); eps uniform flattens to a
  big intercept BUT exact==affine => that intercept is the NOISE FLOOR, not a tail (proves the bias
  matters). NEXT: (a) streaming rebin-on-load for L48/64/96 (pooled >100GB OOMs load_bins), (b) turn
  ON bias correction (tlFrob_BC already in .dat), (c) refit intercept vs 1/L^2: does exact->0 while
  affine holds a tail, AFTER bias correction. See [[breaking-measures-sn]] 2026-08-01 block.
- REFUTATION STRATEGY: exFrob + EPS channel are the durable high-S/N observables (pure breaking (1)-(3)
  restores ~4x/L-doubling). Endgame = tlFrob(a^2) restoration curve, exact (->0) vs affine (tail?).
- PARALLEL LOGIC TRACK: refine the b_lambda CG/irrep spherical-symmetry framework in notes/ ([[sph-symm-cg-framework]]);
  3 pressure-test checks to verify to machine precision on small orbits before trusting.
- Open: jackknife-bias-correct the Var measures if the optimized-arm absolute S/N matters (relative
  l-pattern is robust; user said not needed now). Fix correlator_claude.h:25-26 comment (eps1 is orbit-SUMMED not averaged).



Consolidated task list (2026-07-25). Companion to `s2ising_impl_plan_claude.md`,
`s2ising_chunk5_subplan_claude.md`, `s2ising_precision_plan_claude.md`,
`s2ising_h5_format_claude.md`. Memory index: `~/.claude/projects/.../memory/MEMORY.md`.

Status legend: [ ] todo  [~] in progress  [x] done

## A. Before / at production launch
- [x] **CLEAN PRODUCTION RELAUNCHED 2026-07-28 ~02:20** (fixed sampler) via
      `launch_production_claude.sh` -> run_wrapper (ENSROOT=prod BINSIZE=100000 NBIN=100
      NTHERM=2000 SEEDROOT="" COLD thermalize, GEOMS=u/o/j). 28 ensembles, ~290 -hold_jid
      jobs. Verified on a running job: "thermalized 2000 blocks" (cold, not seeded),
      "Nwolff=8 fixed", per-L maxsec correct, bin 1 matches calibration. Per-L CHUNK5_MAXSEC
      (maxsec_for_L: 82800/82800/81000/73800/66000) + N_CHAIN (nchain_for_L: 2/2/5/13/22) so
      no bin is killed mid-write. ANALYZE-WHILE-GENERATING (ylm_jackknife --method=wignerD for
      L>=64); qdel remaining chain once significance reached. See [[farming-strategy]], [[precision-assessment]].
      -- SUPERSEDED (INVALID, buggy sampler): production launched 2026-07-27 seeded from therm
      b10, 266 jobs -- deleted with the rest of the adaptive-era data.
- [x] **Thermalization pilot #2** DONE 2026-07-25 (ENSROOT=therm, jobids 6887729-6887759):
      all 28 ensembles exit 0, full 10/Inf bins written, dims correct at every L. NO
      8pi-assert crashes - previously core-dumped Rohan-opt L64/96 and Jin (all L incl
      L128) all clean. Timing: L128 1e4 configs in ~40min -> ~6.7h per 1e5-bin (fits 22h
      wall single-stream; binsize=1e5 OK for L128 after all, better than the ~5e4 guess).
- [x] **L=128 binsize vs 24h wall calibration** RESOLVED 2026-07-25 from pilot #2 timing:
      L128 1e4 configs in ~40min -> ~6.7h per 1e5-config bin, ~3.6 bins/24h. binsize=1e5
      FITS the 24h wall single-stream at ALL L incl L128 (margin ~15h). No farming needed
      for the 1-2wk budget (30-bin L128 single-stream ~8-9 days); farming optional to
      parallelize. Correlator meas O(nb*N) dominates -> time ~ nb*N*binsize.
- [x] SUPERSEDED by the clean relaunch above (2026-07-28); the seed-from-checkpoint plan
      below is VOID (therm seeds deleted -> cold thermalize). Kept for the wrapper-mechanics
      reference (chaining, per-L N_CHAIN, CHUNK5_SEED_CKPT plumbing) only.
  **Launch production** (NBIN=100, user 2026-07-25): `BINSIZE=100000 NBIN=100
      NTHERM=2000 N_CHAIN=... bash run_wrapper_chunk5_claude.sh` (3 arms u/o/j, Rohan-L128
      auto-skipped, 24h wall, int32+gzip). NBIN=100 (1e7 cfg = 1000x pilot, err/31.6) lifts
      ALL arms to >=~4.5 sigma at l=3 (weakest optimized-L96 2.5->4.6, uniform-L128 3.1->5.7).
      STRATEGY: ANALYZE WHILE GENERATING, stop an arm early once significance is reached (so
      NBIN=100 is a ceiling, not a fixed cost). DISK ~300-400GB at NBIN=100 (3:1 gz, <1TB).
      TIME: L<=64 single-stream days; L96 ~9d single; L128 NBIN=100 single = ~28d -> FARM
      ~4 streams x25 bins (~7d) OR rely on early-stop. N_CHAIN sized so links cover the bins
      (L128 ~3.5 bins/23h-link). See [[farming-strategy]], [[precision-assessment]].
      SEED (user 2026-07-25): start from the 1e4 pilot's LAST checkpoint, NOT a cold
      re-thermalize. WRAPPER CHANGE DONE 2026-07-25: `run_wrapper_chunk5_claude.sh` now sets
      per-arm CHUNK5_SEED_CKPT=$SEEDROOT/ens_<arm>/ckpoint_s0_$SEEDLABEL (SEEDROOT default
      "therm", SEEDLABEL "b10"; empty SEEDROOT disables). Driver reads it into a FRESH .h5 and
      skips NTHERM (chunk5_meas_claude.cc:172); only the first chain link uses it. Dry-run:
      all 28 arms SEED-OK. TURNKEY LAUNCH: `ENSROOT=prod SEEDROOT=therm BINSIZE=100000
      NBIN=100 NTHERM=0 N_CHAIN=<>=~30 for L128> bash run_wrapper_chunk5_claude.sh`.
      STILL TODO for L128 farming: current wrapper is SINGLE-stream (stream=0); farmed streams
      must seed the CONFIG but RE-SEED RNG per stream (vary seed/stream arg) - separate change.
      N_CHAIN now PER-L auto (2026-07-25 `nchain_for_L`): 16/32=2, 64=5, 96=14, 128=32 (sized
      so ~NBIN=100 bins finish within 23h-links; over-provision safe). Explicit N_CHAIN env
      overrides all L. Dry-run: 266 total queued jobs, all 28 arms SEED-OK. Pre-flight L16
      build OK. LAUNCH (awaiting user go): `ENSROOT=prod SEEDROOT=therm BINSIZE=100000 NBIN=100
      NTHERM=0 bash run_wrapper_chunk5_claude.sh` (L128 full-100 = ~28d single-stream ->
      early-stop or farm).

## B. Validation / analysis (mostly needs user's numpy+h5py conda env)
- [x] **Wolff L-scaling test** DONE 2026-07-25 (`run_wolffscale_claude.sh` ->
      `wolffscale_claude.log`, KFLIP=2 Nheat=2 Ntherm=300 Nmeas=1000, L=16,32,64,96,128).
      Global log-log fits: <cluster> ~ L^{+1.776} (exp 7/4), <cluster>/N ~ L^{-0.223}
      (exp -1/4), <nwolff> ~ L^{+0.212} (exp 1/4) - all confirm 2D-Ising criticality.
      KFLIP=2.0 VALIDATED: <nwolff> ~ 7->11 across L=16->128 (bounded, ~L^{1/4} growth).
- [x] **Run `ylm_jackknife_claude.py`** on the 1e4 pilot DONE 2026-07-25 (module
      python3/3.10.5, h5py 3.7.0). l=1,2 ~ 0 (no splitting) at all L; l=3 signal present.
      Feeds [[precision-assessment]]. Re-run on PRODUCTION data (with a^2 scaling fit) once
      bins accumulate - that fit IS the refutation shape (pilot too noisy to trace it).
- [x] **Large-L analysis path** DONE 2026-07-25: Wigner-D reduced projection implemented
      (`wignerD_claude.py`: `build_wignerD` extracts D^l from our own real-Ylm by an exact
      grid-free solve, orient="R"; `connected_reduced` nb x N; `wignerD_degeneracy_variance`).
      Wired into `ylm_jackknife_claude.py` via `--method=auto|dense|wignerD` (auto->wignerD
      when N>20000). VALIDATED == dense to machine precision at L16/L32 (max|P diff| 1e-13..
      4e-11, `wignerD_check_claude.py`); L32 dense==wignerD end-to-end; L64 runs 25s/4.9GB
      (dense needs 13GB). NOW UNBLOCKS L64/96/128 precision assessment.
- [x] **Run L96/L128 precision** DONE 2026-07-25 (`run_precision_L96_L128_claude.sh`).
      Production S/N on the l=3 affine-exact separation: uniform 6.8/6.2/15/3.1, optimized
      4.5/6.0/2.5/5.5 (L16/32/96/128) -> ~3-15 sigma at every L; NBIN=100 makes all >=~4.5.
      Exact V_l does NOT collapse below the ~1e-6 floor at L128. l=1,2 ~ 1e-11 (Wigner-D
      self-consistent on large-L data). Full record: [[precision-assessment]]. L128 analysis
      = 6:14/73GB (fits 187GB node); connected_reduced RAM chunking still a nice-to-have.
- [ ] **eps-eps Z-normalization**: the antipodal-Z=1 condition takes sqrt(C_conn at antipode),
      which is <=0 for the connected ENERGY-energy correlator -> NaN (ss channel is fine). Pick
      a different Z for eps (e.g. normalize by the l=0 mode or by <eps^2>-<eps>^2), then the
      eps-eps V_l becomes usable. Blocks the eps-eps precision + the eeT three-point later.
      Lives in `ylm_jackknife_claude.py` degeneracy_variance / `wignerD_claude.py` _P_diagonal.
- [x] **gzip decision** RESOLVED 2026-07-25 (user): gzip is NOT part of cfg generation
      (Wolff sampling + .lat/.rng checkpoints are raw binary). For the correlator .h5 KEEP it:
      ~4:1 (pilot-measured) -> NBIN=100 ~350GB vs ~1.1TB raw; write-CPU ~30-60s/L128-bin is
      negligible vs ~6.7h to generate the bin; already wired+tested (HDF5 1.10.10 in
      run_chunk5_claude.sh). Default Deflate(6) is fine - no benchmark/level-tuning needed.
- [ ] **Chunk 2B**: cross-check magnetization/action vs Jin's q5k*/ reference MC results
      (`/projectnb/qfe/jlin3/IsingS2/Area/Icosahedron/q5k*/`), matching his convention.
- [ ] (optional) cross-check our UNIFORM vertices vs qed3 `pts_n<L>.dat` (user-generated).

## C. Future observables (design later; PING USER before starting)
- [~] **Face EMT + eps + sigma-sigma-eps** (Chunk C, STARTED 2026-07-25): DERIVATION DONE
      `s2ising_emt_operators_derivation_claude.md` (KW Jacobian d beta_hex/dL=-sinh(2beta);
      face E_k/eps/T_munu via geodesic-vector projection; exact-only for face eps+T, both for
      sigmasigma-eps). AWAITING user answers to Q1-Q4 (md Sec 8) -> finalize -> user implements.
      Sources [D] s2ising-4.pdf Sec V, [P] arXiv:2502.00512 Sec 5 (fetched via WebFetch).
      See [[chunk-c-emt-operators]]. (eeT / eps-eps also blocked on the eps-Z fix in B.)
- [ ] **TT two-point** `<T_ab T_cd>`: new observable alongside ss / eps-eps in the same
      int-sum+gzip .h5 (reduced source=basePoints x sink=all). T_munu per site in
      `ising_tri_claude.h`; sum_TT accumulators/datasets in `correlator_claude.h`. Draw the
      operator from the repo's `T11_jk.cc`/`T12_jk.cc`/`T22_jk.cc`/`trT_jk.cc`.
- [ ] **Three-point** `<sigma sigma T>` (ssT) and `<eps eps T>` (eeT): carry OPE/conformal
      data. 3 legs -> naive object O(nb x N^2) (huge); design a careful symmetry reduction
      (fix the T leg in the fundamental domain, or a fixed pair-separation class) + its own
      storage layout. int-sum exactness still applies.

## Done this session (2026-07-25) - reference
- [x] Primal GetBasePoints fundamental-domain bug FIXED (a>=b>=c wedge). [[primal-basepoints-fix]]
- [x] Optimized-geometry ingestion FIXED (orbit sorted-triple lookup); 3 arms
      uniform/optimized(Rohan)/optimized_jin. Rohan xivec_128 DEFECTIVE (480 non-Delaunay
      triangles) -> use Jin for L=128. [[optimized-geometry-8pi-bug]]
- [x] Exact int32-SUM + shuffle/gzip .h5 schema; exact connected correlator; adaptive
      Wolff + cluster observable; orbit-table cache; seed-from-ckpt. [[intsum-schema-precision]]
- [x] Code cleaned (all debug instrumentation reverted); production driver + tools build clean.
- [x] 3-arm run wrapper (Rohan-L128 skipped), 24h chained batch. Thermalization pilot #2 submitted.
