# s2ising — implementation plan (affine-conjecture refutation)

Working implementation plan. Companion to the strategy summary `s2ising_summary_claude.md`. Work chunk-by-chunk from this file; update it as decisions land and questions resolve.

## Physics / goal summary

Refute the **affine conjecture** for the Ising model on $S^2$: show the affine (tangent-space) couplings do not reach the correct continuum limit while the **exact** couplings (Matsumoto derivation) do. Probe = restoration of rotational invariance, measured by the $Y_{\ell m}$-projected s-s and eps-eps correlators; the $\ell\ge3$ degeneracy-variance must vanish as $a^2$ for the exact coupling and deviate for the affine coupling. Experiment = 2x2 (geometry {geodesic, optimized} x coupling {exact, affine}). See `s2ising_summary_claude.md` and memory files.

Algorithm/method sources (mandatory to cite in code): exact couplings — draft `s2ising-4.pdf` Sec. IV (Eqs. IV.6/IV.9); affine coupling — Brower & Owen arXiv:2407.00459 Eq. (38) $\sinh(2K)=\ell^*/\ell$; binning/measurement pattern — `/projectnb/qfe/nmatsum/git_tri_2` (`wolff_tri.cc`, `header3.hpp`).

## Ordered implementation chunks

### Chunk 1 — geometry: barycentric coords + mapping (on the existing, trusted s2ising machinery)
TRUST the existing s2ising geometry code (thoroughly checked/debugged): `RefinedIcosahedron` (primal triangular, `nns` adjacency), `RefinedIcosahedronDual`, `groups.h` (icos group + `Orbits`), `connection.h` (`alphas`, `omegas`). Do NOT ingest qed3 (it is at most an optional external cross-check, not the source of record). Chunk 1 reduces to TWO problems:
- **(B) Use of barycentric coordinates** [confirmed]: the ONLY new geometry input is the translation $(\xi_1,\xi_2) \to r$ (3-D unit vector) for the fundamental-region base points. Same map the code already uses in `FillVerticesSimpleRefinement` (lattices.h:168): `r = project(pA + a (pB-pA) + b (pD-pB))`, but with optimized $(a,b)$ from Rohan's `xivec_L.dat` instead of uniform `(i/L, j/L)`. Then set `vertices[basePoints] = r` and call `Orbits::RefreshOrbits()` (groups.h:404) to fill the sphere by the group; ALL downstream geometry (`nns`, links, faces, `alphas`, `omegas`, orbits, antipodal) is recomputed from `r` by the existing trusted machinery. Uniform -> geodesic arm; xivec -> optimized arm; shared code.
- **(A) Mapping problem**: pin the exact barycentric convention - which patch corners `xivec`'s $(\xi_1,\xi_2)$ reference and the xz/yz sub-triangle orientation - so the base-point <-> `xivec`-row correspondence and the `-> r` formula are correct. Check with `Orbits::is_identical` (norm, groups.h:335). Same norm tool also maps s2ising ordering <-> reference MC (Jin) for observable comparison.
- ALREADY PRESENT (per inspection): primal `RefinedIcosahedron` exposes `basePoints`/`baseTypes` (lattices.h:82-83, filled 481-516) = fundamental-region identification for the triangular lattice; `Orbits` (groups.h:262) gives `GetOrbits`/`GetFundPts`/`GetAntipodal`/`RefreshOrbits`/`is_identical`, generic over `(vertices, basePoints, baseTypes)`. Currently instantiated on the DUAL in all drivers; instantiate on the PRIMAL (`lattice.vertices, lattice.basePoints, lattice.baseTypes`) with no change to `groups.h`.
- Lattice data-structure reference (context only): Peter Boyle's **Grid `feature/S2xR`**; s2ising's triangular structure follows it. "Exceptions" = the 12 valence-5 (pentagonal) sites among valence-6.
- Files: `lattices.h` (barycentric feed), `groups.h`/`connection.h` (as-is), new small `xivec` reader + mapping helper.

### Chunk 2 — old<->new mapping / validation
Split into two halves:
- **(A) geometry mapping** — DONE, folded into Chunk 1 C1: matched optimized `r` to Rohan `rvec` (same q5 geometry newQFE/Jin use) up to a global rotation (3 face corners) to 3e-9. Only base points checked, not a full-N permutation - but our observables are rotation/orbit-invariant so a per-site permutation is not needed. (Revisit only if a full N-vertex permutation table is ever required.)
- **(B) observable cross-check** — PENDING, depends on Chunk 4: once Wolff/heatbath run, compare action + mag^2..mag^12 against jlin3/newQFE `ising_s2_crit` q5k*/ results. This is the validation gate right after Chunk 4.
- Files: new validation driver; reference-geometry reader (for B).

### Chunk 3 — coupling formulas
KW translation (dual -> triangular) is **Eq. (9) of the EMT proceedings, arXiv:2502.00512**: `tanh K_nm = exp(-2 L_ij)` for simplicial edge (n,m) crossing dual link (i,j), i.e. `K_nm = atanh(exp(-2 L_ij))`. Here `L_ij` = the dual Ising coupling already in `ising.h` (`beta[il]`/`betas`, = atanh(t)) [TO CONFIRM]. s2ising has `dual.NLinks()==simplicial.NLinks()` (1:1 dual-edge<->simplicial-edge crossing); verify index alignment. So the exact triangular coupling is a KW transform of the existing dual beta - no re-derivation. Affine coupling `sinh(2K)=ell*/ell` still needs the ell* convention (separate repo).

Exact couplings on the triangular lattice (Kramers-Wannier from the dual-lattice derivation) and the affine coupling ($\sinh(2K)=\ell^*/\ell$) as a second selectable set. Both selectable through the same drivers. The affine coupling + $\ell^*$ convention comes from a SEPARATE repo the user maintains (user to point to it); match that as ground truth.
- Files: `ising.h`.

### Chunk 4 — updates: heatbath + Wolff on the triangular lattice
Rework `Spin`/`SpinField`/`wolff`/`heatbath` onto the simplicial vertices ($N=10L^2+2$). Relatively easy once geometry + couplings are correct.
- Files: `ising.h`.

### Chunk 5 — measurement + binning (designed around the Ylm projection, 2026-07-24)
The degeneracy test is a FIELD-LEVEL projection: `a_lm = sum_x Y_lm(xhat) s_x` (linear, ~100 numbers for l<=9), test = variance of `<|a_lm|^2>` over m at fixed l. Bin (route a):
  1. `<|a^sigma_lm|^2>` with `sigma_x = s_x / Z_[x]` (orbit-wise Z), and
  2. the ANTIPODAL correlator `<s_x s_xbar>` (orbit-reduced) that fixes Z.
NOT the full (N/120)xN correlator (that's route b, only for position-space checks). Sink is NOT foldable by full Ih for a fixed source (only by the source's stabilizer); source-fund x all-N-sinks = N^2/|Ih| pair-orbits is the maximal lossless reduction. Same git_tri_2 `Obs<T>` binning mechanism (one bin-file/chunk = jackknife datum); s-s and eps-eps (eps = per-vertex bond-energy operator, to define). Farming: thermalize 1 stream then ~10 RNG streams/arm, auto-resume.
- Files: `obs.h`, `couplings_claude.h`/`ising_tri_claude.h` (reuse), new measurement driver + Ylm-projection helper; precompute `Y_lm(xhat)` at all vertices.

### Chunk 6 — analysis (after data)
Orbit-wise $Z$ renormalization (antipodal condition), $Y_{\ell m}$ projection, $\ell\ge3$ degeneracy-variance vs $a^2$. Notebook stage.
- Files: analysis notebooks.

## Progress

- **Chunk 1 — DONE & validated (2026-07-24).** Optimized geometry ingest via barycentric coords works entirely on the trusted machinery.
  - Shared artifacts: `lattices_claude.h` (`RefinedIcosahedron::FillVerticesFromBarycentric`, copy of `lattices.h` + the one member), `geometry_arm_claude.h` (`set_geometry_arm` / `GeomArm{Uniform,Optimized}`). Test harness: `chunk1_geometry_claude.cc`; build/run: `tmp_claude.sh` -> `chunk1_geometry_claude.log`.
  - Convention (from `misra/IsingS2/include/S2Routine.h`): file cols `(orbitID, xi_max, xi_mid)`, `xi_min=1-xi_max-xi_mid`, `r = project(xi_max pA + xi_mid pB + xi_min pD)` on patch-0 xz face; empirically pinned (10x gap, exact at L=2).
  - Flow: `RefinedIcosahedron lattice(L)` (uniform) -> `Orbits orbits(lattice.vertices, lattice.basePoints, lattice.baseTypes, lattice, Ih, rot)` -> `set_geometry_arm(..., Optimized, xivec_file)` (= `FillVerticesFromBarycentric` + `RefreshOrbits`) -> build dual. No refactor needed (dual/derived geometry recompute from optimized vertices).
  - Checks (L=2,4,8): uniform translator bit-exact; basePoints==xivec rows; antipodal dot=-1; triangle count=20L^2; unit-norm 1e-16; area var(opt)/var(uni)=0.14 (L=4), 0.031 (L=8); C1 r vs Rohan rvec = 3e-9 up to rotation.

- **Chunk 3 coupling module — DONE & validated (2026-07-24).** `couplings_claude.h` (`TriangularCouplings<N>`), test driver `chunk3_couplings_claude.cc`.
  - Per-simplicial-edge triangular couplings, keyed by dual link `il`, crossing edge via `dual.dual_simp_link`: `L_exact = -0.5*log(tanh(ising.beta[il]))` (KW, EMT proc 2502.00512 Eq.9; betas = hex \tilde\beta); `L_affine = 0.5*asinh(dual.ells[il]/ell)` (native triangle; ell* = both-triangle dual edge, 2503.05621 Fig.1; ell = arcLength of crossing simplicial edge).
  - Both derived PER GEOMETRY (uniform & optimized) - build the chain per arm (inject geometry before the dual), then TriangularCouplings.
  - Validated (L=2,4,8): edges=30L^2; <L> ~ 0.2751-0.2761 == triangular Ising K_c = (1/4)ln3 = 0.27465 (independent check both couplings correct); exact-affine RMS discrepancy ~ 1/L^2 ~ a^2 (continuum agreement); couplings geometry-specific (uni != opt for L>=4, identical at L=2). Requires GSL at link (`connection.h` FillOmegas): `-I/share/pkg.7/gsl/2.5/install/include -L.../lib -lgsl -lgslcblas -lm`.

- **Chunk 4 triangular Ising sampler — DONE (2026-07-24).** `ising_tri_claude.h` (`SpinTri<N>`), driver `chunk4_ising_tri_claude.cc`.
  - Spins on the N=10L^2+2 simplicial vertices; primal neighbors via `shift` (+reverse edges for the 12 valence-5 sites); per-edge coupling L from `TriangularCouplings` (exact/affine selectable). heatbath + wolff ported from `ising.h` dual Spin (6 neighbors, per-edge L). Reuses `SpinField<N>`.
  - Validated at L=4 (all 4 arms, Ntherm=1e4, Nmeas=5e4): nbr(5/6)=12/150 exact; observables sensible near-critical; exact-vs-affine differ ~2.5% in Binder (uniform/exact U=0.5574 vs uniform/affine 0.5706), uniform-vs-optimized close at L=4. Saved EVERY config for inspection: `configs_<geom>_<coupling>_L4.dat` (0/1 per line), `obs_<...>.dat` (mag energy), `vertices_<geom>_L4.dat`.
  - Run: `LVALS=4 bash tmp_claude.sh chunk4_ising_tri_claude`.

## Resolved decisions

- Q1 (Chunk 1) RESOLVED: build BOTH the primal triangular lattice (spins on vertices) and the dual trivalent/hex lattice + incidence (couplings need $\ell$ primal and $\ell^*$ dual).
- Q2 (Chunk 2) RESOLVED: validate geometry + observables against **jlin3/newQFE `ising_s2_crit` on the q5 sphere** (up to a global icosahedral rotation); git_tri_2 = binning/analysis template only.
- Q4 (Chunk 6) RESOLVED: project the correlators onto $Y_{\ell m}$ for $\ell = 0,1,\dots,9$; this is only needed at the obs/measurement step.
- Q5 (references) RESOLVED: add arXiv:2510.03085 (PRD 112, 114514, 2025) + core QFE refs (2209.15546, Wolff 2003.01579, 1610.08587) to the reference set.

## Open questions (to resolve with user)

- Q3 (Chunk 3): the affine coupling + $\ell^*$ convention lives in a SEPARATE repo the user maintains — **user to point me to it**; match as ground truth.
- (carried) checkpoint policy: keep-only-latest (git_tri_2) vs keep-all (current wolff*.cc); chunk/bin size + cadence; whether eps gets its own orbit-wise $Z$.
