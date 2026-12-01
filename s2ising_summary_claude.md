# s2ising project — conversation summary

This is a **summary of basic information and strategy** for the affine-conjecture refutation project. It is not the detailed working plan (that will be written separately); it records the goal, the experimental design, the data/code landscape, decisions made, and open questions, so a fresh session can pick up with full context.

## 1. Physics goal

Refute the **affine conjecture** for the Ising model on $S^2$: show that the affine (tangent-space) couplings do **not** approach the correct continuum limit, while the **exact** couplings (Matsumoto's derivation) do.

- The Ising CFT on $S^2$ is realized via the QFE program on a refined-icosahedral discretization: free Majorana fermion $\leftrightarrow$ Ising, matched by an exact loop expansion.
- Central charge $c=1/2$; trace anomaly $\Theta = -(c/12)\mathcal{R} + C_\Theta$, with $\mathcal{R}=2/R^2$.
- Lattice sizes: dual trivalent lattice has $N_V=10L^2+2$ sites, $N_F=20L^2$ faces, $N_E=30L^2$ links, at refinement level $L$.

## 2. Key documents

- **Main draft** (in repo, `s2ising-4.pdf`): "Exact loop expansion on $S^2$ and the trace anomaly on the lattice" — Boyle, Brower, Fleming, Katz, Matsumoto, Misra. Exact couplings in Sec. IV (Eqs. IV.6/IV.9); trace anomaly / continuum limit in Sec. V (Fig. 4 = `trT.pdf`); orbit-wise renormalization flagged in Sec. VI.
- **Affine conjecture**: R. C. Brower & E. K. Owen ("Rich and Evan"), "The Ising Model on $\mathbb{S}^2$", arXiv:2407.00459 (inspire 2803769).
- R. C. Brower, G. T. Fleming, N. Matsumoto, R. Misra, "Energy-momentum tensor in the 2D Ising CFT in full modular space", arXiv:2502.00512, PoS LATTICE2024 374 (inspire 2874713).
- R. C. Brower, G. T. Fleming, J.-Y. Lin, N. Matsumoto, R. Misra, "Ising on $S^2$ — The Affine Conjecture", arXiv:2503.05621, PoS LATTICE2024 385 (inspire 2897819).

## 3. Experimental design — 2x2 (geometry x coupling)

Two independent physical axes, four runs:

| | Geodesic geometry | Optimized geometry |
|---|---|---|
| **Exact couplings** (Matsumoto) | run | run |
| **Affine couplings** (Brower-Owen) | run | run |

- **Axis 1 — geometry**: geodesic (equal-arclength) refinement = current `s2ising` `RefinedIcosahedron`; vs. optimized (q5 barycentric) refinement = external data (Sec. 5).
- **Axis 2 — coupling**: exact couplings (in `ising.h`, Sec. 6); vs. affine conjecture (Brower-Owen, arXiv:2407.00459 **Eq. (38)**): $\sinh(2K) = \ell^*/\ell$ (dual length / primal length). **Caveat**: the $\ell^*$ convention (normal length for a single triangle vs. the full dual edge across both triangles touching the link) may differ between paper and code — verify at implementation.
- **Expectation**: exact couplings restore rotational invariance on **any** geometry; the affine conjecture only looks good on the **optimized** geometry, and fails generically to reach the correct continuum limit.

## 4. Measurement and analysis

- Measure the **s-s** and **eps-eps** ($\varepsilon$ = energy density) correlators.
- **Orbit-wise $Z$ renormalization**: the lattice spin $s$ and the CFT primary $\sigma$ relate multiplicatively, $s_x \sim Z_{[x]}\,\sigma$, with a **separate $Z$ per icosahedral orbit** (inequivalent orbits have different local lattice environments). **Renormalization condition**: fix $Z$ from the correlator at the **antipodal point** (maximal geodesic separation). Apply before the $Y_{\ell m}$ projection — the degeneracy test needs properly $Z$-renormalized correlators. Ties into `orbit_size.dat` / `Orbits` and draft Sec. VI.
- **Project onto spherical harmonics $Y_{\ell m}$**. Check the degeneracy of $\ell \ge 3$ modes: the $2\ell+1$ harmonics first split under the icosahedral group at $\ell=3$ ($7 \to 3+4$); $\ell=1,2$ stay irreducible (no splitting) — consistent with "distinct $m$ cannot mix, at least for $\ell=3$".
- **Estimator**: variance across the would-be-degenerate $m$ at fixed $\ell$; check it $\to 0$ as $L \to \infty$.
- **Scaling (the sharp prediction)**: for the **exact** coupling the variance must vanish as $a^2$ (leading $\sim 1/L^2$, since $a^2 = (R^2/L^2)(1 - c_\text{lat}/L^2)$). The refutation is that the **affine** coupling does **not** follow this $a^2$ law (finite intercept / wrong power) as $L \to \infty$.
- **Statistics reach**: refined/geodesic lattices likely need $L \sim 100$ to expose a finite $L\to\infty$ intercept.

## 5. External data (optimized-geometry side)

**Rohan Misra — optimized geometry** `/projectnb/qfe/misra/IsingS2/data/q5/` (q=5 icosahedral), per refinement $L$:
- `xivec_L.dat`: orbit-representative **barycentric** coords for ONE fundamental triangle — `idx xi1 xi2` (third $= 1 - \xi_1 - \xi_2$). Map to full sphere via icosahedral group.
- `rvec_L.dat`: full per-face Cartesian `idx x y z`, $(L+1)(L+2)/2$ rows.
- `geom_L.dat`: `rvec` + 2 per-site geometric weights (col4 ~ dual area $A$, col5 ~ length/$\mu$-like).
- `Triangle_L.dat`: triangulation connectivity, $L^2$ triangles/face. Plus `q5_summary.txt`, `testarea_*`, `testrvec_*`.

**Jin-Yun Lin — reference Ising MC on that geometry** `/projectnb/qfe/jlin3/IsingS2/Area/Icosahedron/`:
- `q5k{k}/q5k{k}_bulk_{SEED}.dat` for $k \in \{4,8,16,24,32,36,48,52,64,72,84,96,128\}$; many seed streams (230 small $k$ -> 2082 at $k=128$); each: `action, mag, mag^2..mag^12` as `(mean, err, N=1.5e6)`.
- `orbit/xivec_*.dat` (input), `q5_summary.txt`, `SCC_S2_Ising.sh` (SGE array job -> `/projectnb/qfe/jlin3/newQFE/bin/ising_s2_crit -q 5 -N k -o orbit/xivec_k.dat`, NTRAJ=2e6, critical), `Plotres.ipynb`.

Note: `s2ising` refines by geodesics; the q5 data is a different area/spectrally-optimized placement. **Decision**: try BOTH Rohan's and Jin's `xivec` as the optimized geometry.

## 6. Code migration plan (work inside `s2ising`)

The work is done inside the `s2ising` repo (cleaner base), not newQFE. Porting tasks:

1. **Geometry ingest**: read `xivec_L.dat` barycentric reps and generate the full-sphere vertex set via icosahedral transformations. Reuse `groups.h` (`FullIcosahedralGroup`, `Orbits`) + `lattices.h` fundamental-domain machinery; swap the vertex **source** from geodesic subdivision to barycentric-from-file, keeping the geodesic path for the geodesic arm.
2. **Triangular (simplicial) lattice** [CONFIRMED]: do everything **entirely** on the **triangular/simplicial** lattice (spins on the $N=10L^2+2$ vertices), not the dual trivalent lattice `s2ising` currently uses ($N_F=20L^2$ faces). Requires reworking `Spin`/`SpinField`/`wolff`/`heatbath` in `ising.h` onto the simplicial vertices.
3. **Coupling translation (Kramers-Wannier)**: exact couplings are derived on the DUAL lattice; translate to the simplicial lattice via Kramers-Wannier duality. Deferred.
4. **Affine coupling**: add the affine coupling as a second selectable coupling set through the same drivers.

Where the exact couplings already live: `ising.h::FillAugmentedTs()` builds `ts_aug` from fermion corner values $u$ as `sqrt(uC0A*uA0B/uB0C)` (Eq. IV.6/IV.9); `FillBetas()` -> per-link $\bar\beta$; `FillDerivs()` -> $\mu$/$\kappa$ derivatives. Construction chain: `Fermion D` -> `DualLoop loop(D)` -> `Ising ising(loop)` -> `Spin s(ising, seed)`. Observable drivers: `trT_jk.cc` ($\Theta \leftrightarrow 2\pi/A_y$), `T11/T12/T22_jk.cc`, `ss_jk.cc`, `sseps_jk.cc`, `corr_jk_fin.cc`.

## 7. Farming / production strategy

1. **Thermalize**: one single stream per ensemble, run Wolff + heatbath to equilibrium, checkpoint.
2. **Fan out**: branch ~10 streams per ensemble, each with a distinct RNG, continuing from the thermalized state; grow statistics over time by re-submitting (maps to the per-stream `id` in `data_L<L>_<id>/` and `wolff*.cc` auto-resume).
3. **Measure + pre-bin**: within each stream, compute the **all-to-all** correlators (s-s and eps-eps), average over a **chunk** of configs, and save the chunk-average. Each saved chunk-average is one **binned datum** (binning done online, not from a stored time series).
4. **Analysis**: feed chunk-averages into `obs.h` `Jackknife` as bins -> mean + error; then orbit-wise $Z$ renormalization, then $Y_{\ell m}$ projection and the $\ell\ge3$ degeneracy-variance test.

**Binning reference to mimic**: `/projectnb/qfe/nmatsum/git_tri_2` (`wolff_tri.cc` + `header3.hpp`). Pattern: an `Obs<T>` object per observable (name, bin size, functor `f:Spin->T` with `T` = `Scalar`/`Corr`, pair-filter `is_measure`) accumulates `sum += f(s)` each config and every `binsize` configs writes the bin-average to `{name}_{label}.dat` and checkpoints. One bin = one chunk = one jackknife datum. The symmetry reduction lives in `Corr` + `is_measure` (torus: correlator indexed by separation via translation invariance; s2ising analog: folded by icosahedral symmetry). Jackknife over the numbered bin files. **Checkpoint policy open**: git_tri_2 keeps only the latest checkpoint (deletes previous); current `wolff*.cc` keeps all — user to decide.

**Stored correlator object** [DECIDED]: reduce the all-to-all by icosahedral symmetry — **source leg = points in the fundamental triangle** (one rep per orbit, ~$N/120$); **sink leg ranges over all $N$ points**. The reduction uses the group average on the **pair simultaneously**, $\bar C(x,y)=\frac1{|G|}\sum_g C(gx,gy)=C(x,y)$ in expectation; since $g$ hits both legs, the relative geometry of every pair is preserved — **lossless**, minimum-variance, no angular-resolution loss. $\{C(x,y):x\in\text{fund. domain},y\in\text{all }N\}$ is a complete dataset for the $Y_{\ell m}$ test. Object $\sim (N/120)\times N$ (~0.6 GB/chunk at $L=100$).

## 8. Decisions and open questions

**Decided:**
- Everything runs **entirely on the triangular/simplicial lattice** (spins on vertices).
- Affine coupling = **Eq. (38)** $\sinh(2K)=\ell^*/\ell$ (with the $\ell^*$-convention caveat to verify).
- Variance scaling target = $a^2$ (for the exact coupling); the affine coupling is expected to deviate from it.
- Try both Rohan's and Jin's optimized geometry.
- Do the migration inside `s2ising`.
- **Stored correlator**: source in the fundamental triangle (group-averaged), sink over all $N$ points (§7).
- Stream branching (same config vs. independent) → deferred to the **analysis** stage.

**Open:**
1. $\ell^*$ convention in the affine coupling — normal length for a single triangle vs. both triangles across the link (verify at implementation).
2. Whether $\varepsilon$ gets its own orbit-wise $Z$, and whether the antipodal condition is per orbit-pair (analysis stage).
3. Kramers-Wannier translation details (dual -> simplicial couplings).
4. Farming: chunk size (target $\gtrsim 20$ chunks/stream) and measurement cadence — user will work on shortly.

**Suggested first task** once work resumes: the geometry-ingest port (Sec. 6.1), since all four 2x2 arms depend on it.
