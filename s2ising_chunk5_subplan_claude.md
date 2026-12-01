# Chunk 5 sub-plan — measurement (bare correlators) + analysis (Ylm + Z + jackknife)

Thorough working plan; written to survive context compaction. Companion to `s2ising_impl_plan_claude.md` and the memory files ([[two-by-two-design]], [[farming-strategy]], [[progress-and-artifacts]] in memory). Physics goal: refute the affine conjecture by showing the $\ell\ge3$ $Y_{\ell m}$ degeneracy-breaking variance of the $s$-$s$ (and $\varepsilon$-$\varepsilon$) correlator vanishes like $a^2$ for the exact coupling and not for affine, across the 2x2 (geometry {uniform, optimized} x coupling {exact, affine}).

## 0. Status entering Chunk 5

DONE and validated: Chunk 1 (optimized geometry via barycentric, `lattices_claude.h`), Chunk 2A (geometry vs reference up to rotation), Chunk 3 (triangular couplings `couplings_claude.h`: `L_exact`, `L_affine` per simplicial edge), Chunk 4 (`ising_tri_claude.h` `SpinTri<N>`: Wolff+heatbath on the N=10L^2+2 vertices). ss-correlator exponent check gave 2*Delta_sigma ~ 0.25.

Standard chain per arm (from `chunk4_ising_tri_claude.cc`):
```
RefinedIcosahedron lattice(L);
FullIcosahedralGroup Ih("multtablemathematica.dat",3,19,60); Rotation rot;
Orbits orbits(lattice.vertices, lattice.basePoints, lattice.baseTypes, lattice, Ih, rot); // PRIMAL
set_geometry_arm(lattice, orbits, GeomArm::{Uniform,Optimized}, xivec_file);              // before dual
RefinedIcosahedronDual dual(lattice); DualSpinStructure spin(dual); Fermion D(spin);
DualLoop<N> loop(D); Ising ising(loop);
TriangularCouplings<N> C(lattice, dual, ising);
SpinTri<N> sp(lattice, C, CouplingKind::{Exact,Affine}, seed);
```
Build/run: `LVALS=4 bash tmp_claude.sh <driver>` (direct compile; gcc13.2, Eigen `-I/projectnb/qfe/nmatsum/opt/eigen`, GSL `/share/pkg.7/gsl/2.5/install`, `-std=c++23 -fopenmp`, `<unsupported/Eigen/MatrixFunctions>`). Logs to `<driver>.log` in repo. Single-thread.

## 1. Route decision (user)

**Route (b).** The C++ MEASUREMENT stores the BARE (NOT orbit-Z-renormalized) chunk-averaged correlators, symmetry-reduced. The ANALYSIS + jackknife script (Python) introduces $Y_{\ell m}$, projects, applies the orbit-wise $Z$ renormalization, and computes the degeneracy variance. Keeps the measurement generic; estimator choices stay in post-processing.

## 2. Conventions

### 2a. Real spherical harmonics (qed3 `src/both_3d/includes/valence.h:3`) - USE THIS, not complex
$$Y_{\ell m}(\theta,\phi) = \sqrt{2}\,\sqrt{\frac{2\ell+1}{4\pi}\frac{(\ell-|m|)!}{(\ell+|m|)!}}\; P_\ell^{|m|}(\cos\theta)\; T_m(\phi),\qquad T_m=\begin{cases}\cos(|m|\phi)&m>0\\ \sin(|m|\phi)&m<0\\ 1/\sqrt2&m=0\end{cases}$$
- $P_\ell^{|m|}$ = associated Legendre with NO Condon-Shortley phase (C++ `std::assoc_legendre` has none).
- vector form: unit $r$, $\theta=\arccos r_z$, $\phi=\mathrm{atan2}(r_y,r_x)$.
- Python replication caveat: `scipy.special.lpmv(m,l,x)` INCLUDES the $(-1)^m$ Condon-Shortley phase -> divide by $(-1)^m$ (or build $P_\ell^{|m|}$ without it). Validate the Python `Ylm_real` numerically against the qed3 C++ values before trusting projections.

### 2b. Energy density operator $\varepsilon$ (TO FINALIZE)
Per-vertex bond energy on the triangular lattice, mirror git_tri_2 `header3.hpp` `eps_1pt`/`epseps_corr` and the draft s2ising-4.pdf. Proposed: $\varepsilon_x = \sum_{y\sim x} L_{xy}\, s_x s_y$ (or its per-vertex normalized/vacuum-subtracted form). Store also $\langle\varepsilon_x\rangle$ so the analysis can form the CONNECTED $\varepsilon$-$\varepsilon$ (subtract $\langle\varepsilon_x\rangle\langle\varepsilon_y\rangle$; note $\langle\varepsilon\rangle\ne0$). CONFIRM the exact normalization with the user / git_tri_2.

## 3. Measurement (C++) - the bare reduced correlators

### 3a. What is stored, per (geometry, coupling) arm
Reduced all-to-all, source leg on the fundamental domain, sink leg over ALL vertices (the maximal lossless reduction; sink is NOT foldable by full $I_h$ - see [[two-by-two-design]]):
- source $x_0 \in$ `lattice.basePoints` (the ~$N/120$ fundamental-domain reps), sink $y \in [0,N)$.
- `Css[a][y] = < s_{basePoints[a]} s_y >`  (chunk-averaged)
- `Cee[a][y] = < eps_{basePoints[a]} eps_y >`  (chunk-averaged)
- one-point: `S1[y] = <s_y>` (approx 0 by Z2, keep for checks), `E1[y] = <eps_y>` (for connected eps-eps)
- The ANTIPODAL correlator needed for $Z$ is a SUBSET of `Css` (sink `y = orbits.antipodal[basePoints[a]]`), so NOT stored separately - the analysis extracts it.
- Size: (#basePoints) x N per observable. L=4: 4x162; L=8: 10x642; L=100: ~800x100002 (~0.6 GB/chunk double) - matches the farming-strategy estimate.
- OPTIONAL variance reduction: symmetrize the estimator over the group on the PAIR, $\bar C(x_0,y)=\frac1{|G|}\sum_g s_{g x_0} s_{g y}$ (lossless, exact icos symmetry). Costs x|G| per config. DECISION PENDING: start WITHOUT symmetrization (rely on ensemble symmetry); add later if noisy. The stored object is identical in shape either way.

### 3b. Binning (git_tri_2 `Obs<T>` pattern; jackknife via `obs.h`)
- Per observable: an accumulator `sum += f(config)` each measured config; every `binsize` configs, write the BIN-AVERAGED array to a numbered file and checkpoint. One bin = one chunk = one jackknife datum.
- Output dir per arm: `obs_<geom>_<coupling>_L<L>_<streamid>/` with `ss_corr_<bin>.dat`, `epseps_corr_<bin>.dat`, `s1_<bin>.dat`, `eps1_<bin>.dat`. Also write ONCE per geometry: `vertices_<geom>_L<L>.dat` (x y z, N rows) and `basepoints_<geom>_L<L>.dat` (the basePoints indices + baseTypes) and `antipodal_L<L>.dat` (orbits.antipodal) so the analysis is self-contained.
- File format: keep simple/loadable. `ss_corr_<bin>.dat` = (#basePoints) rows x N cols of doubles (row a = Css[a][:]), or binary; decide when coding (text ok for L<=8, binary for large L). Include a header line with #basePoints, N, binsize, nconf_in_bin.
- Checkpoint policy: KEEP ALL checkpoints (current wolff*.cc convention), NOT git_tri_2 keep-only-latest (per the still-open item; default keep-all, no in-code delete). Auto-resume from highest bin label.

### 3c. Farming (see [[farming-strategy]])
Thermalize ONE stream/arm, then fan out ~10 RNG streams/arm (distinct seeds), grow statistics by re-submitting (auto-resume). Each run = a fixed (geometry, coupling, streamid). L~100 for the refined/geodesic arm to see a finite $L\to\infty$ intercept.

## 4. Analysis + jackknife (Python) - Ylm projection + Z + degeneracy variance

Reads the per-arm bin files; each bin is one jackknife sample. Steps per arm:
1. Load `vertices`, `basepoints`, `antipodal`, and all `ss_corr_<bin>.dat` / `epseps_corr_<bin>.dat`.
2. Build `Ylm_real(l,m, r_hat)` for l=0..9, all vertices (validate vs qed3 numerically).
3. Orbit-wise $Z$: $\sigma_x = s_x / Z_{[x]}$; fix $Z_{[x]}$ (per orbit) from the ANTIPODAL correlator condition (extract `Css[a][antipodal]` per orbit). EXACT renormalization condition TO FINALIZE (e.g. set the renormalized antipodal $\langle\sigma\sigma\rangle$ to a common reference / CFT value per orbit-pair). This is where $Z$ enters.
4. Projection (efficient, avoid materializing full NxN): reduced correlator is $C(x_0,y)$, $x_0\in$fund. Sink-leg project once per source: $b_{x_0,\ell m}=\sum_y Y_{\ell m}(\hat y)\,C(x_0,y)/(Z_{[x_0]}Z_{[y]})$. Complete the source sum over the full orbit using the group (rotation matrices / orbit index maps from `Orbits`): $b_{gx_0,\ell m}=\sum_{m'}D^{\ell}_{mm'}(g)\,b_{x_0,\ell m'}$, then $M_{\ell m,\ell'm'}=\sum_x Y_{\ell m}(\hat x)\,b_{x,\ell'm'}$. For small L just reconstruct full $C(x,y)$ via $C(gx_0,gy)=C(x_0,y)$ and project directly (simpler; ok up to L~48). The degeneracy observable is the diagonal $P_{\ell m}\equiv M_{\ell m,\ell m}=\langle|a_{\ell m}|^2\rangle$.
5. Degeneracy variance: at fixed $\ell$, $V_\ell=\mathrm{Var}_m[P_{\ell m}]$ (variance over the $2\ell+1$ values of $m$). Test $V_\ell\to0$; for the EXACT coupling expect $V_\ell\sim a^2$ (leading $1/L^2$), for AFFINE a finite intercept / wrong power. Do this for $\ell=3,4,5$ first (l=1,2 do not split; l=6 first icos invariant).
6. Jackknife over bins for the errors on $V_\ell$ and its $L\to\infty$ extrapolation. Use `obs.h` `Jackknife` in C++ if a C++ analysis is preferred, else numpy jackknife in Python.
7. Repeat for all 4 arms; plot $V_\ell(L)$ vs $a^2$ and compare exact vs affine, uniform vs optimized. Real Ylm; distinguish series by marker+color (color-blind rule).

## 5. Ordered steps (each with a check)

1. **eps operator** in `ising_tri_claude.h` (or a small `obs` header): `SpinTri::eps(x)` and `eps` field. Check: <eps> sensible, matches a direct bond-energy sum.
2. **Reduced correlator estimator** (C++): compute `Css`, `Cee` (source=basePoints x sink=all). Check on L=2/4: symmetry-reduced result reconstructs the same as a brute-force full NxN correlator (lossless-reduction check).
3. **Obs<T> binning + checkpoint/resume** (reuse git_tri_2 pattern + `obs.h`): write bin files, resume from highest bin. Check: bin averages stable; resume continues cleanly; jackknife over bins reproduces the naive mean.
4. **Farming driver** `chunk5_meas_claude.cc`: per-arm, streams, args `<seed> <streamid>`, auto-resume. Check: two streams give consistent means within jackknife errors.
5. **Python analysis** `ylm_jackknife_claude.py`: real Ylm (validate vs qed3), Z renorm, projection, $V_\ell$ + jackknife. Check: l=1,2 show no splitting (V ~ 0 to noise); l>=3 splitting present and shrinking with L.
6. **Run 4 arms** at L=4 (then 8): produce $V_\ell$ and eyeball the exact-vs-affine and $a^2$ trend.

## 6. Files
- C++: reuse `obs.h` (`Jackknife`), `ising_tri_claude.h`, `couplings_claude.h`, `lattices_claude.h`, `geometry_arm_claude.h`; NEW `chunk5_meas_claude.cc` (measurement+binning+farming driver), possibly `correlator_claude.h` (reduced-correlator Obs<T> accumulators + eps).
- Python: NEW `ylm_jackknife_claude.py` (analysis: real Ylm, Z, projection, degeneracy variance, jackknife).
- Build: extend `tmp_claude.sh` (already generic over drivers + LVALS).

## 7. Open questions (resolve while coding)
1. Exact $\varepsilon$ operator normalization / vacuum subtraction (mirror git_tri_2 `eps_1pt`/`epseps_corr` + s2ising-4.pdf).
2. Precise orbit-wise $Z$ renormalization condition from the antipodal correlator (what fixes the per-orbit $Z$).
3. Group-symmetrize the pair estimator (variance reduction) now or later? Default: later.
4. Bin/chunk size and #streams; file format text vs binary (L-dependent).
5. Checkpoint policy keep-all vs keep-latest (default keep-all; no in-code rm).
6. Whether the Wigner-D group-sum projection is needed (large L) or full-C reconstruction suffices (small/med L).
