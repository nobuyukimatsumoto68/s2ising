# L-scaling of the rotational-breaking measures — impl plan

Goal: turn the per-L S/N tables into the actual **continuum-limit (a -> 0) scaling curves** of the
rotational-symmetry breaking, and use them to test the **affine conjecture** (R. C. Brower & E. K.
Owen, arXiv:2407.00459) by comparing the **exact vs affine** coupling as $a\to0$. Anchor: Owen sees
a finite deviation at $a\approx0.02 \leftrightarrow L\approx50$. See memory [[breaking-measures-sn]],
[[sph-symm-cg-framework]], [[project-goal]].

## Data inventory (pooled, as of this session)
| L | a≈1.0/L | statistics | N_config |
|---|---|---|---|
| 16 | 0.063 | x16 | 1.6e8 |
| 24 | 0.042 | x16 | 1.6e8 |
| 32 | 0.031 | x16 | 1.6e8 |
| 48 | 0.021 | x8 (filling) | 8e7 |
| 64 | 0.016 | x8 (filling) | 8e7 |
| 96 | 0.010 | x1 (filling) | 1e7 |
| 128| 0.008 | x1 (filling) | 1e7 |

## THE CRUX: the measures are BIASED, and the bias depends on statistics
diagVar/matVar/tlFrob/exFrob are nonlinear (quadratic / norm) in the estimated M. With
$M=M_\text{true}+\varepsilon$ (noise, $\mathrm{cov}\sim1/N_\text{config}$):
$$
E[\mathrm{matVar}] = \mathrm{matVar}_\text{true} + \tfrac1n\!\sum_{ij}\mathrm{Var}(\varepsilon_{ij})
= \mathrm{matVar}_\text{true} + \frac{c}{N_\text{config}} .
$$
So each L carries a POSITIVE noise-floor $\propto 1/N_\text{config}$. Because our statistics are
MIXED (x16 at L16/24/32, x8 at L48/64, x1 at L96/128), a naive central-value curve $V(L)$ mixes
DIFFERENT noise floors -> the scaling is contaminated and the small-signal (optimized, large-L)
points are worst hit. This must be handled or the scaling is meaningless.

Three ways out (decide which; can combine):
- **(A) jackknife bias-correct** the central value: $\hat V_\text{BC}=n\,\hat V_\text{full}-(n-1)\bar V_{(\cdot)}$,
  removing the $O(1/N)$ floor to leading order. Keeps all statistics.
- **(B) equalize statistics**: subsample every L to a common $N_\text{config}$ (e.g. x1 = 1e7) so the
  floor is L-independent -> no correction needed, but discards the farming and is noisier.
- **(C) affine - exact DIFFERENCE**: at fixed L and fixed statistics the noise floor is identical for
  the two couplings (same geometry, same N) and **cancels in the difference**. This is the cleanest,
  bias-robust **refutation quantity**: $\Delta V(L)=V_\text{affine}(L)-V_\text{exact}(L)$.

## Proposed observables (central VALUE +- jackknife error, NOT S/N)
Per (channel, measure, l, geometry): tabulate $V(L)\pm\sigma(L)$ vs $a=1.0/L$ (or a better mesh a).
- **Primary refutation quantity**: $\Delta V(L)=V_\text{aff}-V_\text{exact}$ (bias-robust, (C)) for
  - sigma exFrob (durable, resolved at all L),
  - eps matVar/tlFrob at the icosahedral-invariant l = 6,10,12 (A-channel; strongest breaking).
- **Absolute restoration** $V(L)$ (bias-corrected, (A)): to see HOW the breaking restores (power $a^p$,
  plateau, or exponential) and whether exact vs affine restore at different rates / to different limits.
- Do it per geometry (uniform, optimized=Rohan, optimized_jin=Jin) -> geometry-independence check.

## Fit / assessment
- log-log $V$ vs $a$: slope = restoration exponent $p$ ($V\sim A\,a^p$); a plateau (nonzero $a\to0$
  limit) would be the smoking gun for a coupling that does NOT restore SO(3).
- exact vs affine: same $p$ and same $A\to$ conjecture holds for that measure; different limit/rate ->
  refuted. The DIFFERENCE $\Delta V(a)\to0$ (and how fast) is the direct test.
- "LOC" caveat (memory): optimized geometry may sit on a different line-of-constant-physics, so its
  per-arm $a^2$ need not hold; but $\Delta V$ at fixed geometry cancels the geometric/LOC piece.

## Implementation chunks
1. **Central-value + error extractor.** Files: `Lscaling_extract_claude.py` (new). Reuse the wignerD
   full-M pipeline (breaking_sn_table / eps_breaking_sn primitives); for each ensemble output, for the
   chosen (measure,l): the full-sample $\hat V_\text{full}$, the jackknife mean $\bar V$, the jackknife
   error $\sigma$, and the bias-corrected $\hat V_\text{BC}$. Emit a tidy table (L, a, geom, coupling,
   measure, l, V_full, V_BC, err) to a .dat for plotting.
2. **Assemble across L** (16,24,32 x16; 48,64 x8; 96,128 x1 as they finish). Files: same script, loops L.
3. **Difference + fit.** Files: `Lscaling_fit_claude.py` (new): $\Delta V(a)$, power-law/plateau fits.
4. **Plot** (one concept per cell if in a notebook; else PNG). log-log $V(a)$ + $\Delta V(a)$, exact vs
   affine, per geometry, per invariant l.

## OPEN QUESTIONS (resolve before coding)
Q1. Bias handling: (A) bias-correct absolute + (C) difference [recommended], or (B) equalize statistics?
Q2. Primary measure(s) & l: sigma exFrob + eps {matVar or tlFrob} at l=6,10,12? aggregate the invariant
    l's or keep per-l?
Q3. The mesh a: use $a=1.0/L$, or the actual mean edge length / a Owen-matched normalization?
Q4. Scope now: only the L with clean x8/x16 (16,24,32,48,64), or include x1 L96/L128 as provisional?
Q5. Plot target: new standalone PNG, or a new cell in an existing .ipynb (which)?
