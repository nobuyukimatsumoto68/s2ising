# s2ising: primal (triangular) lattice optimizer: implementation plan

**Status (2026-12-01):** plan only, no code written. Revised to **build on the user's existing
optimizer code**: `optimizer.h` (free arm) is used unchanged and new evaluators derive from it;
`optimizer_symm.h` (symmetric arm) gets a fixed `_claude` copy; `area_opt2.cc` is the template driver.
Q1-Q9 resolved. **Approved 2026-12-01: minimal path first** (see "Minimal path" below); the
full chunks 1-5 are deferred until its results are in.

## Sources / algorithms (cited)

- **Minimizers** (GSL `gsl_multimin`; all are to be compared, Q2):
  - BFGS (`vector_bfgs`, `vector_bfgs2`): line search from R. Fletcher, *Practical Methods of
    Optimization*, 2nd ed. (Wiley, 1987), Algs. 2.6.2 / 2.6.4.
  - Fletcher-Reeves CG (`conjugate_fr`, used by `angle_opt.cc:152`): R. Fletcher and C. M. Reeves,
    Comput. J. 7 (1964) 149.
  - Polak-Ribiere CG (`conjugate_pr`): E. Polak and G. Ribiere, Rev. Fr. Inform. Rech. Oper. 3 (1969)
    35; B. T. Polyak, USSR Comput. Math. Math. Phys. 9 (1969) 94.
  - Steepest descent (`steepest_descent`): baseline.
  - Nelder-Mead simplex (`nmsimplex2`, used by `angle_opt2.cc`): J. A. Nelder and R. Mead, Comput. J. 7
    (1965) 308. Derivative-free; small L only.
  - Nelder-Mead restarts (fresh simplex around the best point), used in M1 `area_opt2_claude.cc`:
    C. T. Kelley, "Detection and remediation of stagnation in the Nelder-Mead algorithm using a
    sufficient decrease condition", SIAM J. Optim. 10 (1999) 43.
- **Spherical triangle area** (diagnostic only, since the cost uses flat areas): A. Van Oosterom and
  J. Strackee, IEEE Trans. Biomed. Eng. BME-30 (1983) 125.
- **Reference geometry**: R. Misra's q5 optimized barycentric data `xivec_L.dat`
  (`/projectnb/qfe/misra/IsingS2/data/q5/`, convention in `misra/IsingS2/include/S2Routine.h`). Context:
  R. C. Brower and E. K. Owen, arXiv:2407.00459.
- **In-repo template**: `dual_optimizer.h` (`DualLatticeOptimizerBase`, `DualLatticeAngleCostEvaluator`)
  + `angle_opt.cc` (dual lattice, angle cost). This plan is the primal-lattice analog with an area cost.

## Goal

Decide whether an $I_h$-symmetric placement of the refined-icosahedron **primal** vertices with **all
triangle areas exactly equal** exists. The user's recollection is that it does not; the collaborators
hope it does. Tools:

1. An in-repo optimizer over the symmetric DOFs that minimizes the area spread, with several costs and
   several minimizers.
2. A counting argument (below).
3. Convergence diagnostics: is the minimum spread $> 0$ with $\Vert\nabla C\Vert \to 0$?

Also record how "uniform-looking" the minimizers are (angle / aspect-ratio spread). The user recalls
that the exact minimum did not have a desired uniform-looking shape.

The output is written in Rohan's `xivec` format, so the existing
`set_geometry_arm(..., GeomArm::Optimized, file)` (`geometry_arm_claude.h`) can load any result.

## Prior work in repo (arrived in commit `c209608`, 2026-12-01)

**Dropbox conflict resolved (2026-12-01, user ran `git mv`, uncommitted):** Dropbox mtimes on 2026-01-06:

- 09:22 symmetric WIP;
- 21:50 `area_opt.cc`, 22:01 `area_opt2.cc`;
- 22:02 free version.

The 01-12 sync kept the stale morning file as `optimizer.h`. It is now `optimizer_symm.h`, and the
evening free version (formerly the conflicted copy) is `optimizer.h` again, which is what
`area_opt*.cc` include. Both still define `OptimizerBase` (Q8). File names below are the
post-resolution names.

- `optimizer.h`: the **working** earlier
  attempt.
  - `OptimizerBase` + `AreaCostEvaluator` give **all** primal vertices free, as $(\theta,\phi)$ each
    (`yns`; `size() = 2(N-1)`, so the last vertex is fixed). **No $I_h$ constraint.**
  - Cost: $\mathrm{std}$ of `dual.site_volumes` (`lattices.h:1265`).
  - The dual geometry is re-run every call (`FillPointsCircumCenterDual`, `set_vol`, ...).
- `area_opt2.cc`: GSL Nelder-Mead (`nmsimplex2`) driver for it, at L=2. `area_opt.cc` is the same driver
  with a dummy cost $x_0^2$ at L=1 (a harness test).
- `optimizer_symm.h`: **unfinished** symmetric (orbit-parametrized) primal version, ported from
  `dual_optimizer.h`. It does not compile:
  - the members `in2pIdx` / `basePoints` / `baseTypes` are undeclared;
  - there is a typo `first;90`;
  - type 3 is missing from the parameter counter and from `Check`/`Update`;
  - it writes `dual.vertices` where `simp.vertices` is meant;
  - the cost classes still derive from `DualLatticeOptimizerBase`.
- Geometry caveat for the type-3 frame in `optimizer_symm.h`: `is_type3` tests $r\cdot\hat\zeta_1 = 0$ with
  $\hat\zeta_1 \propto p_D - (p_A+p_B)/2$. The mirror plane for type 3 is the plane $O p_A p_B$, whose
  normal is $\propto p_A\times p_B$, not $\hat\zeta_1$; at $r = p_A$,
  $r\cdot(p_D - (p_A+p_B)/2) = (\cos\theta_0 - 1)/2 \ne 0$. The type-1 normal ($p_B-p_A$) and the type-2
  normal ($p_D-p_B$) are correct.
- Caveat on the old cost: `site_volumes[f]` is the sum of three **unsigned** (L'Huilier,
  `lattices.h:45`) spherical sub-triangles around the **circumcenter** dual vertex. It equals the
  spherical triangle area only if the circumcenter lies inside the triangle (acute triangle). Once a
  triangle goes obtuse during optimization, it over-counts: $\sum_f$ `site_volumes` $> 4\pi$, and the
  cost has a kink. This is likely why the $4\pi$ asserts were commented out in `set_vol` /
  `set_site_volume`. The new optimizer computes triangle areas directly from the three primal
  vertices, so it avoids this.

- From session `s2n_mac` (2026-12-01; Mac root `~/Dropbox/0_BU/0_ising_s2n/s2ising`):
  - **No logs, results or transcripts survive** from the 2026-01 area work; only code. Nelder-Mead
    (`nmsimplex2`) is the only minimizer in the code.
  - Rohan's q5 generator is `/projectnb/qfe/misra/IsingS2/bin/2ising_mesh_crit` ("area"). Its source,
    including the exact cost, is in `/projectnb/qfe/misra/IsingS2/src` (SCC only). This is the target
    for Q1 details.
  - Measured triangle-area var(opt)/var(uniform) is 0.14 at L=4 and 0.031 at L=8: reduced, never zero.
  - Rohan's `xivec_128` is defective (480 non-Delaunay triangles); use Jin's file for L=128. So the new
    optimizer must also check the Delaunay property / triangle validity.
  - The parent dir has `dof.nb`, `dual.pdf`, `fund.pdf`, `pts_*.dat`.
- From session `s2n` (2026-12-01; `/mnt/hdd_barracuda/Dropbox/0_BU/0_ising_s2n`):
  - The closed form in `dof.nb`:
    $N_\text{DOF}(L) = L/2 - 1 + (f_1+1)(L-3) - 3f_1(f_1+1) + (f_2+1)(L-6) - 3f_2(f_2+1)$, with
    $f_1 = \lfloor L/6 - 2/3\rfloor$, $f_2 = \lfloor L/6 - 4/3\rfloor$. It equals the orbit rule above for
    every even $L$ from 4 to 256 (re-checked here with exact rational floors).
  - `dofs.pdf` p.1 has the annotation "DOF=10, Area=7+4" at L=8. The user explained it (2026-12-01):
    the fundamental wedge holds 7 whole triangles plus 8 halves, i.e. $7 + 8/2 = 11$ triangles' worth
    of area. See "Area count vs. condition count" below.

### Area count vs. condition count (L=8 worked example)

Classify the 15 triangle orbits by their in-face $S_3$ orbit size, i.e. by how the mirror lines cut
the triangle:

- size 6 (not cut): $n_6 = 7$ orbits, each contributing 1 whole triangle to the wedge;
- size 3 (bisected by one mirror line): $n_3 = 7$, each contributing $1/2$;
- size 1 (the face-center triangle, down triple $(2,2,2)$, cut into 6 by three mirror lines):
  $n_1 = 1$, contributing $1/6$.

Wedge area in triangle units:

$$
n_6 + \tfrac12 n_3 + \tfrac16 n_1 = 7 + \tfrac72 + \tfrac16 = \tfrac{32}{3} = \frac{L^2}{6}
$$

(The memo's $7+8/2=11$ counts the center triangle as a half; its true share is $1/6$.)

As **equations**, however, every orbit contributes exactly one condition $A_t = \bar A$, whatever
fraction of it lies in the wedge: a bisected triangle is still one whole triangle whose area must
equal $\bar A$. Hence:

$$
\#\text{eq} = n_6 + n_3 + n_1 = 15, \qquad \#\text{unknowns} = N_\text{DOF} + 1 = 11
$$

The deficit is 4 $= L/2$. Counting by area weight instead would give
$\#\text{eq} \approx 11 = \#\text{unknowns}$, which looks exactly balanced. That is probably where the
hope for an exact symmetric solution comes from. The half and sixth triangles are the source of the
$-L/2$ deficit: they sit on the mirror lines, so there are $O(L)$ of them.
  - Best place on SCC for Rohan's cost: `/projectnb/qfe/misra/IsingS2/data/q5/q5_summary.txt` and
    `.../src`.
  - Physical relevance: the Friedberg-Lee-Ren hopping $\kappa = 2A_{y_1y_2}/(a_s\,\ell_{y_1y_2})$
    (R. Friedberg, T. D. Lee, H.-C. Ren, Prog. Theor. Phys. Suppl. 86 (1986)) uses triangle areas. It
    sits in `on_ferm.pdf` (Dropbox parent dir) next to the affine
    $\kappa_{ij} = 2\ell_{ij}/\sum_k \ell_{ik}$ (Eq. 36 of arXiv:2407.00459).

## Counting argument: DOF vs. equal-area conditions

Under $I_h$, the stabilizer of a face is $S_3$, acting by permuting barycentric coordinates. Hence:

- **vertex orbits** correspond to sorted triples $a\ge b\ge c\ge0$, $a+b+c=L$;
- **up-triangle orbits** correspond to sorted triples summing to $L-1$;
- **down-triangle orbits** correspond to sorted triples summing to $L-2$.

DOF per vertex orbit = dimension of the tangent subspace fixed by its stabilizer: 2 if none of
$\{a=b,\ b=c,\ c=0\}$ holds, 1 if exactly one holds, 0 if two or more hold.

Equal flat areas means $A_t = \bar A$ for every triangle orbit. That is $n_\text{tri}$ equations in
$n_\text{DOF} + 1$ unknowns (the common $\bar A$ is free), i.e. a net $n_\text{tri} - 1$ conditions.
(For spherical areas, $\sum A = 4\pi$ removes one equation: same count.)

| $L$ | vertex orbits | $n_\text{DOF}$ | triangle orbits | conditions $n_\text{tri}-1$ | $n_\text{DOF} - (n_\text{tri}-1)$ |
|---|---|---|---|---|---|
| 2 | 2 | 0 | 2 | 1 | -1 |
| 4 | 4 | 2 | 5 | 4 | -2 |
| 8 | 10 | 10 | 15 | 14 | -4 |
| 16 | 30 | 42 | 51 | 50 | -8 |
| 32 | 102 | 170 | 187 | 186 | -16 |
| 64 | 374 | 682 | 715 | 714 | -32 |
| 128 | 1430 | 2730 | 2795 | 2794 | -64 |

(Checked: at L=4 the orbit sizes reproduce 162 vertices and 320 triangles.)

For even $L$ the system is **overdetermined by exactly $L/2$**. In the bulk, DOF and conditions balance
(about 2 DOF per vertex orbit, and about 2 triangles per vertex). The deficit comes from the
mirror-line vertices, which carry only 1 DOF. So, **generically, exact equal area is impossible**, and
more so as $L$ grows. This is not a proof: the equations could be dependent, or admit a special
solution. The numerics must confirm it, by showing that the minimum of the spread stays $> 0$ at
converged $\Vert\nabla C\Vert \approx 0$. Out of scope here: allowing edge flips (a different
triangulation) changes the count.

**Without the $I_h$ constraint** (the setup of the 2026-01 attempt), the count flips:

- DOF: $2N - 3$ (all vertices, minus global rotations), plus the free $\bar A$ for flat areas.
- Conditions: $N_t = 2N - 4$ triangles.
- Margin: $(2N - 3 + 1) - (2N - 4) = +2$ for every $L$.

So generically an equal-area triangulation of this fixed connectivity **may exist as a 2-parameter
family, but only by breaking icosahedral symmetry**. Both views may be partly right:

- the user's recollection (no symmetric solution; the exact minimum does not look uniform);
- the collaborators' hope (equal areas do exist).

The study should therefore run both a symmetric arm and an unconstrained arm (Q7).

## Evidence from Rohan's L=4 geometry (local data)

From `vertices_uniform_L4.dat` / `vertices_optimized_L4.dat`; triangulation from the convex hull (320
triangles, identical). The gradient is the full tangent-space gradient by central FD. At an
$I_h$-symmetric point it vanishes iff the point is stationary within the symmetric subspace.

| quantity | uniform | optimized | ratio |
|---|---|---|---|
| rel. std of spherical area | 0.120 | 0.045 | |
| max/min spherical area | 1.517 | 1.101 | |
| $\Vert\nabla\,\mathrm{var}(A_\text{flat})/\overline{A}_\text{flat}^2\Vert$ | 9.32e-2 | 1.34e-3 | 1.43e-2 |
| $\Vert\nabla \sum_t (A_{\text{flat},t} - 4\pi/N_t)^2\Vert$ | 4.43e-2 | 6.46e-4 | 1.46e-2 |
| $\Vert\nabla\,\mathrm{var}(A_\text{sph})\Vert$ | 1.49e-4 | 2.19e-6 | 1.47e-2 |
| $\Vert\nabla \sum_t (\theta - \pi/3)^2\Vert$ (angle regularity) | 15.7 | 38.0 | 2.4 |

So Rohan's geometry is a near-minimizer of area spread (about 70x gradient reduction), with nonzero
spread (4.5%), consistent with the counting. The residual 1.4% may mean his stopping tolerance was
loose, or that his cost differs in a detail.

## Cost functions (flat triangle areas, Q1)

Triangles $t=1..N_t$, $N_t=20L^2$, $A_t = \frac12\Vert (r_b-r_a)\times(r_c-r_a)\Vert$, mean
$\bar A = \frac{1}{N_t}\sum_t A_t$ (not fixed for flat areas).

$$
C_\text{var}(p) = \frac{1}{N_t}\sum_t \left(A_t - \bar A\right)^2 \Big/ \bar A^{2}
$$

$$
C_\text{sq}(p) = \sum_t A_t^2
$$

$C_\text{sq}$ is the user's "sum of area squares". Note $C_\text{sq} = N_t(\mathrm{var}(A) + \bar A^2)$:
unlike the spherical case, the $\bar A^2$ term also pushes toward smaller total flat area. That is
exactly why its minimizer may differ from $C_\text{var}$'s, and may not look uniform. The
relative-variance normalization in $C_\text{var}$ makes it scale-free. Both are cheap; run both and
compare the minimizers.

Diagnostics at every minimum: $\max A/\min A$, rel. std of $A$ (flat and spherical), angle spread
$\mathrm{std}(\theta - \pi/3)$, max edge-length ratio, $\Vert\nabla C\Vert$.

## Parametrization

### Symmetric arm: the user's frames from `optimizer_symm.h` (Q6 resolved: reuse)

Base points live in the $I_h$ fundamental wedge of patch 0 (`lattices_claude.h:491`). The orthonormal
frames are built from the patch-0 corners $p_A, p_B, p_D$:

- $\hat\xi = (\widehat{AF},\ \widehat{BD},\ \widehat{OM})$;
- $\hat\zeta = (\widehat{AB},\ \widehat{ED},\ \widehat{OM})$.

A point is stored by its first two frame components, $r = \text{embed}(u, v, \sqrt{1-u^2-v^2})$,
normalized. Mirror-plane points have one component pinned to 0 (see `dofs.pdf`):

| type | mirror plane | normal | DOF | parameters (`optimizer_symm.h`) |
|---|---|---|---|---|
| 0 | two planes | - | 0 | fixed |
| 1 | $a=b$ | $p_B-p_A$ $(=\hat\zeta_0)$ | 1 | $\zeta$-frame $(0, t)$ |
| 2 | $b=c$ | $p_D-p_B$ $(=\hat\xi_1)$ | 1 | $\xi$-frame $(t, 0)$ |
| 3 | $c=0$ (icosahedron edge $AB$) | $p_A\times p_B$ (**not** $\hat\zeta_1$) | 1 | new frame needed (below) |
| 4 | none | - | 2 | $\xi$-frame $(u, v)$ |

Type-3 fix: use the orthonormal frame $\hat\eta = (\widehat{AB},\ \widehat{(p_A+p_B)},\ \widehat{p_A\times p_B})$.
Store $t = r\cdot\hat\eta_0$ and set $r = t\,\hat\eta_0 + \sqrt{1-t^2}\,\hat\eta_1$. This stays exactly
on the great circle $AB$.

Forward map: $p \to$ base-point $r$ $\to$ `Orbits::RefreshOrbits()` (`groups_claude.h:475`) $\to$ all
vertices.

### Unconstrained arm: the user's $(\theta,\phi)$ from the 2026-01-12 `OptimizerBase`

`yns[2i], yns[2i+1]` $= (\theta_i, \phi_i)$, and $r_i = (\sin\theta\cos\phi, \sin\theta\sin\phi, \cos\theta)$
(`Sphere::r`). `size() = 2(N-1)` (`optimizer.h:26`), so the last vertex, `idxN()` = the north pole, is
held fixed. The south pole sits at $\theta=\pi$, where $\partial r/\partial\phi = 0$, so its $\phi$ is a
null direction, and the global rotation about $z$ is another. Both are harmless for Nelder-Mead but
make the BFGS Hessian singular (Q9).

## Analytic gradient (Q3)

Per triangle, with $n = (r_b-r_a)\times(r_c-r_a)$, $A=\frac12\Vert n\Vert$, $\hat n = n/\Vert n\Vert$:

$$
\frac{\partial A}{\partial r_a} = \frac12\,(r_c - r_b)\times\hat n \quad\text{(cyclic in } a,b,c)
$$

Chain rule: $\partial C_\text{sq}/\partial A_t = 2A_t$. For $C_\text{var}$, differentiate the ratio
$\mathrm{var}/\bar A^2$ directly, including the dependence of $\bar A$ on every $A_t$. Accumulate
$g_v = \partial C/\partial r_v$ over the full sphere.

Pull back to base points. With $M_g$ = `Ih.rotation(g, ms, mt)` and $v = $ `orbits[b][g]`, sum over
the **distinct** images (one $g$ per image, because stabilizer elements repeat $v$):

$$
\frac{\partial C}{\partial r_b} = \sum_{v \in \text{orbit}(b)} M_{g(v)}^{T}\, g_v
$$

Then go through the frame embedding: $r = \sum_\mu x_\mu \hat e_\mu$ with
$x = (u, v, \sqrt{1-u^2-v^2})$, so

$$
\frac{\partial r}{\partial u} = \hat e_0 - \frac{u}{x_2}\,\hat e_2, \qquad \frac{\partial r}{\partial v} = \hat e_1 - \frac{v}{x_2}\,\hat e_2
$$

(the final normalization in `embedXi` / `embedZeta` is a no-op on the unit sphere), restricted per type
as in the table.

Unconstrained arm: $\partial r/\partial\theta = (\cos\theta\cos\phi,\ \cos\theta\sin\phi,\ -\sin\theta)$
and $\partial r/\partial\phi = (-\sin\theta\sin\phi,\ \sin\theta\cos\phi,\ 0)$, with no orbit pull-back.

Check: against central FD in $p$, to about 1e-7 relative.

## Files (revised 2026-12-01: derive from the user's classes, do not edit them)

The user's code already contains both arms:

- **Unconstrained arm**: `optimizer.h:5` `OptimizerBase` (all vertices, $(\theta,\phi)$) and
  `optimizer.h:59` `AreaCostEvaluator`, driven by `area_opt2.cc`. It **works as is; it is not edited.**
- **Symmetric arm**: `optimizer_symm.h:9` `OptimizerBase` (orbit-parametrized, $\hat\xi$ / $\hat\zeta$
  frames from `dual_optimizer.h`). It is **unfinished and does not compile**, so it needs a fixed
  copy.

New cost classes **derive** from the user's bases, the same way `AreaCostEvaluator` does at
`optimizer.h:59`. Only the broken symmetric base gets a `_claude` copy.

- `flat_area_claude.h` (new): struct `FlatAreaCost`, the shared core, used by composition in both
  arms.
  - Built from a `RefinedIcosahedron&`. It holds the triangle list (`nbrs` construction as in
    `chunk1_geometry_claude.cc:204`).
  - Members: `areas()`, `cost_var()`, `cost_sq()`, `grad_vertices()` ($\partial C/\partial r_v$ for
    every vertex), and diagnostics.
  - It uses only the lattice API common to `lattices.h` and `lattices_claude.h` (`shift`, `idx`,
    `vertices`), so it works with either header.
- `area_cost_claude.h` (new): `FlatAreaCostEvaluator : public OptimizerBase` (from `optimizer.h`).
  - Owns a `FlatAreaCost`. `cost()` calls `updateSimp()` only; the dual is rebuilt once, in the
    base constructor, not per call.
  - Adds `grad()`: the $(\theta,\phi)$ chain on top of `FlatAreaCost::grad_vertices()`.
  - Its own `size()` / parameter map for Q9.
  - The old `AreaCostEvaluator::cost()` (std of `site_volumes`) remains available for comparison.
- `optimizer_symm_claude.h` (new): a fixed copy of `optimizer_symm.h`.
  - Compile fixes: `in2pIdx`, members, typo `first;90`, leftover `DualLattice*` classes.
  - Type 3 added to the counter and to `init` / `CheckBasePoints` / `UpdateBasePoints`, with the
    $\hat\eta$ frame.
  - Writes `simp.vertices`, then `RefreshOrbits`.
  - Plus `SymmFlatAreaCostEvaluator : public OptimizerBase`, which owns a `FlatAreaCost`, with `grad()`
    = frame chain + orbit pull-back.
  - `optimizer_symm.h` itself stays untouched.
- `area_opt_claude.cc` (new): copy of `area_opt2.cc` for the unconstrained arm.
  - Includes `lattices.h`, `optimizer.h`, `flat_area_claude.h`, `area_cost_claude.h`.
  - `#ifndef LL`; cost and minimizer chosen by `argv`; the GSL fdf minimizers are added next to the
    existing `nmsimplex2` loop (kept).
  - Writes an `x y z` vertex file.
- `area_opt_symm_claude.cc` (new): the symmetric-arm driver.
  - Includes `lattices_claude.h`, `groups_claude.h`, `optimizer_symm_claude.h`, `flat_area_claude.h`.
    It needs the corrected base points (`lattices_claude.h:491`; the old `lattices.h:479` under-counts
    for $L\ge16$) and `Orbits`.
  - Writes an xivec file (Q4).
- The two arms use separate drivers, so the two classes named `OptimizerBase` never meet in one
  translation unit.
- `orbit_count_claude.py`: the counting tables above, for any $L$.
- `tmp_claude.sh`: build + run handoff, tee to `area_opt_claude.log`.

## Minimal path (approved 2026-12-01; runs before the full chunks)

Goal: get hands-on results from the user's existing free-arm optimizer, with the existing spherical
cost (`optimizer.h:70`), before writing any new cost or gradient code.

- **M0 (= Chunk 0):** build and run `area_opt2.cc` unchanged at L=2 (Nelder-Mead).
  - Handoff: `tmp_area_claude.sh` -> `area_opt2_claude.log`. (A separate script name, because the
    tracked `tmp_claude.sh` is the cluster's L-scaling script.)
  - Record: does it compile, initial and final cost, iteration count, wall time, exit status.
- **M1:** `area_opt2_claude.cc`, a copy of `area_opt2.cc`.
  - `L` from `#ifndef LL`.
  - Print every $k$-th iteration only.
  - At the end, load the minimizer's best point `s->x` back into `yns`, `update()`, and write the
    vertices (`x y z`) to `area_opt_vertices_L<L>_claude.dat`.
  - Run L=2 and L=4.
- **M2:** Python analysis of the saved vertices, for comparison with the uniform lattice and with
  Rohan's L=4:
  - spread of spherical and flat areas;
  - largest triangle angle (validity of the `site_volumes` cost);
  - whether $I_h$ symmetry is broken;
  - shape.
- **M3:** a new flat-area cost class deriving from `OptimizerBase` (`optimizer.h:5`), compared
  against M1/M2. **On hold (2026-12-01)**: the user chose to keep the existing cost and stop at
  obtuse configurations instead (see results).

### Minimal-path results so far (2026-12-01)

- **M0** (`area_opt2_claude.log`): builds with g++ 15.2. Nelder-Mead at L=2 stalls at
  $f = 0.01144$ (rel. spread 7.3%, uniform 8.4%) after about 190k iterations, in under a minute.
- **M1 run 1** (`area_opt_m1_claude.log`): the first restart drops $f$ to about $2\times10^{-3}$, then
  GSL "contraction failed" (a non-finite cost) aborts the program; no vertices saved. L=4 aborted the
  same way at $f = 7.8\times10^{-4}$.
- **M1 run 2** (`area_opt_m1_run2_claude.log`, GSL error handler off): L=2 finished 21 passes with
  reported rel. spread 0.35%, but $\sum$ `site_volumes` $= 13.48 > 4\pi$ and 2658 NaN evaluations.
  M2 analysis of the saved vertices:
  - true spherical-area spread 15.4% (worse than uniform);
  - 18 obtuse triangles, max angle 112.8 deg;
  - not Delaunay;
  - $I_h$ broken (within-orbit spread up to 17.5%).

  The optimizer exploited the unsigned circumcenter over-count. This **agrees with the user's
  recollection** that the minimum did not look uniform.
- **Decision (user):** stop at the first obtuse configuration and report a failure.
  - Implemented in `area_opt2_claude.cc`: whenever the best point improves, check
    $\sum$ `site_volumes` $- 4\pi$; on failure, save `area_opt_vertices_obtuse_L<L>_claude.dat`, keep
    the last all-acute best point, and exit with code 3.
  - Run 3 logs to `area_opt_m1_run3_claude.log`.
- `lattices.h:106` `set_nns()` never stores into `nns` (pre-existing bug, unused elsewhere; not
  touched).
- **M1 run 3** (`area_opt_m1_run3_claude.log`, obtuse stop on), L=2: FAILURE at pass 0, iteration 8324
  (1 s).
  - Last all-acute point: spherical spread 8.09% (uniform 8.37%), max/min 1.37 (uniform 1.20),
    largest angle 89.9 deg, within-orbit spread 3.2% ($I_h$ broken).
  - The free descent heads straight for a right angle while barely lowering the spread.
  - L=4 (free): FAILURE at pass 0, iteration 315487 (about 3 min). Last all-acute point: spread 4.21%
    vs Rohan's symmetric 4.54%; but max/min 1.20 (Rohan 1.10), largest angle 89.9 deg (Rohan 71.2),
    within-orbit spread up to 2.0%, largest vertex move 0.30 edge (Rohan 0.09).
  - **User (2026-12-01): obtuse configurations are not of interest; report them as failure.**

## Symmetric arm: impose $I_h$ (user decision 2026-12-01)

The free runs break $I_h$ and run into obtuse triangles almost immediately. Rohan's $I_h$-symmetric
L=4 geometry is all-acute (largest angle 71.2 deg) at 4.5% spread. So the symmetric arm becomes the
main line.

- **Same cost as the free arm:** std of `dual.site_volumes` (the user's `optimizer.h:70`),
  recomputed after `RefreshOrbits`.
- **Same obtuse stop:** $\sum$ `site_volumes` vs $4\pi$, exit code 3.
- **Parameters:** base-point frame coordinates (Q6), $N_\text{DOF}$ = 0, 2, 10, 42, 170 at L = 2, 4, 8,
  16, 32 (counting table).
  - L=2 has nothing to optimize: the uniform lattice is the only symmetric configuration.
  - Nelder-Mead is cheap at these sizes, so no gradient is needed to start.

### Files

- `optimizer_symm_claude.h`: a fixed copy of `optimizer_symm.h`; the original stays untouched.
  - **Constructor (`:9`):** take `RefinedIcosahedron& simp` and `RefinedIcosahedronDual& dual`
    separately, because `lattices_claude.h:597` holds the primal by const reference. Hold `Orbits`
    (`groups_claude.h:265`) on `simp.vertices`, as in `chunk1_geometry_claude.cc:83`.
  - **Members:** `basePoints` / `baseTypes` as references to `simp.basePoints` / `simp.baseTypes`
    (currently declared `simpBasePoints`, but used as `basePoints`).
  - **Parameter counter (`:45`):** one name for the index map (`if2pIdx`); add type 3 with 1 DOF.
    Also push an entry for **every** base point, including type 0 (0 DOF). Currently only types
    1/2/4 push, but the map is read as `if2pIdx.at(iff)` over all base points, so any type-0 point
    before a movable one shifts the indices.
  - **4π asserts (S1-Q):** `lattices_claude.h:1242`, `:1279` and `:1316` assert the $8\pi$/$4\pi$
    sums. These would abort at the first obtuse configuration, before the obtuse stop can report it.
    `lattices.h` has them commented out.
  - **Type-3 frame (`:106`, `:165`):** add $\hat\eta = (\widehat{AB}, \widehat{p_A+p_B}, \widehat{p_A\times p_B})$
    and `embedEta`; `is_type3` tests $r\cdot\hat\eta_2 = 0$.
  - **`init` / `CheckBasePoints` / `UpdateBasePoints` (`:172`, `:224`, `:256`):** read and write
    `simp.vertices`, not `dual.vertices`; add the type-3 branch; fix the typo at `:205`.
  - **`update()`:** `UpdateBasePoints()`, then `orbits.RefreshOrbits()`, then the dual rebuild (as in
    `optimizer.h:46` `updateDual`).
  - **Leftover dual classes (`:286`, `:366`):** dropped from the copy.
  - **New `SymmAreaCostEvaluator`:** `cost()` = std of `dual.site_volumes`, as in `optimizer.h:70`.
- `area_opt_symm_claude.cc`: driver, built from `area_opt2_claude.cc`.
  - Nelder-Mead with restarts, obtuse stop, `-DLL`.
  - Saves vertices (`x y z`) and, later, an xivec file (Q4 format).
  - Includes: `sphere.h`, `icosahedron.h`, `lattices_claude.h`, `groups_claude.h`,
    `optimizer_symm_claude.h`. `Ih` comes from `multtablemathematica.dat` (as
    `chunk1_geometry_claude.cc:76`).
- `area_opt_symm_scan_claude.py` (S0 only): an independent Python cross-check at L=4.

### Chunks

- **S0: Python cross-check, L=4 (2 DOF)** (`area_opt_symm_scan_claude.py`).
  - Parametrize the two free base points (edge point: 1 DOF; mirror-line point: 1 DOF).
  - Group-fill with the 120 $I_h$ matrices (as in `area_opt_analyze_claude.py`).
  - Map the 2-D cost landscape of the spherical-area std, and locate its minimum and the all-acute
    region.
  - Compare with Rohan's L=4 point (spread 4.54%, recomputed: is it the minimum?).
  - Gives the target the C++ arm must reproduce.
  - **Result (2026-12-01, 51 s):**
    - Vertex orbit sizes 12, 60, 30, 60; $t=0$ reproduces the uniform lattice to 4e-16; Rohan's
      vertices lie in the mirror planes (off-plane 3e-16) and are rebuilt from $(t_1,t_2)$ to 7e-16.
    - Grid $121^2$ over $|t| \le 0.6$ edge, then 2-D Nelder-Mead: a single minimum, **rel. spread
      4.5366%** at $(t_1,t_2) = (-0.027094, +0.018211)$, largest angle 71.18 deg (**all acute**;
      triangulation unchanged).
    - Rohan's point is $(-0.027511, +0.018390)$ with spread 4.5393%, i.e. 0.4 mrad off the minimum.
      This is consistent with the 1.4% residual gradient found earlier (loose tolerance, or a
      slightly different cost).
    - At L=4, the $I_h$-constrained minimum does **not** collapse triangles.
- **S1 + S2 written (2026-12-01), not yet built:**
  - `optimizer_symm_claude.h`: the fixes above. Own `compute_site_volumes()` without the assert (user
    choice (a)). An `in_domain()` guard returns NaN for parameters outside the unit disk.
  - `area_opt_symm_claude.cc`: S1 checks (exit 2 on failure), then Nelder-Mead with restarts and the
    obtuse stop (exit 3). Simplex size tolerance 1e-10.
  - `tmp_area_symm_claude.sh` builds and runs L = 2, 4, 8, 16 into `area_opt_symm_claude.log`.
  - `area_opt_analyze_claude.py` gained `--prefix=area_opt_symm`.
- **S1 + S2 results (2026-12-01, `area_opt_symm_claude.log`; first build compiled cleanly with g++ 15.2):**
  - S1 checks passed at L = 2, 4, 8, 16: parameter counts 0, 2, 10, 42 equal $N_\text{DOF}$; uniform
    round trip to 1e-15.
  - **L=4:** converged in 120 iterations to rel. spread **0.0453656**, largest angle 71.18 deg, all
    acute, Delaunay, within-orbit spread 1e-15. This reproduces S0 exactly.
  - **L=8:** converged (1753 iterations, 2 s) to **2.31%** (uniform 13.0%); max/min 1.053, largest
    angle 71.79 deg, all acute, Delaunay. This is consistent with Rohan's var ratio 0.031 at L=8
    ($\sqrt{0.031}\times 13.0\% \approx 2.3\%$).
  - **L=16: FAILURE** at pass 0, iteration 792.
    - Last all-acute point: spread 9.46% (uniform 13.3%), largest angle 83.5 deg.
    - First obtuse point: one triangle orbit (120 triangles) at 90.3 deg; still Delaunay; $I_h$ intact.
    - The symmetric Nelder-Mead path drives a whole orbit to a right angle early, as the user recalls
      ("collapse even under constraint").
  - **Decision (user, 2026-12-01): accept L=16 as FAILURE and stop here.** Not pursued:
    - (b) treating obtuse configurations as infeasible (cost = NaN) to search only the acute region;
    - (c) starting L=16 from Rohan's `xivec_16`.

    Chunks S3 (xivec writer) and M3 (signed-area cost) remain on hold.
- **S1: `optimizer_symm_claude.h` base class.** Checks:
  - parameter count = $N_\text{DOF}$ for L = 2, 4, 8, 16;
  - uniform $p$ round-trips (`CheckBasePoints` at 1e-14);
  - after a random $p$ + `RefreshOrbits`, `area_opt_analyze_claude.py` reports within-orbit spread
    about 1e-15, all vertices unit norm, still Delaunay.
- **S2: cost + driver.**
  - L=4: must reproduce the S0 minimum.
  - Then L = 8, 16 (and 32), each reporting spread, largest angle, failure or not.
  - Compare with Rohan's `vertices_optimized_L4.dat` locally; larger L on the cluster.
- **S3: xivec writer + round trip** through `set_geometry_arm` (`geometry_arm_claude.h:17`), so the
  results can feed the couplings / MC pipeline and be diffed against Rohan's `xivec_L.dat`.

## Ordered implementation chunks

### Chunk 0: baseline: build and run the user's 2026-01 code unchanged

Files: `tmp_claude.sh` (only).

- Build `area_opt2.cc` as is (it includes `optimizer.h`, the free version) at L=2. Log the iterations
  and the final cost.
- Purpose: establish whether the January code runs at all, and its cost and timing at L=2, as the
  reference for every later change. No source edits.

### Chunk 1: shared flat-area core + unconstrained arm costs

Files: `flat_area_claude.h`, `area_cost_claude.h`, `area_opt_claude.cc`, `orbit_count_claude.py`.

- `FlatAreaCost`: triangle list, `areas()`, `cost_var()`, `cost_sq()`, diagnostics.
- `FlatAreaCostEvaluator : public OptimizerBase` with `cost()` and the Q9 parameter map.
- Checks:
  - triangle count $=20L^2$;
  - L=4 flat rel. std matches Python (uniform 0.118, Rohan 0.0446);
  - the user's `AreaCostEvaluator::cost()` reproduces the Chunk 0 value from the same driver.

### Chunk 2: symmetric arm: fixed copy of `optimizer_symm.h`

Files: `optimizer_symm_claude.h`, `area_opt_symm_claude.cc`.

- The fixes listed under Files, plus `SymmFlatAreaCostEvaluator` (cost only).
- Checks:
  - the parameter count equals $N_\text{DOF}$ from the table / `dof.nb`;
  - uniform $p$ reproduces `lattice.vertices` to machine precision;
  - triangle-orbit classification ($n_6, n_3, n_1$) equals the table.

### Chunk 3: analytic gradients (both arms)

Files: `flat_area_claude.h`, `area_cost_claude.h`, `optimizer_symm_claude.h`.

- `FlatAreaCost::grad_vertices()` for both costs.
- The $(\theta,\phi)$ chain in `FlatAreaCostEvaluator::grad()`; the frame chain + orbit pull-back in
  `SymmFlatAreaCostEvaluator::grad()`.
- Check: vs central FD in $p$ at uniform and at random $p$, both arms, both costs.

### Chunk 4: minimizers + output

Files: `area_opt_claude.cc`, `area_opt_symm_claude.cc`, `tmp_claude.sh`, plus `lattices_claude.h` if
Q4 = (B).

- GSL fdf minimizers `steepest_descent`, `conjugate_fr`, `conjugate_pr`, `vector_bfgs`, `vector_bfgs2`,
  and f-only `nmsimplex2` (small L), selectable by `argv`.
- Stop on $\Vert\nabla C\Vert < \epsilon$, with an iteration cap.
- Guards: no triangle flips orientation ($\hat n\cdot r > 0$); symmetric base points stay in the
  wedge.
- Output:
  - unconstrained arm: an `x y z` vertex file;
  - symmetric arm: an xivec file in Rohan's orbit order (Q4), columns `orbitID xi_max xi_mid` (frame
    coordinates converted to barycentric by a 3x3 solve on face $ABD$).

### Chunk 5: existence study + validation

Files: `area_opt_claude.cc`, `area_opt_symm_claude.cc`, `tmp_claude.sh`.

- For L = 2, 4, 8, 16, (32, 64 on the cluster), both arms: every cost x minimizer from the uniform start,
  plus random starts. Report the minimum spread vs L, $\Vert\nabla C\Vert$ at termination, and the shape
  diagnostics.
- Expected from counting:
  - symmetric arm: minimum spread $> 0$ at converged gradient, for all $L \ge 2$;
  - unconstrained arm: spread may reach 0 (a 2-parameter family), with $I_h$ broken. Check how
    "uniform-looking" those configurations are.
- Comparison with Rohan: L=4 local (`vertices_optimized_L4.dat`), larger L on the cluster
  (`xivec_L.dat`).
- Round trip (symmetric): written file -> `set_geometry_arm` -> identical vertices.
- Minimizer comparison table (iterations, wall time, final cost) to settle which ones work best.

## Open questions

- **Q1 (resolved):** flat areas. Costs: relative variance and sum of squares.
- **Q2 (resolved):** try all GSL minimizers and compare.
- **Q3 (resolved):** analytic gradient.
- **Q4 (resolved 2026-12-01, user):** the xivec format is fully fixed by the reader
  `FillVerticesFromBarycentric` (`lattices_claude.h:526-586`):
  - columns `orbitID xi_max xi_mid`, with `xi_min = 1 - xi_max - xi_mid`;
  - position = project(`xi_max` $p_A$ + `xi_mid` $p_B$ + `xi_min` $p_D$);
  - rows in first-occurrence order of the sorted triple over the scan `ny=0..L`, `nx=0..L`,
    `nz=L-nx-ny`.

  The writer is the reader run backwards. Where its copy of the scan lives is decided at
  implementation time, and only if the symmetric arm is built.
- **Q5 (resolved):** the goal is the existence question for exactly equal areas (see Goal and the
  counting argument).
- **Q6 (resolved 2026-12-01):** reuse the user's frame-based `optimizer_symm.h` (fixed copy), with the
  $\hat\eta$ frame for type 3.
- **Q7 (resolved 2026-12-01):** both arms; both already exist in the user's code.
- **Q8 (resolved 2026-12-01):** no merged header. The user's `optimizer.h` is not edited; new evaluators
  derive from each arm's `OptimizerBase`; the shared area/gradient code is the composed `FlatAreaCost`;
  separate drivers keep the two `OptimizerBase` classes apart.
- **Q9 (resolved 2026-12-01, user):** no change needed. The south-pole $\phi$ and the global
  $z$-rotation do not change any area, so $\partial C$ along them is exactly 0. Gradient-based steps
  (CG, BFGS) are built from the gradient and never move along them, and Nelder-Mead is unaffected in
  value. The earlier remark about a singular BFGS Hessian was overstated: the quasi-Newton matrix
  stays positive definite.
