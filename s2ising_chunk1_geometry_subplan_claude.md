# Chunk 1 sub-plan — optimized geometry via barycentric coords (for review)

Goal: give `RefinedIcosahedron` an **optimized** vertex set (from Rohan's `xivec_L.dat`) in addition to the existing **uniform** one, reusing the trusted routines, with a check at every step. End product is only the 3-D vertex array `r` (= `vertices`); all derived geometry is recomputed from it by existing code. No code is written until this plan is approved.

## Facts this builds on (verified by inspection)

- `RefinedIcosahedron::FillVerticesSimpleRefinement()` (`lattices.h:168`) sets each vertex `r = project(pA + a (pB-pA) + b (pD-pB))` with UNIFORM `a=i/L, b=j/L` per patch `s`.
- Primal `RefinedIcosahedron` exposes `basePoints`/`baseTypes` (`lattices.h:82-83`, filled `481-516`) = fundamental-domain reps (types: 0 vertex/edge-mid, 1/2/3 edges, 4 interior).
- `Orbits` (`groups.h:262`) is generic over `(vertices, basePoints, baseTypes)` and provides `GetOrbits` (orbit index map, position-matched), `GetFundPts` (asserts `sum(npts)==nVertices`), `GetAntipodal` (`antipodal[if]=orbits[if][Ih.iu]`), `RefreshOrbits` (regenerate non-base vertices from base ones by group action), `is_identical` (norm match, `groups.h:335`).
- `xivec_L.dat` = fundamental-triangle base-point barycentric coords `idx xi1 xi2`. Row counts match base-point counts (xivec_2 -> 2, xivec_4 -> 4, xivec_8 -> 10).
- All current drivers build `Orbits` on the DUAL; we build it on the PRIMAL (no change to `groups.h`).

## Steps (each: what it uses / what is new / the check)

### Step 1 — Inventory the primal fundamental domain
- Uses: build `RefinedIcosahedron lattice(L)`; `Orbits orbits(lattice.vertices, lattice.basePoints, lattice.baseTypes, lattice, Ih, rot)` for L=2,4,8.
- New: nothing (a read-only diagnostic driver).
- Check: primal `Orbits` constructs (currently only dual is used); `GetFundPts` assertion `sum(npts)==nVertices` passes; `lattice.basePoints.size() == #rows(xivec_L)`. Print each base point's `(i,j,s)`, `baseType`, uniform `(i/L,j/L)`, and `r`.
- Deliverable: confirmed base-point list + count match to xivec.

### Step 2 — Pin the barycentric convention against the UNIFORM data (the "mapping")
- Uses: existing uniform vertices as ground truth; `is_identical`.
- New: a small `xi -> r` translator `r = project(pA + a (pB-pA) + b (pD-pB))`.
- Check (self-consistency first): feed the UNIFORM `(a,b)=(i/L,j/L)` of each base point through the translator and require it reproduces the existing `vertices[basePoint]` via `is_identical`. This validates the corner assignment and the xz/yz sub-triangle orientation with data we already trust, BEFORE any optimized input.
- Then: determine the `xivec` row <-> base-point correspondence (match by baseType / by `is_identical` after applying the candidate convention). Resolve any global rotation / reflection ambiguity here.
- Deliverable: a verified `(xivec row -> basePoint slot, (xi1,xi2) -> r)` map; convention pinned. (This is the main open-question resolution — flagged below.)

### Step 3 — Inject optimized base points, then `RefreshOrbits`
- Uses: `Orbits::RefreshOrbits` (`groups.h:404`).
- New: set `vertices[basePoints] = r_optimized` (from xivec via Step 2), then `RefreshOrbits()`.
- Order of operations: build uniform lattice -> `GetOrbits` (orbit index map is combinatorial, position-matched on uniform) -> overwrite base-point `r` with optimized -> `RefreshOrbits` (applies group rotations to the optimized base `r`, writes into the SAME orbit-index slots). Valid because the optimized geometry is icosahedrally symmetric, so the combinatorial orbit map is unchanged.
- Check: every vertex unit-norm; re-run `GetOrbits` on the optimized vertices and confirm the orbit index map is UNCHANGED; confirm `nns` adjacency unchanged (only positions relaxed).
- Deliverable: optimized `vertices`; symmetry + adjacency checks pass.

### Step 4 — Recompute downstream geometry from optimized `r`
- Uses: existing routines for `nns`/links/faces/`ells`/dual/`alphas`/`omegas`.
- New: possibly a small refactor so vertex-set finalization happens BEFORE derived-geometry computation (so injecting optimized `r` triggers a clean recompute) — scope TBD, flagged below.
- Check: link-length `ell` and area distributions are sane; OPTIONAL independent cross-check of dual areas/lengths against Rohan's `geom_L.dat` (area/length columns) — a sanity check, not a dependency.
- Deliverable: full optimized-lattice geometry, cross-checked.

### Step 4b — validation comparisons (user-requested)
- **C1 (r equality)**: NOTE qed3 uses the UNIFORMLY-spaced lattice (not optimized). So:
  - C1a (uniform arm): s2ising UNIFORM full-sphere `r` vs `qed3/geometry/data/pts_n<R>.dat` (uniform, full sphere, e.g. 162 rows at L=4).
  - C1b (optimized arm): s2ising OPTIMIZED `r` vs Rohan `rvec_L.dat` (optimized, one face, 15 rows at L=4) / `xivec_L.dat`.
  - In both: align by a GLOBAL ROTATION first (s2ising vs newQFE/Rohan may orient the icosahedron differently), then match each vertex with `Orbits::is_identical` (norm); report max deviation. Independent cross-checks, not a generation dependency.
- **C2 (area variance)**: build the triangle list from the `(i,j,s)` patch grid (needs the Step 2 triangulation/convention; primal stores no explicit face list — only `nns`/`NFaces()`). Compute triangle areas for the UNIFORM and OPTIMIZED lattices; report mean + variance. EXPECT var(optimized) < var(uniform) - the physical signature that the optimized points equalize triangle areas better than the uniform base-triangle discretization.
- Deliverable: C1 max-deviation ~ tol (up to rotation); C2 shows var(optimized) < var(uniform).

### Step 5 — Geometry-arm selector
- New: a switch to choose UNIFORM (geodesic arm) vs OPTIMIZED (xivec arm); keep the uniform path intact (add optimized as an option, per the preserve-original convention).
- Check: uniform arm reproduces existing behavior exactly (regression); optimized arm passes Steps 3-4 checks.
- Deliverable: selectable geometry feeding the rest of the pipeline.

## Acceptance criteria for Chunk 1
- Uniform arm: bit-for-bit regression vs current code.
- Optimized arm: base points reproduce `xivec`; `RefreshOrbits` preserves the orbit index map and `nns`; all vertices unit-norm; antipodal map correct; dual areas/lengths match Rohan `geom_L.dat` within tolerance.

## Open questions for user review
1. Barycentric convention: confirm the `xivec` corner/orientation once Step 2 resolves it empirically (I will report the pinned convention for your sign-off).
2. Step 4 refactor: is a small restructuring of `RefinedIcosahedron` (separate vertex finalization from derived-geometry compute) acceptable, or do you prefer a specific injection point?
3. Cross-check against Rohan `geom_L.dat` (area/length) as an external sanity check — OK, or keep strictly within s2ising?
4. xivec source for the first pass: Rohan `misra/.../q5/xivec_L.dat` (vs Jin `orbit/xivec_L.dat`) — start with Rohan?
