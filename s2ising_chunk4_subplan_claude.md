# Chunk 4 sub-plan — triangular Ising sampler (for review)

Goal: Ising spins on the N=10L^2+2 simplicial VERTICES (triangular lattice), with Wolff + heatbath using the per-edge triangular couplings from `couplings_claude.h`. Mirrors the trusted algorithm in `ising.h` (dual `Spin`) and git_tri_2 (`header3.hpp`), swapping 3 dual neighbors -> up to 6 primal neighbors and dual `beta` -> per-edge `L`.

## Design

**New shared header `ising_tri_claude.h`** with `SpinTri<N>`:
- Reuses `SpinField<N>` (from `ising.h`): config (`std::vector<bool>`), `operator()` = +-1, `set1/set0/flip`, `ckpoint/read`.
- Precomputes, in the ctor:
  - `nbr[v]` = primal neighbors of vertex v, via `RefinedIcosahedron::shift(np, coords, mu)` for mu=0..5 keeping `np[2]!=PatchIdxVoid`, plus reverse edges so the 12 valence-5 sites (incl. the 2 poles) are populated (verified approach from the Chunk 1 sandbox).
  - `Lnbr[v][k]` = coupling on edge (v, nbr[v][k]), looked up from `TriangularCouplings<N>::edges[{min,max}]` (exact or affine, selectable at construction).
- `heatbath()`: for each v, `henv = sum_k Lnbr[v][k]*s(nbr[v][k])`; set s(v)=+1 with prob `p/(1+p)`, `p=exp(2 henv)`. (= ising.h heatbath, 6 neighbors.)
- `wolff()`: cluster from a random seed; for aligned neighbor q not in cluster, add bond with prob `1-exp(-2 L_{vq})` (reject if `r < exp(-2 L)`). (= ising.h wolff, per-edge L.)
- Observables: `mag = sum s / N`; moments `mag^2..mag^12`; `action` (energy density) - the set Jin reports.
- Construction: `SpinTri(RefinedIcosahedron& lattice, TriangularCouplings<N>& C, CouplingKind kind, int seed)`.

**Test driver `chunk4_ising_tri_claude.cc`**: build chain per geometry arm -> `TriangularCouplings` -> `SpinTri` -> thermalize + measure -> print/compare.

## Steps (each with a check)

1. **Neighbor build** — verify: exactly 12 vertices have 5 neighbors, the rest 6; adjacency symmetric (q in nbr[v] <=> v in nbr[q]); total directed links = 2*30L^2.
2. **heatbath + wolff** — sanity: from a hot start the energy relaxes and stabilizes; magnetization distribution sensible; no NaNs.
3. **Observables** — mag^2..mag^12, action; jackknife-able later.
4. **Validation (Chunk 2B)** — thermalize the (OPTIMIZED geometry, AFFINE coupling) arm and compare action + mag^2..mag^12 against Jin `jlin3/.../q5k{k}/` bulk at matching k. [Assumes Jin's newQFE `ising_s2_crit` uses the affine coupling on the optimized geometry - CONFIRM.]

## Open questions for review
1. New header `ising_tri_claude.h` for `SpinTri` (vs. modifying `ising.h`) - OK?
2. Validation target: does Jin's newQFE `ising_s2_crit` use the AFFINE coupling (sinh(2K)=ell*/ell) on the q5 optimized geometry, so our (optimized, affine) arm should reproduce his mag^2..mag^12? If it uses a different coupling, tell me which.
3. Coupling selection API: one `SpinTri` per (geometry, coupling) arm (4 total), or hold both couplings and switch? (Default: one per arm - simplest, matches the farming where each run is a fixed arm.)
