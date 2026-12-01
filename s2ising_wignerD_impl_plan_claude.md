# Wigner-$D$ large-$L$ $Y_{\ell m}$ projection — implementation plan

**STATUS: DONE 2026-07-25.** Chunks 1-4 all implemented and validated == dense to machine
precision (max$|P_\text{dense}-P_\text{wignerD}|$ $\sim 10^{-13}$ at L16/L32; L64 runs 25s/4.9GB).
D source: **Option E (extract from our own $Y$)**, orient `"R"` ($p\,R_g$). Files:
`wignerD_claude.py`, `wignerD_check_claude.py`, `ylm_jackknife_claude.py` (`--method` switch).

Goal: replace the $O(N^2)$-memory dense reconstruction in `ylm_jackknife_claude.py`
with a symmetry-reduced projection that works directly on the stored $n_b\times N$
reduced correlator, so $L\ge 64$ becomes analyzable. Physics/derivation:
`s2ising_wignerD_largeL_claude.md`. Same result as the dense path where both run.

## Algorithm sources (cite in code)
- Real-$D$ recursion (analytical option): **Ivanic & Ruedenberg, J. Phys. Chem. 100, 6342 (1996);
  correction 102, 9099 (1998)**.
- Complex Wigner $d^\ell_{m'm}(\beta)$ (Euler-angle option): Wigner (1959); Varshalovich et al.,
  "Quantum Theory of Angular Momentum" (1988).
- Our real-$Y$ convention: qed3 `Ylm_real` (NO Condon-Shortley), NR `plgndr` — already in
  `build_ylm`/`assoc_legendre_noCS`.

## Core identities (from the derivation)
Sink projection of each reduced source (cheap, uses only the stored object):
$$ b_{\ell m}(a) = \sum_y w_y\,Y_{\ell m}(y)\,C_\text{red}[a,y],\qquad a=1..n_b . $$
Full harmonic matrix via the exact orbit assignment $x\!\to\!(b0,g)=$ `b0_g_pairs[x]`:
$$ M_{\ell m,\ell'm'} = \sum_{x} w_x\,\big[D^{\ell}(g_x)^{\mathsf T}Y^{s}(b0_x)\big]_m\,
   \big[D^{\ell'}(g_x)^{\mathsf T}b(b0_x)\big]_{m'} , $$
with $Y^{s}(a)_{\ell m}=Y_{\ell m}(x_a)$ at the rep. Summing over ALL $N$ points (each once,
via `b0_g_pairs`) handles stabilizers automatically — no per-orbit multiplicity bookkeeping.
$V_\ell=\mathrm{Var}_m M_{\ell m,\ell m}$ as before.

## Getting $D^\ell(R_g)$ (DECISION — see below)
Option E (extract, recommended): for each $\ell$ pick $K=2\ell+3$ fixed generic directions
$p_k$; `Yp=build_ylm(p_k)` gives $(K,2\ell{+}1)$; for each $g$, `YRp=build_ylm(R_g p_k)`;
solve $D^\ell = \text{lstsq}(Yp,\,YRp)$ (exact, $K\ge 2\ell{+}1$). Convention-free, uses our own $Y$.
Option A (analytical): Ivanic-Ruedenberg recursion; must match our no-CS real convention exactly.

$R_g$ from `geometry/rotations[120,3,3]`; the direction ($g$ vs $g^{-1}$, $R$ vs $R^{\mathsf T}$)
is fixed empirically by the L$\le$32 machine-precision check (below).

## Chunks
1. **`build_wignerD(rotations, lmax, ...)`** in a new `wignerD_claude.py` (importable), returning
   `D[l]` as a list of `(120, 2l+1, 2l+1)` arrays. Self-test: $D^\ell(g)$ orthogonal, $D^\ell(e)=I$,
   $D^\ell(g_1)D^\ell(g_2)=D^\ell(g_1 g_2)$ on a few products (uses the group mult table / composition
   of `rotations`). Files: `wignerD_claude.py`.
2. **`project_wignerD(Cred_conn, geom, Yw, Y, D, lm_list, lmax)`** computing $M$ and $V_\ell$ via the
   identities above, matching the signature that `degeneracy_variance` consumes. Files:
   `ylm_jackknife_claude.py` (new function; leave `reconstruct_full`/`degeneracy_variance` intact).
3. **Validation driver** `wignerD_check_claude.py`: at L16/L32, compute $M$ (or at least $V_\ell$ and
   the full $P_{\ell m}$ diagonal) both ways on ONE pilot bin; assert `max|dense - wignerD| < 1e-10`.
   Fix the $g$/$g^{-1}$ orientation here. Files: `wignerD_check_claude.py`.
4. **Wire into `jackknife`**: add `--method=dense|wignerD` (default `wignerD` when $N>20000$, else
   `dense`); route `analyze_sample` accordingly. Keep the Z-renormalization step unchanged (it acts on
   the reduced antipodal element, not on $N\times N$). Files: `ylm_jackknife_claude.py`.

## Open items
- eps-eps NaN (antipodal-$Z$ $\sqrt{\cdot}$ of a non-positive connected value) is ORTHOGONAL to this;
  tracked separately — needs a different $Z$ condition for eps.
- Memory of $b(a)$ and $M$ is trivial; the only $O(N)$ arrays are $Y$ at all vertices (already built)
  and the per-vertex rotated small-vectors (streamed).
