# Cross-$m$ modes and the right measure of rotational-symmetry breaking

Answering: "if spherical symmetry is not exact, is it manifest that the cross-$m$ modes
vanish?" Short answer: **only for $\ell\le2$. For $\ell\ge3$ they generically do NOT vanish,
and the diagonal variance $V_\ell$ is an incomplete, basis-dependent proxy.**

## Setup
Project the connected two-point function onto real $Y_{\ell m}$:
$$
M^{(\ell)}_{mm'} \equiv \langle a_{\ell m}\,a_{\ell m'}\rangle
= \sum_{x,y} w_x w_y\, Y_{\ell m}(x)\,Y_{\ell m'}(y)\, C(x,y),
\qquad a_{\ell m}=\sum_x w_x Y_{\ell m}(x)\,\sigma(x).
$$
- **Exact $SO(3)$**: isotropy forces $M^{(\ell)}_{mm'}=C_\ell\,\delta_{mm'}$ (one eigenvalue,
  $2\ell+1$-fold degenerate; no $m$-dependence, no cross-$m$).
- **Our lattice**: the EXACT symmetry is the icosahedral group $I_h$, so $M^{(\ell)}$ is
  $I_h$-invariant: $[\,M^{(\ell)},\,D^\ell(g)\,]=0\ \ \forall g\in I_h$ (with $D^\ell$ the
  Wigner matrices already in `wignerD_claude.py`).

## Schur's lemma -> the $\ell\le2$ vs $\ell\ge3$ dichotomy
Because $M^{(\ell)}$ commutes with the whole rep $D^\ell(I_h)$, it is constant on every
$I_h$-**irreducible** subspace of the spin-$\ell$ space. The subduction $SO(3)\!\downarrow\!I_h$:
$$
\ell=0:\,A_g\quad \ell=1:\,T_{1u}\quad \ell=2:\,H_g\quad
\boxed{\ell=3:\,T_{2u}\oplus G_u}\quad \ell=4:\,G_g\oplus H_g\quad
\ell=5:\,T_1\oplus T_2\oplus H\quad \ell=6:\,A\oplus T_1\oplus G\oplus H .
$$
- **$\ell\le2$**: the $\ell$-irrep stays $I_h$-**irreducible**, so Schur gives
  $M^{(\ell)}\propto\mathbb I$ EXACTLY, in ANY basis. No $m$-splitting, no cross-$m$.
  (This is exactly why the measured $V_1,V_2\sim10^{-11}$.) So YES, cross-$m$ manifestly
  vanishes -- but only here.
- **$\ell\ge3$**: the irrep **decomposes** into $\ge2$ inequivalent $I_h$ irreps. Schur now
  allows a DIFFERENT eigenvalue on each irrep block:
  $$
  M^{(\ell)} = \bigoplus_{\Gamma\subset\ell} c^{(\Gamma)}_\ell\,\mathbb I_{\dim\Gamma}
  \quad(\text{irrep-adapted basis}).
  $$
  Since the $c^{(\Gamma)}_\ell$ differ, $M^{(\ell)}\ne\propto\mathbb I$: the symmetry is broken
  at level $\ell$.

## Why cross-$m$ does NOT vanish (and $V_\ell$ is incomplete)
The clean block-diagonal form above is in the $I_h$-**irrep-adapted** basis. The standard
$Y_{\ell m}$ ($m$-)basis is a FIXED unitary rotation $U$ of it (depending on how the
$(\theta,\phi)$ frame is oriented relative to the icosahedron):
$$
M^{(\ell)}_{\text{$m$-basis}} = U\,\Big(\bigoplus_\Gamma c^{(\Gamma)}_\ell \mathbb I\Big)\,U^\dagger .
$$
Unless $U$ happens to be block-aligned, this is a GENERICALLY FULL matrix: it has both an
$m$-dependent diagonal (-> $V_\ell$) AND nonzero off-diagonal **cross-$m$** entries
$M^{(\ell)}_{mm'}$, $m\ne m'$. Which specific off-diagonals are zero depends on the FRAME
ORIENTATION (a basis choice) -- aligning $\hat z$ with an icosahedral axis kills some but not
the splitting. Hence:
1. **Cross-$m$ is not manifestly zero for $\ell\ge3$**; it is generically $O(\text{same size})$
   as the diagonal spread.
2. **$V_\ell=\mathrm{Var}_m\,M^{(\ell)}_{mm}$ is basis-dependent** (rotate the frame -> different
   number) and captures only the diagonal part of the breaking.

## The basis-independent, complete measure: eigenvalues of $M^{(\ell)}$
The **eigenvalues** of $M^{(\ell)}$ are frame-independent and capture diagonal+cross-$m$
together. Under exact $SO(3)$ they are all equal ($=C_\ell$); under $I_h$ they split into the
irrep-multiplicity groups $\{c^{(\Gamma)}_\ell\}$. So:
- The **spread of the eigenvalues** of $M^{(\ell)}$ (e.g. their variance, or the
  Frobenius norm of the traceless part $\lVert M^{(\ell)}-\bar c_\ell\mathbb I\rVert_F$) is the
  right rotation-frame-independent breaking measure. It equals
  $\mathrm{Var}_m(\text{diag}) + \sum_{m\ne m'}|M^{(\ell)}_{mm'}|^2/(2\ell+1)$ -- i.e. $V_\ell$
  PLUS the cross-$m$ piece.
- Number of independent breaking parameters at level $\ell$ = (\#$I_h$ irreps in $\ell$) $-1$:
  $\ell{=}3\!\to\!1$ (the $T_2$-$G$ splitting), $\ell{=}4\!\to\!1$, $\ell{=}5\!\to\!2$,
  $\ell{=}6\!\to\!3$. The physical $\ell=3$ signal is a SINGLE number: $c^{(T_2)}_3-c^{(G)}_3$.
- The trace $\mathrm{tr}\,M^{(\ell)}=\sum_m\langle a_{\ell m}^2\rangle=(2\ell+1)\bar c_\ell$ is
  the isotropic (frame-independent) part; divide it out for a dimensionless splitting.

## Consequences for the analysis
- Keep $V_\ell$ as a quick diagonal proxy, but **report the eigenvalue splitting of
  $M^{(\ell)}$** as the physical quantity (basis-independent, complete). Diagonalizing a
  $(2\ell+1)\times(2\ell+1)$ block is trivial. Optionally project onto the $I_h$ irreps to read
  off $c^{(\Gamma)}_\ell$ directly.
- The eigenvalue view sidesteps the whole "did I orient the frame right / are cross-$m$
  suppressed" worry -- it is manifestly frame-independent and vanishes iff $SO(3)$ is restored.

## What the two requested plots show (position + harmonic space)
1. **$C_{\rm ren}(\theta)$ vs inner angle** (after orbit-$Z$): exact $SO(3)$ -> a single curve
   $C(\theta)$ independent of source; the SCATTER off a single curve and any SOURCE-DEPENDENCE
   are the position-space image of the same $\ell\ge3$ breaking / cross-$m$.
2. **$M^{(\ell)}$ structure**: heatmap (diagonal $m$-variance + off-diagonal cross-$m$) and the
   eigenvalue spectrum vs $\ell$ (degeneracy splitting), showing $\ell\le2$ degenerate,
   $\ell\ge3$ split into the $I_h$-irrep groups.
