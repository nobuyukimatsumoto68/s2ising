# Rotational-symmetry-breaking measures (S/N scan)

Per $\ell$-block. After orbit-$Z$ renormalization (antipodal condition), project the connected
$\sigma\sigma$ correlator onto real $Y_{\ell m}$:
$$
M_{\ell m,\ell'm'} = \sum_{x,y} w_x w_y\, Y_{\ell m}(x)\, Y_{\ell'm'}(y)\, C_\text{ren}(x,y)
= \langle a_{\ell m} a_{\ell'm'}\rangle .
$$
Let $M_\ell$ be the $(2\ell+1)\times(2\ell+1)$ diagonal block, $n=2\ell+1$. Under exact $SO(3)$,
Schur gives $M_\ell \propto I$, so measures (1)-(3) vanish.

**(1) diagonal degeneracy variance** (only the diagonal $\langle|a_{\ell m}|^2\rangle$):
$$
V^\text{diag}_\ell = \frac1n\sum_m (M_\ell)_{mm}^2 - \Big(\frac1n\sum_m (M_\ell)_{mm}\Big)^2 .
$$
Blind to cross-$m$ off-diagonal power.

**(2) matrix variance** (full block, incl. cross-$m$):
$$
V^\text{mat}_\ell = \frac1n\,\mathrm{tr}(M_\ell^2) - \Big(\frac1n\,\mathrm{tr}\,M_\ell\Big)^2
= \mathrm{Var}(\text{eigenvalues of }M_\ell).
$$

**(3) traceless Frobenius**:
$$
F^\text{tl}_\ell = \big\| M_\ell - \tfrac1n(\mathrm{tr}\,M_\ell)\,I \big\|_F
= \sqrt{\mathrm{tr}(M_\ell^2) - (\mathrm{tr}\,M_\ell)^2/n} = \sqrt{n\,V^\text{mat}_\ell}.
$$

**(4) continuum-difference Frobenius**:
$$
F^\text{ex}_\ell = \big\| M_\ell - M^\text{ex}_\ell \big\|_F ,
$$
where $M^\text{ex}_\ell$ is the SAME projection of the continuum CFT correlator
$C_\text{ex}(\theta)=[\sin(\theta/2)]^{-2\Delta_\sigma}$, $2\Delta_\sigma=1/4$, through the same
lattice quadrature $w_x Y_{\ell m}$ (so the shared grid artifact cancels). Normalization: the
power law already equals 1 at the antipode $\theta=\pi$, matching the MC orbit-$Z$ convention
$C_\text{ren}(x,\text{anti})=1$. **Diagonal (self, $\theta=0$) choice:** set $M^\text{ex}$'s
diagonal source equal to the MC one (i.e. $\Delta C = C_\text{ren}^\text{MC}-C_\text{ex}$ has
zero diagonal), so $F^\text{ex}$ isolates the ANGULAR (off-diagonal) deviation and does not
depend on the divergent contact term. Unlike (1)-(3), $F^\text{ex}$ is NOT zero at $\ell=1,2$
(it is an absolute comparison to the exact answer, not a Schur-degeneracy test).

Requested $\ell$: (1),(2),(3) at $\ell=3,6$; (4) at $\ell=1,2,3$.
S/N $=$ central value / delete-1 jackknife error over the 100 bins. Numbers are meaningless
without the $L$-scaling; only the S/N is reported here.
