# Why Wigner-$D$ for the large-$L$ $Y_{\ell m}$ analysis

## The observable

The rotational-breaking test needs the two-point function projected onto real spherical harmonics:

$$
M_{\ell m,\,\ell' m'} \;=\; \sum_{x,y} w_x\,w_y\,Y_{\ell m}(x)\,Y_{\ell' m'}(y)\,C(x,y)
\;=\; \langle a_{\ell m}\,a_{\ell' m'}\rangle ,
$$

and the degeneracy variance $V_\ell = \mathrm{Var}_m\, M_{\ell m,\ell m}$. Here $x,y$ run over all $N=10L^2+2$ vertices, $w_x$ are the dual (quadrature) weights, and $C(x,y)$ is the connected correlator.

## What the current code does (brute force) and why it dies

We do **not** store the full $C(x,y)$. By icosahedral symmetry $C(gx,gy)=C(x,y)$, so we store only the **reduced** correlator

$$
C_\text{red}[a,y] = C(x_a, y),\qquad x_a \in \text{fundamental domain } (n_b \approx N/120 \text{ reps}),\quad y \in \text{all } N .
$$

The current analysis (`reconstruct_full` in `ylm_jackknife_claude.py`) **expands** this back to the dense $N\times N$ matrix and contracts:

$$
M = (Y w)\; C_\text{full}\; (Y w)^{\mathsf T}.
$$

Cost / memory of materializing $C_\text{full}$:

| $L$ | $N$ | $N^2\times 8$ bytes |
|----:|----:|----:|
| 32 | 10 242 | 0.84 GB |
| 64 | 40 962 | 13.4 GB |
| 96 | 92 162 | 68 GB |
| 128 | 163 842 | **215 GB** |

So the dense route is fine at $L\le 32$ but **infeasible at $L\ge 64$** — purely a memory/compute wall, not a physics change. That is the entire meaning of "for large $L$."

## The Wigner-$D$ reduction

The defining property you already know: the $2\ell+1$ harmonics of fixed $\ell$ carry the spin-$\ell$ irrep of the rotation group, so rotating the *argument* mixes only within that $\ell$,

$$
Y_{\ell m}(R\,x) \;=\; \sum_{m'} D^{\ell}_{m'm}(R)\, Y_{\ell m'}(x) .
$$

(For real harmonics $D^\ell$ is the real orthogonal version, block size $2\ell+1$.)

**Step 1 — project only the sink leg of the fundamental-domain sources** (this is cheap: $n_b\approx N/120$ sources, and it uses exactly the stored $n_b\times N$ object):

$$
b_{\ell' m'}(a) \;=\; \sum_{y} w_y\, Y_{\ell' m'}(y)\, C_\text{red}[a,y],
\qquad a=1,\dots,n_b .
$$

Cost $O(n_b \cdot N \cdot n_{\ell m})$ and memory $O(n_b\cdot N)$ — the size of the data we already hold. No $N\times N$.

**Step 2 — do the source-leg orbit sum analytically.** A general source point is $x = g\,x_a$ for some group element $g\in I_h$ and rep $a$. Using $C(gx_a,y)=C(x_a,g^{-1}y)$ and weight-invariance,

$$
b_{\ell' m'}(g x_a) \;=\; \sum_{m''} D^{\ell'}_{m'' m'}(g)\; b_{\ell' m''}(x_a),
$$

and likewise $Y_{\ell m}(g x_a)=\sum_{m'''} D^{\ell}_{m''' m}(g)\,Y_{\ell m'''}(x_a)$. Hence the full sum over $x$ becomes a sum over the $n_b$ reps and the $|G|=120$ group elements, with the point-sum replaced by $D$-matrix rotations of small $(2\ell+1)$-vectors:

$$
M_{\ell m,\ell' m'} \;=\; \sum_{a}\sum_{g\in G} w_{x_a}
\Big[\textstyle\sum_{m_3} D^{\ell}_{m_3 m}(g) Y_{\ell m_3}(x_a)\Big]
\Big[\textstyle\sum_{m''} D^{\ell'}_{m'' m'}(g) b_{\ell' m''}(x_a)\Big].
$$

The group sum $\sum_g D^{\ell}_{\cdot}(g)\,D^{\ell'}_{\cdot}(g)$ lives entirely in the tiny $(2\ell+1)\times(2\ell'+1)$ harmonic space (orthogonality of irreps makes it collapse), and $120$ elements is nothing. We never leave the $n_b\times N$ footprint.

## Bottom line

- Dense route: $O(N^2 n_{\ell m})$ time, $O(N^2)$ memory $\Rightarrow$ 215 GB at $L{=}128$. Wall.
- Wigner-$D$ route: $O(n_b N\, n_{\ell m}) + O(|G|\, n_{\ell m}^2)$ time, $O(n_b N)$ memory $\Rightarrow$ $\sim 120\times$ smaller in both. Feasible at every $L$.

Same numbers where both run, so the plan is: **validate the Wigner-$D$ path against the brute-force dense result at $L\le 32$, then use it alone at $L\ge 64$.** The rotations $D^\ell(g)$ are built from the 120 stored rotation matrices `geometry/rotations[120,3,3]` (already in `geom.h5`); the orbit/rep bookkeeping (`orbits[N,120]`, `b0_g_pairs[N,2]`) is already there too.
