# Face EMT and $\varepsilon$ operators on the simplicial $S^2$ lattice (and $\sigma\sigma\varepsilon$)

Derivation for Chunk C observables: the energy-momentum tensor $T_{\mu\nu}$ and energy
density $\varepsilon$ **localized on a simplicial face**, plus the three-point
$\langle\sigma\sigma\varepsilon\rangle$. Written for review before implementation.

## Sources (cite in the implementing code)
- **[D]** draft `s2ising-4.pdf`: Boyle, Brower, Fleming, Katz, Matsumoto, Misra,
  "Exact loop expansion on $S^2$ and the trace anomaly on the lattice". Sec. V, Eqs
  (V.3)-(V.8); geometry Eqs (III.1),(III.2),(III.11); operators (II.5),(II.6),(II.11).
- **[P]** EMT proceedings arXiv:2502.00512 (Brower, Fleming, Matsumoto, Misra, PoS
  LATTICE2024 374). Sec. 5, Eqs (20),(21),(22),(25),(26). Flat modular-torus triangular
  lattice; we port its projection to $S^2$.
- **[A]** affine proceedings arXiv:2503.05621. Affine conjecture; used to mark where the
  exact-only construction fails.
- KW coupling map: `couplings_claude.h:52` (`L_exact = -0.5*log(tanh(beta_hex))`).

## 0. Scope / what is exact for which coupling
The parametric-derivative -> spin-operator dictionary (Sec. V of [D]) is EXACT only
because the fermion loop expansion equals the Ising loop expansion for **our exact
coupling** $\tilde\beta_{xy}$ (Eqs (IV.2),(IV.3) of [D]). The affine conjecture [A] uses a
DIFFERENT coupling with no such exact loop correspondence, so:
- **Face $\varepsilon$ and face $T_{\mu\nu}$: EXACT coupling only.**
- **$\langle\sigma\sigma\varepsilon\rangle$: BOTH exact and affine** (it is built from bare
  spins $\sigma$ and a chosen $\varepsilon$ insertion; no parametric-derivative identity
  needed). See Sec. 6.

## 1. Two lattices and the observable we actually simulate
[D] writes the Ising model on the **dual (hexagonal / trivalent)** lattice,
$$
Z_I = \sum_{\{s\}} \exp\!\sum_{\langle x,y\rangle}\tilde\beta_{xy}\,s_x s_y ,\qquad (\text{[D] IV.1})
$$
spins on dual sites, coupling $\tilde\beta_{xy}$ ("hex $\tilde\beta$", $=$ `ising.beta[il]`).
Our production run (`ising_tri_claude.h`) instead simulates the **simplicial (triangular)**
Ising model, spins on primal vertices $i,j$, coupling $L_{ij}$, related by
Kramers-Wannier (`couplings_claude.h`):
$$
\tanh\tilde\beta_{xy} = e^{-2 L_{ij}}
\quad\Longleftrightarrow\quad
L_{ij} = -\tfrac12\log\tanh\tilde\beta_{xy},
\tag{KW}
$$
where the simplicial link $(i,j)$ is the one crossing the dual link $(x,y)$.

## 2. The KW Jacobian (core new factor)
Sec. V of [D] represents lattice bilinears as derivatives w.r.t. the **hex** action
parameters. A hex link-energy insertion is
$$
\frac{\partial}{\partial\tilde\beta_{xy}}\log Z_I = \langle s_x s_y\rangle_{\text{hex}} .
$$
But we can only measure **simplicial** spin products $\langle s_i s_j\rangle_{\text{simp}}
= \partial_{L_{ij}}\log Z$. Convert by the chain rule with (KW):
$$
\frac{\partial}{\partial\tilde\beta_{xy}}
= \frac{dL_{ij}}{d\tilde\beta_{xy}}\,\frac{\partial}{\partial L_{ij}},
\qquad
\boxed{\;\frac{d\tilde\beta}{dL} = -\sinh(2\tilde\beta)\;}
$$
Derivation: from $\tanh\tilde\beta=e^{-2L}$,
$\operatorname{sech}^2\tilde\beta\,d\tilde\beta = -2e^{-2L}dL$, and $e^{-2L}=\tanh\tilde\beta$,
so $d\tilde\beta/dL = -2\tanh\tilde\beta\cosh^2\tilde\beta = -2\sinh\tilde\beta\cosh\tilde\beta
= -\sinh(2\tilde\beta)$. Hence $dL/d\tilde\beta = -1/\sinh(2\tilde\beta)$, and
$$
\langle s_x s_y\rangle_{\text{hex-parametric}}
\;\longleftrightarrow\;
-\frac{1}{\sinh(2\tilde\beta_{xy})}\,\langle s_i s_j\rangle_{\text{simp}} .
\tag{J}
$$
This factor $1/\sinh(2\tilde\beta)$ is the "Jacobian from dual coupling to simplicial
coupling" and multiplies every operator that (in [D]) is a $\partial/\partial\tilde\beta$
(equivalently $\partial/\partial\kappa$; see OPEN Q1) on a link.

## 3. Link (bond) operator on the simplicial lattice
Combine [D] (V.4),(V.6) -- the hex bilinear $\mathcal P_{xy}\leftrightarrow\partial_{\kappa_{xy}}$
-- with the proceedings' bond operator [P] (26) $E_{nm} = -\tfrac12\kappa_{nm}^{-1}s_is_j$
and the Jacobian (J). Define the **simplicial link operator** on the simplicial edge
$(i,j)$ that crosses dual link $k=(x,y)$ of face $y$:
$$
\boxed{\;E_k \;\equiv\; -\frac{1}{2\,\sinh(2\tilde\beta_k)}\;s_i s_j\;}
\tag{E}
$$
(sign/normalization to be fixed against [P] (26) and [D] (V.6), OPEN Q1/Q2). This is the
building block for both $T$ and $\varepsilon$.

## 4. The $\varepsilon$ operator on the face (intermediate result)
[D] (V.5),(V.7): $\mathcal I_x=\bar\psi_x\psi_x \leftrightarrow -2\partial_{\mu_x}-2$; the
continuum $\varepsilon(x)=\pi\bar\psi\psi$ [D](II.5) with self-contraction constant $C_\varepsilon$
[D](II.6). On the triangular lattice [P](25): $\varepsilon_n=\sum_{\langle i,j\rangle\ni n}s_is_j-2$.
Localized on **face $y$** (the object the trace [D](V.3) sums), the natural face energy density is
the symmetric combination of its three incident link operators:
$$
\boxed{\;\varepsilon^{\text{face}}(y) \;\equiv\; \sum_{k\in\partial y} E_k \;-\; C_\varepsilon^{\text{lat}}
\;=\; -\sum_{k\in\partial y}\frac{s_{i_k}s_{j_k}}{2\sinh(2\tilde\beta_k)} \;-\; C_\varepsilon^{\text{lat}}\;}
\tag{eps-face}
$$
with the additive constant $C_\varepsilon^{\text{lat}}$ (the "$-2$" of (25) / the divergent part
$C_\varepsilon$ of (II.6)) fixed by normal-ordering / the antipodal or short-distance condition
(OPEN Q3). This is the FIRST of the two exact-case $\varepsilon$ definitions; the second is the
existing vertex-$\varepsilon$ `SpinTri::eps` (sum of $s_x s_y$ over links at a primal vertex),
retained for comparison (OPEN Q3).

## 5. The EMT per face by projection with geodesic vectors
### 5.1 Continuum projection ([P] (20), $e'=e$)
$$
T_k(x) = -\tfrac12\,e_{k\mu}e_{k\nu}\,\bar\psi\,\sigma^\mu\partial^\nu\psi
       = e_{k\mu}e_{k\nu}\,T^{\mu\nu}(x),
$$
i.e. $T_k$ is $T^{\mu\nu}$ projected twice onto the edge unit vector $e_k$. On $S^2$ the
vierbein is $e^1_\mu=\partial_\mu\theta,\ e^2_\mu=\sin\theta\,\partial_\mu\phi$ ([D](II.23)),
and the geodesic edge vector has the $(\theta,\phi)$-frame components ([D](III.11))
$$
e^a_k = \cos\alpha_k\,e^a_\theta + \sin\alpha_k\,e^a_\phi = (\cos\alpha_k,\ \sin\alpha_k),
$$
with $\alpha_k$ the angle of the geodesic tangent of link $k$, **evaluated at the
intersection point of the simplicial link $\ell$ and the dual link $\ell^*$** (OPEN Q4).

### 5.2 Lattice form ([P] (21)) with the KW/Jacobian factors
$$
T_k(y) \simeq \frac{2\pi}{a}\,\frac{1}{|\ell^{\,\prime}_k|}
\Big[\,E_k \;-\; \tfrac12\big(\varepsilon^{\text{face}}_{n} + \varepsilon^{\text{face}}_{n+\hat k}\big)\Big],
$$
where $E_k$ is (E) and the $\varepsilon$ subtraction removes the trace piece so $T_k$ is the
traceless projection. ($a$ = lattice spacing [D](V.10); $|\ell'_k|$ the shifted-lattice edge
length [P].) The overall $2\pi/(a|\ell'_k|)$ and the $\varepsilon$ subtraction weights are to be
matched to [P](21) exactly (OPEN Q2).

### 5.3 Three links -> three components
Each face has three edges $k=1,2,3$ with angles $\alpha_1,\alpha_2,\alpha_3$. Writing
$T_k = e_{k\mu}e_{k\nu}T^{\mu\nu}$ with $e_k=(\cos\alpha_k,\sin\alpha_k)$ and $T^{\mu\nu}$
symmetric:
$$
T_k = \cos^2\!\alpha_k\,T_{11} + 2\cos\alpha_k\sin\alpha_k\,T_{12} + \sin^2\!\alpha_k\,T_{22}.
$$
This is a $3\times3$ linear system for $(T_{11},T_{12},T_{22})$:
$$
\begin{pmatrix}T_1\\T_2\\T_3\end{pmatrix}
=\underbrace{\begin{pmatrix}
\cos^2\alpha_1 & 2\cos\alpha_1\sin\alpha_1 & \sin^2\alpha_1\\
\cos^2\alpha_2 & 2\cos\alpha_2\sin\alpha_2 & \sin^2\alpha_2\\
\cos^2\alpha_3 & 2\cos\alpha_3\sin\alpha_3 & \sin^2\alpha_3
\end{pmatrix}}_{M(\alpha)}
\begin{pmatrix}T_{11}\\T_{12}\\T_{22}\end{pmatrix},
\qquad
\boxed{\;(T_{11},T_{12},T_{22})^{\mathsf T}=M(\alpha)^{-1}(T_1,T_2,T_3)^{\mathsf T}\;}
$$
so the three independent EMT components on the face are fixed linear combinations of the
three link operators $T_k$ (weights = rows of $M^{-1}$, per-face from the geometry).
Trace check: $T_{11}+T_{22}$ should reproduce $\Theta(y)\leftrightarrow 2\pi/A_y$ ([D](V.8),
spin-independent) -- a built-in consistency test. Equivalently, the holomorphic split
[P](22) $T_k=\tfrac12[\cos(\alpha'_k+\alpha^*_k)T(z)-\sin(\alpha'_k+\alpha^*_k)\tilde T(\bar z)]$
gives $T(z),\tilde T(\bar z)$ from any two independent links.

## 6. $\langle\sigma\sigma\varepsilon\rangle$ three-point (BOTH couplings)
Independent of the parametric-derivative machinery: place the two $\sigma$'s at fixed
antipodal **pole points** $x_N,x_S$ (a maximally separated, symmetric pair) and scan the
$\varepsilon$ insertion over faces/vertices $z$:
$$
\boxed{\;C_{\sigma\sigma\varepsilon}(z) = \big\langle\, s_{x_N}\,s_{x_S}\,\varepsilon(z)\,\big\rangle_{\text{conn}}\;}
$$
evaluated for exact AND affine. For the exact case $\varepsilon(z)$ can be either (eps-face)
or the vertex-$\varepsilon$; for affine use the vertex-$\varepsilon$ (bare spins). Storage:
$z$ over a fundamental-domain-reduced set (or, since $\sigma$'s are fixed, over the residual
symmetry stabilizing the pole pair). int-sum exactness applies (products of $\pm1$).

## 7. Final expressions (summary)
- Simplicial link operator: $E_k = -\dfrac{s_{i_k}s_{j_k}}{2\sinh(2\tilde\beta_k)}$  (E)
- Face energy density: $\varepsilon^{\text{face}}(y)=\sum_{k\in\partial y}E_k - C_\varepsilon^{\text{lat}}$ (eps-face)
- Face link-EMT: $T_k(y)=\dfrac{2\pi}{a|\ell'_k|}\big[E_k-\tfrac12(\varepsilon^{\text{face}}_n+\varepsilon^{\text{face}}_{n+\hat k})\big]$
- Components: $(T_{11},T_{12},T_{22})=M(\alpha)^{-1}(T_1,T_2,T_3)$, angles $\alpha_k$ from the
  geodesic vector at $\ell\cap\ell^*$.
- KW Jacobian everywhere: $d\tilde\beta/dL=-\sinh(2\tilde\beta)$.

## 8. OPEN QUESTIONS (please confirm before I finalize)
- **Q1 (derivative variable / prefactor).** In [D] (V.6)/(V.7) the operators are
  $\partial/\partial\kappa_{xy}$ and $\partial/\partial\mu_x$ with $\kappa,\mu$ the FERMION
  couplings ([D] III.2). Is the intended chain fermion $\kappa\to$ hex $\tilde\beta\to$
  simplicial $L$, or should I read $\partial/\partial\kappa_{xy}$ directly as
  $\partial/\partial\tilde\beta_{xy}$ (then apply (J))? This fixes whether the extra factor is
  exactly $1/\sinh(2\tilde\beta)$ or carries an additional $\kappa(\tilde\beta)$ Jacobian and
  the $A_y$ / $\kappa_{y,y+\hat\imath}$ prefactors of (V.3).
- **Q2 (proceedings <-> our lattice).** In [P] (26) $E_{nm}=-\tfrac12\kappa_{nm}^{-1}s_is_j$ and
  (25) $\varepsilon_n=\sum s_is_j-2$ are on the proceedings' triangular lattice with coupling
  $\kappa_{nm}$. Does $\kappa_{nm}$ there correspond to our simplicial $L_{ij}$, the hex
  $\tilde\beta$, or $\tanh\tilde\beta$? This sets the $1/\kappa$ vs $1/\sinh(2\tilde\beta)$ form
  in (E) and the $2\pi/(a|\ell'_k|)$ normalization in (21).
- **Q3 (two $\varepsilon$ definitions + constant).** Confirm the two exact-case $\varepsilon$'s
  are (a) face-$\varepsilon$ (eps-face) and (b) the existing vertex-$\varepsilon$
  `SpinTri::eps`. How do you want $C_\varepsilon^{\text{lat}}$ fixed -- the "$-2$" of (25),
  normal-ordering, or the antipodal/short-distance renormalization used for $\sigma\sigma$?
- **Q4 (geodesic vector at $\ell\cap\ell^*$).** Confirm $\alpha_k$ is the angle of the geodesic
  tangent of the SIMPLICIAL link $\ell_k$ (not the dual $\ell^*_k$), in the local $(\theta,\phi)$
  frame at the $\ell\cap\ell^*$ crossing, and that $e'=e$ means both projection legs use that
  same vector. For [P](22) I also need $\alpha^*_k$ (dual-edge angle) -- same crossing point?
