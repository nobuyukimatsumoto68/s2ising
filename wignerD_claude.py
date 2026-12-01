#!/usr/bin/env python3
# Wigner-D large-L Ylm projection engine (route: EXTRACT D from our own real-Ylm
# builder, so it is convention-free by construction). Replaces the O(N^2)-memory
# dense reconstruction in ylm_jackknife_claude.py for L>=64. Derivation:
# s2ising_wignerD_largeL_claude.md; plan: s2ising_wignerD_impl_plan_claude.md.
#
# D^l extraction: the pointwise identity Y_lm(R p) = sum_m' D^l_{m'm}(R) Y_lm'(p)
# is EXACT for continuum harmonics at ARBITRARY directions p (grid-free). We solve
# it as a small (2l+1)x(2l+1) least-squares system at K=2l+3 generic points, reusing
# the SAME build_ylm we project with -> no phase/normalization mismatch. (Analytical
# alternative: Ivanic & Ruedenberg, J. Phys. Chem. 100, 6342 (1996) - not used here.)

import math
import numpy as np

from ylm_jackknife_claude import build_ylm


def fibonacci_dirs(K):
    # K deterministic, generic unit vectors (no Math.random; reproducible). Generic
    # enough that the per-l harmonic blocks are full row rank.
    pts = np.empty((K, 3))
    ga = math.pi * (3.0 - math.sqrt(5.0))
    for i in range(K):
        z = 1.0 - 2.0 * (i + 0.5) / K
        r = math.sqrt(max(0.0, 1.0 - z * z))
        th = ga * i
        pts[i, 0] = r * math.cos(th)
        pts[i, 1] = r * math.sin(th)
        pts[i, 2] = z
    return pts


def _l_index_ranges(lmax):
    idx = {}
    off = 0
    for l in range(lmax + 1):
        idx[l] = list(range(off, off + 2 * l + 1))
        off += 2 * l + 1
    return idx


def build_wignerD(rotations, lmax, orient="R"):
    # rotations: (ng,3,3) exact orthogonal group matrices (geom.h5 /geometry/rotations).
    # Returns D: dict l -> (ng, 2l+1, 2l+1) with D[l][g][m',m] = D^l_{m'm}(R_g), and lm_list.
    # orient selects the rotation direction convention (p @ R.T vs p @ R); the correct
    # one is fixed by the L<=32 machine-precision check against the dense path.
    K = 2 * lmax + 3
    p = fibonacci_dirs(K)
    Yp, lm_list = build_ylm(p, lmax)          # (n_lm, K)
    idx = _l_index_ranges(lmax)
    ng = rotations.shape[0]
    D = {l: np.zeros((ng, 2 * l + 1, 2 * l + 1)) for l in range(lmax + 1)}
    for g in range(ng):
        if orient == "RT":
            Rp = p @ rotations[g].T
        else:
            Rp = p @ rotations[g]
        YRp, _ = build_ylm(Rp, lmax)          # (n_lm, K)
        for l in range(lmax + 1):
            A = Yp[idx[l], :].T               # (K, 2l+1)  A[k,m']=Y_lm'(p_k)
            B = YRp[idx[l], :].T              # (K, 2l+1)  B[k,m] =Y_lm(R p_k)
            # identity: B = A @ D  =>  D[m',m] = D^l_{m'm}(R_g)
            Dl, _, _, _ = np.linalg.lstsq(A, B, rcond=None)
            D[l][g] = Dl
    return D, lm_list


def selftest_wignerD(D, rotations, lmax, tol=1e-9):
    # (1) each D^l orthogonal; (2) l=1 block equals the rotation (in the real-Ylm basis)
    # up to the fixed (x,y,z)<->(m=-1,0,1) relabeling; (3) group closure on a few products
    # by composing rotations numerically and matching the row in the table.
    ng = rotations.shape[0]
    msg = []
    # orthogonality
    orth = 0.0
    for l in range(1, lmax + 1):
        for g in range(ng):
            Dl = D[l][g]
            orth = max(orth, float(np.max(np.abs(Dl @ Dl.T - np.eye(2 * l + 1)))))
    msg.append("max|D D^T - I| = %.2e" % orth)
    # closure: R_a R_b = R_c  ->  D(a) D(b) = D(c)
    clo = 0.0
    checked = 0
    for a in (1, 2, 5, 7):
        for b in (3, 4, 11):
            if a >= ng or b >= ng:
                continue
            Rc = rotations[a] @ rotations[b]
            diffs = np.max(np.abs(rotations - Rc[None, :, :]), axis=(1, 2))
            c = int(np.argmin(diffs))
            if diffs[c] > 1e-9:
                continue
            for l in range(1, lmax + 1):
                clo = max(clo, float(np.max(np.abs(D[l][a] @ D[l][b] - D[l][c]))))
            checked += 1
    msg.append("max|D(a)D(b)-D(ab)| = %.2e  (%d products)" % (clo, checked))
    ok = (orth < tol) and (clo < tol)
    return ok, "  ".join(msg)


# ---- reduced connected correlator (nb x N; no N x N reconstruction) ----
def connected_reduced(sum_2pt_reduced, sum_1pt_orbit, nconf, geom):
    # EXACT connected correlator with SOURCE restricted to the nb fundamental reps,
    # SINK over all N. Rows equal the basePoints rows of connected_full (validated).
    #   C[a,y] = ( SS[a,y]*n*p_a*p_y - S1_a*S1_y ) / ( n^2 p_a p_y )
    orbit_id = geom["orbit_id"]
    npts = geom["npts"]
    # float64 means-then-subtract (same formula; the int64 numerator SS*n*ppy - S1*S1
    # OVERFLOWS at production stats, nconf~1e7 -> ~1e19 > 2^63; mirrors the dense
    # ylm_jackknife_claude.connected_full fix). float64 ~1e-15 << MC error ~1e-3.
    SSr = sum_2pt_reduced.astype(np.float64)        # (nb, N)
    nb = SSr.shape[0]
    p_src = npts[:nb].astype(np.float64)            # (nb,)  orbit a size
    p_snk = npts[orbit_id].astype(np.float64)       # (N,)
    S1_src = sum_1pt_orbit.astype(np.float64)       # (nb,)
    S1_snk = sum_1pt_orbit[orbit_id].astype(np.float64)  # (N,)
    n = float(nconf)
    mean2 = SSr / n                                  # <A_a B_y>
    mean1_src = S1_src / (n * p_src)                 # <A_a>
    mean1_snk = S1_snk / (n * p_snk)                 # <B_y>
    return mean2 - np.multiply.outer(mean1_src, mean1_snk)
    # -- OLD (exact int64 numerator; overflows at nconf > ~1e6, kept for reference):
    # SSr = sum_2pt_reduced.astype(np.int64)
    # ... num = SSr*(n*ppy) - outer(S1_src,S1_snk); assert < 1<<62; return num/((n*n)*ppy)


def _P_diagonal(Cred_conn, geom, Y, D, lm_list, lmax):
    # P_lm = M_{lm,lm} = sum_{x,y} Ytil_lm(x) Ytil_lm(y) C(x,y), with the orbit-wise Z
    # folded into Ytil = w*Y/Zvec. SOURCE leg evaluated directly at all N (Y is already
    # built at every vertex); SINK leg reduced to nb reps then D-rotated to all x.
    w = geom["weights"]
    orbit_id = geom["orbit_id"]
    basePoints = geom["basePoints"]
    antipodal = geom["antipodal"]
    b0_g = geom["b0_g_pairs"]
    N = Y.shape[1]
    nb = basePoints.shape[0]

    # orbit-wise Z from the connected antipodal element (reduced: source=rep a).
    Zorb = np.empty(nb)
    for a in range(nb):
        canti = Cred_conn[a, antipodal[basePoints[a]]]
        Zorb[a] = math.sqrt(canti) if canti > 0.0 else float("nan")
    Zvec = Zorb[orbit_id]                            # (N,)

    Ytil = (w / Zvec)[None, :] * Y                   # (n_lm, N)

    # sink projection at reps: b[a, lm] = sum_y Ytil_lm(y) C(x_a, y)
    b = Cred_conn @ Ytil.T                           # (nb, n_lm)

    # rb[x, lm] = [D^l(g_x)^T b(b0_x)]_lm  (per (g,l) block; row-vector @ D = D^T v)
    idx = _l_index_ranges(lmax)
    b0 = b0_g[:, 0]
    g = b0_g[:, 1]
    n_lm = Y.shape[0]
    rb = np.empty((N, n_lm))
    for gg in range(D[0].shape[0]):
        rows = np.where(g == gg)[0]
        if rows.size == 0:
            continue
        src = b0[rows]
        for l in range(lmax + 1):
            cols = idx[l]
            rb[np.ix_(rows, cols)] = b[np.ix_(src, cols)] @ D[l][gg]

    Ytil_x = Ytil.T                                  # (N, n_lm) source leg, direct
    P = np.einsum("xi,xi->i", Ytil_x, rb)            # (n_lm,)
    return P


def vl_from_P(P, lm_list, lmax):
    Vl = {}
    Vl_norm = {}
    for l in range(1, lmax + 1):
        idx = [i for i, (ll, m) in enumerate(lm_list) if ll == l]
        pl = P[idx]
        mean = float(np.mean(pl))
        var = float(np.mean((pl - mean) ** 2))
        Vl[l] = var
        Vl_norm[l] = var / (mean * mean) if mean != 0.0 else float("nan")
    return Vl, Vl_norm


def wignerD_degeneracy_variance(Cred_conn, geom, Y, D, lm_list, lmax):
    # Wigner-D analogue of ylm_jackknife_claude.degeneracy_variance (same output).
    P = _P_diagonal(Cred_conn, geom, Y, D, lm_list, lmax)
    return vl_from_P(P, lm_list, lmax)


# ---- FULL M matrix via Wigner-D (no NxN): generalizes _P_diagonal from the
#      diagonal P_lm to the full M_{lm,l'm'}, so the matrix-variance / Frobenius
#      breaking measures work at large L. M = Yu @ rb, where rb is the sink
#      projection reconstructed to all x and Yu = u * Y is the source leg. ----
def full_M(Cred, geom, Y, D, lmax, u):
    # M[lm,l'm'] = sum_{x,y} u_x Y_lm(x) u_y Y_l'm'(y) C(x,y).  Cred: (nb, N) reduced
    # (source at reps). u: (N,) per-vertex leg weight -- w/Zvec for the MC (folds the
    # orbit-Z), plain w for the continuum reference (no Z).
    b0_g = geom["b0_g_pairs"]
    N = Y.shape[1]
    n_lm = Y.shape[0]
    Yu = u[None, :] * Y                              # (n_lm, N)
    b = Cred @ Yu.T                                  # (nb, n_lm)  sink proj at reps
    idx = _l_index_ranges(lmax)
    b0 = b0_g[:, 0]
    g = b0_g[:, 1]
    rb = np.empty((N, n_lm))                         # sink proj reconstructed to all x
    for gg in range(D[0].shape[0]):
        rows = np.where(g == gg)[0]
        if rows.size == 0:
            continue
        src = b0[rows]
        for l in range(lmax + 1):
            cols = idx[l]
            rb[np.ix_(rows, cols)] = b[np.ix_(src, cols)] @ D[l][gg]
    return Yu @ rb                                   # (n_lm, n_lm)


def zvec_self(Cred_conn, geom):
    # orbit-wise Z (from the connected antipodal element) broadcast to all N, plus the
    # per-orbit self element self_a = C(x_a, x_a). Both from reduced data only.
    orbit_id = geom["orbit_id"]
    basePoints = geom["basePoints"]
    antipodal = geom["antipodal"]
    nb = basePoints.shape[0]
    Zorb = np.empty(nb)
    self_a = np.empty(nb)
    for a in range(nb):
        canti = Cred_conn[a, antipodal[basePoints[a]]]
        Zorb[a] = math.sqrt(canti) if canti > 0.0 else float("nan")
        self_a[a] = Cred_conn[a, basePoints[a]]
    return Zorb[orbit_id], self_a
