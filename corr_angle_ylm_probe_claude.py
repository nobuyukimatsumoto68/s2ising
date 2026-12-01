#!/usr/bin/env python3
# Probe the ss-correlator on prod data, two views (user request 2026-07-27):
#  (1) orbit-Z-renormalized C vs INNER ANGLE theta=arccos(x.y): does it collapse to one
#      curve, and does it depend on the source location in the fundamental domain?
#  (2) Ylm-projected block M^(l)_{mm'}=<a_lm a_lm'>: m-dependence (diagonal), CROSS-m
#      (off-diagonal), and the frame-independent eigenvalue splitting (see
#      s2ising_crossm_ylm_claude.md). l<=2 must be ~degenerate; l>=3 splits (I_h irreps).
# Full-sample (all bins summed); dense NxN (L16/L32 only). Uses ylm_jackknife machinery.
#
# Usage: python3 corr_angle_ylm_probe_claude.py <ens_dir> [--lmax=6] [--tag=NAME]

import sys
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import ylm_jackknife_claude as yj


def load_summed(ens):
    import h5py
    geom = yj.load_geom(ens + "/geom.h5")
    with h5py.File(ens + "/corr_s0.h5", "r") as f:
        ss = f["/corr/ss_corr"][:].astype(np.int64).sum(axis=0)   # (nb,N)
        s1 = f["/corr/s1"][:].astype(np.int64).sum(axis=0)        # (nb,)
        nconf = int(f["/corr/nconf"][:].sum())
    return geom, ss, s1, nconf


def orbitZ_renorm(Cfull, geom):
    orbit_id = geom["orbit_id"]
    bp = geom["basePoints"]
    anti = geom["antipodal"]
    nb = bp.shape[0]
    Z = np.empty(nb)
    for a in range(nb):
        c = Cfull[bp[a], anti[bp[a]]]
        Z[a] = math.sqrt(c) if c > 0 else float("nan")
    Zv = Z[orbit_id]
    return Cfull / np.outer(Zv, Zv), Z


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    lmax = 6
    tag = None
    for o in sys.argv[1:]:
        if o.startswith("--lmax="):
            lmax = int(o.split("=")[1])
        if o.startswith("--tag="):
            tag = o.split("=")[1]
    ens = args[0]
    if tag is None:
        tag = ens.rstrip("/").split("/")[-1].replace("ens_", "")

    geom, ss, s1, nconf = load_summed(ens)
    N = geom["N"]
    L = geom["L"]
    v = geom["vertices"]
    bp = geom["basePoints"]
    baseTypes = geom.get("baseTypes")
    print("# %s  L=%d N=%d nb=%d nconf=%d" % (tag, L, N, bp.shape[0], nconf))

    Cfull = yj.connected_full(ss, s1, nconf, geom)
    Cren, Z = orbitZ_renorm(Cfull, geom)

    # ---------- (1) C_ren vs inner angle ----------
    # cos(theta) = xhat . yhat ; sources = fundamental-domain reps (rows bp).
    cosang = np.clip(v[bp] @ v.T, -1.0, 1.0)          # (nb, N)
    theta = np.degrees(np.arccos(cosang))              # (nb, N) degrees
    Csrc = Cren[bp, :]                                 # (nb, N) source-in-fund rows

    plt.figure(figsize=(7, 5))
    # all (source,sink) pairs as a light cloud -> the "band". log-log: mask theta>0 (drop self)
    # and C_ren>0.
    th_all = theta.ravel()
    cv_all = Csrc.ravel()
    pos = (th_all > 1e-6) & (cv_all > 0)
    plt.plot(th_all[pos], cv_all[pos], ".", ms=1.2, color="0.75", alpha=0.5,
             label="all sources (cloud)")
    # 3 representative sources highlighted (distinct color+marker for colorblind)
    nb = bp.shape[0]
    pick = [0, nb // 2, nb - 1]
    styles = [("tab:blue", "o"), ("tab:red", "s"), ("tab:green", "^")]
    for (a, (col, mk)) in zip(pick, styles):
        order = np.argsort(theta[a])
        th = theta[a][order]
        cv = Csrc[a][order]
        keep = (th > 1e-6) & (cv > 0)
        lab = "source %d" % a
        if baseTypes is not None:
            lab += " (type %d)" % int(baseTypes[a])
        plt.plot(th[keep], cv[keep], mk, color=col, ms=4, mfc="none", lw=1.0, label=lab)
    plt.xlabel("inner (geodesic) angle  theta  [deg]")
    plt.ylabel("orbit-Z renormalized  C_ren(x,y)")
    plt.title("(1) %s  L=%d : C_ren vs inner angle (log-log)" % (tag, L))
    plt.legend(fontsize=8, loc="best")
    plt.xscale("log")
    plt.yscale("log")
    plt.grid(alpha=0.3, which="both")
    f1 = "figures/fig_corr_angle_%s_claude.png" % tag
    plt.tight_layout()
    plt.savefig(f1, dpi=130)
    plt.close()
    print("# wrote", f1)

    # quantify collapse: bin by theta, report the RMS spread across sources within each bin
    edges = np.linspace(0, 180, 37)
    which = np.digitize(theta.ravel(), edges)
    vals = Csrc.ravel()
    spread = []
    for b in range(1, len(edges)):
        m = which == b
        if m.sum() > 5:
            spread.append(np.std(vals[m]))
    print("# (1) median within-angle-bin scatter of C_ren = %.3e (0 => perfect collapse)"
          % float(np.median(spread)))

    # ---------- (2) Ylm block M^(l) ----------
    Y, lm_list = yj.build_ylm(v, lmax)
    Yw = Y * geom["weights"][None, :]
    M = Yw @ Cren @ Yw.T                                # (n_lm, n_lm)
    idx = {}
    off = 0
    for l in range(lmax + 1):
        idx[l] = list(range(off, off + 2 * l + 1))
        off += 2 * l + 1

    # (2a) diagonal P_lm vs m per l -- the "m-dependent fluctuation"
    plt.figure(figsize=(7, 5))
    cols = plt.cm.viridis(np.linspace(0, 0.9, lmax))
    mk = ["o", "s", "^", "D", "v", "P"]
    for l in range(1, lmax + 1):
        P = np.diag(M)[idx[l]]
        ms = np.arange(-l, l + 1)
        plt.plot(ms, P / P.mean(), mk[(l - 1) % len(mk)], color=cols[l - 1],
                 mfc="none", label="l=%d" % l)
    plt.axhline(1.0, color="0.5", lw=0.8, ls="--")
    plt.xlabel("m")
    plt.ylabel("diagonal  M^(l)_mm / mean_m  (=1 if degenerate)")
    plt.title("(2a) %s L=%d : m-dependence of the diagonal (V_l)" % (tag, L))
    plt.legend(fontsize=8, ncol=2)
    plt.grid(alpha=0.3)
    f2 = "figures/fig_Ml_diag_%s_claude.png" % tag
    plt.tight_layout()
    plt.savefig(f2, dpi=130)
    plt.close()
    print("# wrote", f2)

    # (2b) MATRIX VARIANCE of M^(l) (user 2026-07-27): basis-independent breaking measure
    #   matvar_l = <M^2> - <M>^2 = (1/n) tr(M^2) - ((1/n) tr M)^2 = Var(eigenvalues) >= 0
    #   (n=2l+1; the un-normalized tr(M^2)-(trM)^2 = -sum_{i!=j} lam_i lam_j < 0). It equals
    #   the DIAGONAL m-variance PLUS the cross-m off-diagonal, and is 0 iff M ~ I (SO(3)).
    #   relvar_l = matvar_l / <M>^2 is scale-free (invariant under M -> cM).
    plt.figure(figsize=(7, 5))
    print("# (2) per-l: matvar(abs)  relvar(=matvar/<M>^2)  Vl(diag,rel)  crossm_frac")
    for l in range(1, lmax + 1):
        n = 2 * l + 1
        Ml = M[np.ix_(idx[l], idx[l])]
        Ml = 0.5 * (Ml + Ml.T)
        t1 = np.trace(Ml)
        t2 = np.trace(Ml @ Ml)
        mean = t1 / n
        matvar = t2 / n - mean * mean                       # Var(eigenvalues) >= 0
        relvar = matvar / (mean * mean) if mean != 0 else float("nan")
        d = np.diag(Ml)
        Vl = np.var(d) / (d.mean() ** 2) if d.mean() != 0 else float("nan")
        tl = Ml - mean * np.eye(n)
        sstot = np.sum(tl ** 2)
        offfrac = (sstot - np.sum(np.diag(tl) ** 2)) / sstot if sstot > 0 else 0.0
        print("MATVAR %s l=%d  matvar=%.6e  relvar=%.6e  Vl=%.6e  crossm_frac=%.3f"
              % (tag, l, matvar, relvar, Vl, offfrac))
        w = np.linalg.eigvalsh(Ml)
        plt.plot(np.full(n, l), w / mean, "o", mfc="none", color=cols[l - 1], ms=6)
    plt.axhline(1.0, color="0.5", lw=0.8, ls="--")
    plt.xlabel("l")
    plt.ylabel("eigenvalues of M^(l) / mean  (all=1 iff SO(3) exact)")
    plt.title("(2b) %s L=%d : M^(l) eigenvalues (matrix-variance breaking)" % (tag, L))
    plt.grid(alpha=0.3)
    f3 = "figures/fig_Ml_eigen_%s_claude.png" % tag
    plt.tight_layout()
    plt.savefig(f3, dpi=130)
    plt.close()
    print("# wrote", f3)

    # (2c) cross-m: heatmap of the TRACELESS part (M^(3) - <M>I), scaled to its own
    # magnitude so both diagonal m-variance and off-diagonal cross-m are visible (the raw
    # block is swamped by the isotropic ~1 diagonal).
    l = 3
    Ml = M[np.ix_(idx[l], idx[l])]
    Ml = 0.5 * (Ml + Ml.T)
    mean = np.trace(Ml) / (2 * l + 1)
    Tl = (Ml - mean * np.eye(2 * l + 1)) / mean       # traceless, in units of the isotropic C_l
    sc = np.abs(Tl).max()
    plt.figure(figsize=(5.5, 4.6))
    im = plt.imshow(Tl, cmap="RdBu_r", vmin=-sc, vmax=sc,
                    extent=[-l - 0.5, l + 0.5, l + 0.5, -l - 0.5])
    plt.colorbar(im, label="(M^(3)-<M>I)_mm' / <M>   [diag=V_l, off=cross-m]")
    plt.xlabel("m'")
    plt.ylabel("m")
    plt.title("(2c) %s L=%d : M^(3) traceless part" % (tag, L))
    f4 = "figures/fig_Ml3_heatmap_%s_claude.png" % tag
    plt.tight_layout()
    plt.savefig(f4, dpi=130)
    plt.close()
    print("# wrote", f4)


if __name__ == "__main__":
    sys.exit(main())
