#!/usr/bin/env python3
# (1) with jackknife errors (user 2026-07-27): orbit-Z-renormalized ss-correlator vs inner
# angle, log-log, with delete-1 jackknife error BANDS on the highlighted sources so the
# source-to-source spread (rotational-symmetry breaking) can be compared to the statistical
# error. Uses the REDUCED connected correlator (nb x N; source rows only) -> cheap jackknife.
#
# Usage: python3 corr_angle_jackknife_claude.py <ens_dir> [--tag=NAME] [--outdir=figures]

import sys
import os
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import ylm_jackknife_claude as yj
from wignerD_claude import connected_reduced


def reduced_Cren(ss_sum, s1_sum, nconf, geom):
    # reduced connected correlator (nb,N), then orbit-Z renormalized (antipodal -> 1).
    Cred = connected_reduced(ss_sum, s1_sum, nconf, geom)      # (nb, N)
    bp = geom["basePoints"]
    anti = geom["antipodal"]
    orbit_id = geom["orbit_id"]
    nb = bp.shape[0]
    Z = np.empty(nb)
    for a in range(nb):
        c = Cred[a, anti[bp[a]]]
        Z[a] = math.sqrt(c) if c > 0 else float("nan")
    # Cren[a, y] = Cred[a,y] / (Z[a] * Z[orbit(y)])
    return Cred / (Z[:, None] * Z[orbit_id][None, :]), Z


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    tag = None
    outdir = "figures"
    for o in sys.argv[1:]:
        if o.startswith("--tag="):
            tag = o.split("=")[1]
        if o.startswith("--outdir="):
            outdir = o.split("=")[1]
    ens = args[0]
    if tag is None:
        tag = ens.rstrip("/").split("/")[-1].replace("ens_", "")
    if not os.path.isdir(outdir):
        print("ERROR: outdir '%s' not a directory" % outdir)
        return 1

    import h5py
    geom = yj.load_geom(ens + "/geom.h5")
    with h5py.File(ens + "/corr_s0.h5", "r") as f:
        ss = f["/corr/ss_corr"][:].astype(np.int64)      # (nbin,nb,N)
        s1 = f["/corr/s1"][:].astype(np.int64)
        nc = f["/corr/nconf"][:].astype(np.int64)
    nbin = ss.shape[0]
    v = geom["vertices"]
    bp = geom["basePoints"]
    baseTypes = geom.get("baseTypes")
    L = geom["L"]

    tot_ss = ss.sum(0)
    tot_s1 = s1.sum(0)
    tot_n = int(nc.sum())
    Cren_full, _ = reduced_Cren(tot_ss, tot_s1, tot_n, geom)    # (nb, N) full sample

    # delete-1 jackknife -> error on Cren for every (source rep a, sink y)
    acc = np.zeros_like(Cren_full)
    acc2 = np.zeros_like(Cren_full)
    for i in range(nbin):
        Ci, _ = reduced_Cren(tot_ss - ss[i], tot_s1 - s1[i], tot_n - int(nc[i]), geom)
        acc += Ci
        acc2 += Ci * Ci
    mean_j = acc / nbin
    var_j = (nbin - 1) / nbin * (acc2 - nbin * mean_j * mean_j)
    err = np.sqrt(np.maximum(var_j, 0.0))                       # (nb, N) jackknife error

    cosang = np.clip(v[bp] @ v.T, -1.0, 1.0)                    # (nb, N)
    theta = np.degrees(np.arccos(cosang))

    plt.figure(figsize=(7.5, 5.2))
    # cloud: all sources (full sample), light
    th_all = theta.ravel()
    cv_all = Cren_full.ravel()
    pos = (th_all > 0.5) & (cv_all > 0)
    plt.plot(th_all[pos], cv_all[pos], ".", ms=1.0, color="0.8", alpha=0.4,
             label="all sources (cloud)")
    # 3 representative sources with jackknife error BANDS
    nb = bp.shape[0]
    pick = [0, nb // 2, nb - 1]
    styles = [("tab:blue", "o"), ("tab:red", "s"), ("tab:green", "^")]
    for (a, (col, mk)) in zip(pick, styles):
        order = np.argsort(theta[a])
        th = theta[a][order]
        c = Cren_full[a][order]
        e = err[a][order]
        keep = (th > 0.5) & (c > 0)
        th, c, e = th[keep], c[keep], e[keep]
        lab = "source %d" % a
        if baseTypes is not None:
            lab += " (type %d)" % int(baseTypes[a])
        plt.fill_between(th, np.maximum(c - e, 1e-12), c + e, color=col, alpha=0.25)
        plt.plot(th, c, mk, color=col, ms=3.5, mfc="none", lw=0.8, label=lab)
    # analytic continuum CFT curve: C(theta) = [sin(theta/2)]^{-2Delta}, 2Delta_sigma=1/4,
    # normalized to 1 at the antipode (theta=pi). This is EXACT on S^2 (conformal symmetry
    # fixes the 2-pt function; no finite-volume correction) -> the lattice must converge to it.
    th_line = np.geomspace(2.0, 180.0, 400)
    cont = np.sin(np.radians(th_line) / 2.0) ** (-0.25)
    plt.plot(th_line, cont, "k--", lw=1.8, label="continuum  sin(th/2)^(-1/4)  [2Delta=1/4]")
    # also the -1/8 exponent (2Delta=1/8, i.e. Delta=1/16 the chiral weight) for comparison:
    # the measured effective exponent (~0.12-0.16) is closer to this than to 1/4.
    cont8 = np.sin(np.radians(th_line) / 2.0) ** (-0.125)
    plt.plot(th_line, cont8, ":", color="purple", lw=1.8, label="sin(th/2)^(-1/8)  [2Delta=1/8]")
    plt.xscale("log")
    plt.yscale("log")
    thmin = float(th_all[pos].min())
    plt.xlim(0.8 * thmin, 200.0)          # start at the lattice-spacing floor (no data below)
    plt.xlabel("inner (geodesic) angle  theta  [deg]")
    plt.ylabel("orbit-Z renormalized  C_ren(x,y)")
    plt.title("(1) %s L=%d : C_ren vs inner angle (log-log, jackknife bands)" % (tag, L))
    plt.legend(fontsize=8, loc="best")
    plt.grid(alpha=0.3, which="both")
    f1 = "%s/fig_corr_angle_%s_claude.png" % (outdir, tag)
    plt.tight_layout()
    plt.savefig(f1, dpi=130)
    plt.close()
    print("# wrote", f1)

    # quantify: median jackknife error and median source-spread within angle bins ->
    # is the source-dependence resolved above the statistical error?
    edges = np.geomspace(1.0, 180.0, 25)
    tid = np.digitize(theta.ravel(), edges)
    cflat = Cren_full.ravel()
    eflat = err.ravel()
    print("# angle[deg]   <C_ren>   src-spread   <jk err>   spread/err")
    for b in range(1, len(edges)):
        m = (tid == b) & (theta.ravel() > 1e-6)
        if m.sum() > 20:
            spread = np.std(cflat[m])
            merr = np.median(eflat[m])
            print("  %7.1f   %.4e  %.3e  %.3e   %.2f"
                  % (0.5 * (edges[b - 1] + edges[b]), np.mean(cflat[m]), spread, merr,
                     spread / merr if merr > 0 else float("nan")))
    return 0


if __name__ == "__main__":
    sys.exit(main())
