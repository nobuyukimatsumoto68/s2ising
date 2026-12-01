#!/usr/bin/env python3
# S/N table of four rotational-breaking measures (see s2ising_breaking_measures_claude.md):
#   (1) diagonal degeneracy variance   (2) matrix variance
#   (3) traceless Frobenius            (4) continuum-difference Frobenius ||M - M_ex||_F
# Rows = ensembles (geom x coupling), columns = measures, cells = per-l S/N (slash-separated).
# Reuses the overflow-fixed primitives in ylm_jackknife_claude.py.
#
# Usage: python3 breaking_sn_table_claude.py [L=16]

import sys
import glob
import math
import numpy as np

import ylm_jackknife_claude as yj
import wignerD_claude as wd

DELTA2 = 0.25   # 2*Delta_sigma


def cren_from_sums(ss_sum, s1_sum, nconf, geom):
    # connected sigma-sigma -> orbit-Z renorm (antipodal = 1)
    Cfull = yj.connected_full(ss_sum, s1_sum, nconf, geom)
    orbit_id = geom["orbit_id"]
    basePoints = geom["basePoints"]
    antipodal = geom["antipodal"]
    nb = basePoints.shape[0]
    Zorb = np.empty(nb)
    for a in range(nb):
        anti = antipodal[basePoints[a]]
        canti = Cfull[basePoints[a], anti]
        Zorb[a] = math.sqrt(canti) if canti > 0.0 else float("nan")
    Zvec = Zorb[orbit_id]
    return Cfull / np.outer(Zvec, Zvec)


def block_measures(M, Mdiff, idx):
    # returns (diagvar, matvar, tl_frob, ex_frob) for one l-block
    Ml = M[np.ix_(idx, idx)]
    n = len(idx)
    d = np.diag(Ml)
    tr = float(np.trace(Ml))
    tr2 = float(np.trace(Ml @ Ml))
    diagvar = float(np.mean(d * d) - np.mean(d) ** 2)
    matvar = tr2 / n - (tr / n) ** 2
    tlfrob = math.sqrt(max(tr2 - tr * tr / n, 0.0))
    Md = Mdiff[np.ix_(idx, idx)]
    exfrob = math.sqrt(float(np.sum(Md * Md)))
    return diagvar, matvar, tlfrob, exfrob


def analyze(ss_sum, s1_sum, nconf, geom, Yw, cont_proj, lblocks):
    # cont_proj = Yw @ cont_offdiag @ Yw.T is FIXED (precomputed once). Using
    #   Mdiff = Yw (Cren - diag(Cren) - cont) Yw^T = M - (Yw*diag(Cren)) Yw^T - cont_proj
    # avoids a second NxN matmul and the Delta NxN copy per jackknife sample.
    Cren = cren_from_sums(ss_sum, s1_sum, nconf, geom)
    M = Yw @ Cren @ Yw.T
    dvec = np.diag(Cren)              # MC self term (dropped from the difference)
    diagterm = (Yw * dvec) @ Yw.T
    Mdiff = M - diagterm - cont_proj
    out = {}
    for l, idx in lblocks.items():
        out[l] = block_measures(M, Mdiff, idx)
    return out


def analyze_wd(ss_sum, s1_sum, nconf, geom, Y, Yw, D, lmax, M_ex, orbit_id, lblocks):
    # Wigner-D backend: full M via the reduced (nb x N) path, no N x N. M_ex is the
    # fixed continuum projection (precomputed once). Validated == dense (1e-13) at L32
    # via validate_wignerD_claude.py.
    w = geom["weights"]
    Cred = wd.connected_reduced(ss_sum, s1_sum, nconf, geom)
    Zvec, self_a = wd.zvec_self(Cred, geom)
    M = wd.full_M(Cred, geom, Y, D, lmax, w / Zvec)
    dvec = self_a[orbit_id] / (Zvec * Zvec)
    Mdiff = M - (Yw * dvec) @ Yw.T - M_ex
    out = {}
    for l, idx in lblocks.items():
        out[l] = block_measures(M, Mdiff, idx)
    return out


def build_cont_reduced(geom, Y):
    # continuum [sin(theta/2)]^{-2Delta} from each fundamental rep to all N sinks,
    # self element zeroed (nb x N; feasible at every L, unlike the dense N x N).
    Vh = geom["vertices"] / np.linalg.norm(geom["vertices"], axis=1, keepdims=True)
    bp = geom["basePoints"].astype(int)
    cont_red = np.empty((len(bp), Y.shape[1]))
    for a in range(len(bp)):
        sa = np.sqrt(0.5 * (1.0 - np.clip(Vh[bp[a]] @ Vh.T, -1.0, 1.0)))
        sa[bp[a]] = 1.0
        cont_red[a] = sa ** (-DELTA2)
        cont_red[a, bp[a]] = 0.0
    return cont_red


def rebin(a, target):
    # sum consecutive bins into ~target super-bins (bins are independent, so this
    # leaves the jackknife error unchanged while cutting the sample count). Trims the
    # remainder. a shape [nbin, ...].
    nb = a.shape[0]
    if nb <= target:
        return a
    g = nb // target
    ntrim = (nb // g) * g
    a = a[:ntrim]
    return a.reshape(ntrim // g, g, *a.shape[1:]).sum(axis=1)


def sn_ensemble(geom_file, corr_files, lmax, ls, target_bins=100, method="auto"):
    geom = yj.load_geom(geom_file)
    bins_ss, bins_ee, bins_s1, bins_e1, bins_nconf = yj.load_bins(corr_files)
    # pool many farmer streams -> rebin to ~target_bins super-bins for a fast jackknife
    bins_ss = rebin(bins_ss, target_bins)
    bins_s1 = rebin(bins_s1, target_bins)
    bins_nconf = rebin(bins_nconf, target_bins)
    Y, lm_list = yj.build_ylm(geom["vertices"], lmax)
    Yw = Y * geom["weights"][None, :]
    lblocks = {l: [i for i, (ll, m) in enumerate(lm_list) if ll == l] for l in ls}

    N = geom["N"]
    if method == "auto":
        method = "wignerD" if N > 4000 else "dense"   # dense N x N infeasible for L>=64

    # ---- fixed precompute per backend ----
    if method == "wignerD":
        D, _ = wd.build_wignerD(geom["rotations"], lmax)
        cont_red = build_cont_reduced(geom, Y)
        M_ex = wd.full_M(cont_red, geom, Y, D, lmax, geom["weights"])  # fixed
        orbit_id = geom["orbit_id"]
    else:
        V = geom["vertices"]
        Vh = V / np.linalg.norm(V, axis=1, keepdims=True)
        s = np.sqrt(0.5 * (1.0 - np.clip(Vh @ Vh.T, -1.0, 1.0)))
        np.fill_diagonal(s, 1.0)
        cont = s ** (-DELTA2)
        np.fill_diagonal(cont, 0.0)
        cont_proj = Yw @ cont @ Yw.T   # fixed continuum projection
        del cont, s, Vh

    def one(ss, s1, n):
        if method == "wignerD":
            return analyze_wd(ss, s1, n, geom, Y, Yw, D, lmax, M_ex, orbit_id, lblocks)
        return analyze(ss, s1, n, geom, Yw, cont_proj, lblocks)

    nbin = bins_ss.shape[0]
    tot_ss = bins_ss.sum(axis=0)
    tot_s1 = bins_s1.sum(axis=0)
    tot_n = int(bins_nconf.sum())

    full = one(tot_ss, tot_s1, tot_n)
    js = {l: [[], [], [], []] for l in ls}
    for i in range(nbin):
        r = one(tot_ss - bins_ss[i], tot_s1 - bins_s1[i], tot_n - int(bins_nconf[i]))
        for l in ls:
            for k in range(4):
                js[l][k].append(r[l][k])

    fac = (nbin - 1.0) / nbin
    sn = {l: [] for l in ls}
    for l in ls:
        for k in range(4):
            arr = np.array(js[l][k])
            err = math.sqrt(fac * np.sum((arr - arr.mean()) ** 2))
            cv = full[l][k]
            sn[l].append(cv / err if err > 0 else float("nan"))
    return sn


def main():
    posargs = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = [a for a in sys.argv[1:] if a.startswith("--")]
    L = int(posargs[0]) if posargs else 16
    method = "auto"
    for o in opts:
        if o.startswith("--method="):
            method = o.split("=")[1]
    lmax = 6
    ls = [1, 2, 3, 6]
    geoms = ["uniform", "optimized", "optimized_jin"]
    coups = ["exact", "affine"]

    # measure index: 0 diagvar, 1 matvar, 2 tl_frob, 3 ex_frob
    # display l per column: (1),(2),(3) at l=3,6 ; (4) at l=1,2,3
    rows = {}
    for g in geoms:
        for c in coups:
            d = "prod/ens_%s_%s_L%d" % (g, c, L)
            corr_files = sorted(glob.glob(d + "/corr_s*.h5"))   # pool ALL farmer streams
            sn = sn_ensemble(d + "/geom.h5", corr_files, lmax, ls, method=method)
            rows[(g, c)] = sn
            print("# done %s %s  (%d streams, method=%s)"
                  % (g, c, len(corr_files), method), flush=True)

    def fmt(vals):
        return "/".join("%.2f" % v for v in vals)

    print()
    print("L=%d  S/N of breaking measures (100 bins x 1e5 cfg).  cells = S/N per l (slash-sep)." % L)
    hdr = "%-22s | %-14s | %-14s | %-14s | %-18s" % (
        "ensemble", "(1)diagVar l3/6", "(2)matVar l3/6", "(3)tlFrob l3/6", "(4)exFrob l1/2/3")
    print(hdr)
    print("-" * len(hdr))
    for g in geoms:
        for c in coups:
            sn = rows[(g, c)]
            c1 = fmt([sn[3][0], sn[6][0]])
            c2 = fmt([sn[3][1], sn[6][1]])
            c3 = fmt([sn[3][2], sn[6][2]])
            c4 = fmt([sn[1][3], sn[2][3], sn[3][3]])
            print("%-22s | %-14s | %-14s | %-14s | %-18s" % (g + "_" + c, c1, c2, c3, c4))
    return 0


if __name__ == "__main__":
    sys.exit(main())
