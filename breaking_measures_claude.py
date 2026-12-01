#!/usr/bin/env python3
# Rotational-breaking measures for the a^2-scaling test (user 2026-07-27). Per l, from the
# Ylm-projected ss two-point block M^(l)_{mm'} = <a_lm a_lm'> (orbit-Z renormalized):
#
#   A) INTERNAL matrix-variance (no continuum input; always works):
#        matvar_full = (1/n)tr(M^2) - ((1/n)trM)^2   [all elems: diag + off-diag cross-m]
#        matvar_diag = (1/n)sum M_mm^2 - ((1/n)sum M_mm)^2   [diagonal only]
#   B) CONTINUUM Frobenius distance (needs the exact answer; here the Ising CFT power law
#      C_ex(theta) ~ [sin(theta/2)]^{-2Delta}, 2Delta=1/4):
#        D = M_MC - M_ex,  M_ex = Ylm-projection of C_ex(theta) on the SAME lattice.
#        frob_full = ||D^(l)||_F^2 ,  frob_tl = ||traceless D^(l)||_F^2
#      Self/coincidence term (theta=0, where C_ex diverges) is matched between MC and ex so
#      it CANCELS in D (diagonal of both correlators zeroed before projecting D).
# We are after DECENT SCALING vs a^2=1/L^2, not a small number (user): the isotropic finite-L
# radial mismatch also scales -> keep the full measures.
# Dense NxN (L16/L32). Usage:
#   python3 breaking_measures_claude.py <ens_dir> [--jack] [--lmax=6] [--2delta=0.25]

import sys
import math
import numpy as np

import ylm_jackknife_claude as yj
from corr_angle_ylm_probe_claude import orbitZ_renorm


def cont_Cex(vertices, two_delta):
    # C_ex_ren(theta) = [sin(theta/2)]^{-2Delta}, antipode(theta=pi)->1. diagonal set to 0
    # (self term handled by matching, see below).
    cos = np.clip(vertices @ vertices.T, -1.0, 1.0)
    s = np.sqrt(np.maximum((1.0 - cos) / 2.0, 0.0))            # sin(theta/2)
    with np.errstate(divide="ignore"):
        C = np.where(s > 0, s ** (-two_delta), 0.0)
    np.fill_diagonal(C, 0.0)
    return C


def measures_from(Cren, Yw, Cex, idx, lmax):
    # M_MC (full, incl self) for matvar; D from diag-zeroed correlators for frobenius.
    M = Yw @ Cren @ Yw.T
    Cod = Cren.copy()
    np.fill_diagonal(Cod, 0.0)
    D = Yw @ (Cod - Cex) @ Yw.T
    out = {}
    for l in range(1, lmax + 1):
        n = 2 * l + 1
        Ml = 0.5 * (M[np.ix_(idx[l], idx[l])] + M[np.ix_(idx[l], idx[l])].T)
        d = np.diag(Ml)
        mean = d.sum() / n
        mv_full = np.sum(Ml * Ml) / n - mean * mean
        mv_diag = np.sum(d * d) / n - mean * mean
        Dl = 0.5 * (D[np.ix_(idx[l], idx[l])] + D[np.ix_(idx[l], idx[l])].T)
        dm = np.trace(Dl) / n
        frob_full = np.sum(Dl * Dl)
        frob_tl = np.sum((Dl - dm * np.eye(n)) ** 2)
        out[l] = (mv_full, mv_diag, frob_full, frob_tl)
    return out


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    lmax = 6
    two_delta = 0.25
    dojack = "--jack" in sys.argv
    for o in sys.argv[1:]:
        if o.startswith("--lmax="):
            lmax = int(o.split("=")[1])
        if o.startswith("--2delta="):
            two_delta = float(o.split("=")[1])
    ens = args[0]
    tag = ens.rstrip("/").split("/")[-1].replace("ens_", "")

    import h5py
    geom = yj.load_geom(ens + "/geom.h5")
    with h5py.File(ens + "/corr_s0.h5", "r") as f:
        ss = f["/corr/ss_corr"][:].astype(np.int64)
        s1 = f["/corr/s1"][:].astype(np.int64)
        nc = f["/corr/nconf"][:].astype(np.int64)
    nbin = ss.shape[0]
    L = geom["L"]
    Y, lm = yj.build_ylm(geom["vertices"], lmax)
    Yw = Y * geom["weights"][None, :]
    Cex = cont_Cex(geom["vertices"], two_delta)
    idx = {}
    off = 0
    for l in range(lmax + 1):
        idx[l] = list(range(off, off + 2 * l + 1))
        off += 2 * l + 1

    def one(ss_sum, s1_sum, nconf):
        C = yj.connected_full(ss_sum, s1_sum, nconf, geom)
        Cren, _ = orbitZ_renorm(C, geom)
        return measures_from(Cren, Yw, Cex, idx, lmax)

    full = one(ss.sum(0), s1.sum(0), int(nc.sum()))
    names = ["matvar_full", "matvar_diag", "frob_full", "frob_tl"]

    if not dojack:
        print("# %s L=%d (central only)  2Delta=%.3f" % (tag, L, two_delta))
        for l in range(1, lmax + 1):
            print("  l=%d  " % l + "  ".join("%s=%.4e" % (nm, full[l][k])
                                             for k, nm in enumerate(names)))
        return 0

    tot_ss, tot_s1, tot_n = ss.sum(0), s1.sum(0), int(nc.sum())
    jack = {l: [] for l in range(1, lmax + 1)}
    for i in range(nbin):
        mi = one(tot_ss - ss[i], tot_s1 - s1[i], tot_n - int(nc[i]))
        for l in range(1, lmax + 1):
            jack[l].append(mi[l])
    print("# %s L=%d  2Delta=%.3f  (value +/- jkerr  [S/N])" % (tag, L, two_delta))
    for l in range(1, lmax + 1):
        arr = np.array(jack[l])                          # (nbin, 4)
        err = np.sqrt((nbin - 1) / nbin * np.sum((arr - arr.mean(0)) ** 2, axis=0))
        row = "  l=%d " % l
        for k, nm in enumerate(names):
            val = full[l][k]
            sn = val / err[k] if err[k] > 0 else float("inf")
            row += "  %s=%.3e+/-%.1e[%.1f]" % (nm, val, err[k], sn)
        print(row)
    return 0


if __name__ == "__main__":
    sys.exit(main())
