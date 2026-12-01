#!/usr/bin/env python3
# Jackknife errors on the rotational-breaking observables (user 2026-07-27):
#  - MATRIX VARIANCE  matvar_l = (1/n)tr(M_l^2) - ((1/n)tr M_l)^2 = Var(eig)  (per l), with
#    delete-1 jackknife error over bins -> S/N of the breaking.
#  - ELEMENT-WISE traceless block (M_l - <M>I)_{mm'} with per-element jackknife error -> S/N
#    heatmap (which diagonal/cross-m entries are significant).
# Dense NxN (L16/L32). Uses ylm_jackknife + corr_angle_ylm_probe machinery.
#
# Usage: python3 matvar_jackknife_claude.py <ens1> [ens2 ...] [--lmax=6] [--L=16] [--outdir=figures]

import sys
import os
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import ylm_jackknife_claude as yj
from corr_angle_ylm_probe_claude import orbitZ_renorm


def load_bins(ens):
    import h5py
    geom = yj.load_geom(ens + "/geom.h5")
    with h5py.File(ens + "/corr_s0.h5", "r") as f:
        ss = f["/corr/ss_corr"][:].astype(np.int64)     # (nbin,nb,N)
        s1 = f["/corr/s1"][:].astype(np.int64)          # (nbin,nb)
        nc = f["/corr/nconf"][:].astype(np.int64)       # (nbin,)
    return geom, ss, s1, nc


def M_of_sample(ss_sum, s1_sum, nconf, geom, Yw):
    C = yj.connected_full(ss_sum, s1_sum, nconf, geom)
    Cren, _ = orbitZ_renorm(C, geom)
    return Yw @ Cren @ Yw.T


def matvar_l(M, idxl):
    # returns (full, diag, mean, Ml):
    #   full = (1/n) tr(M^2) - ((1/n) tr M)^2   [ALL elements: diag + off-diag cross-m]
    #   diag = (1/n) sum_m M_mm^2 - ((1/n) sum_m M_mm)^2   [diagonal only = V_l]
    # user 2026-07-27: diag-only should have better S/N (drops the n^2-n noisy off-diag).
    n = len(idxl)
    Ml = M[np.ix_(idxl, idxl)]
    Ml = 0.5 * (Ml + Ml.T)
    d = np.diag(Ml)
    mean = d.sum() / n
    full = np.sum(Ml * Ml) / n - mean * mean          # tr(M^2)=sum of ALL squared elems
    diag = np.sum(d * d) / n - mean * mean
    return full, diag, mean, Ml


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    lmax = 6
    L = 16
    outdir = "figures"
    for o in sys.argv[1:]:
        if o.startswith("--lmax="):
            lmax = int(o.split("=")[1])
        if o.startswith("--L="):
            L = int(o.split("=")[1])
        if o.startswith("--outdir="):
            outdir = o.split("=")[1]
    if not os.path.isdir(outdir):
        print("ERROR: outdir '%s' is not a directory (fix it, then rerun)" % outdir)
        return 1

    arm_style = {
        "uniform_exact": ("tab:red", "s"),
        "uniform_affine": ("tab:orange", "^"),
        "optimized_jin_exact": ("tab:blue", "o"),
        "optimized_jin_affine": ("tab:cyan", "D"),
    }

    results = {}   # tag -> {l: (matvar, err, sn)}
    heat = {}      # tag -> (SNR block l=3, mean)
    for ens in args:
        tag = ens.rstrip("/").split("/")[-1].replace("ens_", "").replace("_L%d" % L, "")
        geom, ss, s1, nc = load_bins(ens)
        nbin = ss.shape[0]
        Y, lm = yj.build_ylm(geom["vertices"], lmax)
        Yw = Y * geom["weights"][None, :]
        idx = {}
        off = 0
        for l in range(lmax + 1):
            idx[l] = list(range(off, off + 2 * l + 1))
            off += 2 * l + 1

        tot_ss = ss.sum(0)
        tot_s1 = s1.sum(0)
        tot_n = int(nc.sum())
        Mfull = M_of_sample(tot_ss, tot_s1, tot_n, geom, Yw)

        # delete-1 jackknife for BOTH measures
        jack_full = {l: [] for l in range(1, lmax + 1)}
        jack_diag = {l: [] for l in range(1, lmax + 1)}
        jack_block3 = []
        for i in range(nbin):
            Mi = M_of_sample(tot_ss - ss[i], tot_s1 - s1[i], tot_n - int(nc[i]), geom, Yw)
            for l in range(1, lmax + 1):
                fv, dv, _, _ = matvar_l(Mi, idx[l])
                jack_full[l].append(fv)
                jack_diag[l].append(dv)
            _, _, mean3, Ml3 = matvar_l(Mi, idx[3])
            jack_block3.append((Ml3 - mean3 * np.eye(7)) / mean3)   # traceless, rel units

        def jerr(vals):
            v = np.array(vals)
            return math.sqrt((nbin - 1) / nbin * np.sum((v - v.mean()) ** 2))

        results[tag] = {}
        for l in range(1, lmax + 1):
            fv, dv, _, _ = matvar_l(Mfull, idx[l])
            ef = jerr(jack_full[l])
            ed = jerr(jack_diag[l])
            snf = fv / ef if ef > 0 else float("inf")
            snd = dv / ed if ed > 0 else float("inf")
            results[tag][l] = (fv, ef, snf, dv, ed, snd)

        # element-wise S/N of the traceless l=3 block
        JB = np.array(jack_block3)                       # (nbin,7,7)
        _, _, mean3f, Ml3f = matvar_l(Mfull, idx[3])
        Tl3_full = (Ml3f - mean3f * np.eye(7)) / mean3f
        err_block = np.sqrt((nbin - 1) / nbin * np.sum((JB - JB.mean(0)) ** 2, axis=0))
        with np.errstate(divide="ignore", invalid="ignore"):
            snr_block = np.where(err_block > 0, Tl3_full / err_block, 0.0)
        heat[tag] = snr_block

        print("# %s : FULL matvar (S/N)   vs   DIAG-only V_l (S/N)" % tag)
        for l in range(1, lmax + 1):
            fv, ef, snf, dv, ed, snd = results[tag][l]
            print("  l=%d  full %.3e+/-%.3e (S/N=%.1f)   diag %.3e+/-%.3e (S/N=%.1f)"
                  % (l, fv, ef, snf, dv, ed, snd))

    # ---- plot A: matvar_l vs l with jackknife errorbars, all arms ----
    plt.figure(figsize=(7.5, 5))
    for tag, d in results.items():
        base = tag
        col, mk = arm_style.get(base, ("k", "o"))
        ls = list(range(1, lmax + 1))
        y = np.array([d[l][0] for l in ls])
        e = np.array([d[l][1] for l in ls])
        plt.errorbar(ls, np.abs(y), yerr=e, fmt=mk + "-", color=col, mfc="none",
                     capsize=3, label=base)
    plt.yscale("log")
    plt.xlabel("l")
    plt.ylabel("matrix variance  Var(eig M^(l))  +/- jackknife")
    plt.title("L%d (1e7 cfg): rotational-breaking matvar_l with errors" % L)
    plt.legend(fontsize=8)
    plt.grid(alpha=0.3, which="both")
    fA = "%s/fig_matvar_err_vs_l_L%d_claude.png" % (outdir, L)
    plt.tight_layout()
    plt.savefig(fA, dpi=130)
    plt.close()
    print("# wrote", fA)

    # ---- plot B: element-wise S/N heatmap of traceless M^(3), per arm ----
    for tag, snr in heat.items():
        plt.figure(figsize=(5.6, 4.6))
        sc = np.abs(snr).max()
        im = plt.imshow(snr, cmap="RdBu_r", vmin=-sc, vmax=sc,
                        extent=[-3.5, 3.5, 3.5, -3.5])
        plt.colorbar(im, label="element S/N = (M^(3)-<M>I)/jackknife err")
        plt.xlabel("m'")
        plt.ylabel("m")
        plt.title("L%d %s : element-wise S/N of traceless M^(3)" % (L, tag))
        fB = "%s/fig_Ml3_snr_%s_L%d_claude.png" % (outdir, tag, L)
        plt.tight_layout()
        plt.savefig(fB, dpi=130)
        plt.close()
        print("# wrote", fB)
    return 0


if __name__ == "__main__":
    sys.exit(main())
