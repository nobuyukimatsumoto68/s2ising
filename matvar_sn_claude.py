#!/usr/bin/env python3
# Matrix-variance breaking measure with jackknife S/N.
#
# For each l-block, form M_l = <a_lm a_lm'> (the FULL (2l+1)x(2l+1) block, incl the
# cross-m off-diagonals that the diagonal degeneracy variance V_l discards), then
#   matvar_l = (1/n) tr(M_l^2) - ((1/n) tr M_l)^2 ,  n = 2l+1
# = the variance of the eigenvalues of M_l. Under exact SO(3) M_l \propto I (Schur)
# -> matvar=0; any rotational breaking (diagonal spread OR off-diagonal cross-m
# power) makes it positive. Normalized measure matvar_l / (tr M_l / n)^2.
#
# Reuses the (overflow-fixed) primitives from ylm_jackknife_claude.py so the
# connected correlator + Z-renormalization + Ylm projection match exactly.
#
# Usage: python3 matvar_sn_claude.py <geom.h5> <corr.h5> [--lmax=6]

import sys
import math
import numpy as np

import ylm_jackknife_claude as yj


def project_M(ss_sum, s1_sum, nconf, geom, Yw):
    # connected sigma-sigma -> orbit-Z renorm (antipodal=1) -> M = Yw C Yw^T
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
    Cren = Cfull / np.outer(Zvec, Zvec)
    return Yw @ Cren @ Yw.T


def matvar_per_l(M, lm_list, lmax):
    # returns dict l -> (matvar, matvar_norm)
    out = {}
    for l in range(1, lmax + 1):
        idx = [i for i, (ll, m) in enumerate(lm_list) if ll == l]
        Ml = M[np.ix_(idx, idx)]
        n = len(idx)
        tr = float(np.trace(Ml))
        tr2 = float(np.trace(Ml @ Ml))       # = sum_{m,m'} M_mm'^2 (M real symmetric)
        mv = tr2 / n - (tr / n) ** 2
        mean = tr / n
        out[l] = (mv, mv / (mean * mean) if mean != 0.0 else float("nan"))
    return out


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    lmax = 6
    for o in [a for a in sys.argv[1:] if a.startswith("--")]:
        if o.startswith("--lmax="):
            lmax = int(o.split("=")[1])
    if len(args) < 2:
        print("usage: python3 matvar_sn_claude.py <geom.h5> <corr.h5> [--lmax=6]")
        return 1
    geom_file = args[0]
    corr_files = args[1:]

    geom = yj.load_geom(geom_file)
    bins_ss, bins_ee, bins_s1, bins_e1, bins_nconf = yj.load_bins(corr_files)
    Y, lm_list = yj.build_ylm(geom["vertices"], lmax)
    Yw = Y * geom["weights"][None, :]

    nbin = bins_ss.shape[0]
    tot_ss = bins_ss.sum(axis=0)
    tot_s1 = bins_s1.sum(axis=0)
    tot_n = int(bins_nconf.sum())

    # full-sample central value
    M = project_M(tot_ss, tot_s1, tot_n, geom, Yw)
    full = matvar_per_l(M, lm_list, lmax)

    # delete-1 jackknife
    js = {l: [] for l in range(1, lmax + 1)}
    jsn = {l: [] for l in range(1, lmax + 1)}
    for i in range(nbin):
        Mi = project_M(tot_ss - bins_ss[i], tot_s1 - bins_s1[i],
                       tot_n - int(bins_nconf[i]), geom, Yw)
        mvi = matvar_per_l(Mi, lm_list, lmax)
        for l in range(1, lmax + 1):
            js[l].append(mvi[l][0])
            jsn[l].append(mvi[l][1])

    fac = (nbin - 1.0) / nbin
    print("# L=%d N=%d nbin=%d  MATRIX VARIANCE matvar_l = (1/n)tr(M_l^2) - ((1/n)trM_l)^2"
          % (geom["L"], geom["N"], nbin))
    print("# %3s %16s %16s %10s %16s" % ("l", "matvar", "jk_err", "S/N", "matvar/mean^2"))
    for l in range(1, lmax + 1):
        mv = full[l][0]
        arr = np.array(js[l])
        err = math.sqrt(fac * np.sum((arr - arr.mean()) ** 2))
        sn = mv / err if err > 0 else float("nan")
        print("  %3d %16.8e %16.8e %10.2f %16.8e" % (l, mv, err, sn, full[l][1]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
