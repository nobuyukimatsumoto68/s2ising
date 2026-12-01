#!/usr/bin/env python3
# eps-eps spherical-symmetry breaking S/N (l-scan), using the SIMPLE (full) <eps eps>
# two-point -- NOT connected -- decomposed exactly like <sigma sigma>:
#   Cred_eps[a,y] = <eps_{x_a} eps_y> = ee_sum[a,y]/nconf   (no disconnected subtraction)
#   Z_eps,a       = sqrt( <eps eps>(x_a, antipode(x_a)) )    (orbit-wise, VEV-dominated)
#   M_eps         = Yw (Cren_eps) Yw^T,  Cren_eps = <eps eps>/(Z_eps outer Z_eps)
# Measures (SO(3) -> M_eps propto I per l-block): diagVar, matVar, tlFrob. (exFrob omitted:
# the full <eps eps> has a non-universal VEV floor, so a continuum-shape compare is ill-defined.)
# Wigner-D full-M (validated == dense) is used at every L. Usage: python3 eps_breaking_sn_claude.py [L1 L2 ...]

import sys
import glob
import math
import numpy as np

import ylm_jackknife_claude as yj
import wignerD_claude as wd
import breaking_sn_table_claude as bt


def measures_123(M, idx):
    Ml = M[np.ix_(idx, idx)]
    n = len(idx)
    d = np.diag(Ml)
    tr = float(np.trace(Ml))
    tr2 = float(np.trace(Ml @ Ml))
    diagvar = float(np.mean(d * d) - np.mean(d) ** 2)
    matvar = tr2 / n - (tr / n) ** 2
    tlfrob = math.sqrt(max(tr2 - tr * tr / n, 0.0))
    return diagvar, matvar, tlfrob


def eps_M(ee_sum, nconf, geom, Y, D, lmax):
    # full <eps eps> reduced -> orbit-Z (from its own antipodal element) -> full M
    Cred = ee_sum.astype(np.float64) / float(nconf)     # (nb, N) simple full two-point
    Zvec, _ = wd.zvec_self(Cred, geom)                  # sqrt(<ee>(a,antipode)) broadcast to N
    return wd.full_M(Cred, geom, Y, D, lmax, geom["weights"] / Zvec)


def sn_eps(geom_file, corr_files, lmax, ls, target_bins=100):
    geom = yj.load_geom(geom_file)
    bss, bee, bs1, be1, bn = yj.load_bins(corr_files)
    bee = bt.rebin(bee, target_bins)
    bn = bt.rebin(bn, target_bins)
    Y, lm_list = yj.build_ylm(geom["vertices"], lmax)
    D, _ = wd.build_wignerD(geom["rotations"], lmax)
    lblocks = {l: [i for i, (ll, m) in enumerate(lm_list) if ll == l] for l in ls}

    tot = bee.sum(axis=0)
    totn = int(bn.sum())
    Mf = eps_M(tot, totn, geom, Y, D, lmax)
    full = {l: measures_123(Mf, lblocks[l]) for l in ls}

    nbin = bee.shape[0]
    js = {l: [[], [], []] for l in ls}
    for i in range(nbin):
        Mi = eps_M(tot - bee[i], totn - int(bn[i]), geom, Y, D, lmax)
        for l in ls:
            r = measures_123(Mi, lblocks[l])
            for k in range(3):
                js[l][k].append(r[k])

    fac = (nbin - 1.0) / nbin
    sn = {l: [] for l in ls}
    for l in ls:
        for k in range(3):
            arr = np.array(js[l][k])
            err = math.sqrt(fac * np.sum((arr - arr.mean()) ** 2))
            sn[l].append(full[l][k] / err if err > 0 else float("nan"))
    return sn


def main():
    Ls = [int(a) for a in sys.argv[1:]] or [16, 32]
    lmax = 12
    ls = [3, 4, 5, 6, 7, 8, 9, 10, 11, 12]
    geoms = ["uniform", "optimized", "optimized_jin"]
    coups = ["exact", "affine"]
    measures = ["(1)diagVar", "(2)matVar", "(3)tlFrob"]

    for L in Ls:
        rows = {}
        ns = 0
        for g in geoms:
            for c in coups:
                d = "prod/ens_%s_%s_L%d" % (g, c, L)
                cf = sorted(glob.glob(d + "/corr_s*.h5"))
                ns = len(cf)
                rows[(g, c)] = sn_eps(d + "/geom.h5", cf, lmax, ls)
                print("# done L%d %s %s (%d streams)" % (L, g, c, len(cf)), flush=True)
        print()
        print("======== L=%d  x%d  eps-eps sph-symm breaking S/N (full <ee>, l-scan) ========" % (L, ns))
        for k, mname in enumerate(measures):
            print()
            print("%-22s | %s" % (mname, "  ".join("l=%d" % l for l in ls)))
            print("-" * 70)
            for g in geoms:
                for c in coups:
                    sn = rows[(g, c)]
                    print("%-22s | %s" % (g + "_" + c, "  ".join("%5.2f" % sn[l][k] for l in ls)))
        print()


if __name__ == "__main__":
    sys.exit(main())
