#!/usr/bin/env python3
# Chunk-3 validation: at small L (N<20000) the dense N x N reconstruction and the
# Wigner-D reduced path must give the SAME projection to machine precision. Compares
# the full P_lm diagonal and V_l on ONE pilot bin. Also runs the D self-tests and
# auto-picks the rotation-orientation convention (RT vs R).
#
# Usage: python3 wignerD_check_claude.py <ens_dir> [bin_index=0] [--lmax=6]

import sys
import math
import numpy as np

import ylm_jackknife_claude as yj
import wignerD_claude as wd


def dense_P(Cfull_conn, geom, Yw, lm_list, lmax):
    orbit_id = geom["orbit_id"]
    basePoints = geom["basePoints"]
    antipodal = geom["antipodal"]
    nb = basePoints.shape[0]
    Zorb = np.empty(nb)
    for a in range(nb):
        anti = antipodal[basePoints[a]]
        canti = Cfull_conn[basePoints[a], anti]
        Zorb[a] = math.sqrt(canti) if canti > 0.0 else float("nan")
    Zvec = Zorb[orbit_id]
    Cren = Cfull_conn / np.outer(Zvec, Zvec)
    M = Yw @ Cren @ Yw.T
    return np.diag(M).copy()


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    lmax = 6
    for o in [a for a in sys.argv[1:] if a.startswith("--lmax=")]:
        lmax = int(o.split("=")[1])
    ens = args[0]
    ib = int(args[1]) if len(args) > 1 else 0

    geom = yj.load_geom(ens + "/geom.h5")
    N = geom["N"]
    print("# L=%d N=%d nb=%d bin=%d lmax=%d" % (geom["L"], N, geom["basePoints"].shape[0], ib, lmax))

    import h5py
    with h5py.File(ens + "/corr_s0.h5", "r") as f:
        ss_bin = f["/corr/ss_corr"][ib].astype(np.int64)     # (nb, N)
        s1_bin = f["/corr/s1"][ib].astype(np.int64)          # (nb,)
        nconf = int(f["/corr/nconf"][ib])
    print("# nconf(bin) = %d" % nconf)

    Y, lm_list = yj.build_ylm(geom["vertices"], lmax)
    Yw = Y * geom["weights"][None, :]

    # dense reference
    Cfull = yj.connected_full(ss_bin, s1_bin, nconf, geom)
    P_dense = dense_P(Cfull, geom, Yw, lm_list, lmax)
    Vl_d, Vln_d = wd.vl_from_P(P_dense, lm_list, lmax)

    # reduced connected (no NxN) - check it matches dense rows at basePoints first
    Cred = wd.connected_reduced(ss_bin, s1_bin, nconf, geom)
    bp = geom["basePoints"]
    red_row_err = float(np.max(np.abs(Cred - Cfull[bp, :])))
    print("# connected_reduced vs dense rows at basePoints: max|diff| = %.3e" % red_row_err)

    # Wigner-D, try both orientations, pick the machine-precision one
    best = None
    for orient in ("RT", "R"):
        D, lm2 = wd.build_wignerD(geom["rotations"], lmax, orient=orient)
        ok, msg = wd.selftest_wignerD(D, geom["rotations"], lmax)
        P_wd = wd._P_diagonal(Cred, geom, Y, D, lm_list, lmax)
        derr = float(np.max(np.abs(P_wd - P_dense)))
        scale = float(np.max(np.abs(P_dense)))
        print("# orient=%-2s  selftest[%s]: %s | max|P_wd-P_dense|=%.3e (rel %.3e)"
              % (orient, "OK" if ok else "FAIL", msg, derr, derr / scale))
        if best is None or derr < best[1]:
            best = (orient, derr, P_wd)

    orient, derr, P_wd = best
    Vl_w, Vln_w = wd.vl_from_P(P_wd, lm_list, lmax)
    print("#\n# BEST orient=%s  max|P diff|=%.3e" % (orient, derr))
    print("# %3s %18s %18s %12s" % ("l", "V_l(dense)", "V_l(wignerD)", "reldiff"))
    for l in range(1, lmax + 1):
        rd = abs(Vl_w[l] - Vl_d[l]) / (abs(Vl_d[l]) + 1e-300)
        print("  %3d %18.10e %18.10e %12.2e" % (l, Vl_d[l], Vl_w[l], rd))

    tol = 1e-9 * max(1.0, float(np.max(np.abs(P_dense))))
    print("#\n# RESULT: %s (max|P diff|=%.3e, tol=%.3e)"
          % ("PASS" if derr < tol else "FAIL", derr, tol))
    return 0 if derr < tol else 1


if __name__ == "__main__":
    sys.exit(main())
