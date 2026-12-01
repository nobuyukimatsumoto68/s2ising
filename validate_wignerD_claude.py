#!/usr/bin/env python3
# Validate the Wigner-D full-M breaking measures == dense path (full sample, one L).
# Usage: python3 validate_wignerD_claude.py <L> [geom] [coup]

import sys
import glob
import numpy as np

import ylm_jackknife_claude as yj
import wignerD_claude as wd
import breaking_sn_table_claude as bt

L = int(sys.argv[1]) if len(sys.argv) > 1 else 32
geom_name = sys.argv[2] if len(sys.argv) > 2 else "uniform"
coup = sys.argv[3] if len(sys.argv) > 3 else "exact"
lmax = 6
ls = [1, 2, 3, 6]

d = "prod/ens_%s_%s_L%d" % (geom_name, coup, L)
geom = yj.load_geom(d + "/geom.h5")
bss, bee, bs1, be1, bn = yj.load_bins(sorted(glob.glob(d + "/corr_s*.h5")))
tot_ss = bss.sum(0)
tot_s1 = bs1.sum(0)
tot_n = int(bn.sum())

Y, lm_list = yj.build_ylm(geom["vertices"], lmax)
w = geom["weights"]
Yw = Y * w[None, :]
lblocks = {l: [i for i, (ll, m) in enumerate(lm_list) if ll == l] for l in ls}

Vh = geom["vertices"] / np.linalg.norm(geom["vertices"], axis=1, keepdims=True)

# ---- DENSE ----
Cren = bt.cren_from_sums(tot_ss, tot_s1, tot_n, geom)
M_d = Yw @ Cren @ Yw.T
s = np.sqrt(0.5 * (1.0 - np.clip(Vh @ Vh.T, -1.0, 1.0)))
np.fill_diagonal(s, 1.0)
cont = s ** (-0.25)
np.fill_diagonal(cont, 0.0)
dvec_d = np.diag(Cren)
Mdiff_d = M_d - (Yw * dvec_d) @ Yw.T - Yw @ cont @ Yw.T

# ---- WIGNER-D ----
D, _ = wd.build_wignerD(geom["rotations"], lmax)
ok, msg = wd.selftest_wignerD(D, geom["rotations"], lmax)
print("# wignerD selftest [%s] %s" % ("OK" if ok else "FAIL", msg))
Cred = wd.connected_reduced(tot_ss, tot_s1, tot_n, geom)
Zvec, self_a = wd.zvec_self(Cred, geom)
u_mc = w / Zvec
M_w = wd.full_M(Cred, geom, Y, D, lmax, u_mc)
# continuum reduced (source at reps, sink all N)
bp = geom["basePoints"].astype(int)
cont_red = np.empty((len(bp), Y.shape[1]))
for a in range(len(bp)):
    sa = np.sqrt(0.5 * (1.0 - np.clip(Vh[bp[a]] @ Vh.T, -1.0, 1.0)))
    sa[bp[a]] = 1.0
    cont_red[a] = sa ** (-0.25)
    cont_red[a, bp[a]] = 0.0
M_ex_w = wd.full_M(cont_red, geom, Y, D, lmax, w)
orbit_id = geom["orbit_id"]
dvec_w = self_a[orbit_id] / (Zvec * Zvec)
Mdiff_w = M_w - (Yw * dvec_w) @ Yw.T - M_ex_w

print("# max|M_w - M_d|      = %.2e" % np.max(np.abs(M_w - M_d)))
print("# max|Mdiff_w-Mdiff_d| = %.2e" % np.max(np.abs(Mdiff_w - Mdiff_d)))
print("# %s_%s L%d  per-measure (dense / wignerD / reldiff)" % (geom_name, coup, L))
names = ["diagVar", "matVar", "tlFrob", "exFrob"]
worst = 0.0
for l in ls:
    idx = lblocks[l]
    md = bt.block_measures(M_d, Mdiff_d, idx)
    mw = bt.block_measures(M_w, Mdiff_w, idx)
    for k in range(4):
        rd = abs(mw[k] - md[k]) / (abs(md[k]) + 1e-30)
        worst = max(worst, rd)
        print("  l=%d %-8s  %14.6e  %14.6e  %.2e" % (l, names[k], md[k], mw[k], rd))
print("# WORST relative diff across all measures = %.2e" % worst)
