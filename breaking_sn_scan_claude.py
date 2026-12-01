#!/usr/bin/env python3
# l-scan of the four breaking-measure S/N: for each L, print one table per measure
# (rows = ensembles, cols = l=3..8), pooling all corr_s*.h5. Reuses bt.sn_ensemble.
# Usage: python3 breaking_sn_scan_claude.py [L1 L2 ...]   (default 16 32)

import sys
import glob
import numpy as np

import breaking_sn_table_claude as bt

Ls = [int(a) for a in sys.argv[1:]] or [16, 32]
lmax = 12
ls = [3, 4, 5, 6, 7, 8, 9, 10, 11, 12]
geoms = ["uniform", "optimized", "optimized_jin"]
coups = ["exact", "affine"]
measures = ["(1)diagVar", "(2)matVar", "(3)tlFrob", "(4)exFrob"]

for L in Ls:
    rows = {}
    nstream = {}
    for g in geoms:
        for c in coups:
            d = "prod/ens_%s_%s_L%d" % (g, c, L)
            cf = sorted(glob.glob(d + "/corr_s*.h5"))
            nstream[(g, c)] = len(cf)
            rows[(g, c)] = bt.sn_ensemble(d + "/geom.h5", cf, lmax, ls)
            print("# done L%d %s %s (%d streams)" % (L, g, c, len(cf)), flush=True)

    ns = nstream[("uniform", "exact")]
    print()
    print("======== L=%d  x%d  S/N of breaking measures, l-scan ========" % (L, ns))
    for k, mname in enumerate(measures):
        print()
        print("%-22s | %s" % (mname, "  ".join("l=%d" % l for l in ls)))
        print("-" * 70)
        for g in geoms:
            for c in coups:
                sn = rows[(g, c)]
                cells = "  ".join("%5.2f" % sn[l][k] for l in ls)
                print("%-22s | %s" % (g + "_" + c, cells))
    print()
