#!/usr/bin/env python3
# log-log plots of the rotational-breaking measures vs 1/L, from Lscaling_all_L1664_claude.dat.
#   tlFrob_l  = ||M_l - (trM_l/n)I||_F           (breaking amplitude ~ a ~ 1/L  -> slope ~1)
#   matVar_l  = tlFrob_l^2 / (2l+1)              (~ a^2 ~ 1/L^2                   -> slope ~2)
# One figure per (measure, channel). Series = 6 arms at a fixed l (default l=6, the
# icosahedral-invariant A-channel). Geometry -> color+marker (accessible: shape AND color);
# coupling -> fill (exact filled, affine open). See memory [[breaking-measures-sn]].

import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DAT = "Lscaling_all_L1664_claude.dat"
LPLOT = int(sys.argv[1]) if len(sys.argv) > 1 else 6

# geometry -> (color, marker); coupling -> filled?
GSTYLE = {
    "uniform":       ("#1f77b4", "o"),
    "optimized":     ("#d62728", "s"),
    "optimized_jin": ("#2ca02c", "^"),
}
GEOMS = ["uniform", "optimized", "optimized_jin"]
COUPS = ["exact", "affine"]

# --- load: columns  L invL2 channel arm l tlFrob_full tlFrob_BC err ---
rows = []
for line in open(DAT):
    if line.startswith("#") or not line.strip():
        continue
    p = line.split()
    rows.append((int(p[0]), p[2], p[3], int(p[4]), float(p[5]), float(p[6]), float(p[7])))
# (L, channel, arm, l, tlFrob_full, tlFrob_BC, err)


def series(channel, arm, l):
    sel = [r for r in rows if r[1] == channel and r[2] == arm and r[3] == l]
    sel.sort(key=lambda r: r[0])
    L = np.array([r[0] for r in sel], float)
    tl = np.array([r[4] for r in sel], float)   # tlFrob_full (>=0, log-safe)
    err = np.array([r[6] for r in sel], float)
    return L, tl, err


def make_fig(measure, channel, l):
    fig, ax = plt.subplots(figsize=(6.2, 5.2))
    n = 2 * l + 1
    for g in GEOMS:
        color, mk = GSTYLE[g]
        for c in COUPS:
            arm = "%s_%s" % (g, c)
            L, tl, err = series(channel, arm, l)
            if len(L) == 0:
                continue
            x = 1.0 / L
            if measure == "tlFrob":
                y = tl
                ye = err
            else:  # matVar = tlFrob^2 / n ; err propagated: dV = 2 tl err / n
                y = tl * tl / n
                ye = 2.0 * tl * err / n
            filled = (c == "exact")
            ax.errorbar(x, y, yerr=ye, color=color, marker=mk, ls="-" if filled else "--",
                        mfc=color if filled else "none", mec=color, ms=7, capsize=2, lw=1.1,
                        label="%s %s" % (g, c))
    # reference slope line (1 for tlFrob, 2 for matVar) anchored to uniform_exact
    Lref, tlref, _ = series(channel, "uniform_exact", l)
    if len(Lref):
        p = 1 if measure == "tlFrob" else 2
        x0 = 1.0 / Lref[0]
        y0 = (tlref[0] if measure == "tlFrob" else tlref[0] ** 2 / n)
        xr = np.array([1.0 / Lref[0], 1.0 / Lref[-1]])
        ax.plot(xr, y0 * (xr / x0) ** p, color="0.5", ls=":", lw=1.0,
                label=r"$\propto (1/L)^%d$" % p)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"$1/L$")
    ax.set_ylabel(r"$\mathrm{%s}_{\ell=%d}$" % (measure, l))
    ax.set_title(r"%s  %s   ($\ell=%d$,  n=2$\ell$+1=%d)" % (measure, channel, l, n))
    ax.grid(True, which="both", ls=":", alpha=0.4)
    ax.legend(fontsize=8, ncol=2)
    fig.tight_layout()
    fn = "figures/Lscaling_%s_%s_l%d_claude.png" % (measure, channel, l)
    fig.savefig(fn, dpi=130)
    plt.close(fig)
    print("wrote", fn)


for meas in ["tlFrob", "matVar"]:
    for ch in ["eps", "sigma"]:
        make_fig(meas, ch, LPLOT)
