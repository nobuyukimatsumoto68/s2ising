#!/usr/bin/env python3
# focused view: ss (sigma) UNIFORM scaling, tlFrob vs 1/L, series = l, exact + affine.
# Shows where each l sits relative to the (1/L)^1 slope and where the noise floor bites.

import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DAT = sys.argv[1] if len(sys.argv) > 1 else "Lscaling_lowL_claude.dat"
CH = sys.argv[2] if len(sys.argv) > 2 else "sigma"
CHTAG = "ss" if CH == "sigma" else CH
rows = []
for ln in open(DAT):
    if ln.startswith("#") or not ln.strip():
        continue
    p = ln.split()
    rows.append((int(p[0]), p[2], p[3], int(p[4]), float(p[5]), float(p[7])))
# (L, channel, arm, l, tlFrob_full, err)

LS = [3, 4, 5, 6, 7, 8, 9, 10, 11, 12]
CMAP = plt.cm.viridis(np.linspace(0, 0.9, len(LS)))
MK = ["o", "v", "s", "D", "^", "P", "X", "*", "<", ">"]

fig, ax = plt.subplots(figsize=(6.6, 5.4))
for i, l in enumerate(LS):
    for arm, filled in [("uniform_exact", True), ("uniform_affine", False)]:
        sel = sorted([r for r in rows if r[1] == CH and r[2] == arm and r[3] == l])
        if not sel:
            continue
        L = np.array([r[0] for r in sel], float)
        tl = np.array([r[4] for r in sel], float)
        err = np.array([r[5] for r in sel], float)
        lab = (r"$\ell=%d$" % l) if filled else None
        ax.errorbar(1.0 / L, tl, yerr=err, color=CMAP[i], marker=MK[i],
                    ls="-" if filled else "--", mfc=CMAP[i] if filled else "none",
                    mec=CMAP[i], ms=7, capsize=2, lw=1.1, label=lab)
# slope-1 guide anchored to l=3 uniform_exact
sel = sorted([r for r in rows if r[1] == CH and r[2] == "uniform_exact" and r[3] == 3])
L0 = np.array([r[0] for r in sel], float)
y0 = np.array([r[4] for r in sel], float)[0]
xr = np.array([1.0 / L0[-1], 1.0 / L0[0]])
ax.plot(xr, y0 * (xr / (1.0 / L0[0])) ** 1, color="0.5", ls=":", lw=1.0, label=r"$\propto 1/L$")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel(r"$1/L$")
ax.set_ylabel(r"tlFrob$_\ell$   (%s, uniform)" % CHTAG)
ax.set_title(r"%s uniform: tlFrob vs $1/L$ (filled=exact, open=affine)" % CHTAG)
ax.grid(True, which="both", ls=":", alpha=0.4)
ax.legend(fontsize=8, ncol=2)
fig.tight_layout()
fn = "figures/Lscaling_%s_uniform_tlFrob_lowL_claude.png" % CHTAG
fig.savefig(fn, dpi=130)
print("wrote", fn)
