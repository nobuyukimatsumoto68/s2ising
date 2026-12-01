#!/usr/bin/env python3
# Intercept fit for the L-scaling refutation test.
#
# Refutation logic (memory [[breaking-measures-sn]], [[project-goal]]): the rotational
# breaking should restore as a->0. Fit the breaking measure V vs x=1/L and read the
# a->0 INTERCEPT V0=V(x=0):
#   exact coupling  -> V0 consistent with 0 (SO(3) restored),
#   affine coupling -> V0 nonzero at high significance = a coupling that does NOT
#                      restore rotational symmetry in the continuum  ==> refutes the
#                      affine conjecture (R. C. Brower & E. K. Owen, arXiv:2407.00459).
#
# Model: tlFrob ~ a ~ 1/L (linear) -> fit V = V0 + A*x, x=1/L  (weighted LSQ).
#        matVar ~ a^2 ~ 1/L^2      -> fit V = V0 + A*u, u=(1/L)^2.
# Fit the BIAS-CORRECTED column by default: V0 is exactly where a residual O(1/N)
# noise floor would fake a nonzero intercept, so the jackknife bias correction
# (V_BC = n*V_full - (n-1)*V_bar, done in Lscaling_extract_claude.py) is essential here.
#
# Per-L points are INDEPENDENT ensembles -> no cross-L correlation -> a weighted linear
# fit with the per-point jackknife errors gives a valid intercept error from the fit
# covariance. chi2/dof reports whether the linear (or quadratic) model holds.
#
# Usage:
#   python3 Lscaling_fit_claude.py [datfile] [--measure=tlFrob|matVar] [--use=BC|full]
#            [--channel=sigma|eps] [--arm=uniform] [--ls=3,4,5,6,10,12]
#            [--lmin=12] [--lmax=36] [--plot=5]

import sys
import math
import numpy as np


def parse():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a[2:])
    dat = args[0] if args else "Lscaling_all_L1664_claude.dat"
    return dat, opts


def load(dat):
    # columns: L invL2 channel arm l tlFrob_full tlFrob_BC err
    rows = []
    for ln in open(dat):
        if ln.startswith("#") or not ln.strip():
            continue
        p = ln.split()
        rows.append(dict(L=int(p[0]), channel=p[2], arm=p[3], l=int(p[4]),
                         full=float(p[5]), bc=float(p[6]), err=float(p[7])))
    return rows


def wlinfit(x, y, s):
    # weighted y = a + b x ; returns a (intercept), sig_a, b, sig_b, chi2, dof
    w = 1.0 / (s * s)
    S = w.sum()
    Sx = (w * x).sum()
    Sy = (w * y).sum()
    Sxx = (w * x * x).sum()
    Sxy = (w * x * y).sum()
    D = S * Sxx - Sx * Sx
    a = (Sxx * Sy - Sx * Sxy) / D
    b = (S * Sxy - Sx * Sy) / D
    va = Sxx / D
    vb = S / D
    chi2 = float((w * (y - a - b * x) ** 2).sum())
    return a, math.sqrt(va), b, math.sqrt(vb), chi2, len(x) - 2


def measure_arrays(rows, channel, arm, l, use, measure, lmin, lmax):
    sel = [r for r in rows if r["channel"] == channel and r["arm"] == arm and r["l"] == l
           and lmin <= r["L"] <= lmax]
    sel.sort(key=lambda r: r["L"])
    if len(sel) < 3:
        return None
    L = np.array([r["L"] for r in sel], float)
    n = 2 * l + 1
    tl = np.array([r[use] for r in sel], float)          # tlFrob (full or BC)
    tlerr = np.array([r["err"] for r in sel], float)
    if measure == "tlFrob":
        x = 1.0 / L
        y = tl
        ye = tlerr
    else:  # matVar = tlFrob^2/n ; regress on u=(1/L)^2 ; err propagated dV=2 tl err /n
        x = (1.0 / L) ** 2
        y = tl * tl / n
        ye = 2.0 * np.abs(tl) * tlerr / n
    return L, x, y, ye


def main():
    dat, opts = parse()
    measure = opts.get("measure", "tlFrob")
    use = "bc" if opts.get("use", "BC").upper() == "BC" else "full"
    channel = opts.get("channel", "sigma")
    arm = opts.get("arm", "uniform")
    lmin = int(opts.get("lmin", 0))
    lmax = int(opts.get("lmax", 999))
    rows = load(dat)
    lpresent = sorted(set(r["l"] for r in rows))
    ls = [int(v) for v in opts["ls"].split(",")] if "ls" in opts else lpresent

    print("# intercept fit  dat=%s  measure=%s  use=%s  channel=%s  arm=%s_{exact,affine}  Lrange=[%d,%d]"
          % (dat, measure, use.upper(), channel, arm, lmin, lmax))
    print("# model: %s = V0 + A*%s   (V0 = a->0 intercept; sig = V0/err)"
          % (measure, "(1/L)" if measure == "tlFrob" else "(1/L)^2"))
    print("# %-2s %-7s %11s %11s %6s %11s %8s | %s" %
          ("l", "coup", "V0", "errV0", "sig", "slopeA", "chi2/dof", "V0_aff-V0_ex (sig)"))
    for l in ls:
        res = {}
        for coup in ["exact", "affine"]:
            a = measure_arrays(rows, channel, "%s_%s" % (arm, coup), l, use, measure, lmin, lmax)
            if a is None:
                continue
            L, x, y, ye = a
            V0, eV0, A, eA, chi2, dof = wlinfit(x, y, ye)
            res[coup] = (V0, eV0, A, chi2, dof)
            sig = V0 / eV0 if eV0 > 0 else float("nan")
            print("  %-2d %-7s %11.4e %11.4e %6.1f %11.4e %8.2f" %
                  (l, coup, V0, eV0, sig, A, chi2 / dof if dof > 0 else float("nan")), end="")
            if coup == "exact":
                print()
        # exact-vs-affine intercept difference (independent -> errors add in quadrature)
        if "exact" in res and "affine" in res:
            d = res["affine"][0] - res["exact"][0]
            ed = math.hypot(res["affine"][1], res["exact"][1])
            print(" | dV0=%+.3e +- %.3e (%.1f sig)" % (d, ed, d / ed if ed > 0 else float("nan")))
        else:
            print()

    if "plot" in opts:
        make_plot(rows, channel, arm, int(opts["plot"]), use, measure, lmin, lmax, dat)


def make_plot(rows, channel, arm, l, use, measure, lmin, lmax, dat):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    xlab = r"$1/L$" if measure == "tlFrob" else r"$(1/L)^2$"
    for coup, col, filled in [("exact", "#1f77b4", True), ("affine", "#d62728", False)]:
        a = measure_arrays(rows, channel, "%s_%s" % (arm, coup), l, use, measure, lmin, lmax)
        if a is None:
            continue
        L, x, y, ye = a
        V0, eV0, A, eA, chi2, dof = wlinfit(x, y, ye)
        ax.errorbar(x, y, yerr=ye, color=col, marker="o" if filled else "s",
                    mfc=col if filled else "none", mec=col, ls="none", ms=7, capsize=2,
                    label="%s data" % coup)
        xr = np.array([0.0, x.max()])
        ax.plot(xr, V0 + A * xr, color=col, ls="-" if filled else "--", lw=1.2)
        ax.errorbar([0.0], [V0], yerr=[eV0], color=col, marker="D", ms=9, capsize=4,
                    label=r"%s $V_0$=%.2e$\pm$%.1e" % (coup, V0, eV0))
    ax.axhline(0.0, color="0.6", lw=0.8, ls=":")
    ax.set_xlabel(xlab)
    ax.set_ylabel(r"%s$_{\ell=%d}$ (%s, %s)" % (measure, l, channel, arm))
    ax.set_title(r"a$\to$0 intercept: %s %s $\ell=%d$  (%s, L in [%d,%d])"
                 % (measure, channel, l, use.upper(), lmin, lmax))
    ax.grid(True, ls=":", alpha=0.4)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fn = "figures/Lscaling_intercept_%s_%s_%s_l%d_claude.png" % (measure, channel, arm, l)
    fig.savefig(fn, dpi=130)
    print("# wrote", fn)


if __name__ == "__main__":
    main()
