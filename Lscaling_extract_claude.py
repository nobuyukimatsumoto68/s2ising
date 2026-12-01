#!/usr/bin/env python3
# L-scaling extractor: bias-corrected tlFrob (traceless Frobenius, ~ breaking amplitude ~ a^2)
# central value +- jackknife error, for ALL l=3..12, BOTH channels (sigma-sigma connected,
# eps-eps full <ee>), all 6 arms, per L. Output a tidy .dat for the V-vs-1/L^2 scaling.
#
# Why bias-corrected: tlFrob is a norm of the noisy M, so E[tlFrob^2]=true^2 + c/N_config -- a
# positive floor that FAKES a nonzero a->0 intercept (the very "affine tail" we test for) and,
# with mixed x16/x8/x1 statistics, is L-dependent. Jackknife bias correction
#   V_BC = n*V_full - (n-1)*V_bar
# removes the O(1/N) floor so a surviving intercept is physics, not statistics.
# See s2ising_Lscaling_impl_plan_claude.md, memory [[breaking-measures-sn]].
#
# Usage: python3 Lscaling_extract_claude.py 16 24 32   (>> Lscaling_claude.dat)

import sys
import glob
import math
import numpy as np

import ylm_jackknife_claude as yj
import wignerD_claude as wd

LMAX = 12
LS = list(range(3, 13))
GEOMS = ["uniform", "optimized", "optimized_jin"]
COUPS = ["exact", "affine"]


def tlfrob_l(M, idx):
    Ml = M[np.ix_(idx, idx)]
    n = len(idx)
    tr = float(np.trace(Ml))
    tr2 = float(np.trace(Ml @ Ml))
    return math.sqrt(max(tr2 - tr * tr / n, 0.0))


def M_from_reduced(Cred, geom, Y, D):
    # Cred = reduced correlator (connected ss, or full <ee>); orbit-Z from its own antipodal
    # element; M = full projection with Z folded into the leg weight (u = w/Zvec).
    Zvec, _ = wd.zvec_self(Cred, geom)
    return wd.full_M(Cred, geom, Y, D, LMAX, geom["weights"] / Zvec)


def load_rebinned(corr_files, target, channel):
    # STREAMING rebin-on-load: yj.load_bins concatenates every raw bin of every stream
    # as int64 first (L64 x8 -> ~196 GB -> OOM). Instead rebin each stream to
    # K = round(target/nstream) super-bins AS it is read, so only ONE stream's 2-pt
    # array is resident (channel-aware: load ss OR ee, not both). Peak ~25 GB at L64.
    # Bins are independent, so per-stream summing then concatenating is an exact
    # equivalent of load-all-then-rebin for the jackknife (memory [[farming-strategy]]).
    import h5py
    from breaking_sn_table_claude import rebin
    nstream = len(corr_files)
    K = max(1, int(round(target / float(nstream))))
    acc2 = []
    acc1 = []
    accn = []
    for fn in corr_files:
        with h5py.File(fn, "r") as f:
            dt = f["/corr"].attrs.get("datatype", b"")
            dt = dt.decode() if isinstance(dt, bytes) else str(dt)
            if dt != "intsum":
                raise ValueError("%s datatype=%r, expected intsum" % (fn, dt))
            n = f["/corr/nconf"][:].astype(np.int64)
            if channel == "sigma":
                two = f["/corr/ss_corr"][:].astype(np.int64)
                one = f["/corr/s1"][:].astype(np.int64)
            else:
                two = f["/corr/epseps_corr"][:].astype(np.int64)
                one = None
        acc2.append(rebin(two, K))
        accn.append(rebin(n, K))
        if one is not None:
            acc1.append(rebin(one, K))
        del two
        del one
    b2 = np.concatenate(acc2, axis=0)
    bn = np.concatenate(accn, axis=0)
    b1 = np.concatenate(acc1, axis=0) if acc1 else None
    return b2, b1, bn


def scan_ensemble(geom_file, corr_files, channel):
    geom = yj.load_geom(geom_file)
    # streaming rebin-on-load (memory-safe for the x8 pooled L48/L64 arrays)
    b2, b1, bn = load_rebinned(corr_files, 100, channel)
    Y, lm = yj.build_ylm(geom["vertices"], LMAX)
    D, _ = wd.build_wignerD(geom["rotations"], LMAX)
    lblocks = {l: [i for i, (ll, m) in enumerate(lm) if ll == l] for l in LS}

    nbin = b2.shape[0]
    tot2 = b2.sum(0)
    totn = int(bn.sum())
    tot1 = b1.sum(0) if b1 is not None else None

    def reduced(sum2, sum1, n):
        if channel == "sigma":
            return wd.connected_reduced(sum2, sum1, n, geom)
        return sum2.astype(np.float64) / float(n)      # full <ee>

    Mf = M_from_reduced(reduced(tot2, tot1, totn), geom, Y, D)
    full = {l: tlfrob_l(Mf, lblocks[l]) for l in LS}

    reps = {l: [] for l in LS}
    for i in range(nbin):
        s1i = (tot1 - b1[i]) if b1 is not None else None
        Mi = M_from_reduced(reduced(tot2 - b2[i], s1i, totn - int(bn[i])), geom, Y, D)
        for l in LS:
            reps[l].append(tlfrob_l(Mi, lblocks[l]))

    fac = (nbin - 1.0) / nbin
    out = {}
    for l in LS:
        arr = np.array(reps[l])
        vbar = arr.mean()
        err = math.sqrt(fac * np.sum((arr - vbar) ** 2))
        vbc = nbin * full[l] - (nbin - 1.0) * vbar          # bias-corrected central
        out[l] = (full[l], vbc, err)
    return out


def main():
    # positional args = L list; optional --geom=/--coup= restrict to ONE arm (for
    # per-arm batch jobs), --out=FILE writes there instead of stdout (avoids write
    # races when many jobs run concurrently).
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = [a for a in sys.argv[1:] if a.startswith("--")]
    Ls = [int(a) for a in args] or [16, 24, 32]
    geoms = GEOMS
    coups = COUPS
    outf = None
    for o in opts:
        if o.startswith("--geom="):
            geoms = [o.split("=", 1)[1]]
        if o.startswith("--coup="):
            coups = [o.split("=", 1)[1]]
        if o.startswith("--out="):
            outf = o.split("=", 1)[1]
    fh = open(outf, "w") if outf else sys.stdout
    fh.write("# L  invL2  channel  arm  l  tlFrob_full  tlFrob_BC  err\n")
    for L in Ls:
        invL2 = 1.0 / (L * L)
        for g in geoms:
            for c in coups:
                d = "prod/ens_%s_%s_L%d" % (g, c, L)
                cf = sorted(glob.glob(d + "/corr_s*.h5"))
                if not cf:
                    continue
                for ch in ["sigma", "eps"]:
                    res = scan_ensemble(d + "/geom.h5", cf, ch)
                    for l in LS:
                        vf, vbc, err = res[l]
                        fh.write("%d %.6e %-5s %-20s %2d %12.5e %12.5e %11.4e\n"
                                 % (L, invL2, ch, "%s_%s" % (g, c), l, vf, vbc, err))
                    fh.flush()
                    sys.stderr.write("done L%d %s_%s %s\n" % (L, g, c, ch))
                    sys.stderr.flush()
    if outf:
        fh.close()


if __name__ == "__main__":
    sys.exit(main())
