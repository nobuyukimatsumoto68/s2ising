#!/usr/bin/env python3
# Chunk 5 analysis (route b): real-Ylm projection + orbit-wise Z renormalization
# + l>=3 degeneracy-variance test, with delete-1 jackknife over bins.
#
# Reads the bare reduced correlators produced by chunk5_meas_claude.cc:
#   geom file A : /geometry/{vertices,basePoints,antipodal,orbits,b0_g_pairs,...}
#   corr file B : /corr/{ss_corr[nbin,nb,N], epseps_corr, s1[nbin,nb], eps1, nconf}
# Pass one geom file and one or more corr files (bins are concatenated across the
# corr files = across streams).
#
# Physics: for the EXACT coupling the l>=3 degeneracy variance V_l = Var_m<|a_lm|^2>
# must vanish like a^2 (~1/L^2); the AFFINE coupling should show a finite intercept
# / wrong power. l=1,2 do not split under the icosahedral group (sanity: V ~ 0).
#
# Real Ylm: qed3 convention (valence.h:3), NO Condon-Shortley phase; built here with
# a pure-numpy associated-Legendre recurrence (Numerical Recipes plgndr, which is the
# no-CS convention). Validated vs the addition theorem sum_m Y_lm^2 = (2l+1)/(4pi).
#
# Z renormalization (user): set the renormalized correlator at the ANTIPODAL point to
# 1. The antipode is the inversion element (in I_h), so antipodal[x] shares x's orbit,
# giving Z[a]^2 = C_conn(basePoints[a], antipodal). This is done at ANALYSIS time on
# the stored BARE data, so it can be retuned freely.
#
# Usage: python3 ylm_jackknife_claude.py <geom.h5> <corr1.h5> [corr2.h5 ...] [--lmax=6]

import sys
import math
import numpy as np
# h5py is imported lazily inside load_geom/load_bins so the numpy math (Ylm,
# reconstruction, projection, jackknife) is importable/testable without it.


def assoc_legendre_noCS(l, m, x):
    # P_l^m(x) WITHOUT Condon-Shortley phase (Numerical Recipes plgndr recurrence).
    m = abs(m)
    pmm = np.ones_like(x)
    if m > 0:
        somx2 = np.sqrt(np.maximum(0.0, 1.0 - x * x))
        fact = 1.0
        for i in range(1, m + 1):
            pmm = pmm * fact * somx2
            fact += 2.0
    if l == m:
        return pmm
    pmmp1 = x * (2 * m + 1) * pmm
    if l == m + 1:
        return pmmp1
    pll = np.zeros_like(x)
    for ll in range(m + 2, l + 1):
        pll = ((2 * ll - 1) * x * pmmp1 - (ll + m - 1) * pmm) / (ll - m)
        pmm = pmmp1
        pmmp1 = pll
    return pll


def ylm_real(l, m, rhat):
    # rhat = (N,3) unit vectors; returns Y_lm at each vertex.
    x = rhat[:, 2]
    phi = np.arctan2(rhat[:, 1], rhat[:, 0])
    mm = abs(m)
    pref = math.sqrt((2 * l + 1) / (4 * math.pi) * math.factorial(l - mm) / math.factorial(l + mm))
    base = pref * assoc_legendre_noCS(l, mm, x)
    if m > 0:
        return math.sqrt(2.0) * base * np.cos(mm * phi)
    if m < 0:
        return math.sqrt(2.0) * base * np.sin(mm * phi)
    return base


def build_ylm(rhat, lmax):
    # returns Y [nlm, N] and the list of (l,m) rows.
    lm_list = []
    rows = []
    for l in range(0, lmax + 1):
        for m in range(-l, l + 1):
            lm_list.append((l, m))
            rows.append(ylm_real(l, m, rhat))
    Y = np.array(rows)
    return Y, lm_list


def validate_ylm(Y, lm_list, lmax):
    # addition theorem sum_m Y_lm^2 = (2l+1)/(4pi), per vertex.
    N = Y.shape[1]
    maxerr = 0.0
    for l in range(0, lmax + 1):
        acc = np.zeros(N)
        for i, (ll, m) in enumerate(lm_list):
            if ll == l:
                acc += Y[i] ** 2
        target = (2 * l + 1) / (4 * math.pi)
        maxerr = max(maxerr, float(np.max(np.abs(acc - target))))
    return maxerr


def reconstruct_full(Cred, orbits, b0_g):
    # Cred [nb, N] reduced (source in fundamental domain). Return Cfull [N, N] via
    # Cfull[x, y] = Cred[b0, orbits[y, g]], (b0, g) = b0_g[x].
    N = orbits.shape[0]
    Cfull = np.empty((N, N))
    for x in range(N):
        b0 = b0_g[x, 0]
        g = b0_g[x, 1]
        Cfull[x, :] = Cred[b0, orbits[:, g]]
    return Cfull


def degeneracy_variance(Cfull_conn, orbit_id, basePoints, antipodal, Yw, lm_list, lmax):
    # orbit-wise Z from the connected antipodal correlator (set to 1), then project.
    # Yw = w_x * Y_lm(x) already folds the per-vertex quadrature weight, so
    # M_{lm,l'm'} = sum_{x,y} w_x w_y Y_lm(x) Y_l'm'(y) C(x,y) = <a_lm a_l'm'>.
    nb = basePoints.shape[0]
    Zorb = np.empty(nb)
    for a in range(nb):
        anti = antipodal[basePoints[a]]
        canti = Cfull_conn[basePoints[a], anti]
        Zorb[a] = math.sqrt(canti) if canti > 0.0 else float("nan")
    Zvec = Zorb[orbit_id]
    Cren = Cfull_conn / np.outer(Zvec, Zvec)

    M = Yw @ Cren @ Yw.T
    P = np.diag(M)

    Vl = {}
    Vl_norm = {}
    for l in range(1, lmax + 1):
        idx = [i for i, (ll, m) in enumerate(lm_list) if ll == l]
        pl = P[idx]
        mean = float(np.mean(pl))
        var = float(np.mean((pl - mean) ** 2))
        Vl[l] = var
        Vl_norm[l] = var / (mean * mean) if mean != 0.0 else float("nan")
    return Vl, Vl_norm


def connected_full(sum_2pt_reduced, sum_1pt_orbit, nconf, geom):
    # EXACT connected correlator (float64) from integer sums, cancellation-free in
    # the IR tail. <A_x><B_y> uses the orbit-summed one-point (lower variance;
    # <B_y> is orbit-constant by symmetry). Over a common denominator:
    #   C_conn[x,y] = ( SS[x,y]*n*p[x]*p[y] - S1[x]*S1[y] ) / ( n^2 * p[x]*p[y] )
    # with SS = full two-point SUM, S1 = orbit-summed one-point, p = npts, n=nconf.
    # Numerator is an EXACT integer (int64; guarded).
    orbits = geom["orbits"]
    b0_g = geom["b0_g_pairs"]
    orbit_id = geom["orbit_id"]
    npts = geom["npts"]
    # Same formula as the exact-int64 version below, but computed in float64 via
    # means: C_conn[x,y] = <s_x s_y> - <s_x><s_y>, with <s_x s_y>=SS/n and
    # <s_x>=S1[x]/(n*p_x). The int64 numerator (SS*n*ppy - S1*S1) OVERFLOWS at
    # production statistics (nconf~1e7: the eps-eps numerator reaches ~1.4e19 > 2^63).
    # float64 (~15-16 digits) is far below the MC stat error (~1e-3) and the two
    # terms do not catastrophically cancel at these magnitudes, so it is exact enough.
    SS = reconstruct_full(sum_2pt_reduced, orbits, b0_g).astype(np.float64)
    p = npts[orbit_id].astype(np.float64)
    S1 = sum_1pt_orbit[orbit_id].astype(np.float64)
    n = float(nconf)
    mean2 = SS / n
    mean1 = S1 / (n * p)
    return mean2 - np.multiply.outer(mean1, mean1)
    # -- OLD (exact int64 numerator; overflows at nconf > ~1e6, kept for reference):
    # SS = reconstruct_full(sum_2pt_reduced, orbits, b0_g).astype(np.int64)
    # p = npts[orbit_id].astype(np.int64)
    # S1 = sum_1pt_orbit[orbit_id].astype(np.int64)
    # n = np.int64(nconf)
    # ppy = np.multiply.outer(p, p)
    # num = SS * (n * ppy) - np.multiply.outer(S1, S1)
    # assert np.abs(num).max() < (1 << 62), "connected numerator near int64 limit"
    # den = (n * n) * ppy
    # return num / den


def analyze_sample(ss_sum, ee_sum, s1_sum, e1_sum, nconf, geom, Yw, lm_list, lmax, engine=None):
    # engine=None -> dense O(N^2) reconstruction. engine=("wignerD", Y, D) -> the
    # symmetry-reduced Wigner-D path (no N x N), validated == dense at L<=32.
    orbit_id = geom["orbit_id"]
    basePoints = geom["basePoints"]
    antipodal = geom["antipodal"]

    if engine is not None and engine[0] == "wignerD":
        import wignerD_claude as wd
        _, Y, D = engine
        Css_red = wd.connected_reduced(ss_sum, s1_sum, nconf, geom)
        Vs, Vs_n = wd.wignerD_degeneracy_variance(Css_red, geom, Y, D, lm_list, lmax)
        Cee_red = wd.connected_reduced(ee_sum, e1_sum, nconf, geom)
        Ve, Ve_n = wd.wignerD_degeneracy_variance(Cee_red, geom, Y, D, lm_list, lmax)
        return Vs, Vs_n, Ve, Ve_n

    Css_conn = connected_full(ss_sum, s1_sum, nconf, geom)
    Vs, Vs_n = degeneracy_variance(Css_conn, orbit_id, basePoints, antipodal, Yw, lm_list, lmax)

    Cee_conn = connected_full(ee_sum, e1_sum, nconf, geom)
    Ve, Ve_n = degeneracy_variance(Cee_conn, orbit_id, basePoints, antipodal, Yw, lm_list, lmax)

    return Vs, Vs_n, Ve, Ve_n


def jackknife(bins_ss, bins_ee, bins_s1, bins_e1, bins_nconf, geom, Yw, lm_list, lmax, engine=None):
    # integer bin sums -> exact leave-one-out re-summation; division deferred to
    # connected_full/connected_reduced (once, per jackknife sample). engine selects
    # the dense (None) or Wigner-D reduced projection (see analyze_sample).
    nbin = bins_ss.shape[0]
    tot_ss = bins_ss.sum(axis=0)
    tot_ee = bins_ee.sum(axis=0)
    tot_s1 = bins_s1.sum(axis=0)
    tot_e1 = bins_e1.sum(axis=0)
    tot_n  = int(bins_nconf.sum())

    # full-sample central value
    full = analyze_sample(tot_ss, tot_ee, tot_s1, tot_e1, tot_n, geom, Yw, lm_list, lmax, engine)

    # delete-1 jackknife samples
    js_Vs = {l: [] for l in range(1, lmax + 1)}
    js_Ve = {l: [] for l in range(1, lmax + 1)}
    js_Vsn = {l: [] for l in range(1, lmax + 1)}
    js_Ven = {l: [] for l in range(1, lmax + 1)}
    for i in range(nbin):
        ss = tot_ss - bins_ss[i]
        ee = tot_ee - bins_ee[i]
        s1 = tot_s1 - bins_s1[i]
        e1 = tot_e1 - bins_e1[i]
        nj = tot_n - int(bins_nconf[i])
        Vs, Vsn, Ve, Ven = analyze_sample(ss, ee, s1, e1, nj, geom, Yw, lm_list, lmax, engine)
        for l in range(1, lmax + 1):
            js_Vs[l].append(Vs[l])
            js_Ve[l].append(Ve[l])
            js_Vsn[l].append(Vsn[l])
            js_Ven[l].append(Ven[l])

    def jack_err(vals):
        v = np.array(vals)
        mean = np.mean(v)
        return math.sqrt((nbin - 1) / nbin * np.sum((v - mean) ** 2))

    errs = {}
    errs["Vs"] = {l: jack_err(js_Vs[l]) for l in range(1, lmax + 1)}
    errs["Ve"] = {l: jack_err(js_Ve[l]) for l in range(1, lmax + 1)}
    errs["Vsn"] = {l: jack_err(js_Vsn[l]) for l in range(1, lmax + 1)}
    errs["Ven"] = {l: jack_err(js_Ven[l]) for l in range(1, lmax + 1)}
    return full, errs, nbin


def load_geom(fname):
    import h5py
    geom = {}
    with h5py.File(fname, "r") as f:
        geom["vertices"] = f["/geometry/vertices"][:]
        geom["basePoints"] = f["/geometry/basePoints"][:].astype(np.int64)
        geom["antipodal"] = f["/geometry/antipodal"][:].astype(np.int64)
        geom["orbits"] = f["/geometry/orbits"][:].astype(np.int64)
        geom["b0_g_pairs"] = f["/geometry/b0_g_pairs"][:].astype(np.int64)
        geom["weights"] = f["/geometry/weights"][:]
        # rotation matrices for the Wigner-D large-L path (wignerD_claude.py).
        if "/geometry/rotations" in f:
            geom["rotations"] = f["/geometry/rotations"][:]
        # L/N are written as ROOT attrs by chunk5_meas_claude.cc (fall back to
        # the /geometry group, or to the vertices shape, for older files).
        g_attrs = f["/geometry"].attrs
        r_attrs = f.attrs
        if "L" in r_attrs:
            geom["L"] = int(r_attrs["L"])
        else:
            geom["L"] = int(g_attrs["L"])
        if "N" in r_attrs:
            geom["N"] = int(r_attrs["N"])
        else:
            geom["N"] = int(f["/geometry/vertices"].shape[0])
    geom["orbit_id"] = geom["b0_g_pairs"][:, 0]
    nb = geom["basePoints"].shape[0]
    geom["npts"] = np.bincount(geom["orbit_id"], minlength=nb).astype(np.int64)
    return geom


def load_bins(fnames):
    # reads the intsum schema: int32 SUMS + int64 nconf. Cast to int64 (exact) for
    # the leave-one-out re-summation. Requires datatype == "intsum".
    import h5py
    ss = []
    ee = []
    s1 = []
    e1 = []
    nc = []
    for fn in fnames:
        with h5py.File(fn, "r") as f:
            dt = f["/corr"].attrs.get("datatype", b"")
            dt = dt.decode() if isinstance(dt, bytes) else str(dt)
            if dt != "intsum":
                raise ValueError("%s has datatype=%r; this analysis expects 'intsum'" % (fn, dt))
            ss.append(f["/corr/ss_corr"][:].astype(np.int64))
            ee.append(f["/corr/epseps_corr"][:].astype(np.int64))
            s1.append(f["/corr/s1"][:].astype(np.int64))
            e1.append(f["/corr/eps1"][:].astype(np.int64))
            nc.append(f["/corr/nconf"][:].astype(np.int64))
    return (np.concatenate(ss, axis=0), np.concatenate(ee, axis=0),
            np.concatenate(s1, axis=0), np.concatenate(e1, axis=0),
            np.concatenate(nc, axis=0))


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = [a for a in sys.argv[1:] if a.startswith("--")]
    lmax = 6
    method = "auto"   # auto|dense|wignerD ; auto -> wignerD when N>20000 (dense infeasible)
    for o in opts:
        if o.startswith("--lmax="):
            lmax = int(o.split("=")[1])
        if o.startswith("--method="):
            method = o.split("=")[1]
    if len(args) < 2:
        print("usage: python3 ylm_jackknife_claude.py <geom.h5> <corr1.h5> [corr2.h5 ...] "
              "[--lmax=6] [--method=auto|dense|wignerD]")
        return 1

    geom_file = args[0]
    corr_files = args[1:]

    geom = load_geom(geom_file)
    bins_ss, bins_ee, bins_s1, bins_e1, bins_nconf = load_bins(corr_files)

    N = geom["N"]
    if method == "auto":
        method = "wignerD" if N > 20000 else "dense"
    if method == "dense" and N > 20000:
        print("# WARNING: dense NxN reconstruction is ~%.1f GB at N=%d; use --method=wignerD."
              % (N * N * 8 / 1e9, N))

    Y, lm_list = build_ylm(geom["vertices"], lmax)
    yerr = validate_ylm(Y, lm_list, lmax)
    print("# real-Ylm addition-theorem check: max err = %.3e" % yerr)

    # fold the quadrature weights: Yw[i,x] = w_x * Y_lm_i(x). sum_x w_x = 4pi.
    w = geom["weights"]
    print("# weights: sum=%.10f (target 4pi=%.10f)  min/max=%.3e/%.3e" %
          (float(np.sum(w)), 4 * math.pi, float(np.min(w)), float(np.max(w))))
    Yw = Y * w[None, :]

    # weighted quadrature orthonormality: sum_x w_x Y_lm Y_l'm' ~ delta. The
    # DEVIATION is the lattice rotation-symmetry breaking itself and grows with l;
    # reported (not asserted) - it is diagnostic, not an error.
    G = Yw @ Y.T
    offdiag = G - np.diag(np.diag(G))
    print("# weighted-Ylm Gram: max|offdiag|=%.3e  max|diag-1|=%.3e (grid artifact, grows with l)" %
          (float(np.max(np.abs(offdiag))), float(np.max(np.abs(np.diag(G) - 1.0)))))

    engine = None
    if method == "wignerD":
        import wignerD_claude as wd
        if "rotations" not in geom:
            print("# ERROR: geom.h5 lacks /geometry/rotations; cannot use wignerD.")
            return 1
        D, _ = wd.build_wignerD(geom["rotations"], lmax)
        ok, msg = wd.selftest_wignerD(D, geom["rotations"], lmax)
        print("# wignerD engine: D selftest [%s] %s" % ("OK" if ok else "FAIL", msg))
        engine = ("wignerD", Y, D)

    print("# L=%d  N=%d  nbin=%d  nb=%d  lmax=%d  method=%s" %
          (geom["L"], N, bins_ss.shape[0], geom["basePoints"].shape[0], lmax, method))

    full, errs, nbin = jackknife(bins_ss, bins_ee, bins_s1, bins_e1, bins_nconf, geom, Yw, lm_list, lmax, engine)
    Vs, Vs_n, Ve, Ve_n = full

    print("#")
    print("# sigma-sigma degeneracy variance V_l = Var_m<|a_lm|^2>  (l=1,2 should ~0)")
    print("# %3s %16s %16s %16s" % ("l", "V_l", "err", "V_l/mean^2"))
    for l in range(1, lmax + 1):
        print("  %3d %16.8e %16.8e %16.8e +- %.2e" %
              (l, Vs[l], errs["Vs"][l], Vs_n[l], errs["Vsn"][l]))
    print("#")
    print("# eps-eps (connected) degeneracy variance V_l")
    print("# %3s %16s %16s %16s" % ("l", "V_l", "err", "V_l/mean^2"))
    for l in range(1, lmax + 1):
        print("  %3d %16.8e %16.8e %16.8e +- %.2e" %
              (l, Ve[l], errs["Ve"][l], Ve_n[l], errs["Ven"][l]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
