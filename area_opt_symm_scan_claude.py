r"""S0 (s2ising_primal_opt_impl_plan_claude.md, "Symmetric arm"): I_h-constrained area optimization at L=4.

Usage: python3 area_opt_symm_scan_claude.py

At L=4 the I_h-symmetric placements have 2 DOF: the two vertex orbits of size 60 each have a
representative whose stabilizer is a single reflection, so the representative can only move inside
that mirror plane (rotation by an angle t about the plane normal). All other orbits (12 icosahedron
vertices, 30 edge midpoints) are fixed. Group-filling with the 120 I_h matrices gives the whole sphere.

This parametrization is built from the group alone (independent of the C++ \xi / \zeta frames), so it
is a cross-check for optimizer_symm_claude.h.

Reports, over (t1, t2):
  - the relative std of the spherical triangle areas (= the user's std of site_volumes / mean while
    all triangles are acute)
  - the largest flat triangle angle (> 90 deg = obtuse = FAILURE region)
  - the minimum of the spread, with and without the all-acute restriction
  - Rohan's L=4 q5 point (vertices_optimized_L4.dat) in the same coordinates
Writes the grid to area_opt_symm_scan_L4_claude.dat (t1 t2 relstd maxangle).

Sources:
  spherical triangle area: A. Van Oosterom and J. Strackee, IEEE Trans. Biomed. Eng. BME-30 (1983) 125
  Nelder-Mead (scipy, 2-D refinement): J. A. Nelder and R. Mead, Comput. J. 7 (1965) 308
"""

import numpy as np
from scipy.optimize import minimize
from scipy.spatial import ConvexHull

from area_opt_analyze_claude import flat_angles
from area_opt_analyze_claude import icosahedral_group
from area_opt_analyze_claude import spherical_areas

L = 4


def build_orbit_maps(r_uni, mats):
    # perm[g][i] = index of g r_i
    perms = []
    for M in mats:
        d = (r_uni @ M.T) @ r_uni.T
        perm = np.argmax(d, axis=1)
        assert np.all(np.max(d, axis=1) > 1.0 - 1e-10)
        perms.append(perm)
    perms = np.array(perms)
    nv = len(r_uni)
    orbit_of = -np.ones(nv, dtype=int)
    orbits = []
    for i in range(nv):
        if orbit_of[i] >= 0:
            continue
        members = np.unique(perms[:, i])
        orbit_of[members] = len(orbits)
        orbits.append(members)
    return perms, orbits


def mirror_normal(rep, r_uni, mats, perms):
    # stabilizer of a size-60 orbit point = {1, reflection}; normal = eigenvector with eigenvalue -1
    stab = []
    for ig, M in enumerate(mats):
        if perms[ig][rep] == rep:
            stab.append(M)
    assert len(stab) == 2, "expected stabilizer of order 2, got %d" % len(stab)
    for M in stab:
        if np.allclose(M, np.eye(3)):
            continue
        w, v = np.linalg.eig(M)
        k = np.argmin(np.abs(w + 1.0))
        assert abs(w[k] + 1.0) < 1e-10
        n = np.real(v[:, k])
        return n / np.linalg.norm(n)
    raise RuntimeError("no reflection in stabilizer")


def configuration(ts, r_uni, mats, perms, reps, normals):
    r = r_uni.copy()
    for t, rep, n in zip(ts, reps, normals):
        v0 = r_uni[rep]
        vt = np.cos(t) * v0 + np.sin(t) * np.cross(n, v0)
        for ig, M in enumerate(mats):
            r[perms[ig][rep]] = M @ vt
    return r


def spread_and_angle(ts, r_uni, mats, perms, reps, normals, tris):
    r = configuration(ts, r_uni, mats, perms, reps, normals)
    a = spherical_areas(r, tris)
    return a.std() / a.mean(), flat_angles(r, tris).max()


def main():
    r_uni = np.loadtxt("area_opt_vertices_uniform_L%d_claude.dat" % L)
    tris = ConvexHull(r_uni).simplices
    mats = icosahedral_group(r_uni, tris)
    perms, orbits = build_orbit_maps(r_uni, mats)
    sizes = [len(o) for o in orbits]
    print("vertex orbit sizes:", sizes)
    reps = [int(o[0]) for o in orbits if len(o) == 60]
    assert len(reps) == 2, "expected 2 orbits of size 60 at L=4"
    normals = [mirror_normal(rep, r_uni, mats, perms) for rep in reps]

    # sanity: t=0 reproduces the uniform lattice; any t keeps I_h (checked by orbit-wise area spread)
    r0 = configuration([0.0, 0.0], r_uni, mats, perms, reps, normals)
    print("t=0 reproduces uniform: max |dr| = %.2e" % np.abs(r0 - r_uni).max())

    # Rohan's point in these coordinates: angle of his rep vertex inside the mirror plane
    r_ro = np.loadtxt("vertices_optimized_L4.dat")
    t_ro = []
    for rep, n in zip(reps, normals):
        v0 = r_uni[rep]
        w = r_ro[rep]
        off_plane = abs(np.dot(w, n))
        t = np.arctan2(np.dot(w, np.cross(n, v0)), np.dot(w, v0))
        t_ro.append(t)
        print("Rohan rep %d: off-mirror-plane component %.2e, t = %+.6f rad" % (rep, off_plane, t))
    r_ro_rebuilt = configuration(t_ro, r_uni, mats, perms, reps, normals)
    print("Rohan rebuilt from (t1,t2): max |dr| = %.2e" % np.abs(r_ro_rebuilt - r_ro).max())

    s_uni, ang_uni = spread_and_angle([0.0, 0.0], r_uni, mats, perms, reps, normals, tris)
    s_ro, ang_ro = spread_and_angle(t_ro, r_uni, mats, perms, reps, normals, tris)
    print("uniform : rel std %.6f  max angle %.3f deg" % (s_uni, ang_uni))
    print("Rohan   : rel std %.6f  max angle %.3f deg  (t1,t2) = (%+.5f, %+.5f)" % (s_ro, ang_ro, t_ro[0], t_ro[1]))

    # grid scan (half-width = 0.6 x the angular edge length)
    edge = np.arccos(np.clip(np.dot(r_uni[tris[0, 0]], r_uni[tris[0, 1]]), -1.0, 1.0))
    half = 0.6 * edge
    ngrid = 121
    t1s = np.linspace(-half, half, ngrid)
    t2s = np.linspace(-half, half, ngrid)
    rows = []
    best_all = (np.inf, None, None)
    best_acute = (np.inf, None, None)
    for t1 in t1s:
        for t2 in t2s:
            s, ang = spread_and_angle([t1, t2], r_uni, mats, perms, reps, normals, tris)
            r = configuration([t1, t2], r_uni, mats, perms, reps, normals)
            same_hull = len(ConvexHull(r).simplices) == len(tris) and set(map(tuple, np.sort(ConvexHull(r).simplices, axis=1))) == set(map(tuple, np.sort(tris, axis=1)))
            if not same_hull:
                s = np.nan
            rows.append([t1, t2, s, ang])
            if np.isfinite(s) and s < best_all[0]:
                best_all = (s, t1, t2)
            if np.isfinite(s) and ang < 90.0 and s < best_acute[0]:
                best_acute = (s, t1, t2)
    np.savetxt("area_opt_symm_scan_L%d_claude.dat" % L, np.array(rows), header="t1 t2 relstd_sph maxangle_deg  (relstd = nan where connectivity is no longer the convex hull)")
    print("grid %dx%d over |t| <= %.4f rad (0.6 edge)" % (ngrid, ngrid, half))
    print("grid min (valid triangulation): rel std %.6f at (%+.5f, %+.5f)" % best_all)
    print("grid min (all acute)          : rel std %.6f at (%+.5f, %+.5f)" % best_acute)

    # refine both minima with Nelder-Mead in 2-D
    def cost(ts):
        s, ang = spread_and_angle(ts, r_uni, mats, perms, reps, normals, tris)
        return s

    res = minimize(cost, x0=[best_all[1], best_all[2]], method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-14, "maxiter": 20000})
    s_min, ang_min = spread_and_angle(res.x, r_uni, mats, perms, reps, normals, tris)
    print("refined min : rel std %.8f  max angle %.3f deg  at (%+.6f, %+.6f)  [%s]" % (s_min, ang_min, res.x[0], res.x[1], res.message))
    res_ro = minimize(cost, x0=t_ro, method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-14, "maxiter": 20000})
    s_mr, ang_mr = spread_and_angle(res_ro.x, r_uni, mats, perms, reps, normals, tris)
    print("min from Rohan start: rel std %.8f  max angle %.3f deg  at (%+.6f, %+.6f)" % (s_mr, ang_mr, res_ro.x[0], res_ro.x[1]))


if __name__ == "__main__":
    main()
