"""M2 analysis of the M1 area-optimizer output (s2ising_primal_opt_impl_plan_claude.md, "Minimal path").

Usage: python3 area_opt_analyze_claude.py L [--prefix=area_opt_symm] [extra_vertex_file ...]

Reads <prefix>_vertices_uniform_L<L>_claude.dat (start) and <prefix>_vertices_L<L>_claude.dat (best),
prefix default "area_opt" (free arm; "area_opt_symm" = symmetric arm),
plus any extra vertex files (e.g. vertices_optimized_L4.dat = Rohan's q5 at L=4), and reports for each:
  - spread of spherical and flat triangle areas (rel. std, max/min)
  - largest flat triangle angle, number of obtuse triangles (site_volumes over-counts for those)
  - I_h symmetry breaking: within-orbit rel. std of spherical areas, using the triangle orbits of the
    UNIFORM lattice under I_h (rotation-independent, since areas are invariant)
  - vertex displacement from the uniform lattice in units of the mean uniform edge length, raw and after
    the best global rotation (Kabsch)
  - whether the fixed connectivity is still the Delaunay (convex-hull) triangulation

Sources:
  spherical triangle area: A. Van Oosterom and J. Strackee, IEEE Trans. Biomed. Eng. BME-30 (1983) 125
  best rotation: W. Kabsch, Acta Cryst. A32 (1976) 922
"""

import sys

import numpy as np
from scipy.spatial import ConvexHull


def spherical_areas(r, tris):
    a = r[tris[:, 0]]
    b = r[tris[:, 1]]
    c = r[tris[:, 2]]
    num = np.abs(np.einsum("ij,ij->i", a, np.cross(b, c)))
    den = 1.0 + np.einsum("ij,ij->i", a, b) + np.einsum("ij,ij->i", b, c) + np.einsum("ij,ij->i", c, a)
    return 2.0 * np.arctan2(num, den)


def flat_areas(r, tris):
    a = r[tris[:, 0]]
    b = r[tris[:, 1]]
    c = r[tris[:, 2]]
    return 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1)


def flat_angles(r, tris):
    out = []
    for k in range(3):
        p = r[tris[:, k]]
        q = r[tris[:, (k + 1) % 3]]
        s = r[tris[:, (k + 2) % 3]]
        u = q - p
        v = s - p
        cosang = np.einsum("ij,ij->i", u, v) / np.linalg.norm(u, axis=1) / np.linalg.norm(v, axis=1)
        out.append(np.degrees(np.arccos(np.clip(cosang, -1.0, 1.0))))
    return np.stack(out, axis=1)


def icosahedral_group(r_uni, tris):
    # I_h from the 12 valence-5 vertices of the uniform lattice (= icosahedron vertices):
    # every orthogonal M with M a = a', M b = b', M (a x b) = +-(a' x b') for adjacent icosahedron vertex pairs.
    nv = len(r_uni)
    degree = np.zeros(nv, dtype=int)
    edges = set()
    for t in tris:
        for k in range(3):
            i = int(t[k])
            j = int(t[(k + 1) % 3])
            edges.add((min(i, j), max(i, j)))
    for i, j in edges:
        degree[i] += 1
        degree[j] += 1
    ico = np.where(degree == 5)[0]
    assert len(ico) == 12, "expected 12 valence-5 vertices, got %d" % len(ico)
    P = r_uni[ico]
    dots = P @ P.T
    np.fill_diagonal(dots, -2.0)
    nn_dot = dots.max()
    a = P[0]
    b = P[np.argmax(dots[0])]
    B = np.column_stack([a, b, np.cross(a, b)])
    Binv = np.linalg.inv(B)
    mats = []
    for i in range(12):
        for j in range(12):
            if i == j:
                continue
            if abs(dots[i, j] - nn_dot) > 1e-8:
                continue
            for sign in (1.0, -1.0):
                A = np.column_stack([P[i], P[j], sign * np.cross(P[i], P[j])])
                mats.append(A @ Binv)
    assert len(mats) == 120, "expected |I_h| = 120, got %d" % len(mats)
    return mats


def triangle_orbits(r_uni, tris, mats):
    # union-find of triangles under the vertex permutations induced by I_h on the uniform lattice
    key = {}
    for it, t in enumerate(tris):
        key[tuple(sorted(int(v) for v in t))] = it
    parent = list(range(len(tris)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for M in mats:
        rot = r_uni @ M.T
        d = rot @ r_uni.T
        perm = np.argmax(d, axis=1)
        assert np.all(np.max(d, axis=1) > 1.0 - 1e-10), "group element does not map the lattice to itself"
        for it, t in enumerate(tris):
            img = tuple(sorted(int(perm[v]) for v in t))
            jt = key[img]
            ri = find(it)
            rj = find(jt)
            if ri != rj:
                parent[ri] = rj
    roots = np.array([find(i) for i in range(len(tris))])
    labels = np.unique(roots, return_inverse=True)[1]
    return labels


def kabsch_residual(r, r_ref):
    H = r.T @ r_ref
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    return r @ R.T


def report(name, r, r_uni, tris, labels, edge_mean):
    sph = spherical_areas(r, tris)
    flt = flat_areas(r, tris)
    ang = flat_angles(r, tris)
    print("== %s" % name)
    print("   |r|-1 max                 : %.2e" % np.abs(np.linalg.norm(r, axis=1) - 1.0).max())
    print("   sum spherical area / 4pi  : %.15f" % (sph.sum() / (4.0 * np.pi)))
    print("   spherical area rel std    : %.6f   max/min %.6f" % (sph.std() / sph.mean(), sph.max() / sph.min()))
    print("   flat area rel std         : %.6f   max/min %.6f" % (flt.std() / flt.mean(), flt.max() / flt.min()))
    print("   largest angle (deg)       : %.3f   obtuse triangles: %d" % (ang.max(), int(np.sum(ang.max(axis=1) > 90.0))))
    within = []
    for lab in np.unique(labels):
        sel = sph[labels == lab]
        within.append(sel.std() / sel.mean())
    within = np.array(within)
    print("   I_h breaking: within-orbit rel std of sph area: max %.3e  mean %.3e  (%d orbits)" % (within.max(), within.mean(), len(within)))
    disp = np.linalg.norm(r - r_uni, axis=1)
    r_al = kabsch_residual(r, r_uni)
    disp_al = np.linalg.norm(r_al - r_uni, axis=1)
    print("   displacement / mean edge  : raw max %.4f mean %.4f | after best rotation max %.4f mean %.4f" % (disp.max() / edge_mean, disp.mean() / edge_mean, disp_al.max() / edge_mean, disp_al.mean() / edge_mean))
    hull = ConvexHull(r).simplices
    same = set(map(tuple, np.sort(hull, axis=1))) == set(map(tuple, np.sort(tris, axis=1)))
    print("   connectivity still Delaunay (= convex hull): %s" % same)


def main():
    L = int(sys.argv[1])
    prefix = "area_opt"
    extra = []
    for arg in sys.argv[2:]:
        if arg.startswith("--prefix="):
            prefix = arg[len("--prefix="):]
        else:
            extra.append(arg)
    r_uni = np.loadtxt("%s_vertices_uniform_L%d_claude.dat" % (prefix, L))
    r_opt = np.loadtxt("%s_vertices_L%d_claude.dat" % (prefix, L))
    tris = ConvexHull(r_uni).simplices
    assert len(tris) == 20 * L * L, "triangle count %d != 20 L^2" % len(tris)
    mats = icosahedral_group(r_uni, tris)
    labels = triangle_orbits(r_uni, tris, mats)
    e = np.concatenate([np.linalg.norm(r_uni[tris[:, k]] - r_uni[tris[:, (k + 1) % 3]], axis=1) for k in range(3)])
    edge_mean = e.mean()
    print("L = %d  vertices = %d  triangles = %d  triangle orbits = %d  mean edge = %.6f" % (L, len(r_uni), len(tris), len(np.unique(labels)), edge_mean))
    report("uniform (start)", r_uni, r_uni, tris, labels, edge_mean)
    report("Nelder-Mead best (%s)" % prefix, r_opt, r_uni, tris, labels, edge_mean)
    for path in extra:
        r_x = np.loadtxt(path)
        report(path, r_x, r_uni, tris, labels, edge_mean)


if __name__ == "__main__":
    main()
