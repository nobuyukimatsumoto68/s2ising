# Chunk 5 HDF5 correlator format (proposal for review)

Companion to `s2ising_chunk5_subplan_claude.md`. Defines the on-disk `.h5` layout
for the bare reduced correlators (route b) so the C++ measurement and the Python
analysis (`ylm_jackknife_claude.py`) agree. HDF5 available here: C++ `H5Cpp.h` in
`/share/pkg.8/hdf5/1.10.10/install` (gcc13-compatible); Python via `h5py` (conda).

## Notation

- `N = 10 L^2 + 2` vertices, `NIh = 60` icosahedral group elements.
- `nb` = number of fundamental-domain source reps = `basePoints.size()` (2 at L=2, 4 at L=4, small, ~N/40..N/120 asymptotically).
- One (geometry, coupling, stream) run = one correlator file; geometry is shared across streams and couplings so it lives in a separate file.

## Directory layout (per ENSEMBLE = (geometry, coupling, L))

One self-contained directory per ensemble, streams as files inside:
```
ens_<geom>_<coupling>_L<L>/
    geom.h5                    (file A; written once per ensemble dir)
    corr_s<stream>.h5          (file B; one per stream, resizable)
    ckpoint_s<stream>_b<label>.{lat,rng}   (latest checkpoint only)
```
`std::filesystem::create_directories(ensdir)` at startup. geom.h5 is identical for
the exact/affine dirs of a given (geom,L) (duplicated for self-containment).

## Two files

### A. Geometry file `ens_.../geom.h5` (written ONCE per ensemble dir)

Root attributes: `L` (int), `N`, `N2`, `nb`, `NIh`, `geom` (string), `xivec_source` (string, "" for uniform), `code` ("s2ising chunk5"), `date`.

Datasets (all fixed size, integer indices are 0-based into [0,N)):
```
/geometry/vertices    float64  [N, 3]     unit r_hat of every vertex (r_z gives theta, atan2(r_y,r_x) gives phi)
/geometry/weights     float64  [N]        QUADRATURE WEIGHT w_x = spherical dual-cell area (dual.vols), sum=4pi; REQUIRED for the Ylm projection sum_x w_x Y_lm(x) f(x) (unbiased on non-uniform optimized geometry)
/geometry/basePoints  int64    [nb]       vertex index of each fundamental source rep
/geometry/baseTypes   int64    [nb]       orbit type tag per basePoint
/geometry/antipodal   int64    [N]        antipodal[x] = index of the inverted vertex (for Z condition)
/geometry/orbits      int64    [N, NIh]   orbits[x][ig] = index of g_ig . x   (full group action; for reconstruction / Wigner-D)
/geometry/b0_g_pairs  int64    [N, 2]     (b0, g) with basePoints[b0] = g . x  => C(x,y)=C(basePoints[b0], orbits[y][g])
/geometry/rotations   float64  [NIh,3,3]  group rotation matrices M_g (source-leg Wigner-D completion at large L)
```
The Python analysis is fully self-contained from this file: Ylm from `vertices`,
orbit id per vertex from `b0_g_pairs[:,0]`, Z from `antipodal`, full-C
reconstruction from `orbits`+`b0_g_pairs`.

### B. Correlator file (one per (geometry, coupling, stream); APPEND one slab per bin)
`corr_<geom>_<coupling>_L<L>_s<stream>.h5`   (coupling in {exact, affine})

Root attributes: `L`, `N`, `nb`, `geom`, `coupling`, `stream`, `seed`, `binsize`,
`Nheatbath`, `Nwolff`, `Nrepeat`, `geom_file` (name of the file A it pairs with),
`code`, `date`.

Datasets, RESIZABLE along dim 0 (= bin index), chunked one-bin-per-chunk so each
`write_and_clear` appends exactly one chunk. Built with HighFive
(`/projectnb/qfe/nmatsum/opt/highfive/include`) over static HDF5 2.2.0
(`opt/myhdfstuff/.../HDF5/2.2.0`); link `-lhdf5 -ldl -lz -lm`. NO gzip (user: raise
binsize instead of compressing).
```
/corr/ss_corr      float64  [nbin, nb, N]   chunk [1,nb,N]   Css[b][a][y] = <s_{basePoints[a]} s_y>  in bin b
/corr/epseps_corr  float64  [nbin, nb, N]   chunk [1,nb,N]   Cee[b][a][y] = <eps_{basePoints[a]} eps_y> in bin b
/corr/s1           float64  [nbin, nb]      chunk [1,nb]     S1[b][a] = <s_{orbit a}>   ORBIT-WISE (~0 by Z2; check)
/corr/eps1         float64  [nbin, nb]      chunk [1,nb]     E1[b][a] = <eps_{orbit a}> ORBIT-WISE (connected eps-eps)
/corr/nconf        int64    [nbin]          chunk [1]        configs averaged into bin b (= binsize normally)
```
- maxdims dim0 = `H5S_UNLIMITED`; created empty (`nbin=0`) and extended by 1 per bin.
- One bin = one chunk average = one jackknife datum (git_tri_2 `Obs<T>` cadence, binsize=1e4).
- ONE-POINT IS ORBIT-WISE (size nb, user): `<s_y>` and `<eps_y>` depend only on the
  icosahedral orbit of y, so store one value per orbit (index a = orbit of
  basePoints[a]). Estimator ORBIT-AVERAGED over the full orbit for lower variance:
  `S1[a]=(1/(NIh*binsize)) sum_config sum_g s(g.basePoints[a])`. Analysis expands to
  all N sinks via `<eps_y> = E1[ orbit_id(y) ]`, `orbit_id = b0_g_pairs[:,0]`.
- The ANTIPODAL correlator for Z is a SUBSET of `ss_corr` (sink = antipodal[basePoints[a]]); NOT stored separately.

## RNG / config checkpoint (mirrors ising.h Spin::ckpoint, ising.h:508)

Separate from the `.h5` (which holds only reduced bin averages). Per stream:
`ckpoint_<geom>_<coupling>_L<L>_s<stream>.lat` (spins, raw binary bool via
`SpinField::ckpoint`) + `..._s<stream>.rng` (full `std::mt19937` state, text
`os << gen`). `SpinTri` gets `ckpoint(str)`/`read(str)` doing exactly this. Resume:
read `nbin` from the `.h5` `ss_corr` dim0 (= completed bins) AND restore the paired
latest `.lat`/`.rng`; the two must agree (same stream, label = nbin).

## Resume / checkpoint

- On (re)start, open file B (create if absent, seeding datasets + attrs and writing
  file A once). Read `nbin` from `ss_corr` dim0 = number of completed bins =
  resume label. Continue appending at index `nbin`.
- Spin config checkpoint stays as the existing `SpinField::ckpoint/read` (`.lat`
  binary) at `ckpoint_<...>_s<stream>.lat`, paired with the RNG state. Keep-all vs
  keep-latest still per the open item (default keep-all; no in-code rm).
- Because the correlator bins live inside ONE growing `.h5`, resume needs only
  that file's dim0 + the latest spin checkpoint (simpler than counting per-bin
  `.dat` files).

## Sizes (float64)

- Per bin: `ss_corr`+`epseps_corr` ~ `2 * nb * N * 8` bytes.
  - L=8 (nb=10, N=642): ~103 KB/bin.
  - L=100 (nb~800, N~100002): ~1.28 GB/bin -> gzip and/or float32 worth considering at large L.
- `orbits` in file A at L=100: `N*NIh*8` ~ 48 MB (shared once, fine).

## Decisions to confirm (defaults marked)

1. Split geometry (file A) from correlators (file B), geometry shared per (geom,L)? [DEFAULT yes]
2. Resizable one-`.h5`-per-stream with per-bin slab append, vs one `.h5` per bin? [RESOLVED: resizable per stream, HighFive]
3. Correlator dtype float64 vs float32? [DEFAULT float64; revisit float32 only at large L for size]
4. gzip compression on the corr chunks? [RESOLVED: NO gzip; raise binsize instead]
5. Store `orbits`[N,NIh] + `rotations`[NIh,3,3] in file A for analysis reconstruction? [DEFAULT yes]
6. Cadence: same as git_tri_2 `Nrepeat=4 x (Nheatbath=4 + Nwolff=10)`, `binsize=1e4`. [RESOLVED]
7. One-point orbit-wise, size nb (not per-vertex N). [RESOLVED: user]
```
