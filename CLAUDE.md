# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

Monte Carlo simulation of the 2D Ising model on the sphere $S^2$, discretized as a refined icosahedron with
level $L$ ($N = 10L^2+2$ vertices, $N_2 = 20L^2$ triangles). Ising spins live on the triangles (dual
vertices). The couplings $\beta$ on the dual links are not uniform: they come from a Wilson-type fermion
with a spin structure on the dual lattice, through its loop expansion (`fermion.h` -> `loop.h` -> `ising.h`).
Observables (energy density $\epsilon$, $\mathrm{tr}\,T$, $T_{11}, T_{12}, T_{22}$, spin-spin and mixed
correlators) are averaged over orbits of the full icosahedral group $I_h$ and analyzed with jackknife.

## Build

- `make` compiles **every** `*.cc` in the root into a standalone executable named `<name>.o`.
  `.o` is the executable, not an object file. Build one target with e.g. `make wolff8.o`.
- Compiler `g++-13 -std=c++23 -O3`. Needs Eigen, GSL, and HDF5 (HDF5 and HighFive are linked but their
  includes are commented out in the sources). The include and library paths in `Makefile` point at
  `/mnt/hdd_barracuda/opt/...`.
- `-fopenmp` is commented out in `CXXFLAGS`. Sources guard with `#ifdef _OPENMP` and define a stub
  `omp_get_thread_num()` when it is absent. Some generators take a thread count as a macro:
  `#ifndef nparallel` / `#define nparallel 1` (set it with `-Dnparallel=...`).
- There is no test suite. `test.cc`, `ising.cc`, `loop.cc`, `fermion.cc` etc. are ad-hoc check programs.
- `old/` holds retired sources and is not built.

## Header architecture (header-only, order-dependent)

The headers are **not self-contained**. Each `.cc` first includes the std/Eigen headers and defines the
aliases `Idx` (`std::int_fast64_t`), `V3`, `V2`, `M3`, `M2`, `Complex`. It then includes the project
headers in a fixed order, and each header relies on everything included before it:

```
sphere.h, icosahedron.h, lattices.h, groups.h, connection.h, fermion.h, loop.h, ising.h, [obs.h]
```

The objects are built in a chain, and each one holds references to the earlier ones:

```
RefinedIcosahedron lattice(L);          // lattices.h: simplicial lattice, vertex coords (x,y,s)
RefinedIcosahedronDual dual(lattice);   // lattices.h: dual lattice, faces = FaceCoords (x,y,s,XZ/ZY)
DualSpinStructure spin(dual);           // connection.h: spin connection / parallel transporters P(f,df)
Fermion D(spin);                        // fermion.h: Wilson-type Dirac op, kappas (links), mus (sites)
DualLoop<N> loop(D);                    // loop.h: loop configs, corner weights us
Ising ising(loop);                      // ising.h: link couplings betas, d\beta/d\mu, d\beta/d\kappa
Spin<N, N2> s(ising, seed);             // ising.h: MC state; heatbath(), wolff(), ckpoint(), read()
```

- `SpinField<N2>` (`ising.h`) is the lightweight config type that analysis programs read. Its local
  operators are `eps_hat`, `K_hat`, `trT`, `trTo`, `T11`, `T22`, `T12`.
- `groups.h`: `FullIcosahedralGroup` is loaded from `multtablemathematica.dat` (group multiplication table
  exported from Mathematica). `Orbits` maps each dual site to its base point and group element
  (`b0_g_pairs`), so observables are averaged over orbits.
- `obs.h`: `Jackknife` / `JackknifeSimp<T1,T2>`. Configs are stored, binned (`get_bin_avg`),
  jackknifed (`jk_avg`), then `finalize`d into `mean` / `var`.
- `geodesic.h`, `dual_optimizer.h`, `graph.h`, `dualgraph.h`, `integral.h` are used by the geometry and
  angle-optimization programs (`angle_opt*.cc`, `dual.cpp`), not by the MC pipeline.

## Program families and data flow

Most programs are **copies of a template with a different `constexpr int L`** (and sometimes `Nconf` or
a `nparallel` default) baked in. The numeric suffix is $L$. For example, `wolff8.cc` and `wolff16.cc`
differ only in these constants. A logic change to one family member usually has to be applied to all
of them.

1. **Generation**: `wolff<L>.cc` (`./wolff<L>.o <seed> <id>`). Each config does `Nrepeat` sweeps of
   `heatbath()` + `wolff()`, then checkpoints to `data_L<L>_<id>/<n>.lat` and `<n>.rng`. On restart it
   resumes from the last complete pair.
2. **Measurement / jackknife**: `eps_jkavgsimp<L>.cc`, `trT_jkavgsimp<L>.cc`, `t_jkavg<L>.cc`,
   `corr_jkavg<L>.cc`, `ss*_jk.cc`, `T{11,12,22}_jk.cc`, `*_jk_fin.cc`. They read configs
   `n_init..Nconf` from `data_L<L>_0/` and write `obs_L<L>_0/<obs>_jk.dat` (mean, error per orbit base
   point), plus `orbit_size.dat`. The `simp` variants use `JackknifeSimp`.
3. **Plots / continuum extrapolation**: `eps.ipynb`, `trT.ipynb`, `corr.ipynb` load
   `obs_L<L>_0/*_jk.dat` for a list of `Ls`. They use a hard-coded `ells` array of mean dual link
   lengths (`dual.mean_ell`, also printed in each `.dat` header) as the lattice spacing.

`*.o` and `*.d` are gitignored. `data_*` / `obs_*` are not in the repo and not in `.gitignore`, so
never stage them.
