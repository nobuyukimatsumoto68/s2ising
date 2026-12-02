# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

Monte Carlo study of the 2D Ising model on the sphere $S^2$ (QFE / quantum finite element program). The
sphere is discretized as a refined icosahedron with level $L$ ($N = 10L^2+2$ vertices, $N_2 = 20L^2$
triangles). In the original pipeline, Ising spins live on the triangles (dual vertices). The couplings
$\beta$ on the dual links are not uniform: they come from a Wilson-type fermion with a spin structure on
the dual lattice, through its exact loop expansion (`fermion.h` -> `loop.h` -> `ising.h`). Sampling is
heatbath + Wolff cluster. Observables are the energy density (`eps`), the stress tensor (`T11`, `T12`,
`T22`, `trT` = trace), and spin-spin / mixed correlators (`ss`, `sseps`, `corr`). They are averaged over
orbits of the full icosahedral group $I_h$ and analyzed with jackknife.

The newer `*_claude.*` files implement the affine-conjecture study (exact vs. affine couplings x geodesic
vs. optimized geometry, $Y_{\ell m}$ projection of correlators). For its goals, status and decisions, read
`s2ising_summary_claude.md`, `s2ising_impl_plan_claude.md` and `s2ising_todo_claude.md` first.

## Build & run

- `make <name>.o` compiles `<name>.cc` into a standalone executable named `<name>.o`. The `.o` file is
  the linked executable, not an object file. Plain `make` builds every `*.cc` in the root.
- There is no test suite and no lint. `test.cc`, `ising.cc`, `loop.cc`, `fermion.cc` etc. are ad-hoc check
  programs.
- **Two ways `L` is set** (know which kind of file you're editing):
  - Macro-driven (newer): `*_jk.cc`, `corr_jk_fin.cc` and the `chunk*_claude.cc` drivers use
    `#ifndef LL` / `#ifndef nparallel` / `#ifndef Nconf` (and `CORR`) defaults, with `constexpr int L = LL`.
    One source, many `L`.
  - Hand-copied variants: `wolff<L>.cc`, `eps_jkavgsimp<L>.cc`, `trT_jkavgsimp<L>.cc`, `t_jkavg<L>.cc`,
    `corr_jkavg<L>.cc` differ essentially only in `constexpr int L` (and sometimes `Nconf`). A logic
    change to one usually has to be applied to all of them.
- **Local workstation** (committed `Makefile`): `g++-13 -std=c++23 -O3`, Eigen / GSL / HDF5 paths under
  `/mnt/hdd_barracuda/opt/...`, `-fopenmp` commented out. Sources guard with `#ifdef _OPENMP` and define a
  stub `omp_get_thread_num()` when it is absent.
- **Cluster (BU SCC)**: run `source env.sh` first (`module load gcc/13.2.0`). The wrapper scripts call
  e.g. `make trT_jk.o LLM=$L NPARA=1 NCONF=4e5` and expect `LLM -> LL`, `NPARA -> nparallel`,
  `NCONF -> Nconf`, `CORR -> CORR` to become `-D` defines, with `-fopenmp` on. **The committed `Makefile`
  does not do this mapping**, so with it the `LLM=...` arguments are ignored and the source defaults
  apply. Check which `Makefile` is in use before trusting a macro-built binary.

## Cluster execution (SGE)

Jobs are submitted with `qsub` under project `-P qfe`. The `run_wrapper_*.sh` scripts are the entry
points. Each one loops over `L`, runs `make X_jk.o LLM=$L ...`, renames the executable to
`X_jkavg${L}.o`, and `qsub`s a batch script with `-v app=...`. The batch scripts just run `${app}`:

- `run_sing.sh`: 1 core, 48h
- `run_para.sh`: 8 cores, 48h
- `run_trT.sh`: 8 cores, 12h

The affine-study production uses its own launchers: `launch_production_claude.sh`, `launch_farm*_claude.sh`,
`run_chunk5_claude.sh`, `run_wrapper_chunk5_claude.sh`.

## Header architecture (header-only, order-dependent)

The headers are **not self-contained**. Each driver `.cc` first includes the std/Eigen headers and defines
the aliases `Idx` (`std::int_fast64_t`), `V3`, `V2`, `M3`, `M2`, `Complex`. It then includes the project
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
Ising ising(loop);                      // ising.h: ts_aug / betas from loop weights, d\beta/d\mu, d\beta/d\kappa
Spin<N, N2> s(ising, seed);             // ising.h: MC state; heatbath(), wolff(), ckpoint(), read()
```

- `SpinField<N2>` (`ising.h`) is the lightweight config type that analysis programs read. Its local
  operators are `eps_hat`, `K_hat`, `trT`, `trTo`, `T11`, `T22`, `T12`.
- `groups.h`: `FullIcosahedralGroup` is loaded from `multtablemathematica.dat` (group multiplication table
  exported from Mathematica). `Orbits` maps each site to its base point and group element (`b0_g_pairs`),
  so observables are averaged over orbits.
- `obs.h`: `Jackknife` / `JackknifeSimp<T1,T2>`. Configs are stored, binned (`get_bin_avg`),
  jackknifed (`jk_avg`), then `finalize`d into `mean` / `var`.
- `geodesic.h`, `dual_optimizer.h`, `graph.h`, `dualgraph.h`, `integral.h` are used by the geometry and
  angle-optimization programs (`angle_opt*.cc`, `dual.cpp`), not by the MC pipeline.
- Affine-study headers (`lattices_claude.h`, `groups_claude.h`, `geometry_arm_claude.h`,
  `couplings_claude.h`, `ising_tri_claude.h`, `correlator_claude.h`) put spins on the **primal** triangular
  lattice (`SpinTri<N>`). They are described in `s2ising_impl_plan_claude.md`.

## Data flow (original pipeline)

1. **Generation**: `wolff<L>.cc` (`./wolff<L>.o <seed> <id>`). Each config does `Nrepeat` sweeps of
   `heatbath()` + `wolff()`, then checkpoints to `data_L<L>_<id>/<n>.lat` and `<n>.rng`. On restart it
   **auto-resumes** from the last complete pair.
2. **Measurement / jackknife**: the `*_jk*.cc` drivers read configs `n_init..Nconf` from `data_L<L>_0/`
   and write `obs_L<L>_0/<obs>_jk.dat` (mean and error per orbit base point), plus `orbit_size.dat`.
   The `simp` variants use `JackknifeSimp`.
3. **Plots / continuum extrapolation**: `eps.ipynb`, `trT.ipynb`, `corr.ipynb` load
   `obs_L<L>_0/*_jk.dat` for a list of `Ls`. They use a hard-coded `ells` array of mean dual link
   lengths (`dual.mean_ell`, also printed in each `.dat` header) as the lattice spacing.

## Repo-specific conventions

- `*.o`, `*.out`, `*.d`, `*_backup` are gitignored. `data_*` / `obs_*` are generated outputs that are not
  in `.gitignore`, so never stage them.
- `old/` (and `obsolete/`, where present) hold superseded drivers and are not built.
- Large commented-out blocks at the bottom of `ising.cc` / `wolff.cc` are exact-enumeration /
  partition-function cross-checks kept for reference. Leave them.
- Edit `.ipynb` files with surgical single-cell edits only. Never regenerate them from a script (see the
  global CLAUDE.md).
- `delete_data.sh` / `delete_rng.sh` remove generated data. Never run them or add `rm` to any script; ask
  the user to run deletions themselves.
