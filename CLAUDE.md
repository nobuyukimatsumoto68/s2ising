# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

Monte Carlo study of the 2D Ising model on a **refined icosahedral discretization of the sphere $S^2$** (QFE / quantum finite element program). Sampling is Wolff cluster + heatbath; the weight carries a fermionic dual-loop / spin-structure factor. Measured observables include the energy density (`eps`), stress-tensor components (`T11`, `T12`, `T22`, and `trT` = trace), and spin-spin correlators (`ss`, `corr`). Header-only C++23, single translation unit per driver.

## Build & run

`source env.sh` first (`module load gcc/13.2.0`). Then the Makefile builds any `*.cc` into a same-named **`.o` that is actually the linked executable** (not an object file):

```
make trT_jk.o LLM=8 NPARA=1 NCONF=4e5     # -> ./trT_jk.o is an executable
./trT_jk.o <seed> [extra args]
```

Makefile macros (all optional, have defaults) are injected as preprocessor defines:
- `LLM` -> `LL` -> `constexpr int L` (refinement level; `N = 10*L*L+2` vertices, `N2 = 20*L*L` faces)
- `NPARA` -> `nparallel` (OpenMP threads), `NCONF` -> `Nconf`, `CORR` -> `CORR` (correlator selector)

Dependencies: Eigen (`-I .../qed3/opt/eigen`) and GSL (`-lgsl -lgslcblas`), `-fopenmp`, `-std=c++23`. There is **no test suite and no lint**; `test.cc` is an ad-hoc scratch driver.

## Cluster execution (BU SCC / SGE)

Jobs are submitted with `qsub` under project `-P qfe`. The `run_wrapper_*.sh` scripts are the entry points: each loops over `L`, does `make X_jk.o LLM=$L ...`, renames the executable to `X_jkavg${L}.o`, and `qsub`s a batch script passing `-v app=...`. The batch scripts just `exec ${app}`:
- `run_sing.sh` — 1 core, 48h
- `run_para.sh` — 8 core, 48h
- `run_trT.sh` — 8 core, 12h

`run_wrapper_trT.sh`, `run_wrapper_ss.sh`, `run_wrapper_eps.sh`, `run_wrapper_T11/12/22.sh`, etc. select which measurement driver to build and which batch script to submit.

## Architecture

**Geometry / physics header chain** (each `#include`d in order at the top of every driver `.cc`):

`sphere.h` (`Sphere`) -> `icosahedron.h` (`Icosahedron`) -> `lattices.h` (`RefinedIcosahedron`, `RefinedIcosahedronDual`, `DualSpinStructure`) -> `groups.h` (icosahedral symmetry group, `Orbits`) -> `connection.h` -> `fermion.h` (`Fermion`, `FermionVector`) -> `loop.h` (`DualLoop`) -> `ising.h` -> `obs.h` (`Jackknife`).

Object construction in `main` mirrors this chain:
```
RefinedIcosahedron lattice(L);
RefinedIcosahedronDual dual(lattice);
DualSpinStructure spin(dual);
Fermion D(spin);
DualLoop<N> loop(D);
Ising ising(loop);            // ising.h: augmented couplings ts_aug/betas from loop weights
Spin<N,N2> s(ising, seed);    // ising.h: the MC state; .heatbath(), .wolff(), .ckpoint(), .read()
```
`Ising` derives per-link Ising couplings (`betas`) and their `mu`/`kappa` derivatives from the fermion dual-loop `us`. `Spin` (and `SpinField`) in `ising.h` hold the actual spin config and implement the updates and checkpoint I/O.

**Two families of drivers:**
1. **Simulation** — `wolff*.cc`: run the MC, checkpoint each config to `data_L<L>_<id>/<n>.lat` + `.rng`, and **auto-resume** from the highest existing checkpoint.
2. **Measurement** — `*_jk.cc` (`trT_jk`, `ss_jk`, `sseps_jk`, `T11_jk`, `corr_jk_fin`, …): read the checkpointed configs back, compute observables with jackknife (`obs.h`), and write to `obs_L<L>_<id>/` (e.g. `ss_*.dat`, `eps_jk.dat`, `orbit_size.dat`).

**Two ways `L` is set** (know which file you're editing):
- Macro-driven (preferred, newer): `_jk.cc` files read `#define LL` from the Makefile (`LLM=$L`). One source, many `L`.
- Hand-copied variants: `wolff2/4/8/16/24/...cc` are near-duplicate files differing essentially only in `constexpr int L`. Edit the base and re-propagate, or migrate to the macro pattern.

Large commented-out blocks at the bottom of `ising.cc`/`wolff.cc` are exact-enumeration / partition-function cross-checks kept for reference — leave them.

## Repo-specific conventions

- `.o` files are executables and are gitignored (`*.o *.out *.d *_backup`). Don't treat them as build objects.
- `old/` and `obsolete/` hold superseded drivers; `data_*` / `obs_*` are generated outputs.
- Editing `.ipynb` (`trT.ipynb`, `corr.ipynb`): surgical single-cell edits only — never regenerate from a script (see global CLAUDE.md).
- `delete_data.sh` / `delete_rng.sh` remove generated data — never run these or add `rm` to any script; ask the user to run deletions themselves.
