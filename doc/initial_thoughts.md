# ELMxx — Initial Thoughts for a Kokkos Port

## Vision

Different languages serve different purposes in the ELM ecosystem:

| Language | Primary strength |
|---|---|
| Fortran (ELM) | Legacy reference; existing production runs |
| Python/JAX (ELMpy) | Rapid exploration, AD, ML coupling |
| C++/Kokkos (ELMxx) | GPU throughput on HPC nodes |

The intended workflow is AI-assisted translation between these representations.
A developer explores a new parameterization or ML method in ELMpy (fast iteration,
autograd, Python tooling), then an AI agent translates the validated physics into
ELMxx for production throughput.  The Fortran source remains the authoritative
science reference but is not the translation source.

## Why ELMpy → ELMxx (not Fortran → ELMxx)

ELMpy's pure-function design is structurally closer to Kokkos than the Fortran source:

| Property | Fortran ELM | ELMpy/JAX | Kokkos C++ |
|---|---|---|---|
| Pure functions (no global state) | No — `USE` associations everywhere | Yes | Yes |
| Explicit array shapes | No — implicit Fortran dimensions | Yes, documented | Yes, required |
| No variable-length dispatch | No — `filter_nolakec(num_nolakec)` | Yes — pad-and-mask pattern | Yes |
| Parallel-ready loops | No — sequential index loops | Yes — `fori_loop` / `vmap` | Yes — `parallel_for` |
| Explicit data layout | Implicit SoA | `ELMVars` struct of arrays | `Kokkos::View<double*>` |

The pad-and-mask work done during the ELMpy JAX port (Phase F.3) already resolved
the hardest structural problem for Kokkos: all variable-length index arrays
(`filter_nolakec`, `filter_lakec`, etc.) are replaced by boolean masks and static
bounds in the inner kernels.  A Kokkos kernel sees the same padded arrays.

## Direct operation mapping

| ELMpy/JAX | Kokkos C++ analogue |
|---|---|
| `jnp.where(mask, a, b)` | `mask ? a : b` (element-wise ternary in kernel) |
| `xp.fori_loop(0, N, body, init)` | `Kokkos::parallel_for(N, KOKKOS_LAMBDA(...))` |
| `xp.vmap(f)(states)` | `Kokkos::parallel_for(TeamPolicy, ...)` |
| `jnp.sum(x * w, axis=-1)` | `Kokkos::parallel_reduce(...)` |
| `ELMVars.t_soisno` — shape `(npatches,)` | `Kokkos::View<double*> t_soisno` |
| `ColumnFilter.is_roof` — shape `(ncols,)` | `Kokkos::View<bool*> is_roof` |
| `xp.fori_loop` + NamedTuple for convergence loops | Kokkos `RangePolicy` kernel with a reduction struct |

## Domain decomposition

ELMxx will split the ELM domain at the grid-cell level: all subgrid structures
(landunits, columns, patches) for a given grid cell reside on a single MPI rank.
This eliminates halo exchange entirely — land columns are independent, so
`Kokkos::parallel_for(ncols_local, ...)` is the complete parallelism story within
a rank.

## What is genuinely hard

- **Memory ownership** — Kokkos `View`s have explicit `HostMirror` / device sync;
  ELMpy handles this transparently.  `ELMVars` needs to become a struct of
  `Kokkos::View<double*>` with explicit sync at I/O boundaries.
- **No autograd** — Kokkos has no AD.  ELMpy remains the canonical source for
  parameter sensitivity studies and ML coupling.  ELMxx is for throughput.
- **Testing** — no pytest; validation will diff ELMxx output against ELMpy output
  (which serves as the bit-exact reference oracle).
- **Build system** — CMake + Kokkos; the `components/eamxx` tree in E3SM already
  has this wired up and can serve as a template.

## Suggested pilot module

`BareGroundFluxes` is the best first candidate:
- No urban/lake dispatch — pure soil columns only
- One convergence loop (already a `fori_loop` in ELMpy, maps directly to a Kokkos kernel)
- Self-contained inputs/outputs, no cross-module state mutations
- ELMpy JAX output is available as a validation target

## Open questions (to be resolved before starting)

- What is the target `ELMState` struct layout — flat SoA mirroring `ELMVars`,
  or a nested column → patch hierarchy?
- Which Kokkos backend is the primary target for initial development — OpenMP
  (portable, easy to test on laptops) or CUDA/HIP (production)?
- Testing framework: Catch2 or GoogleTest?
