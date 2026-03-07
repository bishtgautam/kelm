# ELMxx — Porting Plan

## Overview

ELMxx is a C++/Kokkos port of ELM (E3SM Land Model) for GPU throughput on HPC
nodes. The translation source is ELMpy (Python/JAX), not Fortran, because
ELMpy's pure-function design maps directly to Kokkos:

| ELMpy/JAX pattern | Kokkos C++ equivalent |
|---|---|
| `jnp.where(mask, a, b)` | `mask ? a : b` (ternary in kernel) |
| `xp.fori_loop(0, N, body, init)` | `Kokkos::parallel_for(N, KOKKOS_LAMBDA(...))` |
| `xp.vmap(f)(states)` | `Kokkos::parallel_for(TeamPolicy, ...)` |
| `jnp.sum(x * w, axis=-1)` | `Kokkos::parallel_reduce(...)` |
| `ELMVars.t_soisno` | `Kokkos::View<double*>` |
| Boolean filter masks | Element-wise conditionals inside kernels |

The Fortran source remains the authoritative science reference but is not the
translation source. See [initial_thoughts.md](initial_thoughts.md) for the
rationale.

## Key Design Decisions

### Per-surface-type memory (not flat `begc:endc`)

ELM Fortran allocates all column-level arrays as contiguous `begc:endc`,
covering natural soil, urban, lake, and glacier columns in one flat range.
Physics loops use filtered index arrays (`filter_nolakec(num_nolakec)`) to
select active subsets.

ELMxx instead allocates memory **per surface type**: natural columns get their
own `Kokkos::View`s indexed `0:num_natural_cols`, urban columns get separate
views indexed `0:num_urban_landunits`, etc. This follows the pattern proven in
URBANxx (the standalone Kokkos port of ELM's urban physics in `e3sm-urbanxx`).

Benefits:
- Contiguous memory per surface type → better GPU cache utilization
- No wasted memory for fields irrelevant to a surface type (e.g., no soil
  hydrology views for wall columns)
- Physics kernels operate on dense arrays — no gather/scatter through filter
  index arrays
- Matches URBANxx's proven architecture

### Shared physics via templates

Some physics formulations are shared across surface types (e.g., subsurface
heat diffusion applies to natural soil columns, pervious roads, roofs; snow
physics applies to natural columns, roads, roofs). These are implemented as
**C++ function templates** parameterized on lightweight property structs, not
duplicated per surface type.

Following URBANxx's pattern:

```cpp
template <typename SurfProps>
KOKKOS_INLINE_FUNCTION void Solve1DHeatDiffusion(
    Real dtime,
    SurfProps &surf,
    const BoundaryConditions &bc);
```

`BoundaryConditions` is a value struct (not a class hierarchy) with boolean
flags controlling surface-specific behavior (top-layer adjustment, bottom BC
type/temperature). This keeps everything device-compatible without vtable
overhead.

There is **no interaction between surface types** within a physics call — each
surface type's kernel runs independently.

### Single top-level state struct

All surface types are contained in a single `ELMState` struct:

```cpp
struct _p_ELMState {
    int numNaturalColumns, numNaturalPatches;
    int numUrbanLandunits;
    int numLakeColumns;
    NaturalColumnData natural;
    UrbanData          urban;    // absorbs URBANxx data structures
    LakeData           lake;
    // GlacierData     glacier; // future
};
```

Each `*Data` struct is a concrete aggregate of `Kokkos::View`s — no pointers,
no polymorphism, capturable by Kokkos lambdas.

### C API from day one

An opaque-handle C API with Fortran `iso_c_binding` wrappers is provided from
the start, enabling incremental coupling into ELM Fortran module-by-module.
This follows URBANxx's proven pattern:

- `ELMxxCreate(numCols, numPatches, &state, &status)`
- `ELMxxSetFieldName(state, data_ptr, size, &status)`
- `ELMxxComputePhysicsName(state, &status)`
- `ELMxxGetFieldName(state, data_ptr, size, &status)`
- `ELMxxDestroy(&state, &status)`

### Urban absorbed into ELMxx

URBANxx's data structures and kernels will be refactored into ELMxx as the
`UrbanData` surface type. Urban becomes one surface type among several, sharing
common physics (heat diffusion, snow) via templates.

### Testing: dual validation

ELMxx validates against **both** reference sources:
- **ELMpy output** (NetCDF): `rtol = 1e-12` — bit-level accuracy target
- **Fortran ELM diagnostic output** (binary): `rtol = 1e-10` — science-level
  accuracy target

Testing framework: GoogleTest (bundled with Kokkos, already used by URBANxx).

## Directory Structure

```
elmxx/
  CMakeLists.txt               # top-level build (C++17, Kokkos subdirectory)
  externals/
    kokkos/                    # Kokkos submodule (E3SM-Project/kokkos)
  include/
    ELMxx.h                    # public C API (opaque handle, error codes)
    ELMxxMacros.h              # error-checking macro (UrbanCall-style)
    elmxx_mod.F90              # Fortran iso_c_binding interface
    private/
      DataTypes.h              # Real, Array1D/2D/3D, layout macros
      KokkosViewMacros.h       # DECLARE_DEVICE_VIEW, ALLOCATE_VIEW, etc.
      Constants.h              # physical constants
      ELMStateImpl.h           # top-level state struct
      NaturalColumnData.h      # natural soil/crop column views
      UrbanData.h              # urban surface views (absorbs URBANxx)
      LakeData.h               # lake column views
      SurfaceRadiationImpl.h   # kernel declarations
      UrbanRadiationImpl.h
      ...                      # one header per physics module
  src/
    CMakeLists.txt
    ELMxx.cpp                  # C API implementation
    SurfaceRadiation.cpp       # natural-column shortwave absorption
    UrbanRadiation.cpp         # canyon multi-reflection LW/SW
    ...                        # one source per physics module
  driver/
    CMakeLists.txt
    driver.cpp                 # standalone C++ test harness
    driver_f.F90               # standalone Fortran driver (calls C API via iso_c_binding)
  tests/
    CMakeLists.txt
    unit/
      test_create_destroy.cpp
      test_surface_radiation.cpp
      test_urban_radiation.cpp
      ...
  for_e3sm/                    # install destination for pre-built lib
  config/
    build_standalone.sh        # local dev build (OpenMP+Serial)
    build_for_e3sm.sh          # installs into for_e3sm/
```

## Phased Porting Plan

### Phase 0: Scaffolding & Build System

- Top-level `CMakeLists.txt` modeled on URBANxx: C++17, Kokkos as subdirectory,
  backend options (`ENABLE_CUDA/HIP/OPENMP/SERIAL`), layout options
  (`LAYOUT_LEFT/RIGHT`), `SINGLE_PRECISION`, MPI, GoogleTest
- `DataTypes.h` and `KokkosViewMacros.h` adapted from URBANxx (namespace
  `ELMXX`)
- `Constants.h` translated from `elmpy/core/constants.py`
- `elmxx_mod.F90`: Fortran `iso_c_binding` interface module wrapping the C API.
  Declares `ELMxxState` as an opaque `type(c_ptr)` handle and provides Fortran
  subroutine wrappers for every `extern "C"` function in `ELMxx.h` (create,
  destroy, setters, getters, compute). Built as a separate static library
  (`libelmxx_fortran.a`) so ELM Fortran can `use elmxx_mod` without linking
  against C++ headers. Follows URBANxx's `urban_mod.F90` pattern.
- `driver/driver_f.F90`: Standalone Fortran driver that exercises the full
  create → set → compute → get → destroy lifecycle through `elmxx_mod`. This
  validates the iso_c_binding interface independently of E3SM/ELM. The driver:
  1. Calls `ELMxxCreate` to allocate the opaque state handle
  2. Populates inputs via setter subroutines (hard-coded or file-read values)
  3. Calls `ELMxxComputeSurfaceRadiation` (and later, additional physics)
  4. Retrieves outputs via getter subroutines and prints/validates them
  5. Calls `ELMxxDestroy` to clean up
- CMake builds both drivers: `driver` (C++ executable linked against
  `libelmxx`) and `driver_f` (Fortran executable linked against
  `libelmxx_fortran` + `libelmxx` + Kokkos)
- Verify: `cmake .. && make` compiles empty C++ library, Fortran interface
  module, both drivers, and test skeleton

### Phase 1: SurfaceRadiation (Natural Columns) — Pilot

Translate `surface_radiation()` from
[elmpy/biogeophys/surface_radiation.py](../../elmpy/elmpy/biogeophys/surface_radiation.py)
(289 lines).

**Why this module:**
- Called early in the driver (step 3 of 12) with well-defined inputs from
  upstream albedo/canopy modules
- Single-pass computation (no iteration), straightforward parallelism over
  patches
- Exercises the core patterns: per-patch `parallel_for`, band loop (VIS/NIR),
  column-level data access via `patch_column` mapping, SNICAR snow-layer
  absorption with conditional redistribution
- Outputs (`fsa`, `fsr`, `sabv`, `sabg`, `sabg_lyr`) feed into many downstream
  modules, validating the data flow architecture

**Deliverables:**
- `NaturalColumnData` struct with radiation-relevant views
- `ELMState` with `NaturalColumnData natural` member
- C API: `ELMxxCreate`, `ELMxxDestroy`, setters for inputs,
  `ELMxxComputeSurfaceRadiation`, getters for outputs
- `elmxx_mod.F90`: Fortran wrappers for all Phase 1 C API functions
- `SurfaceRadiation.cpp`: `Kokkos::parallel_for` over natural patches
- `driver/driver.cpp`: C++ driver loading reference data, calling compute,
  comparing output
- `driver/driver_f.F90`: Fortran driver exercising the same lifecycle through
  `use elmxx_mod` — validates that the iso_c_binding interface round-trips
  data correctly (set inputs from Fortran → compute in Kokkos → get outputs
  back in Fortran)
- GoogleTest: lifecycle + input→output validation against ELMpy reference

### Phase 2: UrbanRadiation

Translate `urban_radiation()` from
[elmpy/biogeophys/urban_radiation.py](../../elmpy/elmpy/biogeophys/urban_radiation.py)
(555 lines).

**Why this module second:**
- Called immediately after SurfaceRadiation (step 4), sharing forcing inputs
- Exercises the per-surface-type memory architecture: `UrbanData` with
  landunit-level geometry, per-surface emissivity/albedo, view factors
- Longwave multi-reflection is an iterative convergence loop inside a
  `parallel_for` — exercises the inner-loop-in-kernel pattern
- Temperature gather uses fixed column offsets — validates the urban subgrid
  layout

**Deliverables:**
- `UrbanData` struct (radiation-relevant subset: landunit geometry, view
  factors, emissivity, surface temperatures, forcing, outputs)
- `ELMState` extended with `UrbanData urban`
- `UrbanRadiation.cpp`: shortwave (trivial dot-product per patch) + longwave
  (iterative convergence per landunit, up to 50 iterations with early exit)
- C API extensions for urban setters/getters
- GoogleTest with `all_urban.1x1_brazil` test case (3 urban landunits)

### Phase 3: Remaining Physics (Incremental)

Port remaining modules one at a time in ELM driver call order:

| # | Module | Key pattern |
|--:|--------|-------------|
| 1 | CanopyHydrology | Snow accumulation, `frac_sno` |
| 2 | CanopySunShadeFractions | Sunlit/shaded LAI split |
| 3 | CanopyTemperature | Roughness, ground humidity |
| 4 | BareGroundFluxes | Monin-Obukhov convergence loop |
| 5 | CanopyFluxes | Dual-source (sunlit+shaded) convergence |
| 6 | UrbanFluxes | Canyon turbulent exchange |
| 7 | LakeFluxes | Lake surface energy balance |
| 8 | LakeTemperature | Lake column heat diffusion |
| 9 | SoilTemperature | **Templated heat diffusion** (natural + urban surfaces) |
| 10 | SoilFluxes | Post-solve flux update |
| 11 | Hydrology | Richards equation, drainage, runoff |
| 12 | LakeHydrology | Lake water balance |

Each module follows the same cycle:
1. Define data views in the appropriate `*Data` struct
2. Translate kernel from ELMpy
3. Add C API setter/getter/compute wrappers
4. Standalone driver integration
5. GoogleTest validation against ELMpy + Fortran references

**SoilTemperature** (module 9) is the key integration point where the templated
heat diffusion pattern pays off — the same `Solve1DHeatDiffusion` template
serves natural soil, pervious road, impervious road, and roof surfaces with
different `BoundaryConditions`.

### Phase 4: Fortran Coupling into E3SM/ELM

The `elmxx_mod.F90` interface and Fortran driver already exist from Phase 0.
This phase focuses on wiring ELMxx into the ELM Fortran source tree:

- `ELMxxInstanceMod.F90`: shared `ELMState` handle in ELM (analogous to
  URBANxx's `UrbanxxInstanceMod.F90`)
- Per-physics wrapper modules (e.g., `ELMxxSurfaceRadiationMod.F90`): extract
  ELM data into contiguous buffers → call setter via `c_loc()` → compute →
  getter → comparison check at `tol = 1e-10`
- `build_for_e3sm.sh` installs `libelmxx.a` + `libelmxx_fortran.a` + headers +
  `.mod` files into `for_e3sm/`
- Machine cmake macros reference installed path

### Phase 5: Full Driver & Production

- `ELMxxAdvance()` calls all physics in sequence (like `UrbanAdvance()` in
  URBANxx)
- End-to-end validation: create E3SM case (`I1850ELM`, `ne4pg2_ne4pg2`), build
  with ELMxx linked, run 5-day SMS test, compare against Fortran baseline
- Performance benchmarking: OpenMP vs CUDA/HIP on target HPC platforms

## Verification Strategy

| Level | Tool | Target |
|-------|------|--------|
| Unit | GoogleTest per module | `rtol = 1e-12` vs ELMpy |
| Integration | Standalone driver, multi-step | `rtol = 1e-10` vs Fortran |
| System | E3SM case (SMS_D) | Bit-for-bit vs Fortran baseline |

Build verification:
```bash
cd elmxx && mkdir build && cd build
cmake .. -DKokkos_ENABLE_OPENMP=ON -DCMAKE_BUILD_TYPE=Debug
make -j8 && ctest --output-on-failure
```

## ELMpy Physics Modules (Translation Source)

For reference, the 15 ELMpy physics modules that will be translated:

| # | ELMpy module | Lines | Fortran source |
|--:|-------------|------:|----------------|
| 1 | `canopy_hydrology.py` | — | `CanopyHydrologyMod.F90` |
| 2 | `canopy_sun_shade_fractions.py` | — | `CanopyFluxesMod.F90` (partial) |
| 3 | `surface_radiation.py` | 289 | `SurfaceRadiationMod.F90` |
| 4 | `urban_radiation.py` | 555 | `UrbanRadiationMod.F90` |
| 5 | `canopy_temperature.py` | — | `CanopyTemperatureMod.F90` |
| 6 | `bare_ground_fluxes.py` | 575 | `BareGroundFluxesMod.F90` |
| 7 | `canopy_fluxes.py` | — | `CanopyFluxesMod.F90` |
| 8 | `urban_fluxes.py` | — | `UrbanFluxesMod.F90` |
| 9 | `lake_fluxes.py` | — | `LakeFluxesMod.F90` |
| 10 | `lake_temperature.py` | — | `LakeTemperatureMod.F90` |
| 11 | `soil_temperature.py` + 4 sub-modules | — | `SoilTemperatureMod.F90` |
| 12 | `soil_fluxes.py` | — | `SoilFluxesMod.F90` |
| 13 | `hydrology_no_drainage.py` + 4 sub-modules | — | `SoilHydrologyMod.F90` |
| 14 | `drainage.py` | — | `SoilHydrologyMod.F90` |
| 15 | `lake_hydrology.py` | — | `LakeHydrologyMod.F90` |
