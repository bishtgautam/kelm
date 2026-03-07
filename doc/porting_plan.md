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

All surface types are contained in a single `_p_ELMxx` struct:

```cpp
struct _p_ELMxx {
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
      ELMImpl.h                # top-level implementation struct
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

### Phase 0: Scaffolding & Build System ✅

**Status: COMPLETE** (commits `99db958`–`1122452`)

- Top-level `CMakeLists.txt` modeled on URBANxx: C++17, Kokkos as subdirectory,
  backend options (`ENABLE_CUDA/HIP/OPENMP/SERIAL`), layout options
  (`LAYOUT_LEFT/RIGHT`), `SINGLE_PRECISION`, MPI, GoogleTest
- `DataTypes.h` and `KokkosViewMacros.h` adapted from URBANxx (namespace
  `ELMXX`)
- `Constants.h` translated from `elmpy/core/constants.py`
- `ELMxx.h`: Public C API with opaque handle `ELMxxType` (renamed from
  `ELMxxState` to reflect that the handle represents the whole ELM model —
  state, parameters, scratch memory, and configuration — matching URBANxx's
  `UrbanType` pattern)
- `ELMImpl.h`: Skeleton `_p_ELMxx` struct (data sub-structs added in Phase 1+)
- `elmxx_mod.F90`: Fortran `iso_c_binding` interface module wrapping the C API.
  Declares `ELMxxType` as an opaque `type(c_ptr)` handle. Built as a separate
  static library (`libelmxx_fortran.a`). Follows URBANxx's `urban_mod.F90`
  pattern.
- `driver/driver.cpp`: C++ driver exercising create → destroy lifecycle
- `driver/driver_f.F90`: Fortran driver exercising the same lifecycle through
  `use elmxx_mod`, with `ELMxxCallA` error-checking macro
- GoogleTest: `test_create_destroy.cpp` with `CreateAndDestroy`,
  `CreateWithInvalidArguments`, `DestroyWithInvalidArguments` — all passing
- `config/build_standalone.sh`: Local dev build script (auto-detects GCC on
  macOS for OpenMP support)
- Verified: `cmake .. && make -j8 && ctest` passes on macOS with GCC-14 +
  OpenMP + Serial backends

### Phase 1: SurfaceRadiation (Natural Columns) — Pilot ✅

**Status: COMPLETE**

Translate `surface_radiation()` from
[elmpy/biogeophys/surface_radiation.py](../../elmpy/elmpy/biogeophys/surface_radiation.py)
(394 lines). Only the **non-urban** computation is ported in this phase; the
urban patch block (~15 lines, just `fsun=0` + albedo diagnostics) belongs in
Phase 2.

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

**Subtasks:**

| # | Subtask | Description |
|--:|---------|-------------|
| 1 | **Data structs** ✅ | `NaturalColumnData` (column-level views) and `NaturalPatchData` (patch-level views) in `include/private/`. Wire into `_p_ELMxx` with allocation in constructor. |
| 2 | **SetView helpers** ✅ | Template `SetView1D`/`SetView2D` for copying raw `double*` → `Kokkos::View` (URBANxx pattern), in `include/private/SetViewHelpers.h`. |
| 3 | **C API setters** ✅ | ~15 setter functions in `ELMxx.h` / `ELMxx.cpp`: `ELMxxSetSnl`, `ELMxxSetSnowDepth`, `ELMxxSetFracSno`, `ELMxxSetAlbgrd`, `ELMxxSetAlbgri`, `ELMxxSetAlbsod`, `ELMxxSetAlbsoi`, `ELMxxSetAlbsndHst`, `ELMxxSetAlbsniHst`, `ELMxxSetFlxAbsdv`, `ELMxxSetFlxAbsdn`, `ELMxxSetFlxAbsiv`, `ELMxxSetFlxAbsin`, `ELMxxSetForcSolad`, `ELMxxSetForcSolai`, `ELMxxSetAlbd`, `ELMxxSetAlbi`, `ELMxxSetFabd`, `ELMxxSetFabi`, `ELMxxSetFtdd`, `ELMxxSetFtid`, `ELMxxSetFtii`, `ELMxxSetElai`, `ELMxxSetFsun`, `ELMxxSetPatchColumn`. |
| 4 | **C API getters** ✅ | ~12 getter functions: `ELMxxGetFsa`, `ELMxxGetFsr`, `ELMxxGetSabv`, `ELMxxGetSabg`, `ELMxxGetSabgSoil`, `ELMxxGetSabgSnow`, `ELMxxGetSabgPen`, `ELMxxGetFsaR`, `ELMxxGetFsun`, `ELMxxGetSabgLyr`, `ELMxxGetSubSurfAbsSW`, `ELMxxGetParveg`, `ELMxxGetFsrVisD`, etc. |
| 5 | **SurfaceRadiation kernel** ✅ | `KOKKOS_INLINE_FUNCTION` in `include/private/SurfaceRadiationImpl.h` translating the ~250-line non-urban computation: band loop (VIS/NIR), canopy absorption, ground absorption (soil/snow/composite), SNICAR layer distribution, error redistribution, shallow-snow override, diagnostics. |
| 6 | **SurfaceRadiation.cpp + C API compute** ✅ | `Kokkos::parallel_for` over natural patches calling the kernel. `ELMxxComputeSurfaceRadiation()` extern C wrapper. |
| 7 | **Fortran interface update** ✅ | Added setter/getter/compute wrappers to `elmxx_mod.F90` for all 46 C API functions (25 setters, 20 getters, 1 compute). |
| 8 | **Reference data** ✅ | Used analytical synthetic test scenarios instead of binary reference files: 3 scenarios (bare ground, snowy, canopy) with hand-calculated expected values. |
| 9 | **GoogleTest** ✅ | `test_surface_radiation.cpp`: 3 analytical test scenarios — `ClearTropical_NoSnow`, `Snowy_OneLayer`, `Canopy_NoSnow` — all passing. |
| 10 | **Driver updates** ✅ | C++ and Fortran drivers exercise full set→compute→get lifecycle with bare-ground scenario, print results and compare to expected values. |
| 11 | **Build, test, commit** ✅ | All targets compile, CTest 100% pass (2 test suites, 5 total test cases). |
| 12 | **Data-driven validation** ✅ | C++ driver reads ELMDIAG1 binary (`elm_diagnostics.bin`), discovers natural-column/non-urban-patch topology via `filter_nourbanp` and `colmeta:itype`, extracts natural-only subset with column-major remapping, and runs set→compute→compare for all 240 timesteps of 2×1 Brazil at rtol=1e-12. Header-only `DiagnosticReader.h` mirrors ELMpy's `DiagnosticReader`. Handles Fortran `spval` (1e36) sentinel in `parveg_ln`; skips `fsun` output comparison (recomputed by sun/shade sub-routine not yet ported). |

**Input fields** (from ELMpy function signature):

| Field | Level | Shape | Description |
|-------|-------|-------|-------------|
| `patch_column` | patch | `(P,)` int | patch → column mapping |
| `snl` | column | `(C,)` int | negative snow layer count |
| `snow_depth` | column | `(C,)` | snow depth [m] |
| `frac_sno` | column | `(C,)` | snow cover fraction |
| `albgrd` | column | `(C,2)` | ground albedo (direct) |
| `albgri` | column | `(C,2)` | ground albedo (diffuse) |
| `albsod` | column | `(C,2)` | soil albedo (direct) |
| `albsoi` | column | `(C,2)` | soil albedo (diffuse) |
| `albsnd_hst` | column | `(C,2)` | snow albedo (direct) |
| `albsni_hst` | column | `(C,2)` | snow albedo (diffuse) |
| `flx_absdv` | column | `(C,6)` | SNICAR direct VIS absorption |
| `flx_absdn` | column | `(C,6)` | SNICAR direct NIR absorption |
| `flx_absiv` | column | `(C,6)` | SNICAR diffuse VIS absorption |
| `flx_absin` | column | `(C,6)` | SNICAR diffuse NIR absorption |
| `forc_solad` | patch | `(P,2)` | direct beam radiation [W/m²] |
| `forc_solai` | patch | `(P,2)` | diffuse radiation [W/m²] |
| `albd` | patch | `(P,2)` | surface albedo (direct) |
| `albi` | patch | `(P,2)` | surface albedo (diffuse) |
| `fabd` | patch | `(P,2)` | canopy absorbed fraction (direct) |
| `fabi` | patch | `(P,2)` | canopy absorbed fraction (diffuse) |
| `ftdd` | patch | `(P,2)` | down direct flux below canopy / direct |
| `ftid` | patch | `(P,2)` | down diffuse flux below canopy / direct |
| `ftii` | patch | `(P,2)` | down diffuse flux below canopy / diffuse |
| `elai` | patch | `(P,)` | effective LAI |
| `fsun` | patch | `(P,)` | sunlit fraction (input for non-urban) |

**Output fields:**

| Field | Level | Shape | Description |
|-------|-------|-------|-------------|
| `fsa` | patch | `(P,)` | total absorbed solar [W/m²] |
| `fsr` | patch | `(P,)` | reflected solar [W/m²] |
| `sabv` | patch | `(P,)` | absorbed by vegetation [W/m²] |
| `sabg` | patch | `(P,)` | absorbed by ground [W/m²] |
| `sabg_soil` | patch | `(P,)` | absorbed by soil [W/m²] |
| `sabg_snow` | patch | `(P,)` | absorbed by snow [W/m²] |
| `sabg_pen` | patch | `(P,)` | penetrating top layer [W/m²] |
| `fsa_r` | patch | `(P,)` | rural absorbed solar [W/m²] |
| `fsun` | patch | `(P,)` | sunlit fraction (output) |
| `sabg_lyr` | patch | `(P,6)` | per-layer absorption [W/m²] |
| `sub_surf_abs_SW` | column | `(C,)` | sub-surface SW fraction |
| `parveg` | patch | `(P,)` | PAR absorbed by vegetation [W/m²] |
| `fsr_vis_d`, etc. | patch | `(P,)` | reflected/incident diagnostics (8 fields) |

**Deliverables:**
- `NaturalColumnData` and `NaturalPatchData` structs with radiation views
- `_p_ELMxx` with column/patch data members populated in constructor
- C API: setters for all inputs, `ELMxxComputeSurfaceRadiation`, getters for
  all outputs
- `elmxx_mod.F90`: Fortran wrappers for all Phase 1 C API functions
- `SurfaceRadiationImpl.h`: per-patch inline kernel
- `SurfaceRadiation.cpp`: `Kokkos::parallel_for` over natural patches
- `driver/driver.cpp`: Data-driven C++ driver that reads an ELMDIAG1 binary
  diagnostic file, discovers natural-column and non-urban-patch topology,
  extracts natural-only subset with column-major remapping, and validates
  SurfaceRadiation outputs against Fortran reference data (all 240 timesteps
  of 2×1 Brazil at rtol=1e-12)
- `driver/DiagnosticReader.h`: Header-only C++ reader for ELMDIAG1 binary
  files, mirroring ELMpy's `DiagnosticReader`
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
- `_p_ELMxx` extended with `UrbanData urban`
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

- `ELMxxInstanceMod.F90`: shared `ELMxxType` handle in ELM (analogous to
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
