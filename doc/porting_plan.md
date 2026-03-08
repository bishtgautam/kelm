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
(555 lines). The Fortran authoritative source is `UrbanRadiationMod.F90`
(900 lines: physics + diagnostic hooks).

**Why this module second:**
- Called immediately after SurfaceRadiation (step 4), sharing forcing inputs
- Exercises the per-surface-type memory architecture: `UrbanData` with
  landunit-level geometry, per-surface emissivity/albedo, view factors
- Longwave multi-reflection is an iterative convergence loop inside a
  `parallel_for` — exercises the inner-loop-in-kernel pattern
- Temperature gather uses fixed column offsets — validates the urban subgrid
  layout

#### Comparison: ELMpy vs URBANxx Approaches

Both ELMpy and URBANxx implement the same physics from `UrbanRadiationMod.F90`,
but with very different architectural choices:

| Aspect | ELMpy | URBANxx |
|--------|-------|---------|
| **Language** | Python/JAX | C++17/Kokkos |
| **Code size** | 555 lines (1 file) | ~1300 lines (LW=455, SW=595, getters=247) |
| **Memory layout** | Flat full-grid arrays indexed by filter (`filter_urbanl`) | Per-surface-type structs; each surface has own Views (roof, sunlitWall, etc.) |
| **Column types** | Fixed offset from `lun_coli`: roof+0, sunwall+1, shadewall+2, imperv+3, perv+4 | Separate struct fields: `urban.roof`, `urban.sunlitWall`, etc. — no column index |
| **Parallelism** | `xp.fori_loop(0, 50, body, state)` for LW iteration; JAX vectorizes over landunits | `Kokkos::parallel_for("...", numLandunits, KOKKOS_LAMBDA)` — one thread per landunit |
| **LW iteration state** | 36-element tuple passed through `fori_loop` | Stack-local POD structs (`SurfaceLongwaveFluxes`, `ReflectedRadFromRoad`, etc.) per thread |
| **SW absorption factors** | Pre-computed by upstream `UrbanAlbedo` (not in this module) — UrbanRadiation just does `sabg = sabs_dir * solad + sabs_dif * solai` | URBANxx has its own `ComputeNetShortwave` with full iterative multi-reflection (merged UrbanAlbedo + UrbanRadiation SW into one module) |
| **Convergence** | LW: 50 iters, threshold 0.001 W/m² | LW: 50 iters, 0.001 W/m²; SW: 50 iters, 1e-5 |
| **Emissivity correction** | Snow-blended inline: `em_s = em * (1-frac_sno) + snoem * frac_sno` | Same formula, applied in kernel |
| **View factors** | Passed as flat 1D arrays indexed by landunit filter | `ViewFactor` struct with 5 named `Array1DR8` fields |
| **C API** | N/A (Python function) | Opaque handle + per-surface setter/getter/compute |
| **Output** | `UrbanRadiationOutput` dataclass (10 fields, patch-level) | Per-surface Views: `NetLongRad(l)`, `UpwardLongRad(l)`, `AbsorbedShortRad(l,b,t)` |
| **Error handling** | Silent (no convergence check) | `Kokkos::atomic_fetch_add` counter + host-side warning |

**Key insight — scope difference:** ELMpy's `urban_radiation()` translates
only `UrbanRadiationMod.F90`: shortwave is a trivial dot-product because the
iterative SW multi-reflection happens earlier in `UrbanAlbedoMod.F90` (separate
module, ~1246 lines). URBANxx merges both into a single urban physics library,
with `ComputeNetShortwave()` implementing the full iterative SW canyon
algorithm.

For ELMxx Phase 2, we follow **ELMpy's scope**: translate only
`UrbanRadiationMod.F90`. The iterative SW absorption factors (`sabs_*_dir`,
`sabs_*_dif`) are treated as **inputs** pre-computed by the upstream
`UrbanAlbedo` module (to be ported later if needed). This keeps Phase 2
focused and matches the ELM driver's call order.

#### ELMxx Design Decisions for Phase 2

**1. Data structures — follow URBANxx's per-surface pattern**

URBANxx's per-surface struct pattern is the right model for ELMxx. Each urban
surface gets its own radiation views, avoiding the Fortran column-type dispatch
and ELMpy's filter-indexed flat arrays. The `UrbanData` struct will contain:

```cpp
struct UrbanViewFactors {
    Array1DR8 skyFromRoad;       // vf_sr(l)
    Array1DR8 skyFromWall;       // vf_sw(l)
    Array1DR8 wallFromRoad;      // vf_wr(l)
    Array1DR8 roadFromWall;      // vf_rw(l)
    Array1DR8 otherWallFromWall; // vf_ww(l)
};

struct UrbanSurfaceRadData {
    // Inputs
    Array1DR8 emissivity;        // 1D(numLandunits)
    Array1DR8 temperature;       // effective surface temp, T_grnd equivalent
    Array2DR8 sabsDir;           // SW absorption factors, (numLandunits, numBands)
    Array2DR8 sabsDif;           // SW absorption factors, (numLandunits, numBands)
    // Outputs
    Array1DR8 netLongwave;       // lwnet per surface
    Array1DR8 upwardLongwave;    // lwup per surface
    Array1DR8 sabg;              // absorbed shortwave (scalar, post dot-product)
};

struct UrbanData {
    int numLandunits;

    // Canyon geometry
    Array1DR8 canyonHWR;         // height-to-width ratio
    Array1DR8 wtRoadPerv;        // fraction of road that is pervious

    // View factors
    UrbanViewFactors viewFactors;

    // Atmospheric forcing (per landunit)
    Array1DR8 forcLwDown;        // downwelling LW [W/m²]
    Array2DR8 forcSolad;         // direct beam [W/m², (l,band)]
    Array2DR8 forcSolai;         // diffuse [W/m², (l,band)]

    // Per-surface radiation data (5 surfaces)
    UrbanSurfaceRadData roof;
    UrbanSurfaceRadData sunlitWall;
    UrbanSurfaceRadData shadedWall;
    UrbanSurfaceRadData imperviousRoad;
    UrbanSurfaceRadData perviousRoad;

    // Snow fraction (needed for emissivity blending)
    Array1DR8 fracSnoRoof;
    Array1DR8 fracSnoImproad;
    Array1DR8 fracSnoPerroad;
};
```

This is a radiation-only subset of URBANxx's full `_p_UrbanType`. Later phases
(UrbanFluxes, SoilTemperature) will extend `UrbanSurfaceRadData` into richer
surface structs with thermal properties, or the structs will be expanded.

**2. Kernel architecture — follow URBANxx's per-landunit parallelism**

Like URBANxx, the LW kernel runs `parallel_for` over `numLandunits`. Within
each lambda, stack-local POD structs hold the iterative state (no heap
allocation in kernel). The LW iteration loop (up to 50 iterations) runs
serially within the lambda — same as URBANxx.

Unlike ELMpy's 36-element tuple through `fori_loop`, ELMxx will use
URBANxx-style named structs for readability:

```cpp
// Stack-local iteration state (per thread)
struct LWSurfaceFluxes { Real absorbed, reflected, emitted; };
struct LWReflectedFromRoad { Real toSky, toSunWall, toShadeWall; };
struct LWReflectedFromWall { Real toSky, toRoad, toOtherWall; };
```

**3. SW computation — ELMpy's dot-product pattern (not URBANxx's iterative)**

ELMxx Phase 2 does **not** include the iterative SW multi-reflection from
URBANxx's `ComputeNetShortwave`. The absorption factors (`sabs_*_dir`,
`sabs_*_dif`) are pre-computed inputs from upstream UrbanAlbedo. The SW
computation is a simple dot-product per surface per landunit:

```
sabg(l) = sabs_dir(l,VIS)*solad(l,VIS) + sabs_dif(l,VIS)*solai(l,VIS)
         + sabs_dir(l,NIR)*solad(l,NIR) + sabs_dif(l,NIR)*solai(l,NIR)
```

This matches both the Fortran (`UrbanRadiationMod.F90` L272-280) and ELMpy.

**4. Output mapping — landunit→patch via column-type dispatch**

The Fortran and ELMpy both compute physics at the landunit level, then
scatter results to the 5 patches via `ctype(c)` dispatch. In ELMxx, with
per-surface-type memory, there is no dispatch needed: each surface's
`UrbanSurfaceRadData` already holds its own output views. The C API getters
return per-surface outputs directly (e.g., `ELMxxGetUrbanNetLwRoof`,
`ELMxxGetUrbanSabgImproad`).

If the ELM Fortran caller needs patch-level arrays, the Fortran wrapper
(`ELMxxUrbanRadiationMod.F90`, Phase 4) will scatter from per-surface getters
to the flat `begp:endp` output arrays.

**5. Conservation checks — include in debug builds**

Both Fortran and ELMpy validate:
- LW energy conservation: `|lwnet_canyon - (lwup_canyon - lwdown)| < 0.10 W/m²`
- View factor consistency: `vf_sr + 2*vf_wr = 1`, `vf_sw + vf_rw + vf_ww = 1`

ELMxx will include these as `assert`-guarded checks (active in Debug builds).
Non-convergence will be tracked via `Kokkos::atomic_fetch_add` (URBANxx
pattern) with a host-side warning, not `endrun`.

**6. Diagnostic binary fields for validation**

The ELMDIAG1 binary contains `urbanrad:in` and `urbanrad:out` records with
all inputs/outputs needed for standalone validation:

*Inputs from `urbanrad:in`:*

| Field | Shape | Description |
|-------|-------|-------------|
| `filter_urbanl` | `(num_urbanl,)` int | Urban landunit indices |
| `canyon_hwr` | `(num_urbanl,)` | Height-to-width ratio |
| `wtroad_perv` | `(num_urbanl,)` | Pervious road fraction |
| `em_roof`, `em_improad`, `em_perroad`, `em_wall` | `(num_urbanl,)` | Emissivities |
| `vf_sr`, `vf_wr`, `vf_sw`, `vf_rw`, `vf_ww` | `(num_urbanl,)` | View factors |
| `sabs_{roof,sunwall,shadewall,improad,perroad}_{dir,dif}` | `(num_urbanl,2)` | SW absorption factors |
| `t_grnd` (per column) | — | Surface temperatures (gathered by column type) |
| `frac_sno` (per column) | — | Snow fractions |
| `forc_lwrad`, `forc_solad`, `forc_solai` | — | Atmospheric forcing |

*Outputs from `urbanrad:out`:*

| Field | Shape | Description |
|-------|-------|-------------|
| `sabg` | `(num_urbanp,)` | Absorbed shortwave per patch |
| `sabv` | `(num_urbanp,)` | Absorbed by vegetation (always 0) |
| `fsa`, `fsa_u` | `(num_urbanp,)` | Total absorbed solar |
| `eflx_lwrad_out` | `(num_urbanp,)` | Upward longwave per patch |
| `eflx_lwrad_net`, `eflx_lwrad_net_u` | `(num_urbanp,)` | Net longwave per patch |

The 2×1 Brazil case has 3 urban landunits = 15 urban columns = 15 urban
patches, providing 15 × 240 = 3600 patch-timestep validation points.

#### Subtasks

| # | Subtask | Description |
|--:|---------|-------------|
| 1 | **UrbanData struct** ✅ | Define `UrbanData`, `UrbanSurfaceRadData`, `UrbanViewFactors` in `include/private/UrbanData.h`. Wire into `_p_ELMxx` with allocation in constructor. Extended `ELMxxCreate` C API with `numUrbanLandunits` parameter. |
| 2 | **C API setters** | ✅ |
| 3 | **C API getters** | ✅ |
| 4 | **LW kernel** | ✅ |
| 5 | **SW computation** | ✅ |
| 6 | **UrbanRadiation.cpp + C API compute** | ✅ |
| 7 | **Fortran interface update** | ✅ |
| 8 | **GoogleTest — analytical** | ✅ |
| 9 | **Data-driven validation** ✅ | Extended `driver/driver.cpp` to read `urbanrad_in`/`urbanrad_out` from the ELMDIAG1 binary, discover urban-landunit topology via `filter_urbanl`, `ctype`, and `lun_coli/colf`, build per-landunit×per-surface column/patch maps, set all 32 urban inputs per timestep (landunit-level, column→surface dispatch for `t_grnd`/`frac_sno`, patch→landunit for atmospheric forcing), compute, and compare 7 output fields (`eflx_lwrad_net`, `eflx_lwrad_out`, `sabg`, `fsa`, `fsa_u`, `eflx_lwrad_net_u`) across all 5 surfaces for 240 timesteps of 2×1 Brazil at rtol=1e-11 (iterative LW solver introduces ~1e-12 level FP differences vs Fortran). |
| 10 | **Build, test, commit** ✅ | All targets compile, CTest 3/3 pass (ELMxxBasicTests, SurfaceRadiationTests, UrbanRadiationTests). Data-driven driver validates 240 timesteps for both SurfaceRadiation (rtol=1e-12) and UrbanRadiation (rtol=1e-11). |

#### Deliverables

- `include/private/UrbanData.h`: Per-surface-type data structs for urban
  radiation
- `include/private/UrbanRadiationImpl.h`: LW multi-reflection kernel +
  SW dot-product kernel (KOKKOS_INLINE_FUNCTION)
- `src/UrbanRadiation.cpp`: `Kokkos::parallel_for` over landunits
- `src/ELMxx.cpp`: Extended with ~32 urban setter/getter/compute functions
- `include/ELMxx.h`: Extended C API for urban radiation
- `include/elmxx_mod.F90`: Extended Fortran interface
- `tests/unit/test_urban_radiation.cpp`: Analytical + data-driven tests
- `driver/driver.cpp`: Extended to validate urban radiation against Fortran
  binary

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

#### Phase 3.1: CanopyHydrology — Detailed Subtask Plan

CanopyHydrology is the first **mixed patch+column** physics kernel:

- **Patch-level** interception → **p2c** weighted averaging → **Column-level**
  snow/SWE/frac_sno → **FracWet** (patch) → **FracH2OSfc** (column).
- **State mutation**: `h2osno`, `h2ocan`, `snl`, `snow_depth`, `frac_sno`,
  `int_snow` are both input and output (in-place update via same Kokkos view).
- **Newton-Raphson**: FracH2OSfc uses 10-iteration iterative solver with `erf()`.
- **Timestep parameter**: First kernel requiring runtime scalar `dtime`.
- **ELMDIAG1 binary**: Routine name `canhydro`, 24 inputs, 17 outputs.
  Grid: 32 columns / 64 patches. Filters: `nolakec(17)`, `nolakep(21)`.

**Subtask 1 — Add new fields to `NaturalColumnData.h`**

| Field | Type | F90 source | Notes |
|-------|------|------------|-------|
| `h2osno` | 1DReal | `col_ws%h2osno` | Snow water [mm] — in/out |
| `int_snow` | 1DReal | `col_ws%int_snow` | Integrated snowfall [mm] — in/out |
| `frac_sno_eff` | 1DReal | `col_ws%frac_sno_eff` | Effective snow fraction — out |
| `h2osfc` | 1DReal | `col_ws%h2osfc` | Surface water [mm] — input only |
| `frac_h2osfc` | 1DReal | `col_ws%frac_h2osfc` | Surface water fraction — out |
| `micro_sigma` | 1DReal | `col_pp%micro_sigma` | Microtopography σ [m] — input |
| `n_melt` | 1DReal | `col_pp%n_melt` | SCA shape parameter — input |
| `t_grnd` | 1DReal | `col_es%t_grnd` | Ground temperature [K] — input |
| `do_capsnow` | 1DI4 | `col_ws%do_capsnow` | Cap-snow flag (0/1) — input |
| `qflx_snow_melt` | 1DReal | `col_wf%qflx_snow_melt` | Snowmelt flux [mm/s] — input |
| `qflx_rain_grnd` | 1DReal | `col_wf%qflx_rain_grnd` | Rain on ground (col avg) — out |
| `qflx_snow_grnd` | 1DReal | `col_wf%qflx_snow_grnd` | Snow on ground (col avg) — out |

(`snl`, `snow_depth`, `frac_sno` already exist from Phase 1.)

**Subtask 2 — Add new fields to `NaturalPatchData.h`**

| Field | Type | F90 source | Notes |
|-------|------|------------|-------|
| `esai` | 1DReal | `canopystate_vars%esai_patch` | Effective SAI — input |
| `dewmx` | 1DReal | `canopystate_vars%dewmx_patch` | Max dew [mm/m²] — input |
| `frac_veg_nosno` | 1DI4 | `canopystate_vars%frac_veg_nosno_patch` | Veg flag — input |
| `h2ocan` | 1DReal | `veg_ws%h2ocan` | Canopy water [mm] — in/out |
| `forc_rain` | 1DReal | `top_af%rain` (topo) | Rain rate [mm/s] — input |
| `forc_snow` | 1DReal | `top_af%snow` (topo) | Snow rate [mm/s] — input |
| `forc_t` | 1DReal | `top_as%tbot` (topo) | Atm temperature [K] — input |
| `wtcol` | 1DReal | `veg_pp%wtcol` | Patch weight in column — input |
| `patch_itype` | 1DI4 | `veg_pp%itype` | PFT type index — input |
| `qflx_prec_intr` | 1DReal | `veg_wf%qflx_prec_intr` | Intercepted precip — out |
| `qflx_prec_grnd` | 1DReal | `veg_wf%qflx_prec_grnd` | Total ground precip — out |
| `qflx_rain_grnd_patch` | 1DReal | `veg_wf%qflx_rain_grnd` | Rain on ground (patch) — out |
| `qflx_snow_grnd_patch` | 1DReal | `veg_wf%qflx_snow_grnd` | Snow on ground (patch) — out |
| `fwet` | 1DReal | `canopystate_vars%fwet_patch` | Wet canopy fraction — out |
| `fdry` | 1DReal | `canopystate_vars%fdry_patch` | Dry canopy fraction — out |

(`elai`, `patch_column` already exist from Phase 1.)

**Subtask 3 — Add `RPI` constant to `Constants.h`**

`constexpr double RPI = 3.14159265358979323846;` — used in frac_sno acos/cos
and FracH2OSfc sqrt(2π).

**Subtask 4 — `CanopyHydrologyImpl.h` — four per-entity kernels**

- `CanopyInterceptionPatch(p, col, patch, dtime)` — canopy interception,
  throughfall, drip, ground partitioning (patch-level).
- `FracWetPatch(p, patch)` — wet/dry canopy fractions (patch-level).
- `CanopyHydrologyColumn(c, col, dtime)` — snow depth, h2osno, int_snow,
  frac_sno update; new snow layer init (column-level).
- `FracH2OSfcColumn(c, col)` — Newton-Raphson for surface water fraction;
  frac_sno/frac_sno_eff adjustment (column-level).

**Subtask 5 — `CanopyHydrology.cpp` — parallel dispatch + p2c**

`ComputeCanopyHydrology(_p_ELMxx &elm, double dtime)`:
1. `parallel_for` patches → `CanopyInterceptionPatch`
2. `fence`
3. Zero column `qflx_rain_grnd` / `qflx_snow_grnd`; `parallel_for` patches
   → `atomic_add` weighted by `wtcol` (p2c reduction)
4. `fence`
5. `parallel_for` columns → `CanopyHydrologyColumn`
6. `fence`
7. `parallel_for` patches → `FracWetPatch`
8. `fence`
9. `parallel_for` columns → `FracH2OSfcColumn`
10. `fence`

**Subtask 6 — C API setters** (~17 new)

Column: `SetH2osno`, `SetIntSnow`, `SetH2osfc`, `SetMicroSigma`, `SetNMelt`,
`SetTGrnd`, `SetDoCapsnow` (int), `SetQflxSnowMelt`, `SetFracSnoEff`.
Patch: `SetEsai`, `SetDewmx`, `SetFracVegNosno` (int), `SetH2ocan`,
`SetForcRain`, `SetForcSnow`, `SetForcT`, `SetWtcol`, `SetPatchItype` (int).

**Subtask 7 — C API getters** (~17 new)

Column: `GetH2osno`, `GetSnowDepth`, `GetIntSnow`, `GetFracSno`,
`GetFracSnoEff`, `GetFracH2osfc`, `GetH2osfc`, `GetQflxRainGrnd`,
`GetQflxSnowGrnd`, `GetSnl` (int).
Patch: `GetH2ocan`, `GetQflxPrecIntr`, `GetQflxPrecGrnd`,
`GetQflxRainGrndPatch`, `GetQflxSnowGrndPatch`, `GetFwet`, `GetFdry`.

**Subtask 8 — `ELMxxComputeCanopyHydrology` — first compute with scalar arg**

```c
ELMXX_EXTERN void ELMxxComputeCanopyHydrology(ELMxxType elm, double dtime,
                                               ELMxxErrorCode *status);
```

**Subtask 9 — Extend Fortran interface (`elmxx_mod.F90`)**

Add `bind(C)` wrappers for all new setters, getters, and
`ELMxxComputeCanopyHydrology`.

**Subtask 10 — Analytical unit tests**

- **Scenario A ("Rainy, vegetated")**: 1 col / 1 patch, no snow, rain-only.
  Verify interception, `h2ocan`, throughfall, `fwet`/`fdry`, `frac_h2osfc`.
- **Scenario B ("Snowy, new layer")**: 1 col / 1 patch, `h2osno=0`, heavy
  snow. Verify `h2osno`, `snow_depth`, `frac_sno`, `snl → -1` transition.

**Subtask 11 — Data-driven validation against ELMDIAG1 binary**

Load `canhydro` routine from binary (24 inputs, 17 outputs). Map
`nolakec(17)` → 17 natural columns, `nolakep(21)` → 21 natural patches.
Validate across timesteps {0, 50, 100, 200} with `rtol = 1e-12` (exact
fields) and `rtol = 1e-6` (iterative `frac_h2osfc`).

**Subtask 12 — Build integration, test, commit**

- Wire `CanopyHydrology.cpp` into `src/CMakeLists.txt`
- Wire `test_canopy_hydrology.cpp` into `tests/unit/CMakeLists.txt`
- `make -j8 && ctest --output-on-failure`
- Commit: `Phase 3.1: CanopyHydrology port to ELMxx`

**Files touched:**

- `include/private/NaturalColumnData.h`: +12 new views
- `include/private/NaturalPatchData.h`: +15 new views
- `include/private/Constants.h`: +1 constant (`RPI`)
- `include/private/CanopyHydrologyImpl.h`: New file — 4 kernels
- `src/CanopyHydrology.cpp`: New file — parallel dispatch + p2c
- `include/ELMxx.h`: ~34 new setter/getter + 1 compute function
- `src/ELMxx.cpp`: Implementations for all new C API functions
- `include/elmxx_mod.F90`: Extended Fortran interface
- `tests/unit/test_canopy_hydrology.cpp`: New file — analytical + data-driven
- `src/CMakeLists.txt`: Add `CanopyHydrology.cpp`
- `tests/unit/CMakeLists.txt`: Add `test_canopy_hydrology.cpp`

#### Phase 3.2: CanopySunShadeFractions — Detailed Subtask Plan

CanopySunShadeFractions is a **purely patch-level** kernel — the simplest
physics module ported so far:

- **Patch-only**: No column data, no p2c reduction, no column-level kernels.
- **No state mutation**: All 7 outputs are freshly computed; no in-place update.
- **No iteration**: Single-pass arithmetic (no Newton-Raphson, no convergence).
- **No `dtime` parameter**: Time-independent computation.
- **`nlevcan = 1`**: For big-leaf mode, all per-layer arrays collapse to 1D.
  The single-layer loop executes when `nrad(p) >= 1` (active canopy) and is
  skipped otherwise (outputs zero).
- **ELMDIAG1 binary**: Routine name `sunshade`, 10 inputs, 7 outputs.
  Grid: 64 patches total; all 1D (nlevcan=1 so layer dim collapsed).

**Physics summary** (from ELMpy `canopy_sun_shade_fractions.py`, 160 lines):

For each non-urban patch with `nrad >= 1`:
1. Sunlit/shaded LAI per layer: `laisun_z = tlai_z * fsun_z`,
   `laisha_z = tlai_z * (1 - fsun_z)`
2. Canopy totals: `laisun = laisun_z`, `laisha = laisha_z` (same when
   `nlevcan=1`)
3. Sunlit fraction: `fsun = laisun / elai` (or 0 if `elai == 0`)
4. Absorbed PAR for sunlit leaves:
   `parsun_z = forc_solad * fabd_sun_z + forc_solai * fabi_sun_z`
5. Absorbed PAR for shaded leaves:
   `parsha_z = forc_solad * fabd_sha_z + forc_solai * fabi_sha_z`

Note: `forc_solad` / `forc_solai` here are the **PAR band only** (band index
0 = VIS). The existing `NaturalPatchData` stores these as 2D `(P, 2)` for
both VIS and NIR bands — the kernel reads only band 0.

**Subtask 1 — Add new fields to `NaturalPatchData.h`**

New input fields (6):

| Field | Type | F90 source | Notes |
|-------|------|------------|-------|
| `tlai_z` | 1DReal | `surfalb_vars%tlai_z_patch(:,1)` | LAI per layer (layer 1) — input |
| `fsun_z` | 1DReal | `surfalb_vars%fsun_z_patch(:,1)` | Sunlit fraction per layer — input |
| `fabd_sun_z` | 1DReal | `surfalb_vars%fabd_sun_z_patch(:,1)` | Absorbed direct PAR frac (sunlit) — input |
| `fabd_sha_z` | 1DReal | `surfalb_vars%fabd_sha_z_patch(:,1)` | Absorbed direct PAR frac (shaded) — input |
| `fabi_sun_z` | 1DReal | `surfalb_vars%fabi_sun_z_patch(:,1)` | Absorbed diffuse PAR frac (sunlit) — input |
| `fabi_sha_z` | 1DReal | `surfalb_vars%fabi_sha_z_patch(:,1)` | Absorbed diffuse PAR frac (shaded) — input |

New input field (1, integer):

| Field | Type | F90 source | Notes |
|-------|------|------------|-------|
| `nrad` | 1DI4 | `surfalb_vars%nrad_patch` | Number of canopy layers (0 or 1) — input |

New output fields (6):

| Field | Type | F90 source | Notes |
|-------|------|------------|-------|
| `parsun_z` | 1DReal | `solarabs_vars%parsun_z_patch(:,1)` | Absorbed PAR, sunlit [W/m²] — output |
| `parsha_z` | 1DReal | `solarabs_vars%parsha_z_patch(:,1)` | Absorbed PAR, shaded [W/m²] — output |
| `laisun_z` | 1DReal | `canopystate_vars%laisun_z_patch(:,1)` | Sunlit LAI per layer — output |
| `laisha_z` | 1DReal | `canopystate_vars%laisha_z_patch(:,1)` | Shaded LAI per layer — output |
| `laisun` | 1DReal | `canopystate_vars%laisun_patch` | Total sunlit LAI — output |
| `laisha` | 1DReal | `canopystate_vars%laisha_patch` | Total shaded LAI — output |

Already existing fields used by this kernel:
- `elai` (1DReal) — input
- `forc_solad` (2DReal, P×2) — reads band 0 only
- `forc_solai` (2DReal, P×2) — reads band 0 only
- `fsun` (1DReal) — **overwritten** by this kernel (was surfrad output)

Total: **13 new fields** (7 input, 6 output) + 4 existing.

**Subtask 2 — `CanopySunShadeFractionsImpl.h` — single per-patch kernel**

One `KOKKOS_INLINE_FUNCTION`:

```cpp
CanopySunShadeFractionsPatch(const int p, const NaturalPatchData &patch)
```

Logic:
- If `nrad(p) < 1`: set all 7 outputs to 0.0, return.
- Compute `laisun_z`, `laisha_z`, `laisun`, `laisha`.
- Compute `fsun` = `laisun / elai` (guarded: 0 when `elai == 0`).
- Compute `parsun_z`, `parsha_z` using `forc_solad(p,0)` and
  `forc_solai(p,0)`.

**Subtask 3 — `CanopySunShadeFractions.cpp` — parallel dispatch**

`ComputeCanopySunShadeFractions(_p_ELMxx &elm)`:
1. `parallel_for` over `numNaturalPatches`
2. Call `CanopySunShadeFractionsPatch(p, patch)` per patch
3. `fence`

No column kernels, no p2c reduction — single parallel_for.

**Subtask 4 — C API setters** (8 new)

Patch: `SetTlaiZ`, `SetFsunZ`, `SetFabdSunZ`, `SetFabdShaZ`,
`SetFabiSunZ`, `SetFabiShaZ`, `SetNrad` (int).

(`SetElai`, `SetForcSolad`, `SetForcSolai` already exist from Phase 1.)

Note: `SetForcSolad`/`SetForcSolai` set the full 2D (P, 2) arrays. The
sunshade binary stores PAR-only 1D arrays, so the driver will scatter band-0
data into the existing 2D views.

**Subtask 5 — C API getters** (7 new)

Patch: `GetParsunZ`, `GetParshaZ`, `GetLaisunZ`, `GetLaishaZ`,
`GetLaisun`, `GetLaisha`, `GetFsun` (already exists from Phase 1 but now
also an output of this kernel).

(`GetFsun` already exists — no new getter needed for it.)

So 6 truly new getters + reuse of `GetFsun`.

**Subtask 6 — `ELMxxComputeCanopySunShadeFractions`**

```c
ELMXX_EXTERN void ELMxxComputeCanopySunShadeFractions(ELMxxType elm,
                                                       ELMxxErrorCode *status);
```

No `dtime` parameter — this kernel is time-independent.

**Subtask 7 — Extend Fortran interface (`elmxx_mod.F90`)**

Add `bind(C)` wrappers for all new setters, getters, and
`ELMxxComputeCanopySunShadeFractions`.

**Subtask 8 — Analytical unit tests**

- **Scenario A ("Active canopy")**: 1 patch, `nrad=1`, `tlai_z=2.0`,
  `fsun_z=0.6`, `elai=2.0`, non-zero forcing/absorption fractions.
  Verify `laisun=1.2`, `laisha=0.8`, `fsun=0.6`, `parsun_z`/`parsha_z`
  match hand-calculated values.
- **Scenario B ("No canopy")**: 1 patch, `nrad=0`. Verify all 7 outputs
  are exactly 0.0.
- **Scenario C ("Zero LAI guard")**: 1 patch, `nrad=1`, `tlai_z>0`,
  `elai=0.0`. Verify `fsun=0.0` (division guard), `laisun_z`/`laisha_z`
  still computed from `tlai_z`.

**Subtask 9 — Data-driven validation against ELMDIAG1 binary**

Load `sunshade` routine from binary (10 inputs, 7 outputs). All fields
are patch-level 1D(64). Extract natural-patch subset using
`natPatchFullIdx`. Special handling:
- `forc_solad`/`forc_solai` in binary are 1D (PAR-only); scatter into
  band 0 of the existing 2D views.
- SPVAL (1e36) sentinel in outputs: skip comparison for inactive patches.
Validate all 240 timesteps at `rtol = 1e-12`.

**Subtask 10 — Build integration, test, commit**

- Wire `CanopySunShadeFractions.cpp` into `src/CMakeLists.txt`
- Wire `test_canopy_sun_shade_fractions.cpp` into `tests/unit/CMakeLists.txt`
- `make -j8 && ctest --output-on-failure`
- Commit

**Files touched:**

- `include/private/NaturalPatchData.h`: +13 new views + allocations
- `include/private/CanopySunShadeFractionsImpl.h`: New file — 1 kernel
- `src/CanopySunShadeFractions.cpp`: New file — parallel dispatch
- `include/ELMxx.h`: ~14 new declarations (7 setters + 6 getters + 1 compute)
- `src/ELMxx.cpp`: Implementations for all new C API functions
- `include/elmxx_mod.F90`: Extended Fortran interface
- `tests/unit/test_canopy_sun_shade_fractions.cpp`: New file — 3 analytical
  scenarios
- `driver/driver.cpp`: +~100 lines Phase 4 sunshade validation block
- `src/CMakeLists.txt`: Add `CanopySunShadeFractions.cpp`
- `tests/unit/CMakeLists.txt`: Add test executable

#### Phase 3.3: CanopyTemperature — Detailed Subtask Plan

CanopyTemperature is the most complex kernel ported so far: 774 lines in
ELMpy, 53 inputs, 38 outputs, mixed column+patch operations, QSat
polynomial evaluation, and soil moisture humidity reduction. The ELMDIAG1
binary routine is `cantemp` (240 timesteps, 32 columns, 64 patches).

**Natural-only simplification**: Since ELMxx processes only natural
soil/crop columns and patches, many Fortran code paths are pruned:
- No urban columns → no pervious road humidity, no wall/roof emissivity
- No wetland/ice/ice_mec → soilbeta always uses soil/crop path
- No lake → no lake forcing height path
- Forcing height → only bare/vegetated soil/crop branches
This reduces the ~774-line ELMpy module to ~350 lines of kernel code.

**Topounit/landunit handling**: The binary stores forcing at topounit
level (size 2) and column/patch→topounit mappings. The driver
pre-scatters forcing to per-column (forc_pbot, forc_q, forc_th) and
per-patch (forc_hgt) arrays before setting via the C API. This avoids
storing topounit/landunit structures in ELMxx.

**PFT parameters**: `z0mr_pft` and `displar_pft` (size 17) are stored in
the top-level `_p_ELMxx` struct as small 1D Kokkos::Views, indexed by
`patch_itype` in the kernel.

**Subtask 1 — Add NaturalColumnData fields**

New column-level views (29 total):
- Inputs (13): `t_h2osfc`, `t_soisno` (2D: C×20), `h2osoi_liq` (2D),
  `h2osoi_ice` (2D), `dz` (2D), `watsat` (2D: C×10), `watfc` (2D),
  `sucsat` (2D), `bsw` (2D), `smpmin`, `forc_pbot_col`, `forc_q_col`,
  `forc_th_col`
- Outputs (16): `emg`, `htvp`, `zii`, `z0mg`, `z0hg`, `z0qg`, `qg`,
  `qg_snow`, `qg_soil`, `qg_h2osfc`, `dqgdT`, `soilalpha`, `soilbeta`,
  `t_ssbef` (2D: C×20), `t_h2osfc_bef`, `thv`

**Subtask 2 — Add NaturalPatchData fields**

New patch-level views (21 total):
- Inputs (2): `htop`, `forc_hgt_patch`
- Outputs (19): `emv`, `thm`, `z0m`, `z0mv`, `z0hv`, `z0qv`, `displa`,
  `forc_hgt_u_patch`, `forc_hgt_t_patch`, `forc_hgt_q_patch`,
  `eflx_sh_tot`, `eflx_lh_tot`, `cgrnd`, `cgrnds`, `cgrndl`,
  `qflx_evap_tot`, `qflx_evap_veg`, `qflx_tran_veg`, `eflx_sh_veg`

**Subtask 3 — Add PFT parameters to `_p_ELMxx` + constants**

- Add `NUMPFT = 16` constant and `NLEVTOT = NLEVSNO + NLEVGRND` to
  Constants.h
- Add `z0mr_pft` (NUMPFT+1), `displar_pft` (NUMPFT+1) Array1DReal views
  to `_p_ELMxx` struct, allocated in constructor

**Subtask 4 — Create `QSat.h` helper**

Standalone `KOKKOS_INLINE_FUNCTION` implementing Flatau et al. 1992
saturation vapor pressure polynomial:
- Horner evaluation with 9 coefficients per branch (liquid/ice)
- Returns `(es, esdT, qs, qsdT)` given `(T, p)`
- Device-compatible, no heap allocations

**Subtask 5 — Create `CanopyTemperatureImpl.h` kernels**

Two KOKKOS_INLINE_FUNCTION kernels:
- `CanopyTemperatureColumn(c, col)`: Sections 1–7 from ELMpy
  (t_ssbef, soilbeta, t_grnd, QSat humidity, emg, z0mg, thv/zii)
- `CanopyTemperaturePatch(p, col, patch, pft)`: Sections 8–13
  (z0m/displa, zero fluxes, emv, z0mv, forcing heights, thm)

**Subtask 6 — Create `CanopyTemperature.cpp` dispatch**

Two `parallel_for` launches:
1. Column-level kernel over `numNaturalColumns`
2. Patch-level kernel over `numNaturalPatches`
Function: `ComputeCanopyTemperature(_p_ELMxx &elm)`

**Subtask 7 — C API setters/getters/compute in `ELMxx.h` + `ELMxx.cpp`**

New C API functions (~57 total):
- 15 column setters (13 new inputs + SetFracSnoEff + SetFracH2osfc)
- 2 patch setters (htop, forc_hgt_patch)
- 2 PFT setters (z0mr_pft, displar_pft)
- 17 column getters (all column outputs)
- 19 patch getters (all patch outputs)
- 2 column 2D getters (t_ssbef, rootr_road_perv — latter as zeros)
- 1 compute function (ComputeCanopyTemperature, no dtime)

**Subtask 8 — Extend Fortran interface (`elmxx_mod.F90`)**

Add `bind(C)` wrappers for all new setters, getters, and
`ELMxxComputeCanopyTemperature`.

**Subtask 9 — Analytical unit tests**

- **Scenario A ("Warm Soil, No Snow")**: 1 col/1 patch, `snl=0`,
  `frac_sno=0`, `t_soisno[NLEVSNO]=300K`, `wx > watfc` → `soilbeta=1`,
  `emg=0.96`, `z0mg=ZLND=0.01`, `htvp=HVAP`. QSat at 300K verified.
  Patch with htop=10, z0mr=0.05 → z0m=0.5.
- **Scenario B ("Snow Covered")**: 1 col/1 patch, `snl=-2`,
  `frac_sno=0.8`, snow T=268K → `z0mg=ZSNO=0.0024`,
  `emg=(1-0.8)*0.96+0.8*0.97`, soilbeta via Lee-Pielke formula.
- **Scenario C ("Bare Ground, No Vegetation")**: `frac_veg_nosno=0`,
  forc_hgt=30 → `forc_hgt_u_patch = 30 + z0mg + displa`.

**Subtask 10 — Data-driven validation against ELMDIAG1 binary**

Load `cantemp` routine from binary (53 inputs, 38 outputs). Driver:
1. Pre-scatter topounit forcing → per-column/per-patch arrays using
   `col_topounit` and `patch_topounit` mappings from binary
2. Extract natural-column/patch subsets
3. Set ~35 inputs via C API (many reuse existing setters)
4. Compute
5. Compare ~35 output fields (column 1D, column 2D, patch 1D)
Special handling: `soilalpha_u`, `rootr_road_perv` are SPVAL/zero for
natural columns → skipped. Validate 240 timesteps at `rtol = 1e-12`.

**Subtask 11 — Build integration, test, commit**

- Wire `CanopyTemperature.cpp` into `src/CMakeLists.txt`
- Wire `test_canopy_temperature.cpp` into `tests/unit/CMakeLists.txt`
- `make -j8 && ctest --output-on-failure`
- Commit

**Files touched:**

- `include/private/Constants.h`: +`NUMPFT`, `NLEVTOT` constants
- `include/private/NaturalColumnData.h`: +29 new views + allocations
- `include/private/NaturalPatchData.h`: +21 new views + allocations
- `include/private/ELMImpl.h`: +PFT parameter views in `_p_ELMxx`
- `include/private/QSat.h`: New file — QSat polynomial helper
- `include/private/CanopyTemperatureImpl.h`: New file — 2 kernels
- `src/CanopyTemperature.cpp`: New file — parallel dispatch
- `include/ELMxx.h`: ~57 new C API declarations
- `src/ELMxx.cpp`: Implementations for all new C API functions
- `include/elmxx_mod.F90`: Extended Fortran interface (~57 wrappers)
- `tests/unit/test_canopy_temperature.cpp`: New file — 3 analytical
  scenarios
- `driver/driver.cpp`: +~250 lines Phase 5 cantemp validation block
- `src/CMakeLists.txt`: Add `CanopyTemperature.cpp`
- `tests/unit/CMakeLists.txt`: Add test executable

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
