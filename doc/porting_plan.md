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

| # | Module | Key pattern | Status |
|--:|--------|-------------|--------|
| 1 | CanopyHydrology | Snow accumulation, `frac_sno` | ✅ |
| 2 | CanopySunShadeFractions | Sunlit/shaded LAI split | ✅ |
| 3 | CanopyTemperature | Roughness, ground humidity | ✅ |
| 4 | BareGroundFluxes | Monin-Obukhov convergence loop + shared `MoninObukhov.h` | ✅ |
| 5 | CanopyFluxes | N-R leaf temperature + photosynthesis coupling | ✅ |
| 6 | UrbanFluxes | Canyon turbulent exchange (absorbs URBANxx) | ✅ |
| 7 | LakeFluxes | Lake surface energy balance + dynamic roughness | ✅ |
| 8 | LakeTemperature | Lake column heat diffusion | ✅ |
| 9 | SoilTemperature | **Pentadiagonal heat diffusion** (natural + urban + SSW + snow) | ✅ |
| 10 | SoilFluxes | Post-solve flux update (first patch-level kernel) | ✅ |
| 11 | Hydrology | Richards equation, drainage, runoff (HydrologyDrainage + SurfRunInfil + RootWaterUpdate) | ✅ |
| 12 | LakeHydrology | Lake water balance + snow dynamics | ✅ |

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

#### Phase 3.4–3.7: Four Flux Routines — Unified Plan

The next four modules all share the **Monin-Obukhov similarity theory**
(MOST) subsystem: an iterative convergence loop that computes friction
velocity, aerodynamic transfer coefficients, and the Obukhov length
scale. Rather than duplicating this code in each module (as ELMpy does),
ELMxx extracts the shared MOST functions into a single header and
specializes only the per-surface physics.

##### Cross-Cutting Foundation: `MoninObukhov.h`

**Problem:** In ELM Fortran, the MOST routines live in
`FrictionVelocityMod.F90` (498 lines) as a shared module. ELMpy
**duplicates** 6 private helper functions (`_stability_func1/2`,
`_monin_obuk_ini`, `_calc_ustar`, `_calc_temp_profile`,
`_friction_velocity`) identically in each of the four flux files.
URBANxx also has its own copy in `UrbanSurfaceFluxes.cpp`.

**Solution:** Create `include/private/MoninObukhov.h` — a shared header
with `KOKKOS_INLINE_FUNCTION` implementations, following URBANxx's
proven decomposition:

```cpp
// include/private/MoninObukhov.h
namespace ELMXX {

// Constants (also usable from other headers)
static constexpr Real VKC   = 0.4;       // von Kármán
static constexpr Real ZETAM = 1.574;     // wind stability transition
static constexpr Real ZETAT = 0.465;     // scalar stability transition

// Pure helpers
KOKKOS_INLINE_FUNCTION void StabilityFunc1(Real zeta, Real &psi);
KOKKOS_INLINE_FUNCTION void StabilityFunc2(Real zeta, Real &psi);

// Decomposed MO building blocks
KOKKOS_INLINE_FUNCTION void ComputeUstar(
    Real zldis, Real obu, Real z0m, Real um, Real &ustar);
KOKKOS_INLINE_FUNCTION void ComputeScalarTransferCoeff(
    Real zldis, Real obu, Real z0, Real &temp);   // VKC/(log-ψ_h)
KOKKOS_INLINE_FUNCTION void ComputeU10m(
    Real zldis, Real obu, Real z0m, Real um, Real ustar, Real &u10);

// Orchestrator (combines the above + fm smoothing)
KOKKOS_INLINE_FUNCTION void FrictionVelocity(
    int iter, Real forc_hgt_u, Real displa, Real z0m,
    Real z0h, Real z0q, Real obu, Real ur, Real um,
    Real &ustar, Real &temp1, Real &temp2,
    Real &temp12m, Real &temp22m, Real &fm);

// Initializer (bulk Richardson number → initial obu)
KOKKOS_INLINE_FUNCTION void MoninObukIni(
    Real ur, Real thv, Real dthv, Real zldis, Real z0m,
    Real &um, Real &obu);

// Stability update (called after flux computation each iteration)
KOKKOS_INLINE_FUNCTION void UpdateObukhov(
    Real zldis, Real ustar, Real thv, Real thvstar,
    Real &zeta, Real &obu);

} // namespace ELMXX
```

The `FrictionVelocity` function accepts separate `z0h`/`z0q` to handle
the general case (BareGround, Lake use different z0h/z0q; Canopy uses
z0hv/z0qv; Urban uses z0m=z0h=z0q). When `z0h == z0q`, the function
optimizes by computing `temp2 = temp1` (one fewer log+stability eval).

**Reuse plan by module:**

| Module | MoninObukIni | FrictionVelocity | z0h==z0q? | Iteration | 
|--------|:---:|:---:|:---:|---|
| BareGroundFluxes | ✓ | ✓ (full: separate z0h,z0q) | No (Zilitinkevich) | 3 fixed |
| CanopyFluxes | ✓ | ✓ (simplified: z0hv=z0qv) | Yes | 41 converge |
| UrbanFluxes | ✓ | ✓ (simplified: z0m=z0h=z0q) | Yes | 3 fixed |
| LakeFluxes | ✓ | ✓ (full: separate z0h,z0q) | No (Charnock+Zilintikevich) | 4 with nmozsgn |

**Implementation order:** MoninObukhov.h is created as part of Phase 3.4
(BareGroundFluxes) and reused without modification in Phases 3.5–3.7.

##### Comparison: Four Flux Routines at a Glance

| Feature | BareGroundFluxes | CanopyFluxes | UrbanFluxes | LakeFluxes |
|---------|:---:|:---:|:---:|:---:|
| **ELMpy lines** | 574 | 1076 | 795 | 897 |
| **F90 lines** | 536 | 1516 | 1274 | 941 |
| **Operating level** | Column (via patch) | Patch | Landunit | Column/Patch |
| **MO iterations** | 3 (fixed) | 41 (converge ≥ 3) | 3 (fixed) | 4 (nmozsgn mask) |
| **Newton-Raphson** | No | Yes (t_veg) | No | No (linearized t_grnd) |
| **Canopy air space** | No | Yes (taf, qaf) | Yes (canyon taf, qaf) | No |
| **Displacement** | 0 | From PFT | z_d_town | 0 |
| **z0 update in iter** | z0hg, z0qg (Zilitinkevich) | No | No | z0mg,z0hg,z0qg (Charnock) |
| **t solved in iter** | No | t_veg (leaf) | No | t_grnd (lake surface) |
| **QSat per iter** | No | Yes (t_veg) | No | Yes (t_grnd) |
| **Photosynthesis** | No | Yes (rssun/rssha) | No | No |
| **LW exchange** | dlrad=ulrad=0 | Nonzero | dlrad=ulrad=0 | Post-iteration |
| **Output count** | ~22 | ~38 | ~29 | ~32 |
| **ELMDIAG1 routine** | `bgflux` | `canflux` | `urbflux` | `lakeflux` |

##### Shared Data Patterns

All four routines share a common stability iteration pattern:

```
1. Initialize:  MoninObukIni(ur, thv, dthv, zldis, z0m, &um, &obu)
2. Loop iter = 0..N-1:
   a. FrictionVelocity(iter, ..., &ustar, &temp1, &temp2, ...)
   b. Compute surface fluxes: SH, LH from resistances
   c. Compute tstar = temp1*dth, qstar = temp2*dqh
   d. thvstar = tstar*(1+0.61*q) + 0.61*θ*qstar
   e. UpdateObukhov(zldis, ustar, thv, thvstar, &zeta, &obu)
   f. Update um: stable → max(ur,0.1); unstable → sqrt(ur²+wc²)
3. Post-iteration: compute final fluxes, 2-m diagnostics
```

Steps (a), (c)–(f) are identical across all four modules and handled by
`MoninObukhov.h`. Steps (b) and (3) are module-specific.

##### Phase 3.4: BareGroundFluxes — Detailed Subtask Plan

BareGroundFluxes is the simplest of the four: column-level MO iteration
with no canopy air space, no Newton-Raphson, and no photosynthesis. It
operates on **non-vegetated patches** (`frac_veg_nosno == 0`).

**Why first among the four:** Simplest MO integration — 3 fixed
iterations, column-level, no N-R, no canopy air. Building and testing
`MoninObukhov.h` here before the more complex routines.

**Translation source:** `bare_ground_fluxes.py` (574 lines) → ~200 lines
kernel code after natural-only simplification.

**ELMDIAG1 routine:** `bgflux` — ~30 inputs, ~22 outputs, 240 timesteps.

**Subtask 1 — Create `MoninObukhov.h`**

Shared MO header (`include/private/MoninObukhov.h`) with all functions
listed above. Translate from ELMpy `_stability_func1/2`,
`_monin_obuk_ini`, `_calc_ustar`, `_calc_temp_profile`,
`_friction_velocity`, matching URBANxx's decomposition pattern.
Move `VKC`, `ZETAM`, `ZETAT` from Constants.h into this header (or
shared constants).

Unit test: `test_monin_obukhov.cpp` with 3 analytical scenarios:
- **Neutral stability** (`dthv=0`): verify `obu` → large, `um → ur`,
  ustar = VKC*ur/ln(zldis/z0m)
- **Unstable** (`dthv<0`): verify `obu < 0`, `um > ur` (convective)
- **Stable** (`dthv>0`): verify `obu > 0`, `um = max(ur, 0.1)`

**Subtask 2 — Add NaturalColumnData fields for BareGroundFluxes**

New column-level views:
- Inputs: `forc_u_col` (topo→col), `forc_v_col` (topo→col),
  `forc_rho_col` (topo→col), `forc_lwrad_col` (topo→col)
- Outputs: `ram1`, `cgrnds`, `cgrndl`, `cgrnd`, `taux`, `tauy`,
  `eflx_sh_grnd`, `eflx_sh_tot`, `eflx_sh_snow`, `eflx_sh_soil`,
  `eflx_sh_h2osfc`, `qflx_evap_soi`, `qflx_evap_tot`, `qflx_ev_snow`,
  `qflx_ev_soil`, `qflx_ev_h2osfc`, `dlrad`, `ulrad`

(Many column views already exist from CanopyTemperature: `z0mg`, `z0hg`,
`z0qg`, `qg`, `dqgdT`, `soilbeta`, `thv`, `forc_pbot_col`, `forc_q_col`,
`forc_th_col`.)

**Subtask 3 — Add NaturalPatchData fields for BareGroundFluxes**

New patch-level views:
- Outputs: `t_ref2m`, `t_ref2m_r`, `q_ref2m`, `rh_ref2m`, `rh_ref2m_r`

(Many patch views already exist: `forc_hgt_u_patch`, `forc_hgt_t_patch`,
`forc_hgt_q_patch`, `thm`, `eflx_sh_tot`, `qflx_evap_tot`,
`qflx_evap_veg`, `qflx_tran_veg`, `eflx_sh_veg`, `eflx_lh_tot`,
`cgrnd`, `cgrnds`, `cgrndl`.)

**Subtask 4 — Create `BareGroundFluxesImpl.h` kernel**

Single `KOKKOS_INLINE_FUNCTION BareGroundFluxes(int p, ...)`:
- Per-patch kernel (filters on `frac_veg_nosno == 0`)
- Section 1: Initialize winds (`ur`, `zldis`), call `MoninObukIni`
- Section 2: 3-iteration MO loop:
  - Call `FrictionVelocity` (with separate z0hg, z0qg)
  - Update `z0hg = z0mg/exp(0.13*(ustar*z0mg/1.5e-5)^0.45)` (Zilitinkevich)
  - Compute `tstar`, `qstar`, `thvstar`
  - Update `obu`, `um` (with convective gustiness from `zii`)
- Section 3: Compute fluxes — `taux`, `tauy`, `eflx_sh_*`, `qflx_ev_*`
  (decomposed by snow/soil/h2osfc fractions)
- Section 4: 2-m diagnostics — `t_ref2m`, `q_ref2m`, `rh_ref2m` via
  QSat at 2-m temperature

**Subtask 5 — Create `BareGroundFluxes.cpp` dispatch**

Single `parallel_for` over `numNaturalPatches` with guard:
```cpp
if (patch.frac_veg_nosno(p) == 0) {
    BareGroundFluxes(p, col, patch, ...);
}
```

**Subtask 6 — C API (setters/getters/compute)**

~25 new C API functions + Fortran wrappers.

**Subtask 7 — Analytical unit tests**

- **Neutral warm bare soil**: ur=5 m/s, thv=300K, dthv=0 → verify
  `obu` large, turbulent exchange
- **Stable nighttime**: ur=2 m/s, dthv=+2K → verify reduced mixing
- **Unstable daytime**: ur=3 m/s, dthv=-5K → verify enhanced mixing +
  gustiness

**Subtask 8 — Data-driven validation**

ELMDIAG1 binary routine `bgflux`. Pre-scatter topounit forcing → column,
apply `frac_veg_nosno == 0` filter. Compare ~22 outputs at rtol=1e-12.
Requires `dtime` parameter (1800 s from binary header).

**Subtask 9 — Build, test, commit**

**Files touched:**
- `include/private/MoninObukhov.h`: New file — shared MOST kernels
- `include/private/NaturalColumnData.h`: +~18 new views
- `include/private/NaturalPatchData.h`: +~5 new views
- `include/private/BareGroundFluxesImpl.h`: New file — 1 kernel
- `src/BareGroundFluxes.cpp`: New file — parallel dispatch
- `include/ELMxx.h`, `src/ELMxx.cpp`: ~25 new C API functions
- `include/elmxx_mod.F90`: ~25 new Fortran wrappers
- `tests/unit/test_monin_obukhov.cpp`: New file — 3 MO scenarios
- `tests/unit/test_bare_ground_fluxes.cpp`: New file — 3 scenarios
- `driver/driver.cpp`: +Phase 6 bgflux validation block

##### Phase 3.5: CanopyFluxes — Detailed Subtask Plan

CanopyFluxes is the **most complex** of the four: 1076 ELMpy lines,
41-iteration convergence with Newton-Raphson on leaf temperature, canopy
air temperature/humidity, photosynthesis coupling, and three-layer
resistance network. However, it shares the `MoninObukhov.h` foundation
from Phase 3.4.

**Key complexity:** The MO iteration wraps a **Newton-Raphson** step
on `t_veg` (leaf temperature) that simultaneously solves the energy
balance with stomatal resistance from photosynthesis lookup tables.

**Translation source:** `canopy_fluxes.py` (1076 lines) → ~500 lines
kernel code after natural-only simplification.

**ELMDIAG1 routine:** `canflux` — ~50+ inputs, ~38 outputs, 240 timesteps.

**Subtask 1 — Add NaturalColumnData fields**

New column-level views (beyond existing):
- Inputs: None new (all needed column fields exist from Phases 1–3.4)
- Outputs: None new at column level

**Subtask 2 — Add NaturalPatchData fields**

New patch-level views:
- Inputs: `btran` (soil moisture stress), `rssun_iter` (2D: P×ITMAX),
  `rssha_iter` (2D: P×ITMAX), `itype` (PFT type, already exists),
  `slope_deg`, `dayl_factor`, `dleaf`, `t_veg_in`, `h2ocan_in`,
  `btran_in`
- Outputs: `t_veg`, `h2ocan` (updated), `btran` (updated),
  `eflx_sh_veg`, `ram1`, `rb1`, `ustar`, `obu`, `um`, `z0mv`, `z0hv`,
  `z0qv`, `displa`, `rssun`, `rssha`, `lbl_rsc_h2o`, `num_iter`,
  `taf`, `qaf`, `rah_above`, `rah_below`, `raw_above`, `raw_below`,
  `uaf`

**Subtask 3 — Create `CanopyFluxesImpl.h` kernel**

Single `KOKKOS_INLINE_FUNCTION CanopyFluxes(int p, ...)`:
- Per-patch kernel (filters on `frac_veg_nosno != 0`)
- Section 1: Initialize — PFT lookup for z0m, displa, dleaf; wind
  components; zldis; `MoninObukIni`
- Section 2: Convergence loop (up to 41 iterations):
  - `FrictionVelocity` (z0hv=z0qv case)
  - Above-canopy resistances: `ram1`, `rah_above`, `raw_above`
  - Leaf boundary layer: `rb = 1/(cf*uaf)` where `cf = 0.01/√(uaf*dleaf)`
  - Below-canopy resistances (Sakaguchi & Zeng 2008)
  - Three-way conductance network: `wta0`, `wtl0`, `wtg0`, `wtga`, `wtal`
  - Stomatal resistance from precomputed `rssun_iter[p,iter]` / `rssha_iter[p,iter]`
  - Latent heat conductances: `wtlq0`, `wtgq0`, `wtaq0`, `wtalq`
  - Newton-Raphson: `dt_veg` from energy balance Jacobian
  - Update `t_veg`, QSat at new `t_veg`
  - Canopy air: `taf`, `qaf` as analytical weighted means
  - Update `obu`, `um` (with nmozsgn sign-change damping)
  - Convergence check: `|dt_veg| < 0.01K` AND `|Δefe| < 0.1 W/m²`
- Section 3: Post-converge — restore best converged state, compute final
  fluxes, LW exchange (`dlrad`, `ulrad`), decompose `eflx_sh_*`,
  `qflx_*` by snow/soil/h2osfc, update `h2ocan`
- Section 4: 2-m diagnostics via QSat + MO correction

**Notes:**
- Photosynthesis is **not** called inside the kernel. Instead,
  `rssun_iter(p,iter)` and `rssha_iter(p,iter)` are pre-computed by the
  ELM Fortran photosynthesis module and passed in as 2D input arrays.
  This avoids porting the photosynthesis code into ELMxx at this stage.
- Convergence tracking uses a stack-local struct to save the best
  converged state (t_veg, fluxes) and restore it after the loop.

**Subtask 4 — Create `CanopyFluxes.cpp` dispatch**

Single `parallel_for` over `numNaturalPatches` with guard:
```cpp
if (patch.frac_veg_nosno(p) != 0) {
    CanopyFluxes(p, col, patch, ...);
}
```

**Subtask 5 — C API (setters/getters/compute)**

~60 new C API functions + Fortran wrappers (largest single module).

**Subtask 6 — Analytical unit tests**

- **Tropical broadleaf**: warm canopy, high LAI, no snow → verify
  t_veg converges near forc_t, positive transpiration
- **Cold conifer**: low temperature, frozen soil → verify reduced
  evapotranspiration, btran near 0
- **Convergence limit**: edge case where nmozsgn ≥ 4 → forced unstable

**Subtask 7 — Data-driven validation**

ELMDIAG1 binary routine `canflux`. Requires `rssun_iter`, `rssha_iter`
2D arrays from binary (pre-computed photosynthesis). Compare ~38 outputs
at rtol=1e-12.

**Subtask 8 — Build, test, commit**

**Files touched:**
- `include/private/NaturalPatchData.h`: +~25 new views
- `include/private/CanopyFluxesImpl.h`: New file — 1 kernel (~500 lines)
- `src/CanopyFluxes.cpp`: New file — parallel dispatch
- `include/ELMxx.h`, `src/ELMxx.cpp`: ~60 new C API functions
- `include/elmxx_mod.F90`: ~60 new Fortran wrappers
- `tests/unit/test_canopy_fluxes.cpp`: New file — 3 scenarios
- `driver/driver.cpp`: +Phase 7 canflux validation block

##### Phase 3.6: UrbanFluxes — Detailed Subtask Plan

UrbanFluxes operates at the **landunit level** (like UrbanRadiation),
with 5 sub-surface types contributing conductances to a canyon air
temperature system. URBANxx already has a complete implementation in
`UrbanSurfaceFluxes.cpp` (951 lines); ELMxx will absorb/adapt this code
rather than translating from ELMpy.

**Translation source:** URBANxx `UrbanSurfaceFluxes.cpp` (primary) +
ELMpy `urban_fluxes.py` (795 lines) for cross-reference.

**Key difference from Phases 3.4–3.5:** This phase extends `UrbanData`
(not `NaturalColumnData`/`NaturalPatchData`) and operates on landunit
indices. The MO routines from `MoninObukhov.h` replace URBANxx's local
copies.

**ELMDIAG1 routine:** `urbflux` — ~40 inputs, ~29 outputs, 240 timesteps.

**Subtask 1 — Extend `UrbanData` for fluxes**

Add flux-related views to `UrbanData` and per-surface structs:
- Landunit: `taf`, `qaf`, `z_0_town`, `z_d_town`, `ht_roof`,
  `wtlunit_roof`, `canyon_hwr`, `wtroad_perv`, `wind_hgt_canyon`,
  `eflx_traffic_factor`, MO scratch (`ustar`, `temp1`, `temp2`, `obu`,
  `um`), outputs (`eflx_wasteheat`, `eflx_heat_from_ac`,
  `eflx_traffic`, `t_building`)
- Per-surface: `cgrnds`, `cgrndl`, `eflx_sh_grnd`, `qflx_evap_soi`

**Subtask 2 — Refactor MoninObukhov.h into UrbanFluxes**

Replace URBANxx's local MO functions (`MoninObukIni`, `StabilityFunc1/2`,
`ComputeUstar`, `FrictionVelocity`) with calls to `MoninObukhov.h`. This
validates that the shared header is a drop-in replacement. Verify
bit-for-bit match with existing URBANxx results.

**Subtask 3 — Create `UrbanFluxesImpl.h` kernel**

Adapt URBANxx's `ComputeSurfaceFluxes` lambda body:
- Canyon wind (3 H/W regimes)
- 3-iteration MO loop: `FrictionVelocity` → resistances →
  `ComputeNewTafAndQaf` → stability update
- Post-iteration: per-surface heat fluxes, derivatives, waste heat,
  building temperature
- Scatter to patch-level outputs

**Subtask 4 — Create `UrbanFluxes.cpp` dispatch**

`parallel_for` over `numUrbanLandunits`.

**Subtask 5 — C API (setters/getters/compute)**

~40 new C API functions + Fortran wrappers.

**Subtask 6 — Analytical unit tests**

- **Summer daytime**: warm surfaces, unstable → verify positive SH,
  canyon wind enhancement
- **Winter nighttime**: cold, stable → verify reduced mixing
- **H/W ratio regimes**: isolated (0.3), wake (0.7), skimming (1.5)

**Subtask 7 — Data-driven validation**

ELMDIAG1 binary routine `urbflux`. 3 urban landunits × 240 timesteps.
Compare ~29 outputs at rtol=1e-11 (matching UrbanRadiation tolerance).

**Subtask 8 — Build, test, commit**

**Files touched:**
- `include/private/UrbanData.h`: +flux views
- `include/private/UrbanFluxesImpl.h`: New file — adapted from URBANxx
- `src/UrbanFluxes.cpp`: New file — parallel dispatch
- `include/ELMxx.h`, `src/ELMxx.cpp`: ~40 new C API functions
- `include/elmxx_mod.F90`: ~40 new Fortran wrappers
- `tests/unit/test_urban_fluxes.cpp`: New file — 3 scenarios
- `driver/driver.cpp`: +Phase 8 urbflux validation block

##### Phase 3.7: LakeFluxes — Detailed Subtask Plan

LakeFluxes is unique among the four: it **solves ground temperature
inside the MO iteration** using a linearized energy balance, and it
dynamically updates roughness lengths (Charnock formula for unfrozen
lakes). This phase introduces `LakeData` (analogous to `NaturalColumnData`
but for lake columns/patches).

**Translation source:** `lake_fluxes.py` (897 lines) → ~400 lines kernel
code.

**ELMDIAG1 routine:** `lakeflux` — ~35 inputs, ~32 outputs, 240 timesteps.

**Note:** The 2×1 Brazil case has zero lake columns. LakeFluxes
validation will require either: (a) a different diagnostic binary from a
grid with lakes, or (b) analytical-only testing initially with data-driven
validation deferred until a lake-containing case is available.

**Subtask 1 — Create `LakeData` struct**

New file `include/private/LakeData.h`:
- Column-level: `snl`, `dz` (2D), `dz_lake` (2D), `lakedepth`, `t_grnd`,
  `t_lake` (2D), `t_soisno` (2D), `h2osoi_liq` (2D), `h2osoi_ice` (2D),
  `savedtke1`, `lakefetch`, `ust_lake`, `z0mg_col`, `z0hg_col`, `z0qg_col`
- Patch-level: forcing heights, solar absorbed, outputs
- Wire into `_p_ELMxx` with `numLakeColumns`, `numLakePatches`

**Subtask 2 — Add lake constants to `Constants.h`**

Lake-specific constants from `LakeCon`: `betavis`, `cur0`, `curm`, `cus`,
`emg_lake`, `fcrit`, `minz0lake`, `tdmax`, `z0frzlake`.

**Subtask 3 — Create `LakeFluxesImpl.h` kernel**

Single `KOKKOS_INLINE_FUNCTION LakeFluxes(int p, ...)`:
- Section 1: Initialize — surface thermal conductivity (`tksur`),
  `betaprime` (NIR absorption), initial roughness, QSat, `MoninObukIni`
- Section 2: 4-iteration MO loop with nmozsgn exit:
  - `FrictionVelocity` (with separate z0hg, z0qg)
  - Linearized energy balance → update `t_grnd` = ax/bx
  - QSat at new `t_grnd`
  - Dynamic roughness: unfrozen → Charnock with fetch; frozen →
    `z0frzlake`; snow → Zilitinkevich
  - Stability update with nmozsgn tracking
- Section 3: Post-iteration corrections — freeze clamp, convective mixing
- Section 4: Final fluxes — `eflx_lwrad_out`, `eflx_gnet`, `eflx_soil_grnd`,
  `ks`, `ws`, 2-m diagnostics, precipitation partitioning

**Subtask 4 — Create `LakeFluxes.cpp` dispatch**

`parallel_for` over `numLakePatches`.

**Subtask 5 — C API (setters/getters/compute)**

~45 new C API functions + Fortran wrappers.

**Subtask 6 — Analytical unit tests**

- **Warm unfrozen lake**: t_grnd > TFRZ, Charnock roughness → verify
  roughness scales with ustar, t_grnd converges
- **Frozen lake, no snow**: t_grnd < TFRZ, z0mg = z0frzlake → verify
  stable boundary layer
- **Snow-covered lake**: snl < 0, snow thermal conductivity → verify
  insulation effect on t_grnd

**Subtask 7 — Data-driven validation**

Deferred until a lake-containing diagnostic binary is available. Mark as
future work (or use the 1×1_glc case if it has lake points).

**Subtask 8 — Build, test, commit**

**Files touched:**
- `include/private/LakeData.h`: New file — lake column/patch views
- `include/private/Constants.h`: +lake constants
- `include/private/ELMImpl.h`: +LakeData member, numLakeColumns/Patches
- `include/private/LakeFluxesImpl.h`: New file — 1 kernel
- `src/LakeFluxes.cpp`: New file — parallel dispatch
- `include/ELMxx.h`, `src/ELMxx.cpp`: ~45 new C API functions
- `include/elmxx_mod.F90`: ~45 new Fortran wrappers
- `tests/unit/test_lake_fluxes.cpp`: New file — 3 scenarios
- `driver/driver.cpp`: +Phase 9 lakeflux validation (conditional)

##### Implementation Order Summary

```
Phase 3.4: BareGroundFluxes  ← creates MoninObukhov.h (shared foundation)
Phase 3.5: CanopyFluxes      ← most complex, reuses MoninObukhov.h
Phase 3.6: UrbanFluxes       ← absorbs URBANxx, replaces local MO with shared
Phase 3.7: LakeFluxes        ← introduces LakeData, dynamic roughness
```

Each phase follows the standard cycle: data structs → kernel → dispatch →
C API → Fortran wrappers → analytical tests → data-driven validation →
build + commit.

The `MoninObukhov.h` header is the key deliverable of Phase 3.4 — once
validated in BareGroundFluxes, it is reused without modification in the
remaining three phases.

#### Phase 3.8–3.9: Temperature Solve — Detailed Plan

The Temperature solve is the first physics module that solves a linear system
$Ax = b$ rather than evaluating explicit formulae. It computes new
snow/soil/lake temperatures via Crank-Nicolson implicit discretization of the
1-D heat equation, followed by a latent-heat phase-change correction.

##### Memory Layout Design Decision

**Separate snow and soil arrays** (matching ELMpy, diverging from Fortran):

| Approach | Fortran ELM | ELMpy | URBANxx | **ELMxx** |
|----------|-------------|-------|---------|--------|
| Snow+soil storage | Combined `(-nlevsno+1:nlevgrnd)` | Separate `snow(NLEVSNO)` + `soil(NLEVGRND)` | Soil only | **Separate** |
| Snow indexing | Negative: `snl+1..0` | 0 = bottom (near soil), `nsnow-1` = top | N/A | **0 = bottom** |
| Soil indexing | `1..nlevgrnd` | `0..nlevgrnd-1` | `0..nlevgrnd-1` | **0-based** |

**Rationale:**
- No wasted memory for snow-free columns (semantically clearer)
- Clean 0-based indexing — no offset constant (`j + NLEVSNO`) everywhere
- 1:1 match with ELMpy for line-by-line translation
- Compatible with URBANxx soil-only arrays (shared thermal property kernels)

**Snow index convention** (same as ELMpy):
- `snow[0]` = bottom snow layer (closest to soil)
- `snow[nsnow-1]` = top snow layer (closest to atmosphere)
- `nsnow = -snl` (number of active snow layers)

**Solver gather/scatter:** Inside per-column Kokkos kernels, stack arrays
combine snow + SSW + soil in physical top-to-bottom order for the linear
solve:

```cpp
// Gather: top-to-bottom physical order into stack array
for (int j = 0; j < nsnow; j++)
  T_combined[j] = snow_t(c, nsnow - 1 - j);   // top snow first
T_combined[nsnow] = t_h2osfc(c);               // SSW slot
for (int j = 0; j < NLEVGRND; j++)
  T_combined[nsnow + 1 + j] = soil_t(c, j);    // top soil first

// ... assemble matrix, solve in-place ...

// Scatter: back to separate views
for (int j = 0; j < nsnow; j++)
  snow_t_out(c, nsnow - 1 - j) = T_combined[j];
t_h2osfc_out(c) = T_combined[nsnow];
for (int j = 0; j < NLEVGRND; j++)
  soil_t_out(c, j) = T_combined[nsnow + 1 + j];
```

The reversal happens once inside each thread on stack data — no extra memory
traffic at the Kokkos view level.

**Diagnostic binary mapping:** The binary stores combined `t_soisno(ncol,20)`.
The test fixture splits on load:

```cpp
int nsnow = -snl_host(c);
for (int j = 0; j < nsnow; j++)
  snow_t_host(c, j) = t_soisno_combined(c, NLEVSNO - nsnow + j);
for (int j = 0; j < NLEVGRND; j++)
  soil_t_host(c, j) = t_soisno_combined(c, NLEVSNO + j);
```

##### Algorithm Overview

The Fortran driver `SoilTemperature` (in `SoilTemperatureMod.F90`, ~4900
lines) executes these steps per column, per timestep:

1. **Thermal properties** (`SoilThermProp`) — compute thermal conductivity
   `tk(c,j)` and heat capacity `cv(c,j)` for every snow and soil layer
2. **Surface heat flux** (`ComputeGroundHeatFluxAndDeriv`) — linearize the
   surface energy balance: `hs_soil`, `hs_top_snow`, `hs_h2osfc`, `dhsdT`,
   and per-layer absorbed solar `sabg_lyr_col`
3. **Diffusion factors** (`ComputeHeatDiffFluxAndFactor`) — interface fluxes
   `fn(c,j)` and implicit factor `fact(c,j) = dt/cv(c,j)` (with `capr`
   correction for the top layer)
4. **Assemble & solve** (`SolveTemperature`) — build the pentadiagonal matrix
   and RHS vector, solve via LAPACK `DGBSV` (Fortran) or dense
   `np.linalg.solve` (ELMpy)
5. **Phase change** (`PhaseChangeH2osfc` + `Phasechange_beta`) — clamp
   temperatures at freezing point, convert latent heat surplus/deficit into
   ice↔liquid mass transfer

##### The Linear System: Pentadiagonal $Ax = b$

The unknowns are temperatures `T[j]` for `j = snl+1..0` (snow layers), `j=0`
(standing surface water), and `j = 1..nlevgrnd` (soil layers) — up to
`5 + 1 + 15 = 21` entries per column.

The heat equation for interior layer $j$ with Crank-Nicolson weight
$\alpha$ (`CNFAC = 0.5`):

$$c_j \frac{T_j^{n+1} - T_j^n}{\Delta t} =
  \alpha (f_{j-1}^n - f_j^n) + (1-\alpha)(f_{j-1}^{n+1} - f_j^{n+1})
  + S_j$$

where $f_j = k_j (T_{j+1} - T_j) / (z_{j+1} - z_j)$ is the interface heat
flux. Rearranging gives a tridiagonal structure per region:

| Layer type | Sub-diag $a_j$ | Diagonal $b_j$ | Super-diag $c_j$ |
|------------|----------------|-----------------|-------------------|
| Top (snow or bare soil) | 0 | $1 + (1-\alpha)\text{fact}\cdot k/\Delta z_+ - \text{fact}\cdot \text{dhsdT}$ | $-(1-\alpha)\text{fact}\cdot k/\Delta z_+$ |
| Interior | $-(1-\alpha)\text{fact}\cdot k_{above}/\Delta z_-$ | $1 + (1-\alpha)\text{fact}\cdot(k/\Delta z_+ + k_{above}/\Delta z_-)$ | $-(1-\alpha)\text{fact}\cdot k/\Delta z_+$ |
| Bottom | $-(1-\alpha)\text{fact}\cdot k_{above}/\Delta z_-$ | $1 + (1-\alpha)\text{fact}\cdot k_{above}/\Delta z_-$ | 0 |

The system is **pentadiagonal** (5-band, not tridiagonal) because Standing
Surface Water (SSW) at index 0 creates non-adjacent couplings between the
bottom snow layer and the top soil layer. The 5 bands store:
- Band 0,1: 2nd/1st sub-diagonal (soil→snow coupling)
- Band 2: main diagonal
- Band 3,4: 1st/2nd super-diagonal (snow→soil coupling)

**Top boundary**: Surface energy balance linearized around $T_g^n$:
$$h_s = S_{abs} + L_{down} - \varepsilon\sigma T_g^4 - H - \lambda E$$
$$\frac{\partial h_s}{\partial T} = -c_{grnd} - 4\varepsilon\sigma T_g^3$$

This enters as `fact·dhsdT` on the top-layer diagonal and `fact·hs` in the
RHS. The surface flux is area-split by `frac_sno_eff` and `frac_h2osfc`.

**Bottom boundary**: Zero-flux for natural soil columns ($f_N = e_{flux,bot}$,
typically 0). Fixed-temperature for urban walls/roofs (coupled to
`T_building`).

##### Phase Change (Post-Solve)

After solving $Ax = b$ for new temperatures:

1. **H2OSFC freezing** — if $T_{h2osfc} \leq T_{frz}$, freeze standing water,
   move ice to bottom snow layer, reset $T = T_{frz}$
2. **Snow/soil phase change** (`Phasechange_beta`) — for each layer:
   - If ice > 0 and $T > T_{frz}$ → melt: clamp $T = T_{frz}$, compute excess
     heat $h_m$, convert to liquid
   - If liquid > supercooled limit and $T < T_{frz}$ → freeze: clamp
     $T = T_{frz}$, convert liquid to ice
   - Supercooled water (soil only): Clapp-Hornberger relation
     $smp = H_{fus}(T_{frz}-T)/(gT) \cdot 1000$;
     $w_{super} = \theta_{sat}(smp/\psi_{sat})^{-1/b_{sw}} \cdot dz \cdot 1000$
   - Residual heat adjusts temperature away from $T_{frz}$
   - Snow layers with coexisting ice+liquid are clamped to $T_{frz}$

##### Key Design Decision: Tridiagonal vs Pentadiagonal

| Approach | Pros | Cons |
|----------|------|------|
| **Thomas algorithm** (tridiagonal) | Simple, GPU-friendly (stack arrays), already in URBANxx | Cannot directly handle SSW off-diagonal coupling |
| **Dense solve** (`linalg.solve`) | Handles pentadiagonal, matches ELMpy | O(n³), not GPU-friendly for small systems |
| **Pentadiagonal Thomas** | Handles all bands, still O(n) | More complex bookkeeping, 5-band forward elim |
| **Split solve** | Tridiagonal per region + SSW coupling as fixup | Approximation; SSW coupling is weak |

**Recommended approach**: Use a **pentadiagonal (5-band) Thomas algorithm**
with stack-allocated arrays inside a Kokkos kernel. This:
- Matches Fortran's band structure exactly (validated against `DGBSV` output)
- Scales as O(n) per column — same as tridiagonal
- Uses fixed-size stack arrays (max 21 entries) — GPU-safe, no allocations
- Handles the SSW off-diagonal naturally

The URBANxx `SolveTridiagonal()` is the template: extend it to 5 bands and
increase the max array size from 15 to 21.

##### What the Diagnostic Binary Provides

The natural-column binary (`2x1_brazil`) has 4 soil-temperature labels per
timestep:

| Label | Contents |
|-------|----------|
| `soiltemp_in` | `snl`, `dz`, `z`, `zi`, `t_soisno`, `t_h2osfc`, `h2osfc`, `frac_sno_eff`, `frac_h2osfc`, `emg`, `htvp`, `t_grnd`, `eflx_bot` |
| `soiltemp_therm` | `h2osoi_liq`, `h2osoi_ice`, `watsat`, `tkmg`, `tkdry`, `tksatu`, `csol`, `nlevbed`, `thk`, `lun_itype` |
| `soiltemp_mid` | `tk`, `cv`, `tk_h2osfc`, `hs_soil/h2osfc/top/top_snow`, `dhsdT`, `fn`, `rvector` (×2), `t_soisno_solved` (×2) |
| `soiltemp_out` | `t_soisno`, `t_h2osfc`, `t_grnd`, `xmf`, `xmf_h2osfc`, `fact` |

This enables stage-by-stage validation:
1. Validate `tk`, `cv` against `soiltemp_therm` + `soiltemp_mid`
2. Validate `fn`, `fact`, `hs_*`, `dhsdT` against `soiltemp_mid`
3. Validate `rvector` and pre-phase-change `t_soisno_solved` against
   `soiltemp_mid`
4. Validate final `t_soisno`, `t_h2osfc`, `t_grnd`, `xmf` against
   `soiltemp_out`

The lake binary (`brazil_with_lakes`) has `laketemp_in/out` with lake-specific
variables (`t_lake`, `lake_icefrac`, `dz_lake`, `z_lake`, `savedtke1`, etc.).

##### Phase 3.8: LakeTemperature — Detailed Subtask Plan

Lake columns use a separate, simpler solver (Thomas algorithm on a
pure tridiagonal system — no SSW layer). The algorithm
(`LakeTemperatureMod.F90` / `lake_temperature.py`):

1. **Lake thermal properties**: conductivity based on molecular + eddy
   diffusivity; ice fraction determines effective `tk` and `cv`
2. **Combined snow + lake + soil column**: variable-size system from `snl+1`
   through `nlevlak + nlevgrnd` layers (up to 5 + 10 + 15 = 30 layers)
3. **Tridiagonal solve** via Thomas algorithm (no SSW, no pentadiagonal)
4. **Lake ice/snow phase change**: freezing/thawing of lake layers, snow
   compaction, ice thickness tracking
5. **Mixing**: convective mixing of unstable lake layers, molecular diffusion

**Subtask 1 — LakeTemperatureData struct** (`LakeTemperatureData.h`)

Extend `LakeData.h` or create new struct with separate snow/lake/soil views:
- Snow arrays: `snow_t(c,NLEVSNO)`, `snow_dz(c,NLEVSNO)`, `snow_z(c,NLEVSNO)`,
  `snow_zi(c,NLEVSNO)`, `snow_h2osoi_liq(c,NLEVSNO)`,
  `snow_h2osoi_ice(c,NLEVSNO)` — index 0 = bottom (near soil)
- Lake arrays: `t_lake(c,NLEVLAK)`, `dz_lake(c,NLEVLAK)`,
  `z_lake(c,NLEVLAK)`, `lake_icefrac(c,NLEVLAK)`, `lake_icethick(c)`
- Soil arrays: `soil_t(c,NLEVGRND)`, `soil_dz(c,NLEVGRND)`,
  `soil_z(c,NLEVGRND)`, `soil_h2osoi_liq(c,NLEVGRND)`,
  `soil_h2osoi_ice(c,NLEVGRND)` — index 0 = top soil
- Soil properties: `watsat(c,NLEVSOI)`, `tkmg(c,NLEVSOI)`,
  `tkdry(c,NLEVSOI)`, `tksatu(c,NLEVSOI)`, `csol(c,NLEVSOI)`
- Scalars: `snl(c)`, `savedtke1(c)`, `etal(c)`, `lakeresist(c)`
- Energy diagnostics: `hc_soi(c)`, `hc_soisno(c)`, `errsoi(c)`

**Subtask 2 — Thermal properties kernel**

`LakeThermalProperties(int c, const LakeTemperatureData &data)`:
- Snow `tk`/`cv` (Jordan 1991 parameterization)
- Lake `tk`/`cv` (molecular + eddy based on wind-driven mixing, savedtke1)
- Soil `tk`/`cv` (Johansen 1975 — shared with natural columns)

**Subtask 3 — Tridiagonal assembly kernel**

`LakeTridiagonalAssemble(int c, ...)`:
- Build `a[j]`, `b[j]`, `c[j]`, `r[j]` for combined snow+lake+soil column
- Top BC: `eflx_gnet` from LakeFluxes (already ported)
- Bottom BC: zero-flux at soil bottom

**Subtask 4 — Thomas algorithm solver**

Reuse or adapt URBANxx's `SolveTridiagonal()` with max size = 30:
```cpp
constexpr int MAX_LAKE_LAYERS = NLEVSNO + NLEVLAK + NLEVGRND; // 5+10+15=30
```

**Subtask 5 — Lake phase change kernel**

`LakePhaseChange(int c, ...)`:
- Lake layer freezing/thawing with ice fraction tracking
- Snow layer phase change (same as natural columns)
- Ice thickness computation, snow depth updates

**Subtask 6 — Lake mixing kernel**

`LakeMixing(int c, ...)`:
- Convective overturn of unstably stratified lake layers
- Molecular diffusion between lake layers

**Subtask 7 — Data-driven validation test**

`test_laketemp_val.cpp` using `brazil_with_lakes` binary:
- Compare `t_lake`, `t_soisno`, `lake_icefrac`, `savedtke1` against
  `laketemp_out`
- Test timesteps: 10, 50, 100, 200

**Files touched:**
- `include/private/LakeTemperatureData.h`: New — extended lake views
- `include/private/LakeTemperatureImpl.h`: New — 4 kernels
- `include/private/TridiagonalSolver.h`: New — shared Thomas algorithm
- `tests/validation/test_laketemp_val.cpp`: New — validation test

##### Phase 3.9: SoilTemperature — Detailed Subtask Plan

This is the most complex temperature module. It handles both natural and urban
soil columns with two separate top-level functions:

- **`SoilTemperatureNonUrban`** — natural/crop/ice/wetland columns with variable
  snow layers (0–5), standing surface water (SSW), and 15-layer soil. Uses the
  pentadiagonal solver to couple snow↔SSW↔soil implicitly.
- **`SoilTemperatureUrban`** — urban columns (roof, sunwall, shadewall,
  road_imperv, road_perv). Nonroad columns (roof/wall) have a building-temperature
  bottom BC at NLEVURB=5 and prescribed tk/cv. Road columns use full nlevgrnd=15.
  Phase change is implemented for both (walls skip snow/supercool; pervious roads
  use the full supercooled-water formula).

Both functions share the same pentadiagonal solver and thermal property helpers.
The diagnostic binary provides intermediate state (`soiltemp_mid`) enabling
stage-by-stage validation.

**Snow/SSW status by urban column type:**
- Walls (sunwall, shadewall): **never** have snow layers, **never** have SSW
- Roof: can have snow (snl<0), **no SSW** (frac_h2osfc=0)
- Road imperv: can have snow, **no SSW**
- Road perv: can have snow, **no SSW**

**Subtask 1 — SoilTemperatureData struct** (`SoilTemperatureData.h`) ✅ DONE

Column-level Kokkos views for the temperature solve. Uses the standard 21-layer
absolute indexing where snow=0..4, SSW=5, soil=6..20. Contains all inputs needed
for thermal properties, heat diffusion, matrix assembly, solve, and phase change.

Includes both natural and urban inputs (urban fields are ignored for non-urban
columns):

```cpp
struct SoilTemperatureData {
  int numCols;
  double dtime;

  // Geometry: (ncol, NLEVTOT_P1) where NLEVTOT_P1 = NLEVSNO+1+NLEVGRND = 21
  Array2DReal dz, z, zi;
  Array1DI4 snl;

  // State: (ncol, NLEVTOT_P1)
  Array2DReal t_soisno, h2osoi_liq, h2osoi_ice;
  Array1DReal t_h2osfc, h2osno;

  // Fractions
  Array1DReal frac_sno_eff, frac_h2osfc;
  Array1DReal dz_h2osfc, h2osfc;

  // Soil properties: (ncol, NLEVGRND)
  Array2DReal watsat, tkmg, tkdry, tksatu, csol;
  Array2DReal sucsat, bsw;
  Array1DI4 nlevbed;

  // Surface boundary (pre-computed by ground_heat_flux)
  Array1DReal hs_soil, hs_top_snow, hs_h2osfc, dhsdT;
  Array2DReal sabg_lyr;   // (ncol, NLEVTOT_P1) absorbed solar by layer
  Array1DReal eflx_bot;   // bottom heat flux [W/m²]

  // Column type and landunit
  Array1DI4 col_itype;
  Array1DI4 col_is_soil, col_is_crop;

  // Urban parameters
  Array1DReal t_building;              // internal building temp [K]

  // Outputs
  Array2DReal t_soisno_out;           // (ncol, NLEVTOT_P1) updated T
  Array1DReal t_h2osfc_out;
  Array2DReal h2osoi_liq_out, h2osoi_ice_out;
  Array1DReal xmf;                    // phase change heat [W/m²]
  Array1DReal eflx_building_heat;     // urban nonroad building flux

  // Intermediate (for staged validation)
  Array2DReal tk, cv, fact, fn;       // (ncol, NLEVTOT_P1)
  Array1DReal tk_h2osfc;
};
```

**Subtask 2 — Thermal properties** (inside `SoilTemperatureImpl.h`) ✅ DONE ✅ DONE

Per-column kernel function computing layer `thk[j]`, interface `tk[j]`,
and heat capacity `cv[j]` for all active layers:

- **Snow layers** (`j = 0..NLEVSNO-1`, active when `j >= NLEVSNO+snl`):
  Jordan 1991 conductivity: `thk = TKAIR + (7.75e-5·ρ + 1.105e-6·ρ²)(TKICE-TKAIR)`;
  heat capacity: `cv = CPICE·ice + CPLIQ·liq` / frac_sno_eff
- **Soil layers** (`j = NLEVSNO+1..NLEVSNO+NLEVGRND`): Johansen 1975 with
  Kersten number; cv = `csol·(1-watsat)·dz + CPICE·ice + CPLIQ·liq`
- **Bedrock** (`j > nlevbed`): `thk = 3.0`, cv from csol
- **h2osno on top soil**: added to cv when `snl==0 && h2osno>0`
- **Interface conductivity**: harmonic mean between adjacent layers
- **SSW conductivity** (`tk_h2osfc`): harmonic mean of TKWAT and top soil thk

**Subtask 3 — Heat diffusion & ground heat flux** (inside `SoilTemperatureImpl.h`) ✅ DONE ✅ DONE

Non-urban: standard `fn[j] = tk[j]·(T[j+1]-T[j])/(z[j+1]-z[j])` with CAPR
correction on top-layer `fact`. Bottom flux = `eflx_bot`.

Urban nonroad: building-temperature bottom BC at `j=NLEVURB`:
`fn = tk·(T_building - CNFAC·T)/(zi - z)`. No CAPR correction.

Urban road: same as natural (CAPR + full nlevgrnd).

Surface BC (`hs_soil`, `hs_top_snow`, `hs_h2osfc`, `dhsdT`) are pre-computed
and passed as input to the kernel.

**Subtask 4 — Pentadiagonal matrix assembly + RHS** ✅ DONE ✅ DONE

Builds the 5-band matrix and RHS for the combined snow+SSW+soil system:

```
Layout: [snow layers | SSW | soil layers]
Absolute: 0..4        | 5   | 6..20
Active:   jtop..jbot
```

Matrix cases (snow top, snow interior, SSW, soil top no-snow, soil top with-snow,
soil interior, soil bottom) follow ELMpy `soil_temperature_matrix.py` exactly.

Urban nonroad: additional diagonal correction at bottom layer for building BC:
`bmatrix[diag, jbot] += (1-CNFAC)·fact·tk/dzp`

**Subtask 5 — Pentadiagonal solver** ✅ DONE ✅ DONE

Dense matrix assembly + `numpy.linalg.solve` equivalent using Gaussian
elimination on stack arrays. For each column: extract the active sub-system
(jtop..jbot), build dense matrix from 5 bands, solve via LU decomposition.
All stack-allocated, GPU-safe via KOKKOS_INLINE_FUNCTION.

**Subtask 6 — Phase change** (`PhaseChangeBeta`) ✅ DONE ✅ DONE

After the linear solve updates temperatures, apply freeze/thaw corrections:

- **Snow layers**: if T>TFRZ and ice>0 → melt; if T<TFRZ and liq>0 → freeze.
  Energy residual `hm = frac_sno_eff·(dhsdT·tinc - tinc/fact)` at top,
  `hm = -frac_sno_eff·tinc/fact` interior. Mass transfer: ice↔liq.
  Temperature correction with leftover heat.
- **Soil layers**: same melt/freeze logic. Top layer hm includes `dhsdT`
  contribution. First soil with snow above: weighted by `(1-frac_sno-frac_h2osfc)`.
  Interior: `hm = -tinc/fact`.
- **Supercooled water**: Clapp-Hornberger formula for soil/crop/road_perv columns.
  `supercool = watsat · (smp/sucsat)^(-1/bsw) · dz · 1000`
- **Urban wall/roof**: soil layers limited to `j <= NLEVURB`; no supercooled water.
- **Urban road_imperv**: all nlevgrnd layers; no supercooled water.
- **Urban road_perv**: all nlevgrnd layers; supercooled water (same as natural).

**Subtask 7 — Post-solve: ground temperature** ✅ DONE (urban building heat deferred)

```
eflx_building_heat = CNFAC·fn_pre + (1-CNFAC)·tk·(T_bldg - T_new)/dzp
t_grnd = frac_sno·T_snow_top + (1-frac_sno-frac_h2osfc)·T_soil_top + frac_h2osfc·T_h2osfc
```

**Subtask 8 — Data-driven validation test** (`test_soiltemp_val.cpp`) ✅ DONE

Uses `2x1_brazil` binary (natural columns at ELMXX_DIAG_BINARY_PATH):

End-to-end validation per timestep (10, 50, 100, 200):
- Load `soiltemp_in:*` inputs (snl, geometry, state, soil props, surface fluxes)
- Run `SoilTemperatureNonUrban` kernel
- Compare `t_soisno`, `h2osoi_liq`, `h2osoi_ice`, `xmf` vs `soiltemp_out:*`

**Subtask 9 — Build, test, commit** ✅ DONE (21/21 tests pass, non-urban complete)

**Files touched:**
- `include/private/SoilTemperatureData.h`: New — column-level Kokkos views
- `include/private/SoilTemperatureImpl.h`: New — `SoilTemperatureNonUrban` +
  `SoilTemperatureUrban` kernels (thermal props, heat diffusion, matrix
  assembly, pentadiagonal solve, phase change, post-solve)
- `include/private/Constants.h`: +any missing constants
- `tests/validation/test_soiltemp_val.cpp`: New — validation test
- `tests/validation/CMakeLists.txt`: +soil temperature test

##### Implementation Order Summary (Temperature)

```
Phase 3.8: LakeTemperature   ← tridiagonal Thomas solve, phase change,
                                convective mixing (single combined kernel)
Phase 3.9: SoilTemperature   ← pentadiagonal 5-band solve with phase change;
                                SoilTemperatureNonUrban (natural columns)
                                SoilTemperatureUrban (urban columns)
```

Both modules operate at the **column level** (no patch-level computation).
Phase change is implemented for both natural and urban columns with column-type-
specific logic (supercooled water, layer limits, etc.).

#### Phase 3.10: SoilFluxes — Detailed Subtask Plan

SoilFluxes is the post-temperature-solve flux update. It corrects sensible and
latent heat fluxes for the temperature increment between the previous and
current timestep, rescales evaporation when demand exceeds available water,
computes ground heat flux, total energy fluxes, outgoing longwave radiation,
evaporation/dew partitioning, snow-capping adjustments, and the soil energy
balance error.

**Fortran:** `SoilFluxesMod.F90` (~635 lines, single subroutine)
**ELMpy:** `soil_fluxes.py` (~600 lines, single function)

##### Structural Uniqueness

SoilFluxes is **structurally different** from all previous ELMxx kernels:

1. **First patch-level kernel.** All prior kernels (SurfaceRadiation through
   SoilTemperature) operate at column level. SoilFluxes is the first module
   that primarily operates at **patch level** with column-level inputs.

2. **Dual-level I/O.** Reads from both column data (`t_grnd`, `snl`,
   `frac_sno_eff`, `emg`, `htvp`, `xmf`, `fact`, `h2osoi_*`, `tssbef`) and
   patch data (`cgrnds`, `cgrndl`, `eflx_sh_grnd`, `sabg_*`, etc.), then
   produces patch-level outputs and one column-level output (`errsoi_col`).

3. **Patch-to-column (p2c) aggregation.** Requires weighted-average
   aggregation of `errsoi_patch` → `errsoi_col` via `p2c()`.

4. **Multi-pass with column intermediate.** The algorithm cannot be a single
   pass per patch — it requires a column-level reduction (`topsoil_evap_tot`
   → `egirat`) between two patch passes:
   - Pass 1 (column): compute `t_grnd0`, `tinc`, `egsmax`
   - Pass 2a (patch): correct fluxes by `tinc`, accumulate `topsoil_evap_tot`
   - Pass 2b (column): compute `egirat = min(egsmax/topsoil_evap_tot, 1)`
   - Pass 3 (patch): evap excess correction, ground heat flux, total fluxes,
     dew/sublim partitioning, energy balance, LW update
   - Pass 4 (column): `p2c` for `errsoi_col`

5. **Read-modify-write fields.** Several inputs are modified in-place:
   `eflx_sh_grnd`, `qflx_evap_soi`, `qflx_ev_snow`, `qflx_ev_soil`,
   `qflx_ev_h2osfc`, `eflx_lwrad_out`, `eflx_lwrad_net`, `qflx_snwcp_liq`,
   `qflx_snwcp_ice`.

6. **Urban vs non-urban branching.** Urban patches use `eflx_lwrad_net`
   (pre-computed by UrbanRadiation) instead of the direct LW formula. Urban
   ground heat flux includes waste heat, AC heat, and traffic heat. For urban
   patches: `qflx_ev_snow = qflx_evap_soi` and `qflx_ev_soil = 0`.

##### Algorithm (4 Logical Steps)

**Step 1 — Column pre-computation** (column loop over `filter_nolakec`):

```
t_grnd0 = frac_sno_eff × T_snow_top
         + (1 - frac_sno_eff - frac_h2osfc) × T_soil_top
         + frac_h2osfc × T_h2osfc_bef
tinc    = t_grnd - t_grnd0
egsmax  = max((h2osoi_ice[j_top] + h2osoi_liq[j_top]) / dtime, 0)
```

**Step 2 — Flux correction & evaporation limiting** (patch + column):

First patch pass updates fluxes for temperature increment:
```
eflx_sh_grnd += tinc × cgrnds
qflx_evap_soi += tinc × cgrndl
```
Urban: `qflx_ev_snow = qflx_evap_soi`, `qflx_ev_soil = 0`, `qflx_ev_h2osfc = 0`
Non-urban: `qflx_ev_snow += tinc × cgrndl` (same for ev_soil, ev_h2osfc)

Column reduction: `topsoil_evap_tot = Σ_p(qflx_evap_soi[p] × wtcol[p])`
Column: `egirat = min(egsmax / topsoil_evap_tot, 1)`

Second patch pass rescales when `egirat < 1`:
```
save = qflx_evap_soi
qflx_evap_soi *= egirat
eflx_sh_grnd += (save - qflx_evap_soi) × htvp
qflx_ev_snow *= egirat; qflx_ev_soil *= egirat; qflx_ev_h2osfc *= egirat
```

**Step 3 — Ground heat flux & total fluxes** (patch loop):

Non-urban:
```
lw_grnd = frac_sno_eff × T_snow_top⁴ + (1 - fse - fh2o) × T_soil_top⁴
         + fh2o × T_h2osfc_bef⁴
eflx_soil_grnd = (1-fse)×sabg_soil + fse×sabg_snow + dlrad
                + (1-fvn)×emg×forc_lwrad - emg×σ×lw_grnd
                - emg×σ×T_grnd0³×4×tinc - (eflx_sh_grnd + qflx_evap_soi×htvp)
```

Urban:
```
eflx_lwrad_del = 4 × emg × σ × T_grnd0³ × tinc
eflx_soil_grnd = sabg + dlrad - eflx_lwrad_net - eflx_lwrad_del
                - (eflx_sh_grnd + qflx_evap_soi×htvp + qflx_tran_veg×hvap)
                + eflx_wasteheat + eflx_heat_from_ac + eflx_traffic
```

Total fluxes:
```
eflx_sh_tot  = eflx_sh_veg + eflx_sh_grnd
qflx_evap_tot = qflx_evap_veg + qflx_evap_soi
eflx_lh_tot  = hvap × qflx_evap_veg + htvp × qflx_evap_soi
```

Evaporation partitioning (dew/sublimation split based on `qflx_ev_snow` sign
and liquid/ice ratio in top layer).

**Step 4 — Energy balance & outgoing LW** (patch loop + p2c):

Energy balance:
```
errsoi = eflx_soil_grnd - xmf - xmf_h2osfc
        - frac_h2osfc×(T_h2osfc - T_h2osfc_bef)×c_h2osfc/dtime
        + eflx_h2osfc_to_snow
        + (urban wall/roof: eflx_building_heat)
        - Σ_j [(T[j] - T_bef[j]) / fact[j]]   # snow weighted by frac_sno_eff
```

Outgoing LW (non-urban):
```
eflx_lwrad_out = ulrad + (1-fvn)×(1-emg)×forc_lwrad
                + (1-fvn)×emg×σ×lw_grnd + 4×emg×σ×T_grnd0³×tinc
eflx_lwrad_net = eflx_lwrad_out - forc_lwrad
```

Urban: `eflx_lwrad_out += eflx_lwrad_del`, `eflx_lwrad_net += eflx_lwrad_del`

Final: `errsoi_col = p2c(errsoi_patch)` (patch-to-column weighted average)

##### Configuration Flags

| Flag | Default | Effect |
|------|---------|--------|
| `use_finetop_rad` | false | When true, LW and ground heat flux divided by `cos(slope_rad)`. **Skip for initial port** — not used in I1850ELM. |
| `use_firn_percolation_and_compaction` | false | When true, skips snow-capping dew adjustment. **Skip** — not used in default config. |

Both flags can be added later as runtime parameters if needed.

##### Diagnostic Binary Labels

The binary provides comprehensive input/output snapshots:

**Column-level inputs** (`soilflx_in:*`, size = ncols):
`snl`, `col_itype`, `frac_sno_eff`, `frac_sno`, `frac_h2osfc`, `h2osfc`,
`t_grnd`, `t_h2osfc`, `t_h2osfc_bef`, `emg`, `htvp`, `xmf`, `xmf_h2osfc`,
`c_h2osfc`, `eflx_building_heat`, `eflx_h2osfc_to_snow`, `forc_lwrad`,
`do_capsnow`, `col_npfts`, `col_pfti`

**Column-level 2D inputs** (`soilflx_in:*`, ncols × 20):
`h2osoi_ice`, `h2osoi_liq`, `tssbef`, `t_soisno`, `fact`

**Patch-level inputs** (`soilflx_in:*`, size = npatches):
`frac_veg_nosno`, `sabg_soil`, `sabg_snow`, `sabg`, `dlrad`, `ulrad`,
`cgrnds`, `cgrndl`, `eflx_sh_grnd`, `eflx_sh_veg`, `qflx_evap_soi`,
`qflx_evap_veg`, `qflx_tran_veg`, `qflx_ev_snow`, `qflx_ev_soil`,
`qflx_ev_h2osfc`, `qflx_snwcp_liq`, `qflx_snwcp_ice`, `eflx_lwrad_net`,
`eflx_lwrad_out`, `eflx_lwrad_net_u`, `eflx_wasteheat`, `eflx_heat_from_ac`,
`eflx_traffic`

**Mapping** (`soilflx_in:*`):
`patch_column`, `patch_topounit`, `patch_gridcell`, `patch_landunit`,
`patch_active`, `is_on_soil_col`, `is_on_crop_col`, `wtcol`,
`urbpoi` (per landunit), `nolakec` (filter), `nolakep` (filter), `slope_deg`

**Patch-level outputs** (`soilflx_out:*`):
`eflx_sh_grnd`, `eflx_sh_tot`, `eflx_sh_tot_r`, `eflx_sh_tot_u`,
`eflx_lh_tot`, `eflx_lh_tot_r`, `eflx_lh_tot_u`, `eflx_soil_grnd`,
`eflx_soil_grnd_r`, `eflx_soil_grnd_u`, `eflx_lwrad_out`, `eflx_lwrad_net`,
`eflx_lwrad_net_r`, `eflx_lwrad_out_r`, `eflx_lwrad_net_u`,
`eflx_lwrad_out_u`, `eflx_lh_vege`, `eflx_lh_vegt`, `eflx_lh_grnd`,
`qflx_evap_soi`, `qflx_evap_tot`, `qflx_evap_veg`, `qflx_evap_can`,
`qflx_tran_veg`, `qflx_evap_grnd`, `qflx_sub_snow`, `qflx_dew_snow`,
`qflx_dew_grnd`, `qflx_ev_snow`, `qflx_ev_soil`, `qflx_ev_h2osfc`,
`qflx_snwcp_liq`, `qflx_snwcp_ice`, `errsoi_patch`

**Column-level output**: `errsoi_col`

##### Subtask 1 — SoilFluxesData struct (`SoilFluxesData.h`)

New data struct containing **all** fields for the SoilFluxes kernel. Unlike
previous column-only or patch-only structs, this is the first struct with
both levels:

```cpp
struct SoilFluxesData {
  int numCols;
  int numPatches;
  double dtime;

  // ── Column-level inputs ──
  int*    snl;               // (ncol) number of snow layers
  int*    col_itype;         // (ncol) column type
  double* frac_sno_eff;      // (ncol)
  double* frac_h2osfc;       // (ncol)
  double* t_grnd;            // (ncol) ground temperature [K]
  double* t_h2osfc;          // (ncol) surface water temperature [K]
  double* t_h2osfc_bef;      // (ncol) previous surface water temperature [K]
  double* emg;               // (ncol) ground emissivity
  double* htvp;              // (ncol) latent heat [J/kg]
  double* xmf;               // (ncol) melting heat flux [W/m²]
  double* xmf_h2osfc;        // (ncol) surface water melting heat [W/m²]
  double* c_h2osfc;          // (ncol) surface water heat capacity factor
  double* eflx_building_heat;// (ncol) building heat flux [W/m²]
  double* eflx_h2osfc_to_snow; // (ncol)
  double** h2osoi_ice;       // (ncol, NLEVTOT) [kg/m²]
  double** h2osoi_liq;       // (ncol, NLEVTOT) [kg/m²]
  double** tssbef;           // (ncol, NLEVTOT) T before update [K]
  double** t_soisno;         // (ncol, NLEVTOT) current T [K]
  double** fact;             // (ncol, NLEVTOT) dt/cv
  int*    do_capsnow;        // (ncol) snow capping flag
  double* forc_lwrad;        // (ncol) downward LW radiation [W/m²]
  int*    col_npfts;         // (ncol) number of patches per column
  int*    col_pfti;          // (ncol) first patch index per column

  // ── Patch-level inputs ──
  int*    patch_column;      // (npatch) patch→column index (0-based)
  int*    patch_landunit;    // (npatch) patch→landunit index (0-based)
  int*    frac_veg_nosno;    // (npatch) vegetation cover flag
  int*    patch_active;      // (npatch) active flag
  int*    is_on_soil_col;    // (npatch) soil column flag
  int*    is_on_crop_col;    // (npatch) crop column flag
  double* wtcol;             // (npatch) patch weight in column
  double* sabg_soil;         // (npatch) absorbed solar by soil [W/m²]
  double* sabg_snow;         // (npatch) absorbed solar by snow [W/m²]
  double* sabg;              // (npatch) total absorbed solar [W/m²]
  double* dlrad;             // (npatch) downward LW below canopy [W/m²]
  double* ulrad;             // (npatch) upward LW above canopy [W/m²]
  double* cgrnds;            // (npatch) dSH/dT [W/m²/K]
  double* cgrndl;            // (npatch) dLH/dT [W/m²/K]
  double* eflx_sh_veg;      // (npatch) veg sensible heat [W/m²]
  double* qflx_evap_veg;    // (npatch) veg evaporation [mm/s]
  double* qflx_tran_veg;    // (npatch) veg transpiration [mm/s]
  double* eflx_wasteheat;   // (npatch) waste heat (urban) [W/m²]
  double* eflx_heat_from_ac;// (npatch) AC heat (urban) [W/m²]
  double* eflx_traffic;     // (npatch) traffic heat (urban) [W/m²]
  int*    urbpoi;            // (nlun) urban landunit flag

  // ── Patch-level in/out (modified in-place) ──
  double* eflx_sh_grnd;     // (npatch) [W/m²]
  double* qflx_evap_soi;    // (npatch) [mm/s]
  double* qflx_ev_snow;     // (npatch) [mm/s]
  double* qflx_ev_soil;     // (npatch) [mm/s]
  double* qflx_ev_h2osfc;   // (npatch) [mm/s]
  double* eflx_lwrad_out;   // (npatch) [W/m²]
  double* eflx_lwrad_net;   // (npatch) [W/m²]
  double* eflx_lwrad_net_u; // (npatch) [W/m²]
  double* qflx_snwcp_liq;   // (npatch) [mm/s]
  double* qflx_snwcp_ice;   // (npatch) [mm/s]

  // ── Patch-level outputs ──
  double* eflx_sh_tot;      // (npatch) [W/m²]
  double* eflx_sh_tot_r;    // (npatch) [W/m²]
  double* eflx_sh_tot_u;    // (npatch) [W/m²]
  double* eflx_lh_tot;      // (npatch) [W/m²]
  double* eflx_lh_tot_r;    // (npatch) [W/m²]
  double* eflx_lh_tot_u;    // (npatch) [W/m²]
  double* eflx_lh_vege;     // (npatch) [W/m²]
  double* eflx_lh_vegt;     // (npatch) [W/m²]
  double* eflx_lh_grnd;     // (npatch) [W/m²]
  double* eflx_soil_grnd;   // (npatch) [W/m²]
  double* eflx_soil_grnd_r; // (npatch) [W/m²]
  double* eflx_soil_grnd_u; // (npatch) [W/m²]
  double* eflx_lwrad_net_r; // (npatch) [W/m²]
  double* eflx_lwrad_out_r; // (npatch) [W/m²]
  double* eflx_lwrad_out_u; // (npatch) [W/m²]
  double* qflx_evap_tot;    // (npatch) [mm/s]
  double* qflx_evap_can;    // (npatch) [mm/s]
  double* qflx_evap_grnd;   // (npatch) [mm/s]
  double* qflx_sub_snow;    // (npatch) [mm/s]
  double* qflx_dew_snow;    // (npatch) [mm/s]
  double* qflx_dew_grnd;    // (npatch) [mm/s]
  double* errsoi_patch;     // (npatch) [W/m²]

  // ── Column-level output ──
  double* errsoi_col;       // (ncol) [W/m²]
};
```

**Subtask 2 — SoilFluxes kernel** (`SoilFluxesImpl.h`)

A single top-level function with internal helper lambdas for the 4 logical
passes. Operates over column and patch filters:

```cpp
static void SoilFluxes(SoilFluxesData &data);
```

Internal structure:
1. Column pass: compute `t_grnd0[c]`, `tinc[c]`, `egsmax[c]` per column
2. Patch pass 1: flux correction + accumulate `topsoil_evap_tot` per column
3. Column pass: compute `egirat[c]`
4. Patch pass 2: evap limiting, ground heat flux, total fluxes, dew/sublim
   partitioning, energy balance, outgoing LW
5. Column pass: `errsoi_col[c] = Σ_p(errsoi_patch[p] × wtcol[p])` (p2c)

The kernel is **not** a per-column KOKKOS_INLINE_FUNCTION like previous
kernels — it's a host-level function because the multi-pass structure with
cross-column reduction doesn't fit the single-column pattern. However, each
pass can use `Kokkos::parallel_for` internally.

**Subtask 3 — Data-driven validation test** (`test_soilflx_val.cpp`)

Load `soilflx_in:*` for column and patch data, run `SoilFluxes()`, compare
all `soilflx_out:*` fields against reference. Key considerations:

- **Patch count discovery:** `soilflx_in:sabg` (or any patch-level label)
  gives the patch dimension. `soilflx_in:snl` gives the column dimension.
- **Mapping:** `patch_column`, `patch_landunit` (1-based Fortran) need
  conversion to 0-based. Build `urbpoi_p = urbpoi[patch_landunit-1]`.
- **Read-modify-write fields:** Load `soilflx_in:eflx_sh_grnd` etc. as
  input, compare against `soilflx_out:eflx_sh_grnd` etc.
- **Filters:** `soilflx_in:nolakec` and `soilflx_in:nolakep` are 1-based
  Fortran filter arrays — convert to 0-based.
- **errsoi_col comparison:** This is a column-level weighted aggregate of
  patch-level errors. Tolerance may need to be slightly relaxed.
- Test timesteps: 10, 50, 100, 200

**Subtask 4 — Build, test, commit**

- Update `CMakeLists.txt` with `test_soilflx_val`
- Build and run: all existing tests + new test must pass
- Commit: `Phase 3.10: SoilFluxes post-temperature flux update`

##### Files Touched

- `include/private/SoilFluxesData.h`: New — dual-level (column+patch) data struct
- `include/private/SoilFluxesImpl.h`: New — multi-pass SoilFluxes kernel
- `tests/validation/test_soilflx_val.cpp`: New — validation test
- `tests/validation/CMakeLists.txt`: +test_soilflx_val

##### Complexity Assessment

| Aspect | Rating | Notes |
|--------|--------|-------|
| Algorithm complexity | Low | No iterative solve, no matrix — just arithmetic corrections |
| Lines of code | ~250-300 | Single function with 4 passes |
| New concepts | Medium | First patch-level kernel, first p2c aggregation, first multi-pass with cross-level reduction |
| Validation complexity | Medium | Many output fields (~35 patch + 1 column), read-modify-write semantics |
| Risk | Low | Straightforward arithmetic; no numerical instability concerns |

**Estimated effort:** 1 session (data struct + kernel + test + validation)

### Phase 4: Fortran Coupling into E3SM/ELM

The `elmxx_mod.F90` interface and Fortran driver already exist from Phase 0.
This phase focuses on bringing the Fortran API to full parity with C++ and
wiring ELMxx into the ELM Fortran source tree.

#### Phase 4 Gap Analysis (as of 2026-03-10)

**Current state:**
- C API (`ELMxx.h`): **314 functions** — 8 Compute + 152 Set + 147 Get + lifecycle/utils
- Fortran bindings (`elmxx_mod.F90`): **196 wrappers** (63% of C API)
- Fortran driver (`driver_f.F90`): exercises SurfaceRadiation only
- C++ driver (`driver.cpp`): validates 6 physics modules against binary

**118 C API functions are missing from the Fortran module:**

| Group | Missing | Details |
|-------|---------|---------|
| CanopyTemp→BareGround bridge setters | 17 | `SetThv`, `SetZii`, `SetEmg`, `SetHtvp`, `SetZ0mg/hg/qg`, `SetQg/Snow/Soil/H2osfc`, `SetDqgdT`, `SetSoilbeta`, `SetThm`, `SetForcHgtU/T/QPatch`, `SetFracH2osfc` |
| BareGroundFluxes | 22 | 1 Compute + 4 Set (`ForcUCol`, `ForcVCol`, `ForcRhoCol`, `UgustCol`) + 17 Get (Ram1, Taux/y, EflxSh*, QflxEv*, Dlrad, Ulrad, TRef2m*, QRef2m, RhRef2m*) |
| CanopyFluxes | 20 | 1 Compute (with dtime) + 12 Set (`Laisun/sha`, `Fwet/Fdry`, `Sabv`, `Emv`, `TVeg`, `Btran`, `Dleaf`, `RssunIter` [2D], `RsshaIter` [2D], `ForcLwradCol`) + 7 Get (`TVeg`, `Btran`, `Rb1`, `Ustar`, `Obu`, `UmPatch`, `Rssun`, `Rssha`) |
| UrbanFluxes | 36 | 1 Compute + 19 Set + 16 Get |
| SurfaceRadiation getters | 15 | `FsaR`, `Fsun`, `SabgSoil/Snow/Pen`, `SabgLyr` [2D], `FsrVisD/I`, `FsrNirD/I`, `FsdsVisD/I`, `FsdsNirD/I`, `SubSurfAbsSW` |
| Kokkos utilities | 5 | Already in separate `ELMxxKokkos.F90` — not counted as gap |

**8 physics kernels have C++ implementations but NO C API:**
SoilTemperature, SoilFluxes, SurfRunInfil, RootWaterUpdate,
HydrologyDrainage, LakeFluxes, LakeTemperature, LakeHydrology

#### Phase 4 Implementation Plan

**Tier 1 — Fortran wrappers for existing C API (~113 functions, mechanical):**
1. Add `elmxx_mod.F90` wrappers for BareGroundFluxes (bridge setters + compute + direct setters + getters)
2. Add `elmxx_mod.F90` wrappers for CanopyFluxes (setters + compute + getters)
3. Add `elmxx_mod.F90` wrappers for UrbanFluxes (setters + compute + getters)
4. Add missing SurfaceRadiation getter wrappers
5. Update Fortran driver (`driver_f.F90`) to exercise Steps 1-7

**Tier 2 — C API for Steps 9-12 + Lake:**

6. Design and implement C API (Set/Compute/Get) for SoilTemperature
7. Design and implement C API for SoilFluxes
8. Design and implement C API for SurfRunInfil + RootWaterUpdate
9. Design and implement C API for HydrologyDrainage
10. Design and implement C API for Lake (Fluxes, Temperature, Hydrology)
11. Add Fortran bindings for all new C API functions
12. Update Fortran driver to exercise full Steps 1-12

**Tier 3 — E3SM integration:**

13. `ELMxxInstanceMod.F90`: shared `ELMxxType` handle in ELM (analogous to
    URBANxx's `UrbanxxInstanceMod.F90`)
14. Per-physics wrapper modules (e.g., `ELMxxSurfaceRadiationMod.F90`): extract
    ELM data into contiguous buffers → call setter via `c_loc()` → compute →
    getter → comparison check at `tol = 1e-10`
15. `build_for_e3sm.sh` installs `libelmxx.a` + `libelmxx_fortran.a` + headers +
    `.mod` files into `for_e3sm/`
16. Machine cmake macros reference installed path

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
| Data-driven | GoogleTest + `elm_diagnostics.bin` | Per-kernel vs Fortran reference |
| Integration | Standalone driver, multi-step | `rtol = 1e-10` vs Fortran |
| System | E3SM case (SMS_D) | Bit-for-bit vs Fortran baseline |

See [validation_plan.md](validation_plan.md) for the detailed data-driven
validation plan (binary reader, index mapping, per-kernel field tables,
tolerances).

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
| 13 | `hydrology_drainage.py` | 299 | `HydrologyDrainageMod.F90` |
| 14 | `hydrology_no_drainage.py` + 5 sub-modules (1,967 lines total) | 413 | `HydrologyNoDrainageMod.F90` + `SoilHydrologyMod.F90` |
| 15 | `lake_hydrology.py` | — | `LakeHydrologyMod.F90` |
#### Phase 3.11: HydrologyDrainage — Detailed Subtask Plan

**Source:** ELMpy `hydrology_drainage.py` (299 lines) / Fortran `HydrologyDrainageMod.F90` (469 lines)

**Scope:** Post-Drainage bookkeeping — computes volumetric water content, end-of-timestep
water balance, wetland/ice/urban flux adjustments, total runoff, and irrigation demand.
The actual `Drainage()` sub-routine (Richards equation, baseflow) has already completed
before the diagnostic snapshot window opens over this code.

##### Why HydrologyDrainage before HydrologyNoDrainage

`HydrologyNoDrainage` is a mega-orchestrator that calls 8+ sub-routines (SnowWater,
SurfaceRunoff, Infiltration, SoilWater, WaterTable, SnowCompaction, CombineSnowLayers,
DivideSnowLayers), **none of which are ported to ELMxx**. Its diagnostic output depends
on all those sub-routines running correctly. The sub-routines also lack individual
diagnostic snapshots at their boundaries (only `infil_mid:*` has partial mid-point data),
making per-sub-module validation impossible with the current binary.

`HydrologyDrainage` is self-contained: its Fortran diagnostic snapshots (`hydrodrain_in:*`
→ `hydrodrain_out:*`) bracket ~200 lines of pure arithmetic that can be ported and
validated immediately without any unported dependencies.

The HydrologyNoDrainage sub-modules are deferred to Phase 3.12+, which will also require
adding per-sub-module diagnostic snapshots to the Fortran code.

##### HydrologyNoDrainage sub-modules (for future reference)

| Sub-routine | ELMpy file | Lines | F90 origin | Diagnostics? |
|-------------|-----------|------:|------------|:---:|
| SurfaceRunoff | `surface_runoff.py` | 209 | `SoilHydrologyMod.F90` | None |
| Infiltration | `infiltration.py` | 262 | `SoilHydrologyMod.F90` | Partial (`infil_mid:*`) |
| RootWaterUptake | `root_water_uptake.py` | 133 | `SoilWaterMovementMod.F90` | None |
| SoilWater (Richards eq.) | `soil_water_movement.py` | 785 | `SoilWaterMovementMod.F90` | None |
| WaterTable | `water_table.py` | 229 | `SoilHydrologyMod.F90` | None |
| Drainage | `drainage.py` | 349 | `SoilHydrologyMod.F90` | None |
| **Total** | | **1,967** | | |

##### Algorithm walkthrough (HydrologyDrainage)

The code between `hydrodrain_in:*` and `hydrodrain_out:*` performs seven steps:

1. **h2osoi_vol** — Recompute volumetric soil water for each layer.
   Skip urban wall/roof layers beyond `NLEVURB`.
   ```
   h2osoi_vol(c,j) = liq(c,j)/(dz(c,j)*DENH2O) + ice(c,j)/(dz(c,j)*DENICE)
   ```

2. **endwb** — End-of-timestep water balance:
   - Urban non-pervious (roof/sunwall/shadewall/impervious road):
     `endwb = h2ocan + h2osno`
   - All others:
     `endwb = h2ocan + h2osno + h2osfc + wa`
   - Then accumulate soil water: `endwb += Σ(h2osoi_ice + h2osoi_liq)` for active layers
   - Also accumulate depth-integrated quantities: `h2osoi_liq_depth_intg`, `h2osoi_ice_depth_intg`
   - Add `total_plant_stored_h2o`

3. **Glacier SMB** — `qflx_glcice_frz = 0` for all columns.
   The `do_smb_c` loop and `istice`/`istice_mec` paths are no-ops for our
   non-glacier 1×1 Brazil test case. (Can be added later for glacier support.)

4. **Wetland/ice/urban adjustments** (nolakec loop):
   - Wetland/ice/ice_mec columns: zero all drainage/surface fluxes; compute residual:
     `qflx_qrgwl = forc_rain + forc_snow + flood - evap_tot - snwcp_ice - (endwb - begwb)/dt`
   - Urban non-pervious: zero drain_perched/h2osfc_surf; set rsub_sat = SPVAL

5. **Total runoff:**
   `qflx_runoff = qflx_drain + qflx_surf + qflx_h2osfc_surf + qflx_qrgwl + qflx_drain_perched`

6. **Irrigation demand** (soil/crop active columns):
   `qflx_irr_demand = -f_surf * qflx_irrig`

7. **Urban/rural runoff split:**
   - Urban columns: `qflx_runoff_u = qflx_runoff`
   - Soil/crop columns: `qflx_runoff_r = qflx_runoff`

##### Available Fortran diagnostic labels

**Inputs (`hydrodrain_in:*`)** — 30+ fields:

| Label | Type | Dim | Description |
|-------|------|-----|-------------|
| `hydrodrain_in:dtime` | real | 1 | timestep [s] |
| `hydrodrain_in:ctype` | int | nc | column type code |
| `hydrodrain_in:lun_itype` | int | nc | landunit type |
| `hydrodrain_in:lun_urbpoi` | logical | nc | is urban landunit |
| `hydrodrain_in:col_is_soil` | logical | nc | is soil column |
| `hydrodrain_in:col_is_crop` | logical | nc | is crop column |
| `hydrodrain_in:col_active` | logical | nc | is active column |
| `hydrodrain_in:col_landunit` | int | nc | column→landunit mapping |
| `hydrodrain_in:col_topounit` | int | nc | column→topounit mapping |
| `hydrodrain_in:col_gridcell` | int | nc | column→gridcell mapping |
| `hydrodrain_in:h2ocan` | real | nc | canopy water [mm] |
| `hydrodrain_in:h2osno` | real | nc | snow water [mm] |
| `hydrodrain_in:h2osfc` | real | nc | surface water [mm] |
| `hydrodrain_in:wa` | real | nc | aquifer water [mm] |
| `hydrodrain_in:begwb` | real | nc | beginning water balance [mm] |
| `hydrodrain_in:total_plant_stored_h2o` | real | nc | plant water [mm] |
| `hydrodrain_in:h2osoi_liq_depth_intg` | real | nc | initial depth-intg liq [kg/m²] |
| `hydrodrain_in:h2osoi_ice_depth_intg` | real | nc | initial depth-intg ice [kg/m²] |
| `hydrodrain_in:qflx_drain` | real | nc | subsurface drainage [mm/s] |
| `hydrodrain_in:qflx_drain_perched` | real | nc | perched drainage [mm/s] |
| `hydrodrain_in:qflx_surf` | real | nc | surface runoff [mm/s] |
| `hydrodrain_in:qflx_h2osfc_surf` | real | nc | h2osfc runoff [mm/s] |
| `hydrodrain_in:qflx_infl` | real | nc | infiltration [mm/s] |
| `hydrodrain_in:qflx_rsub_sat` | real | nc | saturation excess [mm/s] |
| `hydrodrain_in:qflx_lnd2ocn` | real | nc | land→ocean [mm/s] |
| `hydrodrain_in:qflx_qrgwl` | real | nc | wetland/glacier runoff [mm/s] |
| `hydrodrain_in:qflx_evap_tot` | real | nc | total evaporation [mm/s] |
| `hydrodrain_in:qflx_snwcp_ice` | real | nc | snow capping ice [mm/s] |
| `hydrodrain_in:qflx_irrig` | real | nc | irrigation [mm/s] |
| `hydrodrain_in:f_surf_col` | real | nc | surface irrigation fraction |
| `hydrodrain_in:forc_rain` | real | nt | rain forcing [kg/m²/s] |
| `hydrodrain_in:forc_snow` | real | nt | snow forcing [kg/m²/s] |
| `hydrodrain_in:qflx_floodg` | real | ng | flood flux [mm/s] |
| `hydrodrain_in:dz` | real | nc×15 | layer thickness [m] |
| `hydrodrain_in:h2osoi_liq` | real | nc×15 | liquid water [kg/m²] |
| `hydrodrain_in:h2osoi_ice` | real | nc×15 | ice [kg/m²] |
| `hydrodrain_in:filter_nolakec` | int | num_nolakec | no-lake filter (1-based) |

**Outputs (`hydrodrain_out:*`)** — 17 fields:

| Label | Type | Dim | Description |
|-------|------|-----|-------------|
| `hydrodrain_out:h2osoi_vol` | real | nc×15 | volumetric soil water [m³/m³] |
| `hydrodrain_out:endwb` | real | nc | end water balance [mm] |
| `hydrodrain_out:h2osoi_liq_depth_intg` | real | nc | depth-intg liquid [kg/m²] |
| `hydrodrain_out:h2osoi_ice_depth_intg` | real | nc | depth-intg ice [kg/m²] |
| `hydrodrain_out:qflx_drain` | real | nc | subsurface drainage [mm/s] |
| `hydrodrain_out:qflx_drain_perched` | real | nc | perched drainage [mm/s] |
| `hydrodrain_out:qflx_surf` | real | nc | surface runoff [mm/s] |
| `hydrodrain_out:qflx_h2osfc_surf` | real | nc | h2osfc runoff [mm/s] |
| `hydrodrain_out:qflx_infl` | real | nc | infiltration [mm/s] |
| `hydrodrain_out:qflx_rsub_sat` | real | nc | saturation excess [mm/s] |
| `hydrodrain_out:qflx_lnd2ocn` | real | nc | land→ocean [mm/s] |
| `hydrodrain_out:qflx_qrgwl` | real | nc | wetland/glacier runoff [mm/s] |
| `hydrodrain_out:qflx_runoff` | real | nc | total runoff [mm/s] |
| `hydrodrain_out:qflx_runoff_u` | real | nc | urban total runoff [mm/s] |
| `hydrodrain_out:qflx_runoff_r` | real | nc | rural total runoff [mm/s] |
| `hydrodrain_out:qflx_snwcp_ice` | real | nc | snow capping ice [mm/s] |
| `hydrodrain_out:qflx_glcice_frz` | real | nc | glacier ice growth [mm/s] |
| `hydrodrain_out:qflx_irr_demand` | real | nc | irrigation demand [mm/s] |

##### Data struct (HydrologyDrainageData)

Column-level only (no patch dimension). Multi-level mapping: column → topounit → gridcell.
This is the first kernel with three-level indexing (column, topounit, gridcell).

```cpp
struct HydrologyDrainageData {
  int numCols;         // total columns in domain
  int numTopounits;    // total topounits (for forc_rain/forc_snow indexing)
  int numGridcells;    // total gridcells (for qflx_floodg indexing)
  int numFilterC;      // length of nolakec filter
  double dtime;        // time step [s]

  // ── Column metadata ──
  View<int*>    filter_nolakec;      // [nfc] 0-based filter
  View<int*>    ctype;               // [nc] column type code
  View<int*>    lun_itype;           // [nc] landunit type
  View<int*>    col_topounit;        // [nc] column→topounit (0-based)
  View<int*>    col_gridcell;        // [nc] column→gridcell (0-based)
  View<int*>    lun_urbpoi;          // [nc] 0/1 for bool (device-safe)
  View<int*>    col_is_soil;         // [nc] 0/1
  View<int*>    col_is_crop;         // [nc] 0/1
  View<int*>    col_active;          // [nc] 0/1

  // ── Column state ──
  View<double*>   h2ocan, h2osno, h2osfc, wa, begwb;
  View<double*>   total_plant_stored_h2o;
  View<double*>   h2osoi_liq_depth_intg_in, h2osoi_ice_depth_intg_in;
  View<double**>  dz;                // [nc, NLEVGRND]
  View<double**>  h2osoi_liq;        // [nc, NLEVGRND]
  View<double**>  h2osoi_ice;        // [nc, NLEVGRND]

  // ── Flux inputs (from Drainage) ──
  View<double*>   qflx_drain_in, qflx_drain_perched_in;
  View<double*>   qflx_surf_in, qflx_h2osfc_surf_in, qflx_infl_in;
  View<double*>   qflx_rsub_sat_in, qflx_lnd2ocn_in, qflx_qrgwl_in;
  View<double*>   qflx_evap_tot, qflx_snwcp_ice_in, qflx_irrig;
  View<double*>   f_surf_col;

  // ── Topounit forcing ──
  View<double*>   forc_rain;   // [nt]
  View<double*>   forc_snow;   // [nt]

  // ── Gridcell ──
  View<double*>   qflx_floodg; // [ng]

  // ── Outputs ──
  View<double**>  h2osoi_vol;         // [nc, NLEVGRND]
  View<double*>   endwb;
  View<double*>   h2osoi_liq_depth_intg, h2osoi_ice_depth_intg;
  View<double*>   qflx_drain, qflx_drain_perched, qflx_surf, qflx_h2osfc_surf;
  View<double*>   qflx_infl, qflx_rsub_sat, qflx_lnd2ocn, qflx_qrgwl;
  View<double*>   qflx_runoff, qflx_runoff_u, qflx_runoff_r;
  View<double*>   qflx_snwcp_ice, qflx_glcice_frz, qflx_irr_demand;
};
```

##### Kernel structure (HydrologyDrainageImpl)

Multi-pass host function, similar to SoilFluxes:

**Pass 1** — h2osoi_vol (parallel_for over `j * nfc`, or nested `j=0..NLEVGRND-1, fc=0..nfc-1`).
Urban wall/roof columns skip layers ≥ NLEVURB.

**Pass 2** — endwb base value (parallel_for over filter columns).
Urban non-pervious: `endwb = h2ocan + h2osno`. Others: `+ h2osfc + wa`.

**Pass 3** — endwb soil accumulation + depth integrals (parallel_reduce or serial accumulation
per column over layers). Each column sums `h2osoi_liq + h2osoi_ice` for active layers.
Add `total_plant_stored_h2o`.

**Pass 4** — Flux adjustments (parallel_for over filter columns):
- Initialize output fluxes by copying inputs
- Wetland/ice/ice_mec: zero fluxes, compute qflx_qrgwl residual
- Urban non-pervious: zero drain_perched/h2osfc_surf, set rsub_sat=SPVAL
- Compute qflx_runoff, qflx_runoff_u, qflx_runoff_r
- Compute qflx_irr_demand

##### Validation test (test_hydrodrain_val.cpp)

- Load diagnostic binary, read `hydrodrain_in:*` inputs per timestep
- Handle three indexing levels: column (nc), topounit (nt), gridcell (ng)
- Handle boolean diagnostics (`lun_urbpoi`, `col_is_soil`, etc.) — stored as
  `diag_snapshot_logical_1d` in Fortran, emitted as `int32` in binary (0/1)
- Build 0-based col→topounit and col→gridcell maps
- Call kernel, compare 17 output fields against `hydrodrain_out:*`
- Tolerance: rtol=1e-12, with atol_floor=1e-10 for near-zero flux fields
- Test timesteps: 10, 50, 100, 200

##### Subtask breakdown

| # | Task | Description |
|---|------|-------------|
| 1 | `HydrologyDrainageData.h` | Column-level data struct with 3-level indexing |
| 2 | `HydrologyDrainageImpl.h` | Multi-pass kernel (4 passes) |
| 3 | `test_hydrodrain_val.cpp` | Validation test reading `hydrodrain_in/out:*` |
| 4 | Build, test, commit | Update CMakeLists.txt, 24/24 tests pass |

##### Files to create/modify

- `include/private/HydrologyDrainageData.h`: New — column-level data struct
- `include/private/HydrologyDrainageImpl.h`: New — multi-pass kernel
- `tests/validation/test_hydrodrain_val.cpp`: New — validation test
- `tests/validation/CMakeLists.txt`: +test_hydrodrain_val

##### New concepts in this kernel

| Concept | Notes |
|---------|-------|
| Three-level indexing | Column → topounit → gridcell (first time in ELMxx) |
| Boolean diagnostics | Fortran `diag_snapshot_logical_1d` stored as int32 in binary |
| SPVAL sentinel | `qflx_rsub_sat` set to SPVAL (1e36) for urban non-pervious |
| Flux copy-then-modify | Output fluxes initialized from input, then conditionally zeroed |
| Topounit forcing | `forc_rain(t)`, `forc_snow(t)` indexed via col→topounit map |

##### Complexity Assessment

| Aspect | Rating | Notes |
|--------|--------|-------|
| Algorithm complexity | Low | Pure arithmetic, no iterative solve |
| Lines of code | ~150-200 | 4 parallel_for passes |
| New concepts | Medium | 3-level indexing, boolean diags, SPVAL sentinel |
| Validation complexity | Medium | 17 output fields, 30+ input fields |
| Risk | Low | Straightforward bookkeeping |

**Estimated effort:** 1 session