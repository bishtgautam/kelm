# Phase 3+: Integration Driver Plan

## Goal

Build a C++ integration test that chains **all 14 ported physics kernels** in
ELM driver order, running them sequentially for every timestep and validating
the combined state against the Fortran diagnostic binary. This proves the
kernels work together — not just in isolation — before moving to Phase 4
(Fortran coupling).

## Design

### IntegrationState — Single Unified State Struct

A single `IntegrationState` struct owns **all** Kokkos views for all surface
types. Before each kernel call, a per-kernel `*Data` struct is default-
constructed and its view members are shallow-copied from IntegrationState.
Since Kokkos views are reference-counted handles, the kernel writes directly
into the shared state — no explicit data movement between kernels.

```cpp
struct IntegrationState {
    // ── Dimensions ──
    int numCols, numPatches, numTopounits, numGridcells;
    int numUrbanLandunits;
    int numLakeCols, numLakePatches;
    double dtime;

    // ── Column state (natural + urban, indexed 0..numCols-1) ──
    Array1DI4  snl;                    // snow layer count
    Array1DReal t_grnd, h2osno, ...;   // ~60 1D column fields
    Array2DReal h2osoi_liq, ...;       // ~25 2D column fields (NLEVTOT)

    // ── Patch state (indexed 0..numPatches-1) ──
    Array1DReal fsa, sabg, ...;        // ~80 1D patch fields
    Array2DReal sabg_lyr, ...;         // ~10 2D patch fields

    // ── Lake state (separate memory, indexed 0..numLakeCols-1) ──
    Array1DReal t_grnd_lake, ...;      // lake column 1D
    Array2DReal t_lake, ...;           // lake column 2D (NLEVLAK)

    // ── Urban state (indexed 0..numUrbanLandunits-1) ──
    // Per-surface radiation/thermal data (roof, sunwall, shadewall, etc.)

    // ── Mapping arrays ──
    Array1DI4 patch_column, patch_topounit, col_topounit, ...;

    // ── Soil properties (read-only after init) ──
    Array2DReal watsat, bsw, sucsat, hksat, ...;
};
```

### Wiring Pattern

Each physics call follows the same two-step pattern:

```cpp
// 1. Build kernel data from shared state (shallow copy)
SoilTemperatureData soiltemp_data;   // default ctor — empty shell
soiltemp_data.snl        = state.snl;       // shared memory
soiltemp_data.t_soisno   = state.t_soisno;  // shared memory
soiltemp_data.h2osoi_liq = state.h2osoi_liq; // shared memory
// ... wire all fields ...

// 2. Run kernel — writes go directly to shared state
SoilTemperature(soiltemp_data);
Kokkos::fence();
```

A helper function per kernel (`wire_surfrad(state)`, `wire_canhydro(state)`,
etc.) returns a fully wired `*Data` struct.

### Inter-Kernel Glue

Between certain kernels, the driver computes derived quantities that the ELMpy
driver computes inline. These are **host-side `parallel_for`** operations:

| Glue operation | Between steps | Description |
|---|---|---|
| p2c averaging | Steps 8→9, 9→10, 10→11, 11→12 | `sum(patch_val * wtcol)` per column for ~10 fields |
| Solver layout conversion | Before/after Step 9 | Split snow/soil arrays ↔ 21-layer combined arrays |
| Aerodynamic adjustment | Step 5→6 | Zeng sparse/dense canopy blending for displa, z0mv |
| `qflx_top_soil` | Step 10→11 | `qflx_rain_grnd_col + qflx_snow_melt` |
| Urban `qflx_infl` zeroing | After Step 11 | Non-pervious urban columns get 0 |
| Patch→topounit scatter | Before Steps 8, 8b | Atmospheric forcing broadcast |

These will be implemented as small inline functions in the driver.

### Physics Call Order

| Step | Kernel | Diag label | Surface | Data struct |
|---:|--------|------------|---------|-------------|
| 1 | CanopyHydrology | `canhydro` | non-lake | NaturalColumnData + NaturalPatchData |
| 2 | CanopySunShadeFractions | `sunshade` | natural veg | NaturalPatchData |
| 3 | SurfaceRadiation | `surfrad` | non-lake | NaturalColumnData + NaturalPatchData |
| 4 | UrbanRadiation | `urbanrad` | urban | UrbanData |
| 5 | CanopyTemperature | `cantemp` | non-lake | NaturalColumnData + NaturalPatchData |
| 5b | Aerodynamic adjustment | — | natural veg | inline `parallel_for` |
| 6 | BareGroundFluxes | `bgflux` | bare ground | NaturalPatchData |
| 7 | CanopyFluxes | `canflx` | vegetated | NaturalPatchData |
| 8 | UrbanFluxes | `urbanflux` | urban | UrbanData |
| 8b | LakeFluxes | `lakeflux` | lake | LakeData |
| 8c | LakeTemperature | `laketemp` | lake | LakeTemperatureData |
| 9 | SoilTemperature | `soiltemp` | non-lake | SoilTemperatureData |
| 10 | SoilFluxes | `soilflx` | non-lake | SoilFluxesData |
| 11 | SurfRunInfil + RootWaterUpdate | `surfruninf` + `rootwu` | non-lake | SurfRunInfilData + RootWaterUpdateData |
| 11c | LakeHydrology | `lakehydro` | lake | LakeHydrologyData |
| 12 | HydrologyDrainage | `hydrodrain` | non-lake | HydrologyDrainageData |

### Initialization

At timestep 1, the driver reads **all** `*_in` diagnostic records and
populates the IntegrationState. This establishes the initial condition.
External forcings that change every timestep (atmospheric) are re-read from
the binary at each step.

### Validation Strategy

After **each** kernel at **every** timestep, compare kernel outputs against
the corresponding `*_out` diagnostic records. This catches drift immediately
rather than letting errors accumulate.

- **Scalar 1D fields**: relative tolerance `RTOL = 1e-7` (matches per-kernel tests)
- **2D layer fields**: per-element comparison, skip SPVAL (>1e35)
- **Integer fields** (snl, imelt): exact match
- **SPVAL handling**: If reference is SPVAL, check actual is also SPVAL-like

### Surface Type Auto-Detection

The driver reads the binary and checks for the presence of filter arrays:

```
canhydro_in:nolakec  → determines numCols (natural + urban)
surfrad_in:filter_nourbanp → natural patches
urbanrad_in:filter_urbanl → urban landunits (may be empty → skip urban)
lakeflux_in:filter_lakec → lake columns (may be empty → skip lake)
```

If urban filters are empty, UrbanRadiation and UrbanFluxes are skipped.
If lake filters are empty, LakeFluxes/LakeTemperature/LakeHydrology are skipped.

### Two-Binary Approach

The 2×1 Brazil case uses two separate diagnostic binaries:
1. **Non-lake binary** (`2x1_brazil/elm_diagnostics.bin`): 32 columns, 64 patches, 3 urban landunits — covers Steps 1-12 (except lake)
2. **Lake binary** (`brazil_with_lakes/elm_diagnostics.bin`): Has lake columns — covers Steps 8b, 8c, 11c

The integration driver will run **two separate integration loops**:
- Loop A: Non-lake physics chain (Steps 1–12, skipping 8b/8c/11c)
- Loop B: Lake physics chain (Steps 8b, 8c, 11c)

This matches the current separate binary setup. If a combined binary becomes
available later, the driver can be unified.

## File Structure

```
tests/
  integration/
    CMakeLists.txt
    IntegrationState.h          # Unified state struct
    WireHelpers.h               # wire_surfrad(), wire_canhydro(), ...
    GlueOperations.h            # p2c averaging, solver layout, etc.
    test_integration.cpp        # GoogleTest fixture + per-timestep validation
```

## Subtasks


## Next Phase: Steps 9–12 (Soil/Hydro) Integration Plan

### Overview
This phase extends the integration driver to include the full soil and hydrology chain:

- **Step 9:** SoilTemperature (SoilTemperatureData, per-column)
- **Step 10:** SoilFluxes (SoilFluxesData, column+patch)
- **Step 11:** SurfRunInfil + RootWaterUpdate (SurfRunInfilData, RootWaterUpdateData)
- **Step 12:** HydrologyDrainage (HydrologyDrainageData)

### Implementation Plan

1. **WireHelpers:**
  - Implement `wire_soiltemp(state)`, `wire_soilflx(state)`, `wire_surfruninf(state)`, `wire_rootwu(state)`, `wire_hydrodrain(state)`.
  - Each function shallow-copies all required Kokkos views from IntegrationState to the kernel Data struct.

2. **Glue Operations:**
  - Implement p2c averaging (patch-to-column) for all fields required by SoilTemperature, SoilFluxes, SurfRunInfil, RootWaterUpdate, and HydrologyDrainage.
  - Implement solver layout conversions (20↔21 layer mapping) before/after SoilTemperature.
  - Compute `qflx_top_soil` as `qflx_rain_grnd_col + qflx_snow_melt` before SurfRunInfil.
  - Ensure all index mappings (patch_column, col_gridcell, etc.) are correct and 0-based.

3. **Integration Loop:**
  - After Step 8 (Urban/Lake), run Steps 9–12 in sequence for all non-lake columns/patches.
  - At each step, load any fresh inputs from the diagnostic binary as needed (see standalone test patterns).
  - After each kernel, validate all outputs against the Fortran reference using the same RTOL and masking as the standalone tests.

4. **Validation:**
  - Use the same masking and filter logic as the standalone tests (e.g., filter_nolakec, filter_hydrologyc).
  - For each output, skip SPVALs and use RTOL=1e-7 for floating-point fields.
  - For 2D fields, map between 20/21 layers as needed.

5. **Kernel Calls:**
  - Step 9: `Kokkos::parallel_for(numCols, KOKKOS_LAMBDA(int c) { SoilTemperatureNonUrban(c, soiltemp_data); });`
  - Step 10: `SoilFluxes(soilflx_data);` (launches over all columns/patches)
  - Step 11: `SurfRunInfil(surfruninf_data);` then `RootWaterUpdate(rootwu_data);`
  - Step 12: `HydrologyDrainage(hydrodrain_data);`

6. **Testing:**
  - Add integration test coverage for Steps 9–12 at all four timesteps (1, 50, 100, 200).
  - Ensure all outputs match standalone test results.

7. **Commit and Document:**
  - Commit each subtask as it is completed.
  - Update this plan with any deviations or discoveries during implementation.

---
**Ready for implementation.**

## Complexity Estimate

This is the most complex single deliverable in the project:
- ~200 view fields to wire
- 14 kernel calls with inter-kernel glue
- State must be exactly right at every step — errors compound
- p2c reductions, solver layout, and filter logic add non-trivial glue

Estimated: 3000-5000 lines across IntegrationState + WireHelpers + Glue + Test.

## Risk Mitigation

1. **Incremental bring-up**: Start with just Steps 1-3 (CanopyHydrology → SunShade → SurfaceRadiation), validate, then add one kernel at a time.
2. **Per-kernel validation fallback**: If the integration test diverges, compare against the existing per-kernel tests to isolate whether the issue is in the kernel or the wiring.
3. **Diagnostic mode**: Print per-field max-error after each kernel to identify which field drifted first.
