# Plan: Complete the ELMxx Integration Driver

**TL;DR:** The elmxx integration test (`tests/integration/test_integration.cpp`)
chains 10 of 14 physics kernels in ELM driver order with state flowing between
steps.  Four kernels are missing: **UrbanRadiation** (step 4), **UrbanFluxes**
(step 8), and the three **Lake** kernels (steps 8b, 8c, 11c).  The per-kernel
validation driver (`driver/driver.cpp`) covers 6 kernels independently.  This
plan adds the missing steps so both the integration test and the driver cover
all 14 physics kernels in ELM's calling order.

---

## Current State

### Integration test (`tests/integration/test_integration.cpp`, 2105 lines)

Chains kernels with shared state (Kokkos views flow between steps):

| Step | Kernel | API used | Status |
|-----:|--------|----------|--------|
| 1 | CanopyHydrology | C-API (`ELMxxComputeCanopyHydrology`) | **Done** |
| 2 | CanopySunShadeFractions | C-API (`ELMxxComputeCanopySunShadeFractions`) | **Done** |
| 3 | SurfaceRadiation | C-API (`ELMxxComputeSurfaceRadiation`) | **Done** |
| 4 | UrbanRadiation | C-API (`ELMxxComputeUrbanRadiation`) | **Missing** |
| 5 | CanopyTemperature | C-API (`ELMxxComputeCanopyTemperature`) | **Done** |
| 6 | BareGroundFluxes | C-API (`ELMxxComputeBareGroundFluxes`) | **Done** |
| 7 | CanopyFluxes | C-API (`ELMxxComputeCanopyFluxes`) | **Done** |
| 8 | UrbanFluxes | C-API (`ELMxxComputeUrbanFluxes`) | **Missing** |
| 8b | LakeFluxes | C-API (`ELMxxComputeLakeFluxes`) | **Missing** |
| 8c | LakeTemperature | C-API (`ELMxxComputeLakeTemperature`) | **Missing** |
| 9 | SoilTemperature | Data struct (`SoilTemperatureNonUrban`) | **Done** |
| 10 | SoilFluxes | Data struct (`SoilFluxes`) | **Done** |
| 11 | SurfRunInfil + RootWaterUpdate | Data struct | **Done** |
| 11c | LakeHydrology | C-API (`ELMxxComputeLakeHydrology`) | **Missing** |
| 12 | HydrologyDrainage | Data struct (`HydrologyDrainage`) | **Done** |

### Per-kernel validation driver (`driver/driver.cpp`, 1730 lines)

Runs each kernel independently (read all inputs → compute → compare all outputs):

| Phase | Kernel | Status |
|------:|--------|--------|
| 1 | SurfaceRadiation | **Done** |
| 2 | UrbanRadiation | **Done** |
| 3 | CanopyHydrology | **Done** |
| 4 | CanopySunShadeFractions | **Done** |
| 5 | CanopyTemperature | **Done** |
| 6 | BareGroundFluxes | **Done** |
| 7 | CanopyFluxes | **Not yet** |
| 8 | UrbanFluxes | **Not yet** |
| 8b | LakeFluxes | **Not yet** |
| 8c | LakeTemperature | **Not yet** |
| 9 | SoilTemperature | **Not yet** |
| 10 | SoilFluxes | **Not yet** |
| 11 | SurfRunInfil + RootWaterUpdate | **Not yet** |
| 11c | LakeHydrology | **Not yet** |
| 12 | HydrologyDrainage | **Not yet** |

### C API availability (`include/ELMxx.h`, 2193 lines)

All 14 compute functions exist:
- `ELMxxComputeCanopyHydrology`, `ELMxxComputeCanopySunShadeFractions`
- `ELMxxComputeSurfaceRadiation`, `ELMxxComputeUrbanRadiation`
- `ELMxxComputeCanopyTemperature`, `ELMxxComputeBareGroundFluxes`
- `ELMxxComputeCanopyFluxes`, `ELMxxComputeUrbanFluxes`
- `ELMxxComputeSoilTemperature`, `ELMxxComputeSoilFluxes`
- `ELMxxComputeSurfRunInfil`, `ELMxxComputeRootWaterUpdate`
- `ELMxxComputeHydrologyDrainage`
- `ELMxxComputeLakeFluxes`, `ELMxxComputeLakeTemperature`, `ELMxxComputeLakeHydrology`

### Diagnostic binary files

- **Non-lake binary** (`2x1_brazil/elm_diagnostics.bin`): 32 columns, 64 patches, 3 urban landunits — covers Steps 1–12 (except lake)
- **Lake binary** (`brazil_with_lakes/elm_diagnostics.bin`): Has lake columns — covers Steps 8b, 8c, 11c

---

## ELM Timestep Physics — Full Calling Order

From `elmpy/elmpy/driver.py` `elm_timestep()` (lines 308–1813), matching
Fortran `elm_driver.F90`:

| # | ELM Physics Step | Subgrid scope | elmxx C API | Diag label |
|---|---|---|---|---|
| 1 | **CanopyHydrology** | all non-lake cols/patches | `ELMxxComputeCanopyHydrology` | `canhydro` |
| 2 | **CanopySunShadeFractions** | non-urban patches | `ELMxxComputeCanopySunShadeFractions` | `sunshade` |
| 3 | **SurfaceRadiation** | all non-lake patches | `ELMxxComputeSurfaceRadiation` | `surfrad` |
| 4 | **UrbanRadiation** | urban only | `ELMxxComputeUrbanRadiation` | `urbanrad` |
| 5 | **CanopyTemperature** | all non-lake cols/patches | `ELMxxComputeCanopyTemperature` | `cantemp` |
| 5b | Aerodynamic adjustment | natural veg | inline glue | — |
| 6 | **BareGroundFluxes** | bare ground patches | `ELMxxComputeBareGroundFluxes` | `bgflux` |
| 7 | **CanopyFluxes** | vegetated patches | `ELMxxComputeCanopyFluxes` | `canflx` |
| 8 | **UrbanFluxes** | urban only | `ELMxxComputeUrbanFluxes` | `urbanflux` |
| 8b | **LakeFluxes** | lake only | `ELMxxComputeLakeFluxes` | `lakeflux` |
| 8c | **LakeTemperature** | lake only | `ELMxxComputeLakeTemperature` | `laketemp` |
| 9 | **SoilTemperature** | all non-lake cols | `ELMxxComputeSoilTemperature` | `soiltemp` |
| 10 | **SoilFluxes** | all non-lake patches | `ELMxxComputeSoilFluxes` | `soilflx` |
| 11 | **SurfRunInfil + RootWaterUpdate** | all non-lake cols | `ELMxxComputeSurfRunInfil` + `ELMxxComputeRootWaterUpdate` | `surfruninf` + `rootwu` |
| 11c | **LakeHydrology** | lake only | `ELMxxComputeLakeHydrology` | `lakehydro` |
| 12 | **HydrologyDrainage** | all non-lake cols | `ELMxxComputeHydrologyDrainage` | `hydrodrain` |

---

## What Needs To Be Done

### Task A — Add Step 4 (UrbanRadiation) to integration test

**Location:** `tests/integration/test_integration.cpp`, between Step 3 (SurfaceRadiation) and Step 5 (CanopyTemperature).

**Pattern to follow:** The driver (`driver/driver.cpp` lines 523–777) already has a complete Phase 2 that:
1. Discovers urban landunit topology (filter_urbanl, ctype, lun_coli/colf)
2. Builds per-surface column/patch index maps
3. Sets all UrbanRadiation inputs via C-API
4. Computes `ELMxxComputeUrbanRadiation`
5. Compares per-surface outputs against Fortran reference

For the integration test, the same input-setting logic is needed, but outputs
flow into shared state rather than being compared (validation is a bonus but
state flow is the priority).

**Key inputs** (from `urbanrad_in:*` in binary):
- Canyon geometry: `canyon_hwr`, `wtroad_perv`
- View factors: `vf_sr`, `vf_sw`, `vf_wr`, `vf_rw`, `vf_ww`
- Emissivities: `em_roof`, `em_wall`, `em_improad`, `em_perroad`
- Albedos: per-surface direct/diffuse (roof, wall, improad, perroad)
- Temperatures: per-surface `t_grnd`, atmospheric LW
- Solar forcing: `forc_solad`, `forc_solai` from patch-level data

**Key outputs** (from `urbanrad_out:*`):
- `lwnet_roof`, `lwnet_improad`, `lwnet_perroad`, `lwnet_sunwall`, `lwnet_shadewall`
- `lwup_*`, `sabs_*` per surface
- These flow into UrbanFluxes (Step 8) as inputs

### Task B — Add Step 8 (UrbanFluxes) to integration test

**Location:** After Step 7 (CanopyFluxes), before Step 9 (SoilTemperature).

**Pattern:** Similar to UrbanRadiation — use the C-API:
1. Set UrbanFluxes inputs (many flow from UrbanRadiation outputs in Step 4)
2. Call `ELMxxComputeUrbanFluxes(elm, &ierr)`
3. Extract outputs (canyon air temperature, surface fluxes, etc.)
4. Outputs flow into SoilTemperature (Step 9) for urban columns

**Key inputs** (from `urbanflux_in:*` + flowing from Step 4):
- Canyon geometry, atmospheric forcing (temperature, humidity, wind, pressure)
- UrbanRadiation outputs: `lwnet_*`, `sabs_*` per surface
- Building internal temperature, AC/heating parameters
- Per-surface soil thermal properties

**Key outputs** (from `urbanflux_out:*`):
- `taf` (canyon air temperature), `qaf` (canyon air humidity)
- `eflx_sh_*`, `eflx_lh_*` per surface (sensible/latent heat)
- `eflx_urban_ac`, `eflx_urban_heat` (building energy)

### Task C — Add Lake steps (8b, 8c, 11c) to integration test

**Location:** Steps 8b/8c after UrbanFluxes; Step 11c after SurfRunInfil/RootWaterUpdate.

**Requires:** The lake diagnostic binary (`brazil_with_lakes/elm_diagnostics.bin`).
The existing plan notes a two-binary approach — lake steps run in a separate
integration loop or conditional block.

**Kernels:**
- `ELMxxComputeLakeFluxes(elm, &ierr)` — Step 8b
- `ELMxxComputeLakeTemperature(elm, &ierr)` — Step 8c
- `ELMxxComputeLakeHydrology(elm, &ierr)` — Step 11c

### Task D — Add remaining phases to per-kernel driver

**Location:** `driver/driver.cpp`, after Phase 6 (BareGroundFluxes).

The driver currently validates 6 kernels independently. Add phases for the
remaining kernels that have C-API compute functions:

- Phase 7: CanopyFluxes (`canflx`)
- Phase 8: UrbanFluxes (`urbanflux`)
- Phase 8b: LakeFluxes (`lakeflux`)
- Phase 8c: LakeTemperature (`laketemp`)
- Phase 9: SoilTemperature (`soiltemp`)
- Phase 10: SoilFluxes (`soilflx`)
- Phase 11: SurfRunInfil + RootWaterUpdate (`surfruninf` + `rootwu`)
- Phase 11c: LakeHydrology (`lakehydro`)
- Phase 12: HydrologyDrainage (`hydrodrain`)

Each follows the same pattern as existing phases: read `*_in` records →
set via C-API → compute → read `*_out` records → compare.

---

## Implementation Order

Priority is the **integration test** (chained state flow) since it validates
that kernels work together. The per-kernel driver phases are lower priority
since they only test kernels in isolation.

1. **Step 4 — UrbanRadiation in integration test** (Task A)
   - Port urban topology discovery from `driver.cpp` Phase 2 into the integration test fixture
   - Wire all `urbanrad_in:*` inputs via C-API setters
   - Call `ELMxxComputeUrbanRadiation`, validate against `urbanrad_out:*`
   - Capture outputs for Step 8

2. **Step 8 — UrbanFluxes in integration test** (Task B)
   - Wire `urbanflux_in:*` inputs + flowing UrbanRadiation outputs
   - Call `ELMxxComputeUrbanFluxes`, validate against `urbanflux_out:*`
   - Capture outputs for SoilTemperature (Step 9)

3. **Steps 8b, 8c, 11c — Lake kernels in integration test** (Task C)
   - Requires lake binary; implement as separate test fixture or conditional block
   - Wire inputs, compute, validate for each lake kernel

4. **Phases 7–12 in per-kernel driver** (Task D)
   - Add one phase at a time following the existing Phase 1–6 pattern

---

## Wiring Reference

### UrbanRadiation (Step 4) — C-API setters needed

From `driver/driver.cpp` Phase 2 (~lines 530–640), the inputs are:

**Landunit-level** (set via `ELMxxSetUrban*`):
- `canyon_hwr`, `wtroad_perv` — canyon geometry
- `vf_sr`, `vf_sw`, `vf_wr`, `vf_rw`, `vf_ww` — view factors
- `em_roof`, `em_wall`, `em_improad`, `em_perroad` — emissivities
- Per-surface albedos: `alb_roof_dir`, `alb_roof_dif`, `alb_wall_dir`, `alb_wall_dif`, etc.

**Per-surface column-level** (extracted from full-grid column arrays):
- `t_grnd` per surface → `ELMxxSetUrbanTGrndRoof`, etc.

**Patch-level** (atmospheric forcing broadcast to landunit):
- `forc_solad`, `forc_solai` → `ELMxxSetUrbanForcSolad`, `ELMxxSetUrbanForcSolai`
- `forc_lwrad` → `ELMxxSetUrbanForcLWDown`

### UrbanFluxes (Step 8) — C-API setters needed

From `ELMxx.h` around line 616+:
- All UrbanRadiation outputs (already in state after Step 4)
- Atmospheric: `forc_t`, `forc_th`, `forc_q`, `forc_pbot`, `forc_rho`, `forc_u`, `forc_v`
- Building: `t_building_min`, `t_building_max`
- Per-surface soil properties: thermal conductivity, heat capacity

---

## Verification

```bash
# Build
cd /Users/gautam.bisht/projects/e3sm/elmpy/elmxx
cmake --build build -- -j8

# Run integration test
cd build
ctest -R test_integration --output-on-failure

# Run per-kernel driver
./driver/elmxx_driver /path/to/elm_diagnostics.bin
```

---

## Complexity Estimate

- **Task A** (UrbanRadiation): ~200–300 lines — topology discovery + input wiring + validation
- **Task B** (UrbanFluxes): ~200–300 lines — extensive inputs, many flowing from Step 4
- **Task C** (Lake kernels): ~300–400 lines — three kernels, separate binary
- **Task D** (driver phases): ~150 lines each × 9 = ~1350 lines total (mechanical, same pattern)

Total: ~2000–2350 lines of new test code.

---

## Risk Mitigation

1. **Incremental:** Add one step at a time, validate, then proceed
2. **Reference:** `driver/driver.cpp` Phase 2 already has working UrbanRadiation wiring — port it
3. **Per-kernel fallback:** If integration diverges, compare against standalone per-kernel tests
4. **Two-binary approach:** Keep lake steps separate to avoid complicating the main flow
