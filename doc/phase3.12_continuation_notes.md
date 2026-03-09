# Phase 3.12: SurfaceRunoff + Infiltration + RootWaterUpdate — Continuation Notes

**Date paused:** 2026-03-09
**Last commit:** 571ef3b (Phase 3.11 HydrologyDrainage)
**Current test count:** 24/24 passing (10 unit + 14 validation)

---

## What has been completed

### 1. Fortran diagnostic additions (DONE — not yet committed)

Modified `e3sm/components/elm/src/biogeophys/HydrologyNoDrainageMod.F90`:

- Added `use VegetationDataType, only : veg_wf` and `diag_snapshot_scalar` to imports
- Added **`surfrun_in:*`** block (before SurfaceRunoff call) capturing:
  - `hksat` (2D), `wtfact` (1D), `zwt`, `zwt_perched`, `frost_table`, `h2osfc_thresh` (1D)
  - `nlevbed` (int 1D), `topo_slope` (1D), `fover` (1D gridcell-level)
  - `qflx_floodc`, `qflx_snow_h2osfc`, `qflx_ev_soil`, `qflx_ev_h2osfc` (1D)
  - `h2osfc`, `frac_h2osfc_act` (1D)
  - `filter_hydrologyc`, `filter_urbanc` (int 1D)
  - `origflag`, `e_ice`, `dtime` (scalars)
- Added **`surfrun_out:*`** block (after Infiltration) capturing:
  - `qflx_surf`, `fsat`, `fcov`, `fracice` (2D), `icefrac` (2D), `qflx_top_soil`
  - `qflx_infl`, `qflx_h2osfc_surf`, `qflx_gross_infl_soil`, `qflx_gross_evap_soil`
  - `h2osfc`, `eff_porosity` (2D)
- Added **`rootwu_in:*`** block capturing:
  - `rootr_patch` (2D patch-level), `qflx_tran_veg_patch` (1D patch), `qflx_tran_veg_col` (1D col)
  - `npfts`, `pfti` (int col-level), `patch_column` (int patch-level), `patch_wtcol` (1D patch)
- Added **`rootwu_out:*`** block capturing:
  - `rootr_col` (2D), `qflx_rootsoi` (2D)

**IMPORTANT:** These Fortran changes need to be rebuilt and the 2x1_brazil case
rerun to generate the updated `elm_diagnostics.bin` before C++ validation tests
will have the new labels. Until then, the C++ tests can validate outputs using
the existing `infil_mid:*` labels and `hydro_in:*` labels as partial sources.

### 2. Investigation and design (DONE)

All Fortran source code fully read and understood:
- **SurfaceRunoff**: `SoilHydrologyMod.F90:44-290` (247 lines)
- **Infiltration**: `SoilHydrologyMod.F90:293-769` (477 lines)
- **RootWaterUpdate**: `SoilWaterMovementMod.F90:1142-1260` (119 lines)

All ELMpy Python implementations fully read:
- `elmpy/biogeophys/surface_runoff.py` (209 lines)
- `elmpy/biogeophys/infiltration.py` (262 lines)
- `elmpy/biogeophys/root_water_uptake.py` (133 lines)

---

## What remains to be done

### 3. Create `SurfRunInfilData.h` (IN PROGRESS — not started writing)

Combined data struct for SurfaceRunoff + Infiltration. Key design decisions:

- **Combined kernel** because Infiltration depends on SurfaceRunoff outputs (fsat, qflx_surf, qflx_top_soil, icefrac)
- Column-level, uses two filters: `filter_hydrologyc` and `filter_urbanc`
- Config scalars: `origflag` (int), `e_ice` (double), `h2osfcflag` (int), `pc` (double), `mu` (double), `use_modified_infil` (bool), `dtime` (double)

**Inputs needed:**
```
// Column metadata (int)
ctype, col_gridcell, snl, nlevbed, lun_ispolygon (bool, always false in test)

// Column 2D soil (nc × NLEVGRND)
dz, watsat, sucsat, bsw, hksat, h2osoi_liq, h2osoi_ice

// Column 1D
wtfact, zwt, zwt_perched, frost_table, h2osfc_thresh, topo_slope
h2osfc_in, frac_h2osfc, frac_h2osfc_act, frac_sno_eff

// Fluxes (1D)
qflx_top_soil_in, qflx_evap_grnd, qflx_floodc, qflx_snow_h2osfc
qflx_ev_soil, qflx_ev_h2osfc

// Gridcell-level
fover (per gridcell, indexed via col_gridcell)

// Filters
filter_hydrologyc, num_hydrologyc
filter_urbanc, num_urbanc
```

**Outputs:**
```
// SurfaceRunoff outputs
qflx_surf, fsat, fcov, fracice (2D), icefrac (2D)
qflx_top_soil (modified: += qflx_snow_h2osfc + qflx_floodc)
h2osoi_liq (modified for urban ponding only)

// Infiltration outputs
qflx_infl, qflx_h2osfc_surf, eff_porosity (2D)
qflx_gross_infl_soil, qflx_gross_evap_soil
h2osfc (updated storage)
```

### 4. Create `SurfRunInfilImpl.h`

Multi-pass kernel design:

**Pass 1: Ice fraction & impermeability** (`parallel_for` over hydrologyc filter)
- Compute vol_ice, icefrac, fracice for each (c, j=1..nlevbed)
- origflag=1: icefrac = h2osoi_ice/(h2osoi_ice+h2osoi_liq)
- origflag=0: icefrac = vol_ice/watsat
- fracice = max(0, (exp(-3*(1-icefrac)) - exp(-3))/(1-exp(-3)))

**Pass 2: Saturated fraction** (`parallel_for` over hydrologyc filter)
- fsat = wtfact * exp(-0.5 * fover[gridcell] * zwt)
- Perched WT adjustment: if frost_table <= zwt AND frost_table > zwt_perched → use zwt_perched
- origflag=1: fcov = (1-fracice[:,0])*fsat + fracice[:,0]
- origflag=0: fcov = fsat

**Pass 3: Surface runoff** (`parallel_for` over hydrologyc filter)
- origflag=1: qflx_surf = fcov * qflx_top_soil
- origflag=0: qflx_surf = fsat * qflx_top_soil
- No polygon ground (skip for test case)

**Pass 3b: Urban surface runoff** (`parallel_for` over urbanc filter)
- Roof/imperv road: if snow → qflx_surf = max(0, qflx_top_soil)
- Else: xs = max(0, h2osoi_liq[0]/dt + qflx_top_soil - qflx_evap_grnd - pondmx_urban/dt)
- Update h2osoi_liq[0] for urban
- Sunwall/shadewall: qflx_surf = 0
- All urban: qflx_surf += qflx_floodc

**Pass 4: Update qflx_top_soil** (`parallel_for` over hydrologyc filter)
- qflx_top_soil += qflx_snow_h2osfc + qflx_floodc
- (No IM2 hillslope hydrology in test case)

**Pass 5: Infiltration - eff_porosity & partition** (`parallel_for` over hydrologyc filter)
- Compute eff_porosity (per layer)
- Recompute icefrac = min(1, vol_ice/watsat) for Infiltration (same formula as origflag=0)
- Partition fluxes: qflx_in_soil = (1-frac_h2osfc)*(qflx_top_soil-qflx_surf)
- Remove evaporation
- Compute qinmax = min(hksat[0:3] * 10^(-e_ice*icefrac[0:3]))  (use_modified_infil: no fsat factor)
- Infiltration excess
- h2osfc storage update, surface runoff from h2osfc, bottom drainage

**Key config for 2×1 Brazil:**
- origflag=1, e_ice=6.0, h2osfcflag=1, use_modified_infil=True
- pc=0.5, mu=0.5, pondmx_urban=10.0
- use_vichydro=False, use_lnd_rof_two_way=False, use_ocn_lnd_one_way=False
- No polygon ground, no hillslope hydrology

### 5. Create `RootWaterUpdateData.h` + `RootWaterUpdateImpl.h`

Separate kernel because it uses patch-level data (independent of SurfRunInfil).

**Inputs:**
- `rootr_patch` (2D, npatches × NLEVGRND) — patch root fraction
- `qflx_tran_veg_patch` (1D, npatches) — patch transpiration
- `qflx_tran_veg_col` (1D, nc) — column transpiration
- `nlevbed` (int, nc)
- `npfts` (int, nc) — patches per column
- `pfti` (int, nc) — first patch index per column
- `patch_column` (int, npatches) — column for each patch
- `patch_wtcol` (double, npatches) — patch weight
- `patch_active` (int, npatches) — 0/1
- `filter_hydrologyc` (int, nfc)

**Outputs:**
- `rootr_col` (2D, nc × NLEVGRND)
- `qflx_rootsoi` (2D, nc × NLEVGRND)

**Algorithm:**
1. For each column c, loop over patches pi=1..npfts(c):
   - Accumulate rootr_col[c,j] += rootr_patch[p,j] * qflx_tran_veg_patch[p] * wtcol[p]
   - Accumulate temp[c] += qflx_tran_veg_patch[p] * wtcol[p]
2. Normalize: if temp[c] != 0, rootr_col[c,j] /= temp[c]
3. Compute: qflx_rootsoi[c,j] = rootr_col[c,j] * qflx_tran_veg_col[c]

Note: This is a scatter-add from patches to columns. Since max_patch_per_col
is small, this can be done sequentially per column in a parallel_for over columns.

### 6. Create validation tests

**`test_surfruninf_val.cpp`:**
- Read `surfrun_in:*` + `hydro_in:*` + `hydro_after_snow:*` for inputs
- Read `surfrun_out:*` + `infil_mid:*` for reference outputs
- Run SurfRunInfil kernel
- Compare all outputs

**`test_rootwu_val.cpp`:**
- Read `rootwu_in:*` for inputs
- Read `rootwu_out:*` for reference outputs
- Run RootWaterUpdate kernel
- Compare rootr_col and qflx_rootsoi

**DEPENDENCY:** Both tests require the updated `elm_diagnostics.bin` with the
new diagnostic labels. Until the Fortran is rebuilt and rerun, the tests will
skip (GTEST_SKIP).

### 7. Update CMakeLists.txt

Add `test_surfruninf_val` and `test_rootwu_val` to `VAL_TESTS` in
`tests/validation/CMakeLists.txt`.

### 8. Update porting plan

Add Phase 3.12 section to `doc/porting_plan.md`.

---

## Existing diagnostic labels available (without Fortran rebuild)

These are already in the current `elm_diagnostics.bin`:

### Can be used as SurfRunInfil inputs:
- `hydro_in:snl`, `hydro_in:dz`, `hydro_in:h2osoi_liq`, `hydro_in:h2osoi_ice`
- `hydro_in:watsat`, `hydro_in:sucsat`, `hydro_in:bsw`
- `hydro_in:t_grnd`, `hydro_in:frac_sno_eff`, `hydro_in:frac_h2osfc`
- `hydro_in:qflx_top_soil`, `hydro_in:qflx_evap_grnd`
- `hydro_after_snow:qflx_top_soil` (the actual input to SurfaceRunoff)
- `colmeta:itype`, `colmeta:active`, `colmeta:gridcell`, `colmeta:landunit`, `colmeta:lunit_itype`

### Can be used as partial output validation:
- `infil_mid:fsat` — validates SurfaceRunoff fsat output
- `infil_mid:qflx_top_soil` — validates modified qflx_top_soil (after SurfaceRunoff)
- `infil_mid:qflx_infl` — validates Infiltration output
- `infil_mid:h2osfc` — validates Infiltration h2osfc output
- `infil_mid:qinmax` — validates max infiltration rate
- `infil_mid:qflx_in_soil` — validates flux partition
- `infil_mid:qflx_infl_excess` — validates infiltration excess

### NOT available without Fortran rebuild (will use hardcoded defaults):
- hksat, wtfact, fover, zwt, zwt_perched, frost_table, nlevbed
- h2osfc_thresh, topo_slope, qflx_floodc, qflx_snow_h2osfc
- qflx_ev_soil, qflx_ev_h2osfc, frac_h2osfc_act
- origflag, e_ice, dtime (can hardcode from case config)

### Strategy for initial implementation:
Use hardcoded defaults from the ELMpy test (same approach as test_hydrology_no_drainage.py):
```cpp
// Config scalars (from 2x1_brazil I1850CNPRDCTCBCTOP case)
origflag = 1;
e_ice = 6.0;
h2osfcflag = 1;
use_modified_infil = true;
pc = 0.5;
mu = 0.5;
pondmx_urban = 10.0;
dtime = 1800.0;
```

For soil hydraulic properties (hksat, wtfact, fover, etc.), use the same
hardcoded per-column values from the ELMpy test's `meta.get()` defaults until
the Fortran is rebuilt to capture them.

---

## Files to create

| File | Status |
|------|--------|
| `include/private/SurfRunInfilData.h` | NOT STARTED |
| `include/private/SurfRunInfilImpl.h` | NOT STARTED |
| `include/private/RootWaterUpdateData.h` | NOT STARTED |
| `include/private/RootWaterUpdateImpl.h` | NOT STARTED |
| `tests/validation/test_surfruninf_val.cpp` | NOT STARTED |
| `tests/validation/test_rootwu_val.cpp` | NOT STARTED |

## Files modified (uncommitted)

| File | Changes |
|------|---------|
| `e3sm/.../HydrologyNoDrainageMod.F90` | +surfrun_in/out, rootwu_in/out diagnostics |

---

## Key references

| Source | Location | Lines |
|--------|----------|-------|
| Fortran SurfaceRunoff | `SoilHydrologyMod.F90` | 44-290 |
| Fortran Infiltration | `SoilHydrologyMod.F90` | 293-769 |
| Fortran RootWaterUpdate | `SoilWaterMovementMod.F90` | 1142-1260 |
| Fortran HydrologyNoDrainage | `HydrologyNoDrainageMod.F90` | 1-768 |
| ELMpy surface_runoff | `elmpy/biogeophys/surface_runoff.py` | 1-209 |
| ELMpy infiltration | `elmpy/biogeophys/infiltration.py` | 1-262 |
| ELMpy root_water_uptake | `elmpy/biogeophys/root_water_uptake.py` | 1-133 |
| ELMpy test | `elmpy/tests/test_hydrology_no_drainage.py` | 1-478 |
| ELMxx HydroDrain (pattern) | `include/private/HydrologyDrainageData.h` | 1-221 |
| ELMxx HydroDrain (pattern) | `include/private/HydrologyDrainageImpl.h` | 1-204 |
| ELMxx test (pattern) | `tests/validation/test_hydrodrain_val.cpp` | 1-328 |
