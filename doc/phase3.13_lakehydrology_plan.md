# Phase 3.13: LakeHydrology — Detailed Porting Plan

## Source Files

| Language | File | Lines |
|----------|------|------:|
| Fortran | `LakeHydrologyMod.F90` | 1,080 |
| ELMpy | `lake_hydrology.py` | 1,654 |

This is the **largest single kernel** remaining in the ELMxx porting plan.

## Scope

LakeHydrology computes the full snow/soil hydrology for lake columns:

1. **Precipitation partitioning** — rain vs snow, cap-snow handling
2. **Snow accumulation** — layer initialization, density-based depth update
3. **Sublimation and dew** — evaporation partitioning (snow vs no-snow branches)
4. **SnowWater** — liquid percolation through snow layers, outflow to soil
5. **Soil saturation maintenance** — fill undersaturated / cap oversaturated pore water
6. **SnowCompaction** — destructive, overburden, melt metamorphism
7. **CombineSnowLayers** — merge thin layers (enthalpy-conserving)
8. **DivideSnowLayers** — split thick layers (lake-specific thresholds with `lsadz`)
9. **Unfrozen snow layer removal** — single melted layer, energy correction
10. **Snow melt over unfrozen lake** — absorb snow into warm lake top layer
11. **Water balance closure** — `qflx_qrgwl` residual, runoff
12. **Diagnostics** — snow filter rebuild, ice/liquid sums, top-layer diagnostics

## Key Characteristics

| Aspect | Detail |
|--------|--------|
| Column vs patch | Mixed: column-level snow/soil + patch-level flux partitioning |
| 1 PFT per lake column | Simplifies p2c averaging (direct copy) |
| Snow layer dynamics | `snl` changes within kernel (layer creation/removal/merge/split) |
| Sub-routines | 4 snow hydrology helpers (SnowWater, SnowCompaction, CombineSnowLayers, DivideSnowLayers) |
| Iterative solver | None (pure sequential layer operations) |
| Control flags | `use_firn_percolation_and_compaction=false`, `use_extrasnowlayers=false`, `use_lake_wat_storage=false` |
| Config constants | `lsadz=0.03`, `snow_bd=250.0` |

## Existing ELMxx Lake Infrastructure

Already ported:
- **LakeData.h** — shared data struct (218 lines), used by LakeFluxes
- **LakeFluxesImpl.h** — surface energy balance (467 lines)
- **LakeTemperatureData.h** — temperature data struct (192 lines)
- **LakeTemperatureImpl.h** — Crank-Nicolson diffusion (1006 lines)
- **Constants.h** already has: `NLEVLAK=10`, `NLEVSNO=5`, `NLEVGRND=15`, `NLEVTOT=20`, `ISTDLAK=5`, `TFRZ`, `HFUS`, `DENICE`, `DENH2O`, `CPLIQ`, `CPICE`, `SPVAL`, `SNW_RDS_MIN`
- Lake tests use separate `ELMXX_LAKE_DIAG_BINARY_PATH`

## Design Strategy: Multi-Pass Host Function with Inline Helpers

Given the sequential nature of the algorithm (each step depends on the previous), we use a
**multi-pass host function** pattern (like HydrologyDrainageImpl). The 4 snow sub-routines
become `KOKKOS_INLINE_FUNCTION` helpers called from within the parallel_for body, since they
operate per-column with fixed-bound layer loops (NLEVSNO=5).

### Why inline helpers, not separate kernels?

The snow sub-routines share deep state coupling (`snl`, `dz`, `h2osoi_liq`, `h2osoi_ice`,
`t_soisno`, `z`, `zi`, `snw_rds`, `h2osno`, `snow_depth`). Launching separate parallel_for
kernels for each would require repeated fence + data copy overhead. By inlining them into a
single per-column lambda, all state stays in registers/local memory.

**Exception**: CombineSnowLayers and DivideSnowLayers have complex branching (while loops,
data-dependent layer counts). These can still be `KOKKOS_INLINE_FUNCTION` with fixed-bound
loops since NLEVSNO=5, but if compiler codegen is poor, they can be split into separate passes.

## Algorithm Walkthrough (19 Steps)

### Step 1: Beginning water balance
```
for j = 1..NLEVGRND:
    begwb(c) += h2osoi_ice(c,j) + h2osoi_liq(c,j)
    h2osoi_liq_depth_intg(c) += h2osoi_liq(c,j)
    h2osoi_ice_depth_intg(c) += h2osoi_ice(c,j)
```

### Step 2: Precipitation onto ground (patch loop)
```
for each lake patch p:
    c = pcolumn(p); t = ptopounit(p)
    qflx_prec_grnd(p) = forc_snow(t) + forc_rain(t)
    if do_capsnow(c):
        qflx_snwcp_ice(p) = forc_snow(t); qflx_snwcp_liq(p) = forc_rain(t)
        qflx_snow_grnd(p) = 0; qflx_rain_grnd(p) = 0
    else:
        qflx_snow_grnd(p) = forc_snow(t); qflx_rain_grnd(p) = forc_rain(t)
    qflx_snow_grnd_col(c) = qflx_snow_grnd(p)  [1 pft/col]
    qflx_rain_grnd_col(c) = qflx_rain_grnd(p)
```

### Step 3: Snow accumulation (column loop)
- Compute bifall density from forc_t (Alta relationship)
- `dz_snowf = qflx_snow_grnd_col / bifall`
- Accumulate `snow_depth` and `h2osno`
- New node creation when: `snl==0 && snow_grnd>0 && snow_depth >= 0.01+lsadz`
  - Set `snl=-1`, initialize `dz(c,0)`, `z(c,0)`, `zi(c,-1)`, `t_soisno(c,0)`, `h2osoi_ice(c,0)=h2osno`, `snw_rds(c,0)=SNW_RDS_MIN`
- Existing top-layer update when `snl<0` and no new node

### Step 4: Sublimation and dew (patch loop)
Two branches: has-snow (`snl<0`) vs no-snow
- **Has-snow, evap≥0**: partition into `qflx_sub_snow` (ice) and `qflx_evap_grnd` (liquid), limited by top layer content
- **Has-snow, evap<0**: frost vs dew based on `t_grnd` and `t_soisno(j)` temperatures
- **No-snow, evap≥0**: `qflx_sub_snow = min(evap, h2osno/dtime)`, remainder to `qflx_evap_grnd`
- **No-snow, evap<0**: dew_snow if `t_grnd < TFRZ-0.1`, else dew_grnd
- Update h2osno and snow_depth for no-snow case

### Step 5: Patch→column averages
```
qflx_evap_tot_col(c) = qflx_evap_tot(p)  [1 pft/col]
qflx_evap_grnd_col(c) = qflx_evap_grnd(p)
... (6 more fields)
```

### Step 6: Snow branch + frac_sno_eff
```
// No filter arrays needed — use inline conditional (snl < 0)
frac_sno_eff(c) = (h2osno > 0) ? 1.0 : 0.0
```

### Step 7: SnowWater
Per snow-column: update top-layer ice/liq from sublimation/dew, fix negative liquid (propagate deficit downward), compute porosity and effective porosity, drain liquid through layers (irreducible saturation), adjust layer thickness, compute outflow to soil.

### Step 8: Soil saturation maintenance
```
for j = 1..NLEVSOI:
    h2osoi_vol = liq/(dz*DENH2O) + ice/(dz*DENICE)
    if vol < watsat: liq = (watsat*dz - ice/DENICE)*DENH2O   [fill pore space]
    elif liq > watsat*DENH2O*dz: liq = watsat*DENH2O*dz      [cap excess]
```

### Step 9: SnowCompaction
Per snow layer (top to bottom): compute destructive metamorphism (temperature-dependent), overburden compaction (burden accumulation), melt compaction. Apply `dz *= (1 + pdzdtc*dtime)` with minimum thickness floor.

### Step 10: CombineSnowLayers
Phase 1: Remove layers with negligible ice (≤0.01 kg/m²). Shift layers or transfer to soil.
Phase 2: Merge thin layers (thickness < `dzmin+lsadz` or density < 50 kg/m³) using enthalpy-conserving `combo()`.
Reset z/zi after merge.

### Step 11: DivideSnowLayers (lake-specific)
Copy to 1-based working arrays. Per-column cascade:
- 1 layer → split if >0.03+2*lsadz
- 2+ layers → trim layer 1 to 0.02+lsadz, combine excess with layer 2
- 3+ layers → trim layer 2 to 0.05+lsadz
- 4+ layers → trim layer 3 to 0.11+lsadz
- 5 layers → trim layer 4 to 0.23+lsadz
Copy back and reset z/zi.

### Step 12: Remove single unfrozen snow layer
If `snl==-1` and `h2osoi_ice(c,0)==0`: release heat to sensible flux, zero snow.

### Step 13: Snow melt over unfrozen lake
If `t_lake(c,1) > TFRZ` and `lake_icefrac(c,1)==0` and `snl<0`:
Sum snow ice mass and heat deficit → if lake can absorb all heat:
  Remove snow, update t_lake or freeze part of lake top.

### Step 14: Zero empty snow layers
For snow columns, zero all layers above the active pack (j ≤ snl).

### Step 15: (Fortran filter rebuild — not needed in ELMxx)

### Step 16: Snow diagnostic sums
Accumulate `snowice` and `snowliq` over active snow layers.

### Step 17: Ending water balance
```
endwb = h2osno + sum(h2osoi_ice+h2osoi_liq, j=1..NLEVGRND)
h2osoi_vol recomputed
```

### Step 18: Water balance closure
```
qflx_qrgwl = forc_rain + forc_snow - qflx_evap_tot - qflx_snwcp_ice - (endwb-begwb)/dtime + qflx_floodg
qflx_floodc = qflx_floodg
qflx_runoff = qflx_drain + qflx_qrgwl
qflx_surf = 0; qflx_drain = 0; qflx_infl = 0  [lakes]
```

### Step 19: Top-layer diagnostics
Snow columns: `h2osno_top = ice(jtop) + liq(jtop)`
No-snow columns: zero h2osno_top, set snot_top/dTdz_top/snw_rds_top/sno_liq_top = SPVAL

## Data Structure: LakeHydrologyData.h

### Config scalars
| Field | Type | Value | Description |
|-------|------|-------|-------------|
| dtime | double | 1800.0 | Timestep [s] |
| lsadz | double | 0.03 | Lake snow depth additive offset [m] |
| snow_bd | double | 250.0 | Assumed snow bulk density [kg/m³] |
| use_firn | bool | false | Firn percolation and compaction flag |
| use_lake_wat_storage | bool | false | Lake water storage flag |

### Dimensions
| Field | Type | Description |
|-------|------|-------------|
| numCols | int | Number of lake columns |
| numPatches | int | Number of lake patches |
| numTopounits | int | Number of topounits |
| numGridcells | int | Number of gridcells |

> **Note**: Like urban columns, lakes use **separate memory** — views are sized
> to lake-only entities. No `filter_lakec`/`filter_lakep` arrays are needed.
> `parallel_for` loops iterate directly over `0..numCols-1` / `0..numPatches-1`.
> The only "filter" remaining is the intra-kernel snow branch (`snl < 0` vs `snl >= 0`),
> handled as a conditional inside the per-column lambda.

### Mapping arrays (0-based)
| Field | Type | Description |
|-------|------|-------------|
| patchColumn | 1DI4 | patch → column |
| patchTopounit | 1DI4 | patch → topounit |
| colTopounit | 1DI4 | column → topounit |
| colGridcell | 1DI4 | column → gridcell |

### Column-level 1D inputs
| Field | Type | Units | F90 variable |
|-------|------|-------|-------------|
| snl | 1DI4 | - | col_pp%snl (≤0) |
| do_capsnow | 1DI4 | 0/1 | col_ws%do_capsnow |
| h2osno | 1DReal | mm | col_ws%h2osno |
| snow_depth | 1DReal | m | col_ws%snow_depth |
| t_grnd | 1DReal | K | col_es%t_grnd |
| begwb | 1DReal | kg/m² | col_ws%begwb |
| h2osoi_liq_depth_intg | 1DReal | kg/m² | col_ws%h2osoi_liq_depth_intg |
| h2osoi_ice_depth_intg | 1DReal | kg/m² | col_ws%h2osoi_ice_depth_intg |
| qflx_snomelt | 1DReal | mm/s | col_wf%qflx_snomelt |
| qflx_snow_melt | 1DReal | mm/s | col_wf%qflx_snow_melt |
| eflx_snomelt | 1DReal | W/m² | col_ef%eflx_snomelt |

### Column-level 2D inputs
| Field | Dims | Units | F90 variable |
|-------|------|-------|-------------|
| dz | (nc, NLEVTOT) | m | col_pp%dz |
| z | (nc, NLEVTOT) | m | col_pp%z |
| zi | (nc, NLEVTOT+1) | m | col_pp%zi |
| h2osoi_liq | (nc, NLEVTOT) | kg/m² | col_ws%h2osoi_liq |
| h2osoi_ice | (nc, NLEVTOT) | kg/m² | col_ws%h2osoi_ice |
| t_soisno | (nc, NLEVTOT) | K | col_es%t_soisno |
| frac_iceold | (nc, NLEVTOT) | - | col_ws%frac_iceold |
| snw_rds | (nc, NLEVSNO) | µm | col_ws%snw_rds |
| watsat | (nc, NLEVGRND) | m³/m³ | soilstate_vars%watsat_col |
| dz_lake | (nc, NLEVLAK) | m | col_pp%dz_lake |
| t_lake | (nc, NLEVLAK) | K | col_es%t_lake |
| lake_icefrac | (nc, NLEVLAK) | - | lakestate_vars%lake_icefrac_col |
| imelt | (nc, NLEVTOT) | int | col_ef%imelt |

### Topounit-level forcing
| Field | Type | Units |
|-------|------|-------|
| forc_rain | 1DReal | mm/s |
| forc_snow | 1DReal | mm/s |
| forc_t | 1DReal | K |

### Gridcell-level
| Field | Type | Units |
|-------|------|-------|
| qflx_floodg | 1DReal | mm/s |

### Patch-level inputs
| Field | Type | Units |
|-------|------|-------|
| qflx_evap_soi | 1DReal | mm/s |
| qflx_evap_tot | 1DReal | mm/s |
| eflx_sh_tot | 1DReal | W/m² |
| eflx_sh_grnd | 1DReal | W/m² |
| eflx_soil_grnd | 1DReal | W/m² |
| eflx_gnet | 1DReal | W/m² |

### Column-level 1D outputs
| Field | Type | Units |
|-------|------|-------|
| endwb | 1DReal | kg/m² |
| qflx_qrgwl | 1DReal | mm/s |
| qflx_runoff | 1DReal | mm/s |
| qflx_surf | 1DReal | mm/s |
| qflx_drain | 1DReal | mm/s |
| qflx_top_soil | 1DReal | mm/s |
| qflx_sl_top_soil | 1DReal | mm/s |
| qflx_floodc | 1DReal | mm/s |
| qflx_infl | 1DReal | mm/s |
| snowice | 1DReal | kg/m² |
| snowliq | 1DReal | kg/m² |
| h2osno_top | 1DReal | kg |
| frac_sno_eff | 1DReal | - |
| snot_top | 1DReal | K or SPVAL |
| dTdz_top | 1DReal | K/m or SPVAL |
| snw_rds_top | 1DReal | µm or SPVAL |
| sno_liq_top | 1DReal | frac or SPVAL |

### Column-level 2D outputs (mutated in-place)
| Field | Dims | Notes |
|-------|------|-------|
| h2osoi_liq | (nc, NLEVTOT) | Updated by SnowWater, saturation, combine/divide |
| h2osoi_ice | (nc, NLEVTOT) | Updated by all snow steps |
| h2osoi_vol | (nc, NLEVGRND) | Recomputed |
| dz | (nc, NLEVTOT) | Updated by compaction, combine/divide |
| z | (nc, NLEVTOT) | Updated by combine/divide |
| zi | (nc, NLEVTOT+1) | Updated by combine/divide |
| t_soisno | (nc, NLEVTOT) | Modified by combine, unfrozen removal |
| snw_rds | (nc, NLEVSNO) | Modified by combine/divide |
| t_lake | (nc, NLEVLAK) | Modified by unfrozen-lake snow melt |
| lake_icefrac | (nc, NLEVLAK) | Modified by unfrozen-lake snow melt |
| snl (int) | (nc,) | Modified by layer creation/removal/combine/divide |
| h2osno | (nc,) | Modified throughout |
| snow_depth | (nc,) | Modified throughout |
| begwb | (nc,) | Soil water added in Step 1 |

### Patch-level outputs
| Field | Type | Units |
|-------|------|-------|
| qflx_prec_grnd | 1DReal | mm/s |
| qflx_snow_grnd_patch | 1DReal | mm/s |
| qflx_rain_grnd | 1DReal | mm/s |
| qflx_evap_grnd | 1DReal | mm/s |
| qflx_sub_snow | 1DReal | mm/s |
| qflx_dew_snow | 1DReal | mm/s |
| qflx_dew_grnd | 1DReal | mm/s |
| qflx_snwcp_ice | 1DReal | mm/s |
| qflx_snwcp_liq | 1DReal | mm/s |
| eflx_sh_tot | 1DReal | W/m² (modified by unfrozen layer removal) |
| eflx_sh_grnd | 1DReal | W/m² |
| eflx_soil_grnd | 1DReal | W/m² |
| eflx_gnet | 1DReal | W/m² |
| eflx_grnd_lake | 1DReal | W/m² |

> **Note**: The Fortran `filter_shlakesnowc`/`filter_shlakenosnowc` output filters
> are not needed in ELMxx. Since all columns are lake columns and we iterate
> directly over `0..numCols-1`, the snow vs no-snow distinction is just a
> conditional branch (`snl < 0`) inside the per-column lambda.

## Kernel Structure: LakeHydrologyImpl.h

### Option A: Single-Column Inline (Recommended)

```cpp
namespace ELMXX {

// Snow hydrology inline helpers (called from within parallel_for body)
KOKKOS_INLINE_FUNCTION
void combo(double dz1, double wliq1, double wice1, double t1,
           double dz2, double wliq2, double wice2, double t2,
           double &dzc, double &wliqc, double &wicec, double &tc);

KOKKOS_INLINE_FUNCTION
void snowwater_column(int c, LakeHydrologyData &d);

KOKKOS_INLINE_FUNCTION
void snowcompaction_column(int c, LakeHydrologyData &d);

KOKKOS_INLINE_FUNCTION
void combinesnowlayers_column(int c, LakeHydrologyData &d);

KOKKOS_INLINE_FUNCTION
void dividesnowlayers_column(int c, LakeHydrologyData &d);

static void LakeHydrology(LakeHydrologyData &d) {
  const int nc = d.numCols;
  const int np = d.numPatches;

  // Note: Lakes use separate memory (like urban). All views are sized to
  // lake-only entities. No filter indirection needed — loop directly
  // over 0..nc-1 / 0..np-1.

  // Pass 1: begwb soil accumulation (column loop)
  Kokkos::parallel_for("LakeHydro_begwb", nc, KOKKOS_LAMBDA(const int c) {
    for (int j = NLEVSNO; j < NLEVTOT; ++j) {
      d.begwb(c) += d.h2osoi_ice(c, j) + d.h2osoi_liq(c, j);
      // + depth integrals
    }
  });
  Kokkos::fence();

  // Pass 2: Precipitation (patch loop)
  Kokkos::parallel_for("LakeHydro_precip", np, KOKKOS_LAMBDA(const int p) {
    // ... partition rain/snow, capsnow, populate col averages ...
  });
  Kokkos::fence();

  // Pass 3: Snow accumulation + sublimation/dew + column averaging (per-column)
  Kokkos::parallel_for("LakeHydro_snow_accum", nc, KOKKOS_LAMBDA(const int c) {
    // Step 3: bifall, snow depth, new node
    // Step 4: sublimation/dew (inline patch loop — 1 pft/col)
    // Step 5: column averages
  });
  Kokkos::fence();

  // Pass 4: Snow dynamics (per-column, inline sub-routines)
  // This is the main snow physics pass
  Kokkos::parallel_for("LakeHydro_snow_physics", nc, KOKKOS_LAMBDA(const int c) {
    if (d.snl(c) < 0 || d.h2osno(c) > 0.0) {
      // Step 6: frac_sno_eff
      // Step 7: snowwater_column(c, d)
    }
    // Step 8: soil saturation maintenance
    // Step 9: snowcompaction_column(c, d) if snl<0
    // Step 10: combinesnowlayers_column(c, d) if snl<0
    // Step 11: dividesnowlayers_column(c, d) if snl<0
  });
  Kokkos::fence();

  // Pass 5: Post-snow cleanup (per-column)
  Kokkos::parallel_for("LakeHydro_cleanup", nc, KOKKOS_LAMBDA(const int c) {
    // Step 12: unfrozen single layer removal
    // Step 13: snow melt over unfrozen lake
    // Step 14: zero empty snow layers
    // Step 16: snow diagnostic sums
  });
  Kokkos::fence();

  // Pass 6: Water balance + diagnostics (per-column + patch)
  Kokkos::parallel_for("LakeHydro_waterbal", nc, KOKKOS_LAMBDA(const int c) {
    // Step 17: endwb
    // Step 18: qflx_qrgwl, qflx_runoff
    // Step 19: top-layer diagnostics
  });
}

} // namespace ELMXX
```

### Option B: Multi-Pass with Separate Kernels

If the single-column approach causes register pressure or code-size issues on GPU,
the snow sub-routines can be pulled out into separate `parallel_for` passes. Each
pass still iterates over `0..numCols-1` with an inline `if (snl < 0)` guard.

**Recommendation**: Start with Option A. The fixed-bound inner loops (NLEVSNO=5) keep
register usage manageable. Profile and switch to Option B only if needed.

## Snow Hydrology Helper Functions

### `combo()` — Enthalpy-Conserving Layer Combination
```cpp
KOKKOS_INLINE_FUNCTION
void combo(double dz1, double wliq1, double wice1, double t1,
           double dz2, double wliq2, double wice2, double t2,
           double &dzc, double &wliqc, double &wicec, double &tc) {
  dzc = dz1 + dz2;
  wicec = wice1 + wice2;
  wliqc = wliq1 + wliq2;
  double h1 = (CPICE*wice1 + CPLIQ*wliq1)*(t1-TFRZ) + HFUS*wliq1;
  double h2 = (CPICE*wice2 + CPLIQ*wliq2)*(t2-TFRZ) + HFUS*wliq2;
  double hc = h1 + h2;
  double denom = CPICE*wicec + CPLIQ*wliqc;
  tc = (denom > 0.0) ? TFRZ + (hc - HFUS*wliqc)/denom : TFRZ;
}
```

### Snow Compaction Constants
```cpp
constexpr double WIMP = 0.05;   // water impermeable porosity threshold
constexpr double SSI  = 0.033;  // irreducible water saturation
constexpr double SC2  = 23.0e-3;
constexpr double SC3  = 2.777e-6;
constexpr double SC4  = 0.04;
constexpr double SC5  = 2.0;
constexpr double SDM  = 100.0;
constexpr double ETA0 = 9.0e5;
constexpr double DZMIN[5] = {0.010, 0.015, 0.025, 0.055, 0.115};
```

## Diagnostic Labels (Fortran)

Already instrumented in `LakeHydrologyMod.F90`:

### Inputs (`lakehydro_in:*`)

| Label | Type | Dims |
|-------|------|------|
| ~~filter_lakec~~ | ~~int1d~~ | ~~not needed — separate memory~~ |
| ~~filter_lakep~~ | ~~int1d~~ | ~~not needed — separate memory~~ |
| patch_column, patch_topounit, patch_gridcell | int1d | (np) |
| col_topounit, col_gridcell | int1d | (nc) |
| forc_rain, forc_snow, forc_t | 1d | (ntopo) |
| qflx_floodg | 1d | (ng) |
| watsat | 2d | (nc, NLEVGRND) |
| dz_lake | 2d | (nc, NLEVLAK) |
| dz, z, zi | 2d | (nc, NLAY) / (nc, NLAY+1) |
| snl | int1d | (nc) |
| h2osoi_liq, h2osoi_ice | 2d | (nc, NLAY) |
| h2osno, snow_depth | 1d | (nc) |
| do_capsnow | int1d | (nc) |
| frac_iceold | 2d | (nc, NLAY) |
| snw_rds | 2d | (nc, NLEVSNO) |
| h2osoi_liq_depth_intg, h2osoi_ice_depth_intg | 1d | (nc) |
| begwb | 1d | (nc) |
| t_soisno | 2d | (nc, NLAY) |
| t_grnd | 1d | (nc) |
| t_lake | 2d | (nc, NLEVLAK) |
| lake_icefrac | 2d | (nc, NLEVLAK) |
| eflx_sh_tot, eflx_sh_grnd, eflx_soil_grnd, eflx_gnet | 1d | (np) |
| qflx_evap_soi, qflx_evap_tot | 1d | (np) |
| qflx_snomelt, qflx_snow_melt, eflx_snomelt | 1d | (nc) |
| imelt | 2d | (nc, NLAY) |

### Outputs (`lakehydro_out:*`)

| Label | Type | Dims |
|-------|------|------|
| h2osoi_liq, h2osoi_ice | 2d | (nc, NLAY) |
| h2osoi_vol | 2d | (nc, NLEVGRND) |
| h2osno, snow_depth | 1d | (nc) |
| snl | int1d | (nc) |
| dz, z, zi | 2d | (nc, NLAY) / (nc, NLAY+1) |
| snw_rds | 2d | (nc, NLEVSNO) |
| frac_sno_eff | 1d | (nc) |
| frac_iceold | 2d | (nc, NLAY) |
| begwb, endwb | 1d | (nc) |
| qflx_snomelt, qflx_snow_melt, eflx_snomelt | 1d | (nc) |
| qflx_qrgwl, qflx_runoff, qflx_surf, qflx_drain | 1d | (nc) |
| qflx_top_soil, qflx_sl_top_soil, qflx_floodc, qflx_infl | 1d | (nc) |
| snowice, snowliq, h2osno_top | 1d | (nc) |
| qflx_prec_grnd, qflx_snow_grnd_patch, qflx_rain_grnd | 1d | (np) |
| qflx_evap_grnd, qflx_sub_snow, qflx_dew_snow, qflx_dew_grnd | 1d | (np) |
| qflx_snwcp_ice, qflx_snwcp_liq | 1d | (np) |
| eflx_sh_tot, eflx_sh_grnd, eflx_soil_grnd, eflx_gnet, eflx_grnd_lake | 1d | (np) |
| lake_icefrac | 2d | (nc, NLEVLAK) |
| t_lake | 2d | (nc, NLEVLAK) |
| t_soisno | 2d | (nc, NLAY) |
| snot_top, dTdz_top, snw_rds_top, sno_liq_top | 1d | (nc) |
| ~~filter_shlakesnowc~~ | ~~int1d~~ | ~~not needed — inline conditional~~ |
| ~~filter_shlakenosnowc~~ | ~~int1d~~ | ~~not needed — inline conditional~~ |

## Validation Test: test_lakehydro_val.cpp

### Test strategy

1. Load `ELMXX_LAKE_DIAG_BINARY_PATH` diagnostic binary
2. Read `lakehydro_in:*` inputs for each test timestep
3. Populate `LakeHydrologyData` struct
4. Call `LakeHydrology(data)`
5. Compare all outputs against `lakehydro_out:*`:
   - 1D scalars (1e-12 rtol, 1e-10 atol floor for near-zero fields)
   - 2D arrays (skip inactive snow layers)
   - Integer outputs (snl: exact match)
   - SPVAL outputs (snot_top etc.: check exact SPVAL for no-snow columns)
   - No filter arrays to validate (ELMxx uses separate memory, no filters)

### Test timesteps
10, 50, 100, 200 (matching existing lake test pattern)

### Error handling
Skip gracefully if `lakehydro_in:h2osno` not found (Fortran rebuild required).

## Files to Create/Modify

| File | Action | Lines (est.) |
|------|--------|-------------:|
| `include/private/LakeHydrologyData.h` | Create | ~200 |
| `include/private/LakeHydrologyImpl.h` | Create | ~600-800 |
| `tests/validation/test_lakehydro_val.cpp` | Create | ~350 |
| `tests/validation/CMakeLists.txt` | Modify | +1 test |
| `doc/porting_plan.md` | Modify | +section |

## Subtask Breakdown

| # | Task | Description | Est. LOC |
|---|------|-------------|---------|
| 1 | `LakeHydrologyData.h` | Data struct with all views listed above | ~200 |
| 2 | `combo()` + snow constants | Inline helper + constexpr constants | ~30 |
| 3 | `snowwater_column()` | Per-column SnowWater (sublimation, flow, outflow) | ~100 |
| 4 | `snowcompaction_column()` | Per-column compaction (3 mechanisms) | ~60 |
| 5 | `combinesnowlayers_column()` | Per-column layer merge (2 phases) | ~120 |
| 6 | `dividesnowlayers_column()` | Per-column layer split (lake thresholds) | ~120 |
| 7 | `LakeHydrology()` host function | 6-pass multi-step driver | ~200 |
| 8 | `test_lakehydro_val.cpp` | Validation test (4 timesteps) | ~350 |
| 9 | CMakeLists.txt update | Add test_lakehydro_val to LAKE_VAL_TESTS | +1 line |
| 10 | Build, test, commit | Verify 28+ tests pass | - |

## Complexity Assessment

| Aspect | Rating | Notes |
|--------|--------|-------|
| Algorithm complexity | **High** | Snow layer dynamics (create/remove/combine/divide) with data-dependent branching |
| Lines of code | **High** | ~800 kernel + ~200 data + ~350 test |
| New concepts | **Medium** | Inline snow sub-routines, dynamic `snl` mutation, `combo()` enthalpy conservation |
| Validation complexity | **High** | ~50 output fields including 2D, integer, SPVAL, and filter arrays |
| Risk | **Medium** | Layer combine/divide has complex branching; off-by-one errors possible with Fortran 1-based → C++ 0-based indexing |
| Reusability | **Low** | Snow sub-routines are lake-specific due to `lsadz`; standard-column snow hydrology (non-lake) would need separate porting |

## Key Risks and Mitigations

| Risk | Mitigation |
|------|-----------|
| Fortran 1-based → C++ 0-based layer indexing | ELMpy uses 0-based throughout; translate from ELMpy, cross-reference Fortran |
| `snl` mutation mid-kernel | All mutations happen within single parallel_for body (per-column), so no race conditions |
| CombineSnowLayers while-loop | Fixed NLEVSNO=5 bound means maximum 5 iterations; can use for-with-break |
| DivideSnowLayers cascade | Only 5 cases (msno 1→5); each is a simple if-block |
| Register pressure on GPU | NLEVSNO=5 layer arrays are small (~40 doubles); should fit in registers |
| SPVAL comparison | Use exact equality for SPVAL (1e36) sentinel values |

## Dependencies

- **Already ported**: LakeFluxes, LakeTemperature (provide energy fluxes and temperatures)
- **Constants**: All needed constants already in Constants.h
- **LakeCon**: Only `lsadz=0.03` needed; add to data struct or define as constexpr
- **Aerosol tracking**: Skipped (zeroed in Fortran for fresh snow; not needed for validation)
- **SnowHydrologyMod**: Lake-specific inline versions; no need to port the full module

## Estimated Effort

**2-3 sessions** — This is the largest remaining kernel. The snow layer dynamics sub-routines
(CombineSnowLayers and DivideSnowLayers) involve the most intricate branching. A phased
approach (implement + test snow helpers individually before integrating) is recommended.

Suggested session breakdown:
1. Session 1: Data struct + Steps 1-8 (precip, snow accum, sublimation, SnowWater, soil sat)
2. Session 2: Steps 9-11 (SnowCompaction, Combine, Divide) + Steps 12-19 (cleanup, water balance)
3. Session 3: Validation test, build, debug, commit
