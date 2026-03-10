# ELMxx C API Audit: 8 Unimplemented Physics Kernels

## Summary

Eight physics kernels have complete C++ implementations (Data structs + Impl headers + validation tests) but **zero** C API coverage in `ELMxx.h` / `ELMxx.cpp` / `driver.cpp`. This document specifies the exact Set/Get/Compute functions needed for each kernel, following the established patterns.

**Kernels audited:**

| # | Kernel | Data Level | Data Struct | Kernel Function Signature |
|---|--------|-----------|-------------|--------------------------|
| 1 | SoilTemperature | column | `SoilTemperatureData(nc, dtime)` | `SoilTemperatureNonUrban(int c, const SoilTemperatureData &d)` |
| 2 | SoilFluxes | column + patch + landunit | `SoilFluxesData(nc, np, nlun, nfc, nfp, dtime)` | `SoilFluxes(SoilFluxesData &d)` |
| 3 | SurfRunInfil | column + gridcell | `SurfRunInfilData(nc, ng, nfc_h, nfc_u, dtime)` | `SurfRunInfil(SurfRunInfilData &d)` |
| 4 | RootWaterUpdate | column + patch | `RootWaterUpdateData(nc, np, nfc)` | `RootWaterUpdate(RootWaterUpdateData &d)` |
| 5 | HydrologyDrainage | column + topounit + gridcell | `HydrologyDrainageData(nc, nt, ng, nfc, dtime)` | `HydrologyDrainage(HydrologyDrainageData &d)` |
| 6 | LakeFluxes | column + patch + topounit + gridcell | `LakeData(nCols, nPatches, nTopo, nGrid)` | `LakeFluxesPatch(int p, const LakeData &lake)` |
| 7 | LakeTemperature | column + patch | `LakeTemperatureData(nCols, nPatches)` | `LakeTemperatureColumn(int c, int p, const LakeTemperatureData &d)` |
| 8 | LakeHydrology | column + patch + topounit + gridcell | `LakeHydrologyData(nCols, nPatches, nTopo, nGrid)` | `LakeHydrology(LakeHydrologyData &d)` |

**Constants (from `Constants.h`):**
- `NLEVSNO = 5`, `NLEVGRND = 15`, `NLEVTOT = 20`, `NLEVTOT_P1 = 21` (SoilTemp only), `NLEVSOI = 10`
- `NLEVLAK = 10`, `NLEVURB = 5`, `NUMRAD = 2`, `NLEVSNO+1 = 6`

---

## Existing C API Patterns (from `ELMxx.h` / `ELMxx.cpp`)

### Pattern 1: 1D double setter
```c
// Header (ELMxx.h)
void ELMxxSetSnl(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
void ELMxxSetFracSnoEff(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

// Implementation (ELMxx.cpp)
void ELMxxSetFracSnoEff(ELMxxType elm, const double *values, int length,
                         ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.frac_sno_eff, values, length, status);
}
```

### Pattern 2: 2D double setter
```c
// Header
void ELMxxSetAlbgrd(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);

// Implementation
void ELMxxSetAlbgrd(ELMxxType elm, const double *values, const int size[2],
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->naturalCol.albgrd, values, size, status);
}
```

### Pattern 3: 1D getter
```c
// Header
void ELMxxGetFsa(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);

// Implementation
void ELMxxGetFsa(ELMxxType elm, double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.fsa, values, length, status);
}
```

### Pattern 4: Compute with dtime
```c
// Header
void ELMxxComputeCanopyHydrology(ELMxxType elm, double dtime, ELMxxErrorCode *status);

// Implementation
void ELMxxComputeCanopyHydrology(ELMxxType elm, double dtime,
                                 ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  if (dtime <= 0.0) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    ELMXX::ComputeCanopyHydrology(*elm, dtime);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}
```

### Pattern 5: Compute without dtime
```c
void ELMxxComputeSurfaceRadiation(ELMxxType elm, ELMxxErrorCode *status);
```

---

## Kernel 1: SoilTemperature

**Data struct:** `SoilTemperatureData` — column-level only
**Kernel call:** `SoilTemperatureNonUrban(int c, const SoilTemperatureData &d)` per column via `Kokkos::parallel_for`
**Has dtime:** Yes (stored in struct, `dtime` parameter)
**Special:** Uses 21-layer layout (`NLEVTOT_P1 = NLEVSNO + 1 + NLEVGRND`), where index 5 is the standing-surface-water (SSW) slot. Also has urban-specific fields (`t_building`, `thk_urban`, `cv_urban`).

### Set Functions (Inputs)

| C API Name | Type | Dim | Struct Field | Notes |
|-----------|------|-----|-------------|-------|
| `ELMxxSetSoilTempSnl` | `const int*`, `int length` | (nc) | `snl` | snow layer count ≤ 0 |
| `ELMxxSetSoilTempColItype` | `const int*`, `int length` | (nc) | `col_itype` | column type code |
| `ELMxxSetSoilTempColIsSoil` | `const int*`, `int length` | (nc) | `col_is_soil` | bool as int |
| `ELMxxSetSoilTempColIsCrop` | `const int*`, `int length` | (nc) | `col_is_crop` | bool as int |
| `ELMxxSetSoilTempLunItype` | `const int*`, `int length` | (nc) | `lun_itype` | landunit type |
| `ELMxxSetSoilTempNlevbed` | `const int*`, `int length` | (nc) | `nlevbed` | layers to bedrock |
| `ELMxxSetSoilTempTH2osfc` | `const double*`, `int length` | (nc) | `t_h2osfc` | SSW temperature [K] |
| `ELMxxSetSoilTempH2osfc` | `const double*`, `int length` | (nc) | `h2osfc` | standing water [mm] |
| `ELMxxSetSoilTempDzH2osfc` | `const double*`, `int length` | (nc) | `dz_h2osfc` | SSW thickness [m] |
| `ELMxxSetSoilTempFracSnoEff` | `const double*`, `int length` | (nc) | `frac_sno_eff` | |
| `ELMxxSetSoilTempFracH2osfc` | `const double*`, `int length` | (nc) | `frac_h2osfc` | |
| `ELMxxSetSoilTempH2osno` | `const double*`, `int length` | (nc) | `h2osno` | snow water equiv [mm] |
| `ELMxxSetSoilTempHsSoil` | `const double*`, `int length` | (nc) | `hs_soil` | soil heat flux |
| `ELMxxSetSoilTempHsTopSnow` | `const double*`, `int length` | (nc) | `hs_top_snow` | snow heat flux |
| `ELMxxSetSoilTempHsH2osfc` | `const double*`, `int length` | (nc) | `hs_h2osfc` | SSW heat flux |
| `ELMxxSetSoilTempDhsdT` | `const double*`, `int length` | (nc) | `dhsdT` | d(hs)/dT |
| `ELMxxSetSoilTempEflxBot` | `const double*`, `int length` | (nc) | `eflx_bot` | bottom heat flux |
| `ELMxxSetSoilTempTBuilding` | `const double*`, `int length` | (nc) | `t_building` | urban building T [K] |
| `ELMxxSetSoilTempDz` | `const double*`, `const int size[2]` | (nc, 21) | `dz` | 2D NLEVTOT_P1 |
| `ELMxxSetSoilTempZ` | `const double*`, `const int size[2]` | (nc, 21) | `z` | 2D |
| `ELMxxSetSoilTempZi` | `const double*`, `const int size[2]` | (nc, 22) | `zi` | 2D NLEVTOT_P1+1 |
| `ELMxxSetSoilTempTSoisno` | `const double*`, `const int size[2]` | (nc, 21) | `t_soisno` | 2D temperature |
| `ELMxxSetSoilTempH2osoiLiq` | `const double*`, `const int size[2]` | (nc, 21) | `h2osoi_liq` | 2D liquid |
| `ELMxxSetSoilTempH2osoiIce` | `const double*`, `const int size[2]` | (nc, 21) | `h2osoi_ice` | 2D ice |
| `ELMxxSetSoilTempWatsat` | `const double*`, `const int size[2]` | (nc, 15) | `watsat` | 2D NLEVGRND |
| `ELMxxSetSoilTempTkmg` | `const double*`, `const int size[2]` | (nc, 15) | `tkmg` | 2D |
| `ELMxxSetSoilTempTkdry` | `const double*`, `const int size[2]` | (nc, 15) | `tkdry` | 2D |
| `ELMxxSetSoilTempTksatu` | `const double*`, `const int size[2]` | (nc, 15) | `tksatu` | 2D |
| `ELMxxSetSoilTempCsol` | `const double*`, `const int size[2]` | (nc, 15) | `csol` | 2D |
| `ELMxxSetSoilTempSucsat` | `const double*`, `const int size[2]` | (nc, 15) | `sucsat` | 2D |
| `ELMxxSetSoilTempBsw` | `const double*`, `const int size[2]` | (nc, 15) | `bsw` | 2D |
| `ELMxxSetSoilTempSabgLyr` | `const double*`, `const int size[2]` | (nc, 21) | `sabg_lyr` | 2D solar by layer |
| `ELMxxSetSoilTempThkUrban` | `const double*`, `const int size[2]` | (nc, 5) | `thk_urban` | 2D NLEVURB |
| `ELMxxSetSoilTempCvUrban` | `const double*`, `const int size[2]` | (nc, 5) | `cv_urban` | 2D NLEVURB |

**Total Set functions: 32** (18 × 1D + 14 × 2D)

### Get Functions (Outputs)

| C API Name | Type | Dim | Struct Field | Notes |
|-----------|------|-----|-------------|-------|
| `ELMxxGetSoilTempTSoisnoOut` | `double*`, `const int size[2]` | (nc, 21) | `t_soisno_out` | 2D |
| `ELMxxGetSoilTempTH2osfcOut` | `double*`, `int length` | (nc) | `t_h2osfc_out` | 1D |
| `ELMxxGetSoilTempH2osoiLiqOut` | `double*`, `const int size[2]` | (nc, 21) | `h2osoi_liq_out` | 2D |
| `ELMxxGetSoilTempH2osoiIceOut` | `double*`, `const int size[2]` | (nc, 21) | `h2osoi_ice_out` | 2D |
| `ELMxxGetSoilTempXmf` | `double*`, `int length` | (nc) | `xmf` | 1D |
| `ELMxxGetSoilTempTGrndOut` | `double*`, `int length` | (nc) | `t_grnd_out` | 1D |
| `ELMxxGetSoilTempEflxBuildingHeat` | `double*`, `int length` | (nc) | `eflx_building_heat` | 1D |
| `ELMxxGetSoilTempFactOut` | `double*`, `const int size[2]` | (nc, 21) | `fact_out` | 2D diagnostic |
| `ELMxxGetSoilTempFnOut` | `double*`, `const int size[2]` | (nc, 21) | `fn_out` | 2D diagnostic |

**Total Get functions: 9** (3 × 1D + 6 × 2D)

### Compute Function

```c
void ELMxxComputeSoilTemperature(ELMxxType elm, double dtime, ELMxxErrorCode *status);
```

---

## Kernel 2: SoilFluxes

**Data struct:** `SoilFluxesData` — column + patch + landunit
**Kernel call:** `SoilFluxes(SoilFluxesData &d)` — filter-driven, operates on both filters internally
**Has dtime:** Yes (stored in struct)
**Special:** First dual-level kernel (column + patch). Uses 20-layer layout (`NLEVTOT`). Needs column-to-patch index maps (`col_pfti`, `col_npfts`). Uses `filter_nolakec` and `filter_nolakep`. Has in/out fields modified in-place.

### Set Functions (Inputs)

**Column-level 1D (int):**

| C API Name | Struct Field | Notes |
|-----------|-------------|-------|
| `ELMxxSetSoilFluxSnl` | `snl` | |
| `ELMxxSetSoilFluxColItype` | `col_itype` | |
| `ELMxxSetSoilFluxDoCapsnow` | `do_capsnow` | bool as int |
| `ELMxxSetSoilFluxColNpfts` | `col_npfts` | patches per column |
| `ELMxxSetSoilFluxColPfti` | `col_pfti` | first patch index (0-based) |

**Column-level 1D (double):**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetSoilFluxFracSnoEff` | `frac_sno_eff` |
| `ELMxxSetSoilFluxFracSno` | `frac_sno` |
| `ELMxxSetSoilFluxFracH2osfc` | `frac_h2osfc` |
| `ELMxxSetSoilFluxH2osfc` | `h2osfc` |
| `ELMxxSetSoilFluxTGrnd` | `t_grnd` |
| `ELMxxSetSoilFluxTH2osfc` | `t_h2osfc` |
| `ELMxxSetSoilFluxTH2osfcBef` | `t_h2osfc_bef` |
| `ELMxxSetSoilFluxEmg` | `emg` |
| `ELMxxSetSoilFluxHtvp` | `htvp` |
| `ELMxxSetSoilFluxXmf` | `xmf` |
| `ELMxxSetSoilFluxXmfH2osfc` | `xmf_h2osfc` |
| `ELMxxSetSoilFluxCH2osfc` | `c_h2osfc` |
| `ELMxxSetSoilFluxEflxBuildingHeat` | `eflx_building_heat` |
| `ELMxxSetSoilFluxEflxH2osfcToSnow` | `eflx_h2osfc_to_snow` |
| `ELMxxSetSoilFluxForcLwrad` | `forc_lwrad` |

**Column-level 2D (double):**

| C API Name | Struct Field | Dim2 |
|-----------|-------------|------|
| `ELMxxSetSoilFluxH2osoiIce` | `h2osoi_ice` | NLEVTOT=20 |
| `ELMxxSetSoilFluxH2osoiLiq` | `h2osoi_liq` | 20 |
| `ELMxxSetSoilFluxTssbef` | `tssbef` | 20 |
| `ELMxxSetSoilFluxTSoisno` | `t_soisno` | 20 |
| `ELMxxSetSoilFluxFact` | `fact` | 20 |

**Patch-level 1D (int):**

| C API Name | Struct Field | Notes |
|-----------|-------------|-------|
| `ELMxxSetSoilFluxPatchColumn` | `patch_column` | 0-based |
| `ELMxxSetSoilFluxPatchLandunit` | `patch_landunit` | 0-based |
| `ELMxxSetSoilFluxFracVegNosno` | `frac_veg_nosno` | |
| `ELMxxSetSoilFluxPatchActive` | `patch_active` | |
| `ELMxxSetSoilFluxIsOnSoilCol` | `is_on_soil_col` | |
| `ELMxxSetSoilFluxIsOnCropCol` | `is_on_crop_col` | |

**Patch-level 1D (double):**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetSoilFluxWtcol` | `wtcol` |
| `ELMxxSetSoilFluxSabgSoil` | `sabg_soil` |
| `ELMxxSetSoilFluxSabgSnow` | `sabg_snow` |
| `ELMxxSetSoilFluxSabg` | `sabg` |
| `ELMxxSetSoilFluxDlrad` | `dlrad` |
| `ELMxxSetSoilFluxUlrad` | `ulrad` |
| `ELMxxSetSoilFluxCgrnds` | `cgrnds` |
| `ELMxxSetSoilFluxCgrndl` | `cgrndl` |
| `ELMxxSetSoilFluxEflxShVeg` | `eflx_sh_veg` |
| `ELMxxSetSoilFluxQflxEvapVeg` | `qflx_evap_veg` |
| `ELMxxSetSoilFluxQflxTranVeg` | `qflx_tran_veg` |
| `ELMxxSetSoilFluxEflxWasteheat` | `eflx_wasteheat` |
| `ELMxxSetSoilFluxEflxHeatFromAc` | `eflx_heat_from_ac` |
| `ELMxxSetSoilFluxEflxTraffic` | `eflx_traffic` |

**Landunit-level (int):**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetSoilFluxUrbpoi` | `urbpoi` |

**Filters (int):**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetSoilFluxFilterNolakec` | `filter_nolakec` |
| `ELMxxSetSoilFluxFilterNolakep` | `filter_nolakep` |

**Patch-level in/out (double) — need both Set and Get:**

| Field | Set Name | Get Name |
|-------|----------|----------|
| `eflx_sh_grnd` | `ELMxxSetSoilFluxEflxShGrnd` | `ELMxxGetSoilFluxEflxShGrnd` |
| `qflx_evap_soi` | `ELMxxSetSoilFluxQflxEvapSoi` | `ELMxxGetSoilFluxQflxEvapSoi` |
| `qflx_ev_snow` | `ELMxxSetSoilFluxQflxEvSnow` | `ELMxxGetSoilFluxQflxEvSnow` |
| `qflx_ev_soil` | `ELMxxSetSoilFluxQflxEvSoil` | `ELMxxGetSoilFluxQflxEvSoil` |
| `qflx_ev_h2osfc` | `ELMxxSetSoilFluxQflxEvH2osfc` | `ELMxxGetSoilFluxQflxEvH2osfc` |
| `eflx_lwrad_out` | `ELMxxSetSoilFluxEflxLwradOut` | `ELMxxGetSoilFluxEflxLwradOut` |
| `eflx_lwrad_net` | `ELMxxSetSoilFluxEflxLwradNet` | `ELMxxGetSoilFluxEflxLwradNet` |
| `eflx_lwrad_net_u` | `ELMxxSetSoilFluxEflxLwradNetU` | `ELMxxGetSoilFluxEflxLwradNetU` |
| `qflx_snwcp_liq` | `ELMxxSetSoilFluxQflxSnwcpLiq` | `ELMxxGetSoilFluxQflxSnwcpLiq` |
| `qflx_snwcp_ice` | `ELMxxSetSoilFluxQflxSnwcpIce` | `ELMxxGetSoilFluxQflxSnwcpIce` |

**Total Set functions: ~55** (12 int-1D + 15 double-1D col + 5 double-2D col + 6 int-1D patch + 14 double-1D patch + 1 int landunit + 2 filters + 10 in/out double-1D patch)
**Total Get functions: ~32** (10 in/out + 22 output-only patch + 1 column output, detailed below)

### Get Functions (Outputs)

**Patch-level 1D (double) — pure outputs:**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxGetSoilFluxEflxShTot` | `eflx_sh_tot` |
| `ELMxxGetSoilFluxEflxShTotR` | `eflx_sh_tot_r` |
| `ELMxxGetSoilFluxEflxShTotU` | `eflx_sh_tot_u` |
| `ELMxxGetSoilFluxEflxLhTot` | `eflx_lh_tot` |
| `ELMxxGetSoilFluxEflxLhTotR` | `eflx_lh_tot_r` |
| `ELMxxGetSoilFluxEflxLhTotU` | `eflx_lh_tot_u` |
| `ELMxxGetSoilFluxEflxLhVege` | `eflx_lh_vege` |
| `ELMxxGetSoilFluxEflxLhVegt` | `eflx_lh_vegt` |
| `ELMxxGetSoilFluxEflxLhGrnd` | `eflx_lh_grnd` |
| `ELMxxGetSoilFluxEflxSoilGrnd` | `eflx_soil_grnd` |
| `ELMxxGetSoilFluxEflxSoilGrndR` | `eflx_soil_grnd_r` |
| `ELMxxGetSoilFluxEflxSoilGrndU` | `eflx_soil_grnd_u` |
| `ELMxxGetSoilFluxEflxLwradNetR` | `eflx_lwrad_net_r` |
| `ELMxxGetSoilFluxEflxLwradOutR` | `eflx_lwrad_out_r` |
| `ELMxxGetSoilFluxEflxLwradOutU` | `eflx_lwrad_out_u` |
| `ELMxxGetSoilFluxQflxEvapTot` | `qflx_evap_tot` |
| `ELMxxGetSoilFluxQflxEvapCan` | `qflx_evap_can` |
| `ELMxxGetSoilFluxQflxEvapGrnd` | `qflx_evap_grnd` |
| `ELMxxGetSoilFluxQflxSubSnow` | `qflx_sub_snow` |
| `ELMxxGetSoilFluxQflxDewSnow` | `qflx_dew_snow` |
| `ELMxxGetSoilFluxQflxDewGrnd` | `qflx_dew_grnd` |
| `ELMxxGetSoilFluxErrsoi` | `errsoi_patch` |

**Column-level output:**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxGetSoilFluxErrsoiCol` | `errsoi_col` |

### Compute Function

```c
void ELMxxComputeSoilFluxes(ELMxxType elm, double dtime, ELMxxErrorCode *status);
```

---

## Kernel 3: SurfRunInfil

**Data struct:** `SurfRunInfilData` — column + gridcell
**Kernel call:** `SurfRunInfil(SurfRunInfilData &d)` — filter-driven (hydrologyc + urbanc filters)
**Has dtime:** Yes + config scalars (`origflag`, `e_ice`, `h2osfcflag`, `use_modified_infil`, `pc`, `mu`, `pondmx_urban`)
**Special:** Config scalars need dedicated Set functions or a config-group setter. Has gridcell-level `fover` array. Two separate filters.

### Set Functions (Inputs)

**Column metadata (int):**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetSurfRunInfilCtype` | `ctype` |
| `ELMxxSetSurfRunInfilColGridcell` | `col_gridcell` |
| `ELMxxSetSurfRunInfilSnl` | `snl` |
| `ELMxxSetSurfRunInfilNlevbed` | `nlevbed` |
| `ELMxxSetSurfRunInfilColIsSoil` | `col_is_soil` |
| `ELMxxSetSurfRunInfilColIsCrop` | `col_is_crop` |

**Column 2D (double):**

| C API Name | Struct Field | Dim2 |
|-----------|-------------|------|
| `ELMxxSetSurfRunInfilDz` | `dz` | NLEVGRND=15 |
| `ELMxxSetSurfRunInfilWatsat` | `watsat` | 15 |
| `ELMxxSetSurfRunInfilHksat` | `hksat` | 15 |
| `ELMxxSetSurfRunInfilH2osoiLiq` | `h2osoi_liq` | 15 |
| `ELMxxSetSurfRunInfilH2osoiIce` | `h2osoi_ice` | 15 |

**Column 1D (double):**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetSurfRunInfilWtfact` | `wtfact` |
| `ELMxxSetSurfRunInfilZwt` | `zwt` |
| `ELMxxSetSurfRunInfilZwtPerched` | `zwt_perched` |
| `ELMxxSetSurfRunInfilFrostTable` | `frost_table` |
| `ELMxxSetSurfRunInfilH2osfcThresh` | `h2osfc_thresh` |
| `ELMxxSetSurfRunInfilTopoSlope` | `topo_slope` |
| `ELMxxSetSurfRunInfilH2osfc` | `h2osfc` |
| `ELMxxSetSurfRunInfilFracH2osfc` | `frac_h2osfc` |
| `ELMxxSetSurfRunInfilFracH2osfcAct` | `frac_h2osfc_act` |
| `ELMxxSetSurfRunInfilFracSnoEff` | `frac_sno_eff` |
| `ELMxxSetSurfRunInfilQflxTopSoil` | `qflx_top_soil` |
| `ELMxxSetSurfRunInfilQflxEvapGrnd` | `qflx_evap_grnd` |
| `ELMxxSetSurfRunInfilQflxFloodc` | `qflx_floodc` |
| `ELMxxSetSurfRunInfilQflxSnowH2osfc` | `qflx_snow_h2osfc` |
| `ELMxxSetSurfRunInfilQflxEvSoil` | `qflx_ev_soil` |
| `ELMxxSetSurfRunInfilQflxEvH2osfc` | `qflx_ev_h2osfc` |

**Gridcell-level (double):**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetSurfRunInfilFover` | `fover` |

**Filters (int):**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetSurfRunInfilFilterHydrologyc` | `filter_hydrologyc` |
| `ELMxxSetSurfRunInfilFilterUrbanc` | `filter_urbanc` |

**Config scalars (special setters):**

| C API Name | Struct Field | Type |
|-----------|-------------|------|
| `ELMxxSetSurfRunInfilOrigflag` | `origflag` | `int` scalar |
| `ELMxxSetSurfRunInfilH2osfcflag` | `h2osfcflag` | `int` scalar |
| `ELMxxSetSurfRunInfilEIce` | `e_ice` | `double` scalar |
| `ELMxxSetSurfRunInfilPc` | `pc` | `double` scalar |
| `ELMxxSetSurfRunInfilMu` | `mu` | `double` scalar |
| `ELMxxSetSurfRunInfilPondmxUrban` | `pondmx_urban` | `double` scalar |
| `ELMxxSetSurfRunInfilUseModifiedInfll` | `use_modified_infil` | `int` (bool) scalar |

**Total Set functions: ~40**

### Get Functions (Outputs)

| C API Name | Struct Field | Type |
|-----------|-------------|------|
| `ELMxxGetSurfRunInfilQflxSurf` | `qflx_surf` | 1D |
| `ELMxxGetSurfRunInfilFsat` | `fsat` | 1D |
| `ELMxxGetSurfRunInfilFcov` | `fcov` | 1D |
| `ELMxxGetSurfRunInfilQflxTopSoil` | `qflx_top_soil` | 1D (in/out) |
| `ELMxxGetSurfRunInfilQflxInfl` | `qflx_infl` | 1D |
| `ELMxxGetSurfRunInfilQflxH2osfcSurf` | `qflx_h2osfc_surf` | 1D |
| `ELMxxGetSurfRunInfilQflxGrossInflSoil` | `qflx_gross_infl_soil` | 1D |
| `ELMxxGetSurfRunInfilQflxGrossEvapSoil` | `qflx_gross_evap_soil` | 1D |
| `ELMxxGetSurfRunInfilH2osfc` | `h2osfc` | 1D (in/out) |
| `ELMxxGetSurfRunInfilFracice` | `fracice` | 2D (nc, 15) |
| `ELMxxGetSurfRunInfilIcefrac` | `icefrac` | 2D (nc, 15) |
| `ELMxxGetSurfRunInfilEffPorosity` | `eff_porosity` | 2D (nc, 15) |

**Total Get functions: 12** (9 × 1D + 3 × 2D)

### Compute Function

```c
void ELMxxComputeSurfRunInfil(ELMxxType elm, double dtime, ELMxxErrorCode *status);
```

---

## Kernel 4: RootWaterUpdate

**Data struct:** `RootWaterUpdateData` — column + patch
**Kernel call:** `RootWaterUpdate(RootWaterUpdateData &d)` — filter-driven (hydrologyc)
**Has dtime:** No
**Special:** Simplest of the 8 kernels. Scatter-add from patch to column. No dtime parameter.

### Set Functions (Inputs)

**Column metadata (int):**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetRootWUNlevbed` | `nlevbed` |
| `ELMxxSetRootWUNpfts` | `npfts` |
| `ELMxxSetRootWUPfti` | `pfti` |

**Patch-level (double):**

| C API Name | Struct Field | Dim |
|-----------|-------------|-----|
| `ELMxxSetRootWURootrPatch` | `rootr_patch` | 2D (np, 15) |
| `ELMxxSetRootWUQflxTranVegPatch` | `qflx_tran_veg_patch` | 1D |
| `ELMxxSetRootWUPatchWtcol` | `patch_wtcol` | 1D |

**Patch-level (int):**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetRootWUPatchActive` | `patch_active` |

**Column-level (double):**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetRootWUQflxTranVegCol` | `qflx_tran_veg_col` |

**Filter (int):**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetRootWUFilterHydrologyc` | `filter_hydrologyc` |

**Total Set functions: 9**

### Get Functions (Outputs)

| C API Name | Struct Field | Dim |
|-----------|-------------|-----|
| `ELMxxGetRootWURootrCol` | `rootr_col` | 2D (nc, 15) |
| `ELMxxGetRootWUQflxRootsoi` | `qflx_rootsoi` | 2D (nc, 15) |

**Total Get functions: 2** (both 2D)

### Compute Function

```c
void ELMxxComputeRootWaterUpdate(ELMxxType elm, ELMxxErrorCode *status);
```

---

## Kernel 5: HydrologyDrainage

**Data struct:** `HydrologyDrainageData` — column + topounit + gridcell
**Kernel call:** `HydrologyDrainage(HydrologyDrainageData &d)` — filter-driven (nolakec)
**Has dtime:** Yes
**Special:** Three-level indexing (column → topounit → gridcell). Topounit-level forcing arrays. Many `_in` suffixed input fields that correspond to `_out` output fields of the same name.

### Set Functions (Inputs)

**Column metadata (int) — 8 fields:**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetHydroDrainCtype` | `ctype` |
| `ELMxxSetHydroDrainLunItype` | `lun_itype` |
| `ELMxxSetHydroDrainLunUrbpoi` | `lun_urbpoi` |
| `ELMxxSetHydroDrainColIsSoil` | `col_is_soil` |
| `ELMxxSetHydroDrainColIsCrop` | `col_is_crop` |
| `ELMxxSetHydroDrainColActive` | `col_active` |
| `ELMxxSetHydroDrainColTopounit` | `col_topounit` |
| `ELMxxSetHydroDrainColGridcell` | `col_gridcell` |

**Column state 1D (double) — 8 fields:**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetHydroDrainH2ocan` | `h2ocan` |
| `ELMxxSetHydroDrainH2osno` | `h2osno` |
| `ELMxxSetHydroDrainH2osfc` | `h2osfc` |
| `ELMxxSetHydroDrainWa` | `wa` |
| `ELMxxSetHydroDrainBegwb` | `begwb` |
| `ELMxxSetHydroDrainTotalPlantStoredH2o` | `total_plant_stored_h2o` |
| `ELMxxSetHydroDrainH2osoiLiqDepthIntgIn` | `h2osoi_liq_depth_intg_in` |
| `ELMxxSetHydroDrainH2osoiIceDepthIntgIn` | `h2osoi_ice_depth_intg_in` |

**Column flux inputs 1D (double) — 12 fields:**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetHydroDrainQflxDrainIn` | `qflx_drain_in` |
| `ELMxxSetHydroDrainQflxDrainPerchedIn` | `qflx_drain_perched_in` |
| `ELMxxSetHydroDrainQflxSurfIn` | `qflx_surf_in` |
| `ELMxxSetHydroDrainQflxH2osfcSurfIn` | `qflx_h2osfc_surf_in` |
| `ELMxxSetHydroDrainQflxInflIn` | `qflx_infl_in` |
| `ELMxxSetHydroDrainQflxRsubSatIn` | `qflx_rsub_sat_in` |
| `ELMxxSetHydroDrainQflxLnd2ocnIn` | `qflx_lnd2ocn_in` |
| `ELMxxSetHydroDrainQflxQrgwlIn` | `qflx_qrgwl_in` |
| `ELMxxSetHydroDrainQflxEvapTot` | `qflx_evap_tot` |
| `ELMxxSetHydroDrainQflxSnwcpIceIn` | `qflx_snwcp_ice_in` |
| `ELMxxSetHydroDrainQflxIrrig` | `qflx_irrig` |
| `ELMxxSetHydroDrainFSurfCol` | `f_surf_col` |

**Column 2D soil (double) — 3 fields:**

| C API Name | Struct Field | Dim2 |
|-----------|-------------|------|
| `ELMxxSetHydroDrainDz` | `dz` | NLEVGRND=15 |
| `ELMxxSetHydroDrainH2osoiLiq` | `h2osoi_liq` | 15 |
| `ELMxxSetHydroDrainH2osoiIce` | `h2osoi_ice` | 15 |

**Topounit forcing (double) — 2 fields:**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetHydroDrainForcRain` | `forc_rain` |
| `ELMxxSetHydroDrainForcSnow` | `forc_snow` |

**Gridcell-level (double) — 1 field:**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetHydroDrainQflxFloodg` | `qflx_floodg` |

**Filter (int) — 1 field:**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetHydroDrainFilterNolakec` | `filter_nolakec` |

**Total Set functions: 35**

### Get Functions (Outputs)

**Column 1D (double) — 16 fields:**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxGetHydroDrainEndwb` | `endwb` |
| `ELMxxGetHydroDrainH2osoiLiqDepthIntg` | `h2osoi_liq_depth_intg` |
| `ELMxxGetHydroDrainH2osoiIceDepthIntg` | `h2osoi_ice_depth_intg` |
| `ELMxxGetHydroDrainQflxDrain` | `qflx_drain` |
| `ELMxxGetHydroDrainQflxDrainPerched` | `qflx_drain_perched` |
| `ELMxxGetHydroDrainQflxSurf` | `qflx_surf` |
| `ELMxxGetHydroDrainQflxH2osfcSurf` | `qflx_h2osfc_surf` |
| `ELMxxGetHydroDrainQflxInfl` | `qflx_infl` |
| `ELMxxGetHydroDrainQflxRsubSat` | `qflx_rsub_sat` |
| `ELMxxGetHydroDrainQflxLnd2ocn` | `qflx_lnd2ocn` |
| `ELMxxGetHydroDrainQflxQrgwl` | `qflx_qrgwl` |
| `ELMxxGetHydroDrainQflxRunoff` | `qflx_runoff` |
| `ELMxxGetHydroDrainQflxRunoffU` | `qflx_runoff_u` |
| `ELMxxGetHydroDrainQflxRunoffR` | `qflx_runoff_r` |
| `ELMxxGetHydroDrainQflxSnwcpIce` | `qflx_snwcp_ice` |
| `ELMxxGetHydroDrainQflxGlciceFrz` | `qflx_glcice_frz` |
| `ELMxxGetHydroDrainQflxIrrDemand` | `qflx_irr_demand` |

**Column 2D (double) — 1 field:**

| C API Name | Struct Field | Dim2 |
|-----------|-------------|------|
| `ELMxxGetHydroDrainH2osoiVol` | `h2osoi_vol` | NLEVGRND=15 |

**Total Get functions: 18** (17 × 1D + 1 × 2D)

### Compute Function

```c
void ELMxxComputeHydrologyDrainage(ELMxxType elm, double dtime, ELMxxErrorCode *status);
```

---

## Kernel 6: LakeFluxes

**Data struct:** `LakeData` — column + patch + topounit + gridcell
**Kernel call:** `LakeFluxesPatch(int p, const LakeData &lake)` per lake patch via `Kokkos::parallel_for`
**Has dtime:** No (no explicit dtime in struct or kernel)
**Special:** Uses shared `LakeData` struct (also used by LakeTemperature/LakeHydrology for some shared views). Four levels of indexing. Lake-specific arrays: `lakedepth`, `lakefetch`, `savedtke1`, `ust_lake`, `dz_lake`, `t_lake`, `NLEVLAK=10`.

### Set Functions (Inputs)

**Mapping (int):**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetLakeFluxPatchColumn` | `patchColumn` |
| `ELMxxSetLakeFluxPatchTopounit` | `patchTopounit` |
| `ELMxxSetLakeFluxColGridcell` | `colGridcell` |

**Column 1D (int/double):**

| C API Name | Struct Field | Type |
|-----------|-------------|------|
| `ELMxxSetLakeFluxSnl` | `snl` | int |
| `ELMxxSetLakeFluxTGrndIn` | `t_grnd_in` | double |
| `ELMxxSetLakeFluxLakedepth` | `lakedepth` | double |
| `ELMxxSetLakeFluxLakefetch` | `lakefetch` | double |
| `ELMxxSetLakeFluxSavedtke1` | `savedtke1` | double |
| `ELMxxSetLakeFluxUstLakeIn` | `ust_lake_in` | double |
| `ELMxxSetLakeFluxZ0mgColIn` | `z0mg_col_in` | double |

**Column 2D (double):**

| C API Name | Struct Field | Dim2 |
|-----------|-------------|------|
| `ELMxxSetLakeFluxDz` | `dz` | NLEVTOT=20 |
| `ELMxxSetLakeFluxDzLake` | `dz_lake` | NLEVLAK=10 |
| `ELMxxSetLakeFluxTLake` | `t_lake` | 10 |
| `ELMxxSetLakeFluxTSoisno` | `t_soisno` | 20 |
| `ELMxxSetLakeFluxH2osoiLiq` | `h2osoi_liq` | 20 |
| `ELMxxSetLakeFluxH2osoiIce` | `h2osoi_ice` | 20 |

**Patch 1D (double):**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetLakeFluxSabg` | `sabg` |
| `ELMxxSetLakeFluxForcHgtUPatch` | `forc_hgt_u_patch` |
| `ELMxxSetLakeFluxForcHgtTPatch` | `forc_hgt_t_patch` |
| `ELMxxSetLakeFluxForcHgtQPatch` | `forc_hgt_q_patch` |
| `ELMxxSetLakeFluxFsdsNirD` | `fsds_nir_d` |
| `ELMxxSetLakeFluxFsdsNirI` | `fsds_nir_i` |
| `ELMxxSetLakeFluxFsrNirD` | `fsr_nir_d` |
| `ELMxxSetLakeFluxFsrNirI` | `fsr_nir_i` |

**Patch 2D (double):**

| C API Name | Struct Field | Dim2 |
|-----------|-------------|------|
| `ELMxxSetLakeFluxSabgLyr` | `sabg_lyr` | NLEVSNO+1=6 |

**Topounit forcing (double) — 10 fields:**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetLakeFluxForcT` | `forc_t` |
| `ELMxxSetLakeFluxForcTh` | `forc_th` |
| `ELMxxSetLakeFluxForcQ` | `forc_q` |
| `ELMxxSetLakeFluxForcPbot` | `forc_pbot` |
| `ELMxxSetLakeFluxForcRho` | `forc_rho` |
| `ELMxxSetLakeFluxForcU` | `forc_u` |
| `ELMxxSetLakeFluxForcV` | `forc_v` |
| `ELMxxSetLakeFluxForcLwrad` | `forc_lwrad` |
| `ELMxxSetLakeFluxForcRain` | `forc_rain` |
| `ELMxxSetLakeFluxForcSnow` | `forc_snow` |

**Gridcell (double):**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetLakeFluxLat` | `lat` |

**Total Set functions: ~40**

### Get Functions (Outputs)

**Column-level (double) — 9 fields:**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxGetLakeFluxTGrndOut` | `t_grnd_out` |
| `ELMxxGetLakeFluxZ0mgColOut` | `z0mg_col_out` |
| `ELMxxGetLakeFluxZ0hgCol` | `z0hg_col` |
| `ELMxxGetLakeFluxZ0qgCol` | `z0qg_col` |
| `ELMxxGetLakeFluxUstLakeOut` | `ust_lake_out` |
| `ELMxxGetLakeFluxBetaprime` | `betaprime` |
| `ELMxxGetLakeFluxKs` | `ks` |
| `ELMxxGetLakeFluxWs` | `ws` |
| `ELMxxGetLakeFluxLakeRaw` | `lake_raw` |

**Patch-level (double) — 20 fields:**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxGetLakeFluxEflxShGrnd` | `eflx_sh_grnd` |
| `ELMxxGetLakeFluxEflxShTot` | `eflx_sh_tot` |
| `ELMxxGetLakeFluxEflxLhGrnd` | `eflx_lh_grnd` |
| `ELMxxGetLakeFluxEflxLhTot` | `eflx_lh_tot` |
| `ELMxxGetLakeFluxEflxLwradOut` | `eflx_lwrad_out` |
| `ELMxxGetLakeFluxEflxLwradNet` | `eflx_lwrad_net` |
| `ELMxxGetLakeFluxEflxGnet` | `eflx_gnet` |
| `ELMxxGetLakeFluxEflxSoilGrnd` | `eflx_soil_grnd` |
| `ELMxxGetLakeFluxTaux` | `taux` |
| `ELMxxGetLakeFluxTauy` | `tauy` |
| `ELMxxGetLakeFluxQflxEvapSoi` | `qflx_evap_soi` |
| `ELMxxGetLakeFluxQflxEvapTot` | `qflx_evap_tot` |
| `ELMxxGetLakeFluxQflxPrecGrnd` | `qflx_prec_grnd` |
| `ELMxxGetLakeFluxRam1` | `ram1` |
| `ELMxxGetLakeFluxRam1Lake` | `ram1_lake` |
| `ELMxxGetLakeFluxTRef2m` | `t_ref2m` |
| `ELMxxGetLakeFluxQRef2m` | `q_ref2m` |
| `ELMxxGetLakeFluxRhRef2m` | `rh_ref2m` |
| `ELMxxGetLakeFluxTVeg` | `t_veg` |
| `ELMxxGetLakeFluxSabgChk` | `sabg_chk` |

**Total Get functions: 29** (all 1D)

### Compute Function

```c
void ELMxxComputeLakeFluxes(ELMxxType elm, ELMxxErrorCode *status);
```

---

## Kernel 7: LakeTemperature

**Data struct:** `LakeTemperatureData` — column + patch
**Kernel call:** `LakeTemperatureColumn(int c, int p, const LakeTemperatureData &d)` per column via `Kokkos::parallel_for`
**Has dtime:** Yes (stored in struct as `d.dtime`)
**Special:** Two kernel indices (column + patch). Large output set including 2D lake and soil arrays.

### Set Functions (Inputs)

**Mapping (int):**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetLakeTempPatchColumn` | `patchColumn` |

**Column 1D (int/double):**

| C API Name | Struct Field | Type |
|-----------|-------------|------|
| `ELMxxSetLakeTempSnl` | `snl` | int |
| `ELMxxSetLakeTempLakedepth` | `lakedepth` | double |
| `ELMxxSetLakeTempEtal` | `etal` | double |
| `ELMxxSetLakeTempKs` | `ks` | double |
| `ELMxxSetLakeTempWs` | `ws` | double |
| `ELMxxSetLakeTempLakeRaw` | `lake_raw` | double |
| `ELMxxSetLakeTempTGrnd` | `t_grnd` | double |
| `ELMxxSetLakeTempH2osnoIn` | `h2osno_in` | double |
| `ELMxxSetLakeTempSnowDepthIn` | `snow_depth_in` | double |

**Column 2D (double):**

| C API Name | Struct Field | Dim2 |
|-----------|-------------|------|
| `ELMxxSetLakeTempDzLake` | `dz_lake` | NLEVLAK=10 |
| `ELMxxSetLakeTempZLake` | `z_lake` | 10 |
| `ELMxxSetLakeTempDz` | `dz` | NLEVTOT=20 |
| `ELMxxSetLakeTempZ` | `z` | 20 |
| `ELMxxSetLakeTempZi` | `zi` | 20 |
| `ELMxxSetLakeTempTLakeIn` | `t_lake_in` | 10 |
| `ELMxxSetLakeTempTSoisnoIn` | `t_soisno_in` | 20 |
| `ELMxxSetLakeTempLakeIcefracIn` | `lake_icefrac_in` | 10 |
| `ELMxxSetLakeTempH2osoiLiqIn` | `h2osoi_liq_in` | 20 |
| `ELMxxSetLakeTempH2osoiIceIn` | `h2osoi_ice_in` | 20 |
| `ELMxxSetLakeTempWatsat` | `watsat` | NLEVGRND=15 |
| `ELMxxSetLakeTempTksatu` | `tksatu` | 15 |
| `ELMxxSetLakeTempTkmg` | `tkmg` | 15 |
| `ELMxxSetLakeTempTkdry` | `tkdry` | 15 |
| `ELMxxSetLakeTempCsol` | `csol` | 15 |

**Patch 1D (double):**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetLakeTempSabg` | `sabg` |
| `ELMxxSetLakeTempFsdsNirD` | `fsds_nir_d` |
| `ELMxxSetLakeTempFsdsNirI` | `fsds_nir_i` |
| `ELMxxSetLakeTempFsrNirD` | `fsr_nir_d` |
| `ELMxxSetLakeTempFsrNirI` | `fsr_nir_i` |
| `ELMxxSetLakeTempEflxGnetIn` | `eflx_gnet_in` |
| `ELMxxSetLakeTempEflxShTotIn` | `eflx_sh_tot_in` |
| `ELMxxSetLakeTempEflxShGrndIn` | `eflx_sh_grnd_in` |
| `ELMxxSetLakeTempEflxSoilGrndIn` | `eflx_soil_grnd_in` |

**Patch 2D (double):**

| C API Name | Struct Field | Dim2 |
|-----------|-------------|------|
| `ELMxxSetLakeTempSabgLyr` | `sabg_lyr` | NLEVSNO+1=6 |

**Total Set functions: ~36**

### Get Functions (Outputs)

**Column 1D (double) — 12 fields:**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxGetLakeTempLakeIcethick` | `lake_icethick` |
| `ELMxxGetLakeTempSavedtke1` | `savedtke1` |
| `ELMxxGetLakeTempBetaprime` | `betaprime` |
| `ELMxxGetLakeTempHcSoi` | `hc_soi` |
| `ELMxxGetLakeTempHcSoisno` | `hc_soisno` |
| `ELMxxGetLakeTempErrsoi` | `errsoi` |
| `ELMxxGetLakeTempH2osnoOut` | `h2osno_out` |
| `ELMxxGetLakeTempSnowDepthOut` | `snow_depth_out` |
| `ELMxxGetLakeTempQflxSnofrzCol` | `qflx_snofrz_col` |
| `ELMxxGetLakeTempQflxSnomelt` | `qflx_snomelt` |
| `ELMxxGetLakeTempQflxSnowMelt` | `qflx_snow_melt` |
| `ELMxxGetLakeTempEflxSnomelt` | `eflx_snomelt` |

**Column 2D (double) — 5 fields:**

| C API Name | Struct Field | Dim2 |
|-----------|-------------|------|
| `ELMxxGetLakeTempTLakeOut` | `t_lake_out` | NLEVLAK=10 |
| `ELMxxGetLakeTempTSoisnoOut` | `t_soisno_out` | NLEVTOT=20 |
| `ELMxxGetLakeTempLakeIcefracOut` | `lake_icefrac_out` | 10 |
| `ELMxxGetLakeTempH2osoiLiqOut` | `h2osoi_liq_out` | 20 |
| `ELMxxGetLakeTempH2osoiIceOut` | `h2osoi_ice_out` | 20 |

**Patch 1D (double) — 4 fields:**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxGetLakeTempEflxShTotOut` | `eflx_sh_tot_out` |
| `ELMxxGetLakeTempEflxShGrndOut` | `eflx_sh_grnd_out` |
| `ELMxxGetLakeTempEflxSoilGrndOut` | `eflx_soil_grnd_out` |
| `ELMxxGetLakeTempEflxGnetOut` | `eflx_gnet_out` |

**Total Get functions: 21** (16 × 1D + 5 × 2D)

### Compute Function

```c
void ELMxxComputeLakeTemperature(ELMxxType elm, double dtime, ELMxxErrorCode *status);
```

---

## Kernel 8: LakeHydrology

**Data struct:** `LakeHydrologyData` — column + patch + topounit + gridcell
**Kernel call:** `LakeHydrology(LakeHydrologyData &d)` — iterates all lake columns internally
**Has dtime:** Yes (stored in struct)
**Special:** Most complex lake kernel. Modifies multiple 2D arrays in-place (`dz`, `z`, `zi`, `h2osoi_liq`, `h2osoi_ice`, `t_soisno`, `frac_iceold`, `snw_rds`, `t_lake`, `lake_icefrac`). `imelt` is a 2D **integer** array. Has SPVAL sentinel diagnostics.

### Set Functions (Inputs)

**Mapping (int) — 4 fields:**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetLakeHydroPatchColumn` | `patchColumn` |
| `ELMxxSetLakeHydroPatchTopounit` | `patchTopounit` |
| `ELMxxSetLakeHydroColTopounit` | `colTopounit` |
| `ELMxxSetLakeHydroColGridcell` | `colGridcell` |

**Topounit forcing (double) — 3 fields:**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetLakeHydroForcRain` | `forc_rain` |
| `ELMxxSetLakeHydroForcSnow` | `forc_snow` |
| `ELMxxSetLakeHydroForcT` | `forc_t` |

**Gridcell (double) — 1 field:**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetLakeHydroQflxFloodg` | `qflx_floodg` |

**Column 1D (int/double) — 13 fields:**

| C API Name | Struct Field | Type |
|-----------|-------------|------|
| `ELMxxSetLakeHydroSnl` | `snl` | int |
| `ELMxxSetLakeHydroDoCapsnow` | `do_capsnow` | int |
| `ELMxxSetLakeHydroH2osno` | `h2osno` | double |
| `ELMxxSetLakeHydroSnowDepth` | `snow_depth` | double |
| `ELMxxSetLakeHydroTGrnd` | `t_grnd` | double |
| `ELMxxSetLakeHydroBegwb` | `begwb` | double |
| `ELMxxSetLakeHydroH2osoiLiqDepthIntg` | `h2osoi_liq_depth_intg` | double |
| `ELMxxSetLakeHydroH2osoiIceDepthIntg` | `h2osoi_ice_depth_intg` | double |
| `ELMxxSetLakeHydroQflxSnomelt` | `qflx_snomelt` | double |
| `ELMxxSetLakeHydroQflxSnowMelt` | `qflx_snow_melt` | double |
| `ELMxxSetLakeHydroEflxSnomelt` | `eflx_snomelt` | double |

**Column 2D (double) — 12 fields:**

| C API Name | Struct Field | Dim2 |
|-----------|-------------|------|
| `ELMxxSetLakeHydroDz` | `dz` | NLEVTOT=20 |
| `ELMxxSetLakeHydroZ` | `z` | 20 |
| `ELMxxSetLakeHydroZi` | `zi` | NLEVTOT+1=21 |
| `ELMxxSetLakeHydroH2osoiLiq` | `h2osoi_liq` | 20 |
| `ELMxxSetLakeHydroH2osoiIce` | `h2osoi_ice` | 20 |
| `ELMxxSetLakeHydroTSoisno` | `t_soisno` | 20 |
| `ELMxxSetLakeHydroFracIceold` | `frac_iceold` | 20 |
| `ELMxxSetLakeHydroSnwRds` | `snw_rds` | NLEVSNO=5 |
| `ELMxxSetLakeHydroWatsat` | `watsat` | NLEVGRND=15 |
| `ELMxxSetLakeHydroDzLake` | `dz_lake` | NLEVLAK=10 |
| `ELMxxSetLakeHydroTLake` | `t_lake` | 10 |
| `ELMxxSetLakeHydroLakeIcefrac` | `lake_icefrac` | 10 |

**Column 2D (int) — 1 field:**

| C API Name | Struct Field | Dim2 |
|-----------|-------------|------|
| `ELMxxSetLakeHydroImelt` | `imelt` | NLEVTOT=20 |

**Patch 1D (double) — 6 fields:**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxSetLakeHydroQflxEvapSoi` | `qflx_evap_soi` |
| `ELMxxSetLakeHydroQflxEvapTot` | `qflx_evap_tot` |
| `ELMxxSetLakeHydroEflxShTot` | `eflx_sh_tot` |
| `ELMxxSetLakeHydroEflxShGrnd` | `eflx_sh_grnd` |
| `ELMxxSetLakeHydroEflxSoilGrnd` | `eflx_soil_grnd` |
| `ELMxxSetLakeHydroEflxGnet` | `eflx_gnet` |

**Total Set functions: ~40**

### Get Functions (Outputs)

**Column 1D (double + int) — 19 + 1 fields:**

| C API Name | Struct Field | Type |
|-----------|-------------|------|
| `ELMxxGetLakeHydroSnl` | `snl` | int (in/out) |
| `ELMxxGetLakeHydroH2osno` | `h2osno` | double (in/out) |
| `ELMxxGetLakeHydroSnowDepth` | `snow_depth` | double (in/out) |
| `ELMxxGetLakeHydroEndwb` | `endwb` | double |
| `ELMxxGetLakeHydroFracSnoEff` | `frac_sno_eff` | double |
| `ELMxxGetLakeHydroQflxSnomelt` | `qflx_snomelt` | double (in/out) |
| `ELMxxGetLakeHydroQflxSnowMelt` | `qflx_snow_melt` | double (in/out) |
| `ELMxxGetLakeHydroEflxSnomelt` | `eflx_snomelt` | double (in/out) |
| `ELMxxGetLakeHydroQflxQrgwl` | `qflx_qrgwl` | double |
| `ELMxxGetLakeHydroQflxRunoff` | `qflx_runoff` | double |
| `ELMxxGetLakeHydroQflxSurf` | `qflx_surf` | double |
| `ELMxxGetLakeHydroQflxDrain` | `qflx_drain` | double |
| `ELMxxGetLakeHydroQflxTopSoil` | `qflx_top_soil` | double |
| `ELMxxGetLakeHydroQflxSlTopSoil` | `qflx_sl_top_soil` | double |
| `ELMxxGetLakeHydroQflxFloodc` | `qflx_floodc` | double |
| `ELMxxGetLakeHydroQflxInfl` | `qflx_infl` | double |
| `ELMxxGetLakeHydroSnowice` | `snowice` | double |
| `ELMxxGetLakeHydroSnowliq` | `snowliq` | double |
| `ELMxxGetLakeHydroH2osnoTop` | `h2osno_top` | double |
| `ELMxxGetLakeHydroSnotTop` | `snot_top` | double (SPVAL) |
| `ELMxxGetLakeHydroDTdzTop` | `dTdz_top` | double (SPVAL) |
| `ELMxxGetLakeHydroSnwRdsTop` | `snw_rds_top` | double (SPVAL) |
| `ELMxxGetLakeHydroSnoLiqTop` | `sno_liq_top` | double (SPVAL) |

**Column 2D (double) — 10 in/out fields:**

| C API Name | Struct Field | Dim2 |
|-----------|-------------|------|
| `ELMxxGetLakeHydroDz` | `dz` | 20 |
| `ELMxxGetLakeHydroZ` | `z` | 20 |
| `ELMxxGetLakeHydroZi` | `zi` | 21 |
| `ELMxxGetLakeHydroH2osoiLiq` | `h2osoi_liq` | 20 |
| `ELMxxGetLakeHydroH2osoiIce` | `h2osoi_ice` | 20 |
| `ELMxxGetLakeHydroTSoisno` | `t_soisno` | 20 |
| `ELMxxGetLakeHydroFracIceold` | `frac_iceold` | 20 |
| `ELMxxGetLakeHydroSnwRds` | `snw_rds` | 5 |
| `ELMxxGetLakeHydroTLake` | `t_lake` | 10 |
| `ELMxxGetLakeHydroLakeIcefrac` | `lake_icefrac` | 10 |

**Column 2D output:**

| C API Name | Struct Field | Dim2 |
|-----------|-------------|------|
| `ELMxxGetLakeHydroH2osoiVol` | `h2osoi_vol` | NLEVGRND=15 |

**Patch 1D (double) — 13 fields (in/out + output):**

| C API Name | Struct Field |
|-----------|-------------|
| `ELMxxGetLakeHydroQflxPrecGrnd` | `qflx_prec_grnd` |
| `ELMxxGetLakeHydroQflxSnowGrndPatch` | `qflx_snow_grnd_patch` |
| `ELMxxGetLakeHydroQflxRainGrnd` | `qflx_rain_grnd` |
| `ELMxxGetLakeHydroQflxEvapGrnd` | `qflx_evap_grnd` |
| `ELMxxGetLakeHydroQflxSubSnow` | `qflx_sub_snow` |
| `ELMxxGetLakeHydroQflxDewSnow` | `qflx_dew_snow` |
| `ELMxxGetLakeHydroQflxDewGrnd` | `qflx_dew_grnd` |
| `ELMxxGetLakeHydroQflxSnwcpIce` | `qflx_snwcp_ice` |
| `ELMxxGetLakeHydroQflxSnwcpLiq` | `qflx_snwcp_liq` |
| `ELMxxGetLakeHydroEflxShTot` | `eflx_sh_tot` |
| `ELMxxGetLakeHydroEflxShGrnd` | `eflx_sh_grnd` |
| `ELMxxGetLakeHydroEflxSoilGrnd` | `eflx_soil_grnd` |
| `ELMxxGetLakeHydroEflxGnet` | `eflx_gnet` |
| `ELMxxGetLakeHydroEflxGrndLake` | `eflx_grnd_lake` |

**Total Get functions: ~48** (34 × 1D + 11 × 2D + 1 int + 2 SPVAL)

### Compute Function

```c
void ELMxxComputeLakeHydrology(ELMxxType elm, double dtime, ELMxxErrorCode *status);
```

---

## Summary Statistics

| Kernel | Set Functions | Get Functions | Compute | Special Cases |
|--------|:------------:|:------------:|:-------:|--------------|
| SoilTemperature | 32 | 9 | 1 (dtime) | 21-layer (NLEVTOT_P1), SSW slot, urban fields |
| SoilFluxes | ~55 | ~33 | 1 (dtime) | Dual-level (col+patch), 20-layer, in/out fields, filters |
| SurfRunInfil | ~40 | 12 | 1 (dtime) | Config scalars (7), gridcell fover, dual filter |
| RootWaterUpdate | 9 | 2 | 1 (no dtime) | Simplest kernel, patch→column scatter |
| HydrologyDrainage | 35 | 18 | 1 (dtime) | 3-level index (col→topo→grid), topounit forcing |
| LakeFluxes | ~40 | 29 | 1 (no dtime) | 4-level index, lake-specific arrays (NLEVLAK=10) |
| LakeTemperature | ~36 | 21 | 1 (dtime) | 2D lake + soil outputs, _in/_out naming |
| LakeHydrology | ~40 | ~48 | 1 (dtime) | Most complex: 2D int, in/out 2D, SPVAL sentinel |
| **TOTALS** | **~287** | **~172** | **8** | |

## Special Cases to Address in Implementation

### 1. 2D Array Handling
All 2D arrays use the existing `SetView2D`/`GetView2D` pattern with `const int size[2]` parameter. Second dimensions vary:
- `NLEVTOT_P1 = 21` (SoilTemperature only — includes SSW slot)
- `NLEVTOT = 20` (SoilFluxes, lake kernels)
- `NLEVGRND = 15` (soil properties, SurfRunInfil, RootWaterUpdate, HydrologyDrainage)
- `NLEVLAK = 10` (lake kernels)
- `NLEVURB = 5` (SoilTemperature urban)
- `NLEVSNO = 5` (LakeHydrology snw_rds)
- `NLEVSNO + 1 = 6` (sabg_lyr in lake kernels)
- `NLEVTOT_P1 + 1 = 22` (SoilTemperature zi interface)

### 2. 2D Integer Arrays
`LakeHydrology.imelt` is `(nc, NLEVTOT)` integer. Needs a `SetView2DInt` / `GetView2DInt` variant: `ELMxxSetLakeHydroImelt(ELMxxType elm, const int *values, const int size[2], ELMxxErrorCode *status)`. This pattern does not yet exist in the current C API.

### 3. Config Scalar Setters
`SurfRunInfilData` has 7 scalar config fields (`origflag`, `h2osfcflag`, `e_ice`, `pc`, `mu`, `pondmx_urban`, `use_modified_infil`). These need scalar setter functions: `ELMxxSetSurfRunInfilEIce(ELMxxType elm, double value, ELMxxErrorCode *status)`. This is a new pattern (scalar, not array).

### 4. dtime Argument
6 of 8 kernels need `dtime` in their Compute function. Two (RootWaterUpdate, LakeFluxes) do not.

### 5. In/Out Fields
Several kernels modify input fields in-place (SoilFluxes: 10 fields; LakeHydrology: multiple 2D arrays + 1D scalars). These need both Set and Get functions.

### 6. Fortran 1→0 Based Index Conversion
Filters and index maps (`col_pfti`, `patch_column`, `col_topounit`, `col_gridcell`) store 0-based C++ indices in the Data structs, but Fortran diagnostic binary uses 1-based. The C API caller is responsible for providing 0-based indices.

### 7. Multi-Level Indexing
- SoilFluxes: column + patch + landunit
- SurfRunInfil: column + gridcell
- RootWaterUpdate: column + patch
- HydrologyDrainage: column + topounit + gridcell
- Lake kernels: column + patch + topounit + gridcell

These may require extending the `_p_ELMxx` internal struct beyond `naturalCol`/`naturalPatch`/`urban` to include lake-specific and hydrology-specific data sections.

### 8. SPVAL Sentinel Values
LakeHydrology outputs `snot_top`, `dTdz_top`, `snw_rds_top`, `sno_liq_top` can be `SPVAL = 1.0e36` (when no snow layers exist). The Get functions should pass these through unchanged.
