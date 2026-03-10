# ELMxx Data Struct Complete Field Inventory

> Generated for IntegrationState.h design — every field from all 14 physics kernel data headers.

---

## Foundation: Type Aliases (`DataTypes.h`)

```cpp
using I4   = std::int32_t;
using I8   = std::int64_t;
using R4   = float;
using R8   = double;
using Real = double;  // (float if -DSINGLE_PRECISION)

// Device views (via macro expansion):
//   Array1DReal = Kokkos::View<Real*,   MemLayout, DefaultExecSpace>
//   Array2DReal = Kokkos::View<Real**,  MemLayout, DefaultExecSpace>
//   Array1DI4   = Kokkos::View<I4*,     MemLayout, DefaultExecSpace>
//   Array2DI4   = Kokkos::View<I4**,    MemLayout, DefaultExecSpace>
//   (similarly 3D–5D, R4, R8, I8 variants)
//
// Host views:
//   HostArray1DReal = Kokkos::View<Real*, HostMemLayout, HostMemSpace>
//   ... etc.
```

---

## Constants (`Constants.h`)

### Physical Constants

| Name | Value | Units |
|------|-------|-------|
| TFRZ | 273.15 | K |
| HFUS | 3.337e5 | J/kg |
| HVAP | 2.501e6 | J/kg |
| HSUB | HFUS + HVAP | J/kg |
| DENICE | 917.0 | kg/m³ |
| DENH2O | 1000.0 | kg/m³ |
| CPLIQ | 4.188e3 | J/(kg·K) |
| CPICE | 2.11727e3 | J/(kg·K) |
| TKWAT | 0.57 | W/(m·K) |
| TKICE | 2.290 | W/(m·K) |
| TKAIR | 0.023 | W/(m·K) |
| ZLND | 0.01 | m |
| ZSNO | 0.0024 | m |
| GRAV | 9.80616 | m/s² |
| CPAIR | 1004.64 | J/(kg·K) |
| VKC | 0.4 | — |
| SB | 5.670374419e-8 | W/(m²·K⁴) |
| CNFAC | 0.5 | — |
| CAPR | 0.34 | — |
| SPVAL | 1.0e36 | — |
| RPI | 3.14159265358979323846 | — |
| AVOGAD | 6.02214e26 | 1/kmol |
| BOLTZ | 1.38065e-23 | J/K |
| RGAS | AVOGAD * BOLTZ | J/(kmol·K) |
| MWWV | 18.016 | kg/kmol |
| RWV | RGAS / MWWV | J/(kg·K) |
| ROVERG | RWV / GRAV * 1000.0 | K/m |
| SECSPDAY | 86400.0 | s |
| SNW_RDS_MIN | 54.526 | µm |

### Column Type Codes

| Name | Value |
|------|-------|
| ICOL_ROOF | 71 |
| ICOL_SUNWALL | 72 |
| ICOL_SHADEWALL | 73 |
| ICOL_ROAD_IMPERV | 74 |
| ICOL_ROAD_PERV | 75 |

### Landunit Type Codes

| Name | Value |
|------|-------|
| ISTSOIL | 1 |
| ISTCROP | 2 |
| ISTICE | 3 |
| ISTICE_MEC | 4 |
| ISTDLAK | 5 |
| ISTWET | 6 |
| ISTURB_TBD | 7 |
| ISTURB_HD | 8 |
| ISTURB_MD | 9 |

### Grid Dimensions

| Name | Value | Description |
|------|-------|-------------|
| NUMRAD | 2 | VIS, NIR |
| NLEVSNO | 5 | Max snow layers |
| NLEVSOI | 10 | Hydrologically active soil layers |
| NLEVGRND | 15 | Total soil + bedrock layers |
| NLEVTOT | 20 | NLEVSNO + NLEVGRND (combined snow + soil) |
| NLEVLAK | 10 | Lake model layers |
| NLEVURB | 5 | Urban building/road layers |
| NUMPFT | 16 | PFT types |
| CANOPY_FLUX_ITMAX | 41 | Max N-R iterations |
| CANOPY_FLUX_ITMIN | 3 | Min iterations before convergence check |

### Derived (in `SoilTemperatureData.h`)

| Name | Value | Description |
|------|-------|-------------|
| NLEVTOT_P1 | 21 | NLEVSNO + 1 + NLEVGRND (snow + SSW + soil) |

---

## Macro Definitions (`KokkosViewMacros.h`)

```cpp
#define DECLARE_HOST_VIEW(suffix, name)   HostArray##suffix name##H;
#define DECLARE_DEVICE_VIEW(suffix, name) Array##suffix name;

#define DECLARE_DUAL_VIEWS(suffix, name) \
  HostArray##suffix name##H; \
  Array##suffix name;

#define ALLOCATE_VIEW_NO_INIT(viewname, type, ...) \
  viewname = type(#viewname, __VA_ARGS__);

#define ALLOCATE_VIEW(viewname, type, ...) \
  ALLOCATE_VIEW_NO_INIT(viewname, type, __VA_ARGS__) \
  Kokkos::deep_copy(viewname, 0.0);

#define ALLOCATE_VIEW_INT(viewname, type, ...) \
  ALLOCATE_VIEW_NO_INIT(viewname, type, __VA_ARGS__) \
  Kokkos::deep_copy(viewname, 0);

#define ALLOCATE_DEVICE_VIEW(viewname, type, ...)     ALLOCATE_VIEW(viewname, type, __VA_ARGS__)
#define ALLOCATE_HOST_VIEW(viewname, type, ...)       ALLOCATE_VIEW(viewname##H, type, __VA_ARGS__)
#define ALLOCATE_DEVICE_VIEW_INT(viewname, type, ...) ALLOCATE_VIEW_INT(viewname, type, __VA_ARGS__)
#define ALLOCATE_HOST_VIEW_INT(viewname, type, ...)   ALLOCATE_VIEW_INT(viewname##H, type, __VA_ARGS__)

#define ALLOCATE_DUAL_VIEWS(viewname, suffix, ...) \
  ALLOCATE_VIEW(viewname##H, HostArray##suffix, __VA_ARGS__) \
  ALLOCATE_VIEW(viewname, Array##suffix, __VA_ARGS__)
```

---

## 1. `NaturalColumnData`

**File:** `NaturalColumnData.h` | **Index dim:** `numColumns` | **Nested sub-structs:** None

| # | Field | Type | 2D Dim | Category |
|---|-------|------|--------|----------|
| 1 | `snl` | Array1DI4 | — | SurfRad input |
| 2 | `snow_depth` | Array1DReal | — | SurfRad input |
| 3 | `frac_sno` | Array1DReal | — | SurfRad input |
| 4 | `albgrd` | Array2DReal | NUMRAD | SurfRad input |
| 5 | `albgri` | Array2DReal | NUMRAD | SurfRad input |
| 6 | `albsod` | Array2DReal | NUMRAD | SurfRad input |
| 7 | `albsoi` | Array2DReal | NUMRAD | SurfRad input |
| 8 | `albsnd_hst` | Array2DReal | NUMRAD | SurfRad input |
| 9 | `albsni_hst` | Array2DReal | NUMRAD | SurfRad input |
| 10 | `flx_absdv` | Array2DReal | NLEVSNO+1 | SurfRad input |
| 11 | `flx_absdn` | Array2DReal | NLEVSNO+1 | SurfRad input |
| 12 | `flx_absiv` | Array2DReal | NLEVSNO+1 | SurfRad input |
| 13 | `flx_absin` | Array2DReal | NLEVSNO+1 | SurfRad input |
| 14 | `sub_surf_abs_SW` | Array1DReal | — | SurfRad output |
| 15 | `h2osno` | Array1DReal | — | CanHyd input |
| 16 | `int_snow` | Array1DReal | — | CanHyd input |
| 17 | `h2osfc` | Array1DReal | — | CanHyd input |
| 18 | `micro_sigma` | Array1DReal | — | CanHyd input |
| 19 | `n_melt` | Array1DReal | — | CanHyd input |
| 20 | `t_grnd` | Array1DReal | — | CanHyd input |
| 21 | `do_capsnow` | Array1DI4 | — | CanHyd input |
| 22 | `qflx_snow_melt` | Array1DReal | — | CanHyd input |
| 23 | `forc_t_col` | Array1DReal | — | CanHyd input |
| 24 | `frac_sno_eff` | Array1DReal | — | CanHyd output |
| 25 | `frac_h2osfc` | Array1DReal | — | CanHyd output |
| 26 | `qflx_rain_grnd` | Array1DReal | — | CanHyd output |
| 27 | `qflx_snow_grnd` | Array1DReal | — | CanHyd output |
| 28 | `t_h2osfc` | Array1DReal | — | CanTemp input |
| 29 | `t_soisno` | Array2DReal | NLEVTOT | CanTemp input |
| 30 | `h2osoi_liq` | Array2DReal | NLEVTOT | CanTemp input |
| 31 | `h2osoi_ice` | Array2DReal | NLEVTOT | CanTemp input |
| 32 | `dz` | Array2DReal | NLEVTOT | CanTemp input |
| 33 | `watsat` | Array2DReal | NLEVSOI | CanTemp input |
| 34 | `watfc` | Array2DReal | NLEVSOI | CanTemp input |
| 35 | `sucsat` | Array2DReal | NLEVSOI | CanTemp input |
| 36 | `bsw` | Array2DReal | NLEVSOI | CanTemp input |
| 37 | `smpmin` | Array1DReal | — | CanTemp input |
| 38 | `forc_pbot_col` | Array1DReal | — | CanTemp input |
| 39 | `forc_q_col` | Array1DReal | — | CanTemp input |
| 40 | `forc_th_col` | Array1DReal | — | CanTemp input |
| 41 | `emg` | Array1DReal | — | CanTemp output |
| 42 | `htvp` | Array1DReal | — | CanTemp output |
| 43 | `zii` | Array1DReal | — | CanTemp output |
| 44 | `z0mg` | Array1DReal | — | CanTemp output |
| 45 | `z0hg` | Array1DReal | — | CanTemp output |
| 46 | `z0qg` | Array1DReal | — | CanTemp output |
| 47 | `qg` | Array1DReal | — | CanTemp output |
| 48 | `qg_snow` | Array1DReal | — | CanTemp output |
| 49 | `qg_soil` | Array1DReal | — | CanTemp output |
| 50 | `qg_h2osfc` | Array1DReal | — | CanTemp output |
| 51 | `dqgdT` | Array1DReal | — | CanTemp output |
| 52 | `soilalpha` | Array1DReal | — | CanTemp output |
| 53 | `soilbeta` | Array1DReal | — | CanTemp output |
| 54 | `t_ssbef` | Array2DReal | NLEVTOT | CanTemp output |
| 55 | `t_h2osfc_bef` | Array1DReal | — | CanTemp output |
| 56 | `thv` | Array1DReal | — | CanTemp output |
| 57 | `forc_u_col` | Array1DReal | — | BGFlux input |
| 58 | `forc_v_col` | Array1DReal | — | BGFlux input |
| 59 | `forc_rho_col` | Array1DReal | — | BGFlux input |
| 60 | `ugust_col` | Array1DReal | — | BGFlux input |
| 61 | `forc_lwrad_col` | Array1DReal | — | CanFlux input |

**Total: 61 fields** (49 × Array1DReal, 2 × Array1DI4, 10 × Array2DReal)

---

## 2. `NaturalPatchData`

**File:** `NaturalPatchData.h` | **Index dim:** `numPatches` | **Nested sub-structs:** None

| # | Field | Type | 2D Dim | Category |
|---|-------|------|--------|----------|
| 1 | `patch_column` | Array1DI4 | — | Topology |
| 2 | `forc_solad` | Array2DReal | NUMRAD | SurfRad input |
| 3 | `forc_solai` | Array2DReal | NUMRAD | SurfRad input |
| 4 | `albd` | Array2DReal | NUMRAD | SurfRad input |
| 5 | `albi` | Array2DReal | NUMRAD | SurfRad input |
| 6 | `fabd` | Array2DReal | NUMRAD | SurfRad input |
| 7 | `fabi` | Array2DReal | NUMRAD | SurfRad input |
| 8 | `ftdd` | Array2DReal | NUMRAD | SurfRad input |
| 9 | `ftid` | Array2DReal | NUMRAD | SurfRad input |
| 10 | `ftii` | Array2DReal | NUMRAD | SurfRad input |
| 11 | `elai` | Array1DReal | — | SurfRad input |
| 12 | `esai` | Array1DReal | — | CanHyd input |
| 13 | `dewmx` | Array1DReal | — | CanHyd input |
| 14 | `frac_veg_nosno` | Array1DI4 | — | CanHyd input |
| 15 | `h2ocan` | Array1DReal | — | CanHyd in/out |
| 16 | `forc_rain` | Array1DReal | — | CanHyd input |
| 17 | `forc_snow` | Array1DReal | — | CanHyd input |
| 18 | `forc_t` | Array1DReal | — | CanHyd input |
| 19 | `wtcol` | Array1DReal | — | CanHyd input |
| 20 | `patch_itype` | Array1DI4 | — | CanHyd input |
| 21 | `qflx_prec_intr` | Array1DReal | — | CanHyd output |
| 22 | `qflx_prec_grnd` | Array1DReal | — | CanHyd output |
| 23 | `qflx_rain_grnd_patch` | Array1DReal | — | CanHyd output |
| 24 | `qflx_snow_grnd_patch` | Array1DReal | — | CanHyd output |
| 25 | `fwet` | Array1DReal | — | CanHyd output |
| 26 | `fdry` | Array1DReal | — | CanHyd output |
| 27 | `tlai_z` | Array1DReal | — | SunShade input |
| 28 | `fsun_z` | Array1DReal | — | SunShade input |
| 29 | `fabd_sun_z` | Array1DReal | — | SunShade input |
| 30 | `fabd_sha_z` | Array1DReal | — | SunShade input |
| 31 | `fabi_sun_z` | Array1DReal | — | SunShade input |
| 32 | `fabi_sha_z` | Array1DReal | — | SunShade input |
| 33 | `nrad` | Array1DI4 | — | SunShade input |
| 34 | `parsun_z` | Array1DReal | — | SunShade output |
| 35 | `parsha_z` | Array1DReal | — | SunShade output |
| 36 | `laisun_z` | Array1DReal | — | SunShade output |
| 37 | `laisha_z` | Array1DReal | — | SunShade output |
| 38 | `laisun` | Array1DReal | — | SunShade output |
| 39 | `laisha` | Array1DReal | — | SunShade output |
| 40 | `htop` | Array1DReal | — | CanTemp input |
| 41 | `forc_hgt_patch` | Array1DReal | — | CanTemp input |
| 42 | `emv` | Array1DReal | — | CanTemp output |
| 43 | `thm` | Array1DReal | — | CanTemp output |
| 44 | `z0m` | Array1DReal | — | CanTemp output |
| 45 | `z0mv` | Array1DReal | — | CanTemp output |
| 46 | `z0hv` | Array1DReal | — | CanTemp output |
| 47 | `z0qv` | Array1DReal | — | CanTemp output |
| 48 | `displa` | Array1DReal | — | CanTemp output |
| 49 | `forc_hgt_u_patch` | Array1DReal | — | CanTemp output |
| 50 | `forc_hgt_t_patch` | Array1DReal | — | CanTemp output |
| 51 | `forc_hgt_q_patch` | Array1DReal | — | CanTemp output |
| 52 | `eflx_sh_tot` | Array1DReal | — | CanTemp output |
| 53 | `eflx_lh_tot` | Array1DReal | — | CanTemp output |
| 54 | `cgrnd` | Array1DReal | — | CanTemp output |
| 55 | `cgrnds` | Array1DReal | — | CanTemp output |
| 56 | `cgrndl` | Array1DReal | — | CanTemp output |
| 57 | `qflx_evap_tot` | Array1DReal | — | CanTemp output |
| 58 | `qflx_evap_veg` | Array1DReal | — | CanTemp output |
| 59 | `qflx_tran_veg` | Array1DReal | — | CanTemp output |
| 60 | `eflx_sh_veg` | Array1DReal | — | CanTemp output |
| 61 | `t_veg` | Array1DReal | — | CanFlux input |
| 62 | `btran` | Array1DReal | — | CanFlux input |
| 63 | `dleaf` | Array1DReal | — | CanFlux input |
| 64 | `rssun_iter` | Array2DReal | CANOPY_FLUX_ITMAX (41) | CanFlux input |
| 65 | `rssha_iter` | Array2DReal | CANOPY_FLUX_ITMAX (41) | CanFlux input |
| 66 | `rb1` | Array1DReal | — | CanFlux output |
| 67 | `ustar` | Array1DReal | — | CanFlux output |
| 68 | `obu` | Array1DReal | — | CanFlux output |
| 69 | `um_patch` | Array1DReal | — | CanFlux output |
| 70 | `rssun` | Array1DReal | — | CanFlux output |
| 71 | `rssha` | Array1DReal | — | CanFlux output |
| 72 | `ram1` | Array1DReal | — | BGFlux output |
| 73 | `taux` | Array1DReal | — | BGFlux output |
| 74 | `tauy` | Array1DReal | — | BGFlux output |
| 75 | `eflx_sh_grnd` | Array1DReal | — | BGFlux output |
| 76 | `eflx_sh_snow` | Array1DReal | — | BGFlux output |
| 77 | `eflx_sh_soil` | Array1DReal | — | BGFlux output |
| 78 | `eflx_sh_h2osfc` | Array1DReal | — | BGFlux output |
| 79 | `qflx_evap_soi` | Array1DReal | — | BGFlux output |
| 80 | `qflx_ev_snow` | Array1DReal | — | BGFlux output |
| 81 | `qflx_ev_soil` | Array1DReal | — | BGFlux output |
| 82 | `qflx_ev_h2osfc` | Array1DReal | — | BGFlux output |
| 83 | `dlrad` | Array1DReal | — | BGFlux output |
| 84 | `ulrad` | Array1DReal | — | BGFlux output |
| 85 | `t_ref2m` | Array1DReal | — | BGFlux output |
| 86 | `t_ref2m_r` | Array1DReal | — | BGFlux output |
| 87 | `q_ref2m` | Array1DReal | — | BGFlux output |
| 88 | `rh_ref2m` | Array1DReal | — | BGFlux output |
| 89 | `rh_ref2m_r` | Array1DReal | — | BGFlux output |
| 90 | `fsa` | Array1DReal | — | SurfRad output |
| 91 | `fsr` | Array1DReal | — | SurfRad output |
| 92 | `sabv` | Array1DReal | — | SurfRad output |
| 93 | `sabg` | Array1DReal | — | SurfRad output |
| 94 | `sabg_soil` | Array1DReal | — | SurfRad output |
| 95 | `sabg_snow` | Array1DReal | — | SurfRad output |
| 96 | `sabg_pen` | Array1DReal | — | SurfRad output |
| 97 | `fsa_r` | Array1DReal | — | SurfRad output |
| 98 | `fsun` | Array1DReal | — | SurfRad output |
| 99 | `sabg_lyr` | Array2DReal | NLEVSNO+1 | SurfRad output |
| 100 | `parveg` | Array1DReal | — | SurfRad output |
| 101 | `fsr_vis_d` | Array1DReal | — | SurfRad output |
| 102 | `fsr_vis_i` | Array1DReal | — | SurfRad output |
| 103 | `fsr_nir_d` | Array1DReal | — | SurfRad output |
| 104 | `fsr_nir_i` | Array1DReal | — | SurfRad output |
| 105 | `fsds_vis_d` | Array1DReal | — | SurfRad output |
| 106 | `fsds_vis_i` | Array1DReal | — | SurfRad output |
| 107 | `fsds_nir_d` | Array1DReal | — | SurfRad output |
| 108 | `fsds_nir_i` | Array1DReal | — | SurfRad output |

**Total: 108 fields** (84 × Array1DReal, 4 × Array1DI4, 11 × Array2DReal, 1 × Array2DReal NLEVSNO+1)

---

## 3. `SoilTemperatureData`

**File:** `SoilTemperatureData.h` | **Index dim:** `numCols` | **Nested sub-structs:** None

Uses local macros: `SOILTEMP_DECLARE_DEVICE_VIEW(TYPE, DIM, NAME)` → `Kokkos::View<TYPE DIM, DefaultExecSpace>`

| # | Field | Type (raw) | Dim | 2D Dim | Category |
|---|-------|-----------|-----|--------|----------|
| 1 | `numCols` | int (scalar) | — | — | metadata |
| 2 | `dtime` | double (scalar) | — | — | metadata |
| 3 | `dz` | View\<double\*\*\> | (nc, NLEVTOT_P1) | 21 | Geometry |
| 4 | `z` | View\<double\*\*\> | (nc, NLEVTOT_P1) | 21 | Geometry |
| 5 | `zi` | View\<double\*\*\> | (nc, NLEVTOT_P1+1) | 22 | Geometry |
| 6 | `snl` | View\<int\*\> | (nc) | — | Snow meta |
| 7 | `t_soisno` | View\<double\*\*\> | (nc, NLEVTOT_P1) | 21 | State |
| 8 | `h2osoi_liq` | View\<double\*\*\> | (nc, NLEVTOT_P1) | 21 | State |
| 9 | `h2osoi_ice` | View\<double\*\*\> | (nc, NLEVTOT_P1) | 21 | State |
| 10 | `t_h2osfc` | View\<double\*\> | (nc) | — | State |
| 11 | `h2osno` | View\<double\*\> | (nc) | — | State |
| 12 | `frac_sno_eff` | View\<double\*\> | (nc) | — | Fractions |
| 13 | `frac_h2osfc` | View\<double\*\> | (nc) | — | Fractions |
| 14 | `h2osfc` | View\<double\*\> | (nc) | — | Fractions |
| 15 | `dz_h2osfc` | View\<double\*\> | (nc) | — | Fractions |
| 16 | `watsat` | View\<double\*\*\> | (nc, NLEVGRND) | 15 | Soil prop |
| 17 | `tkmg` | View\<double\*\*\> | (nc, NLEVGRND) | 15 | Soil prop |
| 18 | `tkdry` | View\<double\*\*\> | (nc, NLEVGRND) | 15 | Soil prop |
| 19 | `tksatu` | View\<double\*\*\> | (nc, NLEVGRND) | 15 | Soil prop |
| 20 | `csol` | View\<double\*\*\> | (nc, NLEVGRND) | 15 | Soil prop |
| 21 | `sucsat` | View\<double\*\*\> | (nc, NLEVGRND) | 15 | Soil prop |
| 22 | `bsw` | View\<double\*\*\> | (nc, NLEVGRND) | 15 | Soil prop |
| 23 | `nlevbed` | View\<int\*\> | (nc) | — | Soil prop |
| 24 | `hs_soil` | View\<double\*\> | (nc) | — | Surface BC |
| 25 | `hs_top_snow` | View\<double\*\> | (nc) | — | Surface BC |
| 26 | `hs_h2osfc` | View\<double\*\> | (nc) | — | Surface BC |
| 27 | `dhsdT` | View\<double\*\> | (nc) | — | Surface BC |
| 28 | `sabg_lyr` | View\<double\*\*\> | (nc, NLEVTOT_P1) | 21 | Surface BC |
| 29 | `eflx_bot` | View\<double\*\> | (nc) | — | Surface BC |
| 30 | `col_itype` | View\<int\*\> | (nc) | — | Type/flags |
| 31 | `col_is_soil` | View\<int\*\> | (nc) | — | Type/flags |
| 32 | `col_is_crop` | View\<int\*\> | (nc) | — | Type/flags |
| 33 | `lun_itype` | View\<int\*\> | (nc) | — | Type/flags |
| 34 | `t_building` | View\<double\*\> | (nc) | — | Urban |
| 35 | `thk_urban` | View\<double\*\*\> | (nc, NLEVURB) | 5 | Urban |
| 36 | `cv_urban` | View\<double\*\*\> | (nc, NLEVURB) | 5 | Urban |
| 37 | `t_soisno_out` | View\<double\*\*\> | (nc, NLEVTOT_P1) | 21 | Output |
| 38 | `t_h2osfc_out` | View\<double\*\> | (nc) | — | Output |
| 39 | `h2osoi_liq_out` | View\<double\*\*\> | (nc, NLEVTOT_P1) | 21 | Output |
| 40 | `h2osoi_ice_out` | View\<double\*\*\> | (nc, NLEVTOT_P1) | 21 | Output |
| 41 | `xmf` | View\<double\*\> | (nc) | — | Output |
| 42 | `t_grnd_out` | View\<double\*\> | (nc) | — | Output |
| 43 | `eflx_building_heat` | View\<double\*\> | (nc) | — | Output |
| 44 | `fact_out` | View\<double\*\*\> | (nc, NLEVTOT_P1) | 21 | Diagnostic |
| 45 | `fn_out` | View\<double\*\*\> | (nc, NLEVTOT_P1) | 21 | Diagnostic |

**Total: 45 fields** (2 scalars, 16 × 1D double, 5 × 1D int, 22 × 2D)

---

## 4. `SoilFluxesData`

**File:** `SoilFluxesData.h` | **Index dims:** `numCols`, `numPatches` | **Nested sub-structs:** None

Uses local macros: `SOILFLX_DECLARE_DEVICE_VIEW(TYPE, DIM, NAME)`

| # | Field | Type | Dim | 2D Dim | Category |
|---|-------|------|-----|--------|----------|
| 1 | `numCols` | int (scalar) | — | — | metadata |
| 2 | `numPatches` | int (scalar) | — | — | metadata |
| 3 | `numLandunits` | int (scalar) | — | — | metadata |
| 4 | `numFilterC` | int (scalar) | — | — | metadata |
| 5 | `numFilterP` | int (scalar) | — | — | metadata |
| 6 | `dtime` | double (scalar) | — | — | metadata |
| **Column-level 1D inputs** | | | | | |
| 7 | `snl` | View\<int\*\> | (nc) | — | col input |
| 8 | `col_itype` | View\<int\*\> | (nc) | — | col input |
| 9 | `frac_sno_eff` | View\<double\*\> | (nc) | — | col input |
| 10 | `frac_sno` | View\<double\*\> | (nc) | — | col input |
| 11 | `frac_h2osfc` | View\<double\*\> | (nc) | — | col input |
| 12 | `h2osfc` | View\<double\*\> | (nc) | — | col input |
| 13 | `t_grnd` | View\<double\*\> | (nc) | — | col input |
| 14 | `t_h2osfc` | View\<double\*\> | (nc) | — | col input |
| 15 | `t_h2osfc_bef` | View\<double\*\> | (nc) | — | col input |
| 16 | `emg` | View\<double\*\> | (nc) | — | col input |
| 17 | `htvp` | View\<double\*\> | (nc) | — | col input |
| 18 | `xmf` | View\<double\*\> | (nc) | — | col input |
| 19 | `xmf_h2osfc` | View\<double\*\> | (nc) | — | col input |
| 20 | `c_h2osfc` | View\<double\*\> | (nc) | — | col input |
| 21 | `eflx_building_heat` | View\<double\*\> | (nc) | — | col input |
| 22 | `eflx_h2osfc_to_snow` | View\<double\*\> | (nc) | — | col input |
| 23 | `forc_lwrad` | View\<double\*\> | (nc) | — | col input |
| 24 | `do_capsnow` | View\<int\*\> | (nc) | — | col input |
| 25 | `col_npfts` | View\<int\*\> | (nc) | — | col input |
| 26 | `col_pfti` | View\<int\*\> | (nc) | — | col input |
| **Column-level 2D inputs** | | | | | |
| 27 | `h2osoi_ice` | View\<double\*\*\> | (nc, NLEVTOT) | 20 | col 2D |
| 28 | `h2osoi_liq` | View\<double\*\*\> | (nc, NLEVTOT) | 20 | col 2D |
| 29 | `tssbef` | View\<double\*\*\> | (nc, NLEVTOT) | 20 | col 2D |
| 30 | `t_soisno` | View\<double\*\*\> | (nc, NLEVTOT) | 20 | col 2D |
| 31 | `fact` | View\<double\*\*\> | (nc, NLEVTOT) | 20 | col 2D |
| **Patch-level inputs** | | | | | |
| 32 | `patch_column` | View\<int\*\> | (np) | — | patch input |
| 33 | `patch_landunit` | View\<int\*\> | (np) | — | patch input |
| 34 | `frac_veg_nosno` | View\<int\*\> | (np) | — | patch input |
| 35 | `patch_active` | View\<int\*\> | (np) | — | patch input |
| 36 | `is_on_soil_col` | View\<int\*\> | (np) | — | patch input |
| 37 | `is_on_crop_col` | View\<int\*\> | (np) | — | patch input |
| 38 | `wtcol` | View\<double\*\> | (np) | — | patch input |
| 39 | `sabg_soil` | View\<double\*\> | (np) | — | patch input |
| 40 | `sabg_snow` | View\<double\*\> | (np) | — | patch input |
| 41 | `sabg` | View\<double\*\> | (np) | — | patch input |
| 42 | `dlrad` | View\<double\*\> | (np) | — | patch input |
| 43 | `ulrad` | View\<double\*\> | (np) | — | patch input |
| 44 | `cgrnds` | View\<double\*\> | (np) | — | patch input |
| 45 | `cgrndl` | View\<double\*\> | (np) | — | patch input |
| 46 | `eflx_sh_veg` | View\<double\*\> | (np) | — | patch input |
| 47 | `qflx_evap_veg` | View\<double\*\> | (np) | — | patch input |
| 48 | `qflx_tran_veg` | View\<double\*\> | (np) | — | patch input |
| 49 | `eflx_wasteheat` | View\<double\*\> | (np) | — | patch input |
| 50 | `eflx_heat_from_ac` | View\<double\*\> | (np) | — | patch input |
| 51 | `eflx_traffic` | View\<double\*\> | (np) | — | patch input |
| **Landunit flag** | | | | | |
| 52 | `urbpoi` | View\<int\*\> | (nlun) | — | landunit |
| **Filters** | | | | | |
| 53 | `filter_nolakec` | View\<int\*\> | (nfc) | — | filter |
| 54 | `filter_nolakep` | View\<int\*\> | (nfp) | — | filter |
| **Patch-level in/out** | | | | | |
| 55 | `eflx_sh_grnd` | View\<double\*\> | (np) | — | patch in/out |
| 56 | `qflx_evap_soi` | View\<double\*\> | (np) | — | patch in/out |
| 57 | `qflx_ev_snow` | View\<double\*\> | (np) | — | patch in/out |
| 58 | `qflx_ev_soil` | View\<double\*\> | (np) | — | patch in/out |
| 59 | `qflx_ev_h2osfc` | View\<double\*\> | (np) | — | patch in/out |
| 60 | `eflx_lwrad_out` | View\<double\*\> | (np) | — | patch in/out |
| 61 | `eflx_lwrad_net` | View\<double\*\> | (np) | — | patch in/out |
| 62 | `eflx_lwrad_net_u` | View\<double\*\> | (np) | — | patch in/out |
| 63 | `qflx_snwcp_liq` | View\<double\*\> | (np) | — | patch in/out |
| 64 | `qflx_snwcp_ice` | View\<double\*\> | (np) | — | patch in/out |
| **Patch-level outputs** | | | | | |
| 65 | `eflx_sh_tot` | View\<double\*\> | (np) | — | patch output |
| 66 | `eflx_sh_tot_r` | View\<double\*\> | (np) | — | patch output |
| 67 | `eflx_sh_tot_u` | View\<double\*\> | (np) | — | patch output |
| 68 | `eflx_lh_tot` | View\<double\*\> | (np) | — | patch output |
| 69 | `eflx_lh_tot_r` | View\<double\*\> | (np) | — | patch output |
| 70 | `eflx_lh_tot_u` | View\<double\*\> | (np) | — | patch output |
| 71 | `eflx_lh_vege` | View\<double\*\> | (np) | — | patch output |
| 72 | `eflx_lh_vegt` | View\<double\*\> | (np) | — | patch output |
| 73 | `eflx_lh_grnd` | View\<double\*\> | (np) | — | patch output |
| 74 | `eflx_soil_grnd` | View\<double\*\> | (np) | — | patch output |
| 75 | `eflx_soil_grnd_r` | View\<double\*\> | (np) | — | patch output |
| 76 | `eflx_soil_grnd_u` | View\<double\*\> | (np) | — | patch output |
| 77 | `eflx_lwrad_net_r` | View\<double\*\> | (np) | — | patch output |
| 78 | `eflx_lwrad_out_r` | View\<double\*\> | (np) | — | patch output |
| 79 | `eflx_lwrad_out_u` | View\<double\*\> | (np) | — | patch output |
| 80 | `qflx_evap_tot` | View\<double\*\> | (np) | — | patch output |
| 81 | `qflx_evap_can` | View\<double\*\> | (np) | — | patch output |
| 82 | `qflx_evap_grnd` | View\<double\*\> | (np) | — | patch output |
| 83 | `qflx_sub_snow` | View\<double\*\> | (np) | — | patch output |
| 84 | `qflx_dew_snow` | View\<double\*\> | (np) | — | patch output |
| 85 | `qflx_dew_grnd` | View\<double\*\> | (np) | — | patch output |
| 86 | `errsoi_patch` | View\<double\*\> | (np) | — | patch output |
| **Column-level output** | | | | | |
| 87 | `errsoi_col` | View\<double\*\> | (nc) | — | col output |
| **Scratch** | | | | | |
| 88 | `t_grnd0` | View\<double\*\> | (nc) | — | scratch |
| 89 | `tinc` | View\<double\*\> | (nc) | — | scratch |
| 90 | `egsmax` | View\<double\*\> | (nc) | — | scratch |
| 91 | `topsoil_evap_tot` | View\<double\*\> | (nc) | — | scratch |
| 92 | `egirat` | View\<double\*\> | (nc) | — | scratch |

**Total: 92 fields** (6 scalars, 86 Kokkos views)

---

## 5. `SurfRunInfilData`

**File:** `SurfRunInfilData.h` | **Index dim:** `numCols` | **Nested sub-structs:** None

Uses local macros: `SURFRUNINFL_DECLARE_VIEW(TYPE, DIM, NAME)`

| # | Field | Type | Dim | 2D Dim | Category |
|---|-------|------|-----|--------|----------|
| 1 | `numCols` | int scalar | — | — | metadata |
| 2 | `numGridcells` | int scalar | — | — | metadata |
| 3 | `numFilterHydro` | int scalar | — | — | metadata |
| 4 | `numFilterUrban` | int scalar | — | — | metadata |
| 5 | `origflag` | int scalar | — | — | config |
| 6 | `h2osfcflag` | int scalar | — | — | config |
| 7 | `e_ice` | double scalar | — | — | config |
| 8 | `pc` | double scalar | — | — | config |
| 9 | `mu` | double scalar | — | — | config |
| 10 | `dtime` | double scalar | — | — | config |
| 11 | `pondmx_urban` | double scalar | — | — | config |
| 12 | `use_modified_infil` | bool scalar | — | — | config |
| **Column metadata** | | | | | |
| 13 | `ctype` | View\<int\*\> | (nc) | — | meta |
| 14 | `col_gridcell` | View\<int\*\> | (nc) | — | meta |
| 15 | `snl` | View\<int\*\> | (nc) | — | meta |
| 16 | `nlevbed` | View\<int\*\> | (nc) | — | meta |
| 17 | `col_is_soil` | View\<int\*\> | (nc) | — | meta |
| 18 | `col_is_crop` | View\<int\*\> | (nc) | — | meta |
| **2D soil arrays** | | | | | |
| 19 | `dz` | View\<double\*\*\> | (nc, NLEVGRND) | 15 | soil 2D |
| 20 | `watsat` | View\<double\*\*\> | (nc, NLEVGRND) | 15 | soil 2D |
| 21 | `hksat` | View\<double\*\*\> | (nc, NLEVGRND) | 15 | soil 2D |
| 22 | `h2osoi_liq` | View\<double\*\*\> | (nc, NLEVGRND) | 15 | soil 2D |
| 23 | `h2osoi_ice` | View\<double\*\*\> | (nc, NLEVGRND) | 15 | soil 2D |
| **1D state** | | | | | |
| 24 | `wtfact` | View\<double\*\> | (nc) | — | state |
| 25 | `zwt` | View\<double\*\> | (nc) | — | state |
| 26 | `zwt_perched` | View\<double\*\> | (nc) | — | state |
| 27 | `frost_table` | View\<double\*\> | (nc) | — | state |
| 28 | `h2osfc_thresh` | View\<double\*\> | (nc) | — | state |
| 29 | `topo_slope` | View\<double\*\> | (nc) | — | state |
| 30 | `h2osfc` | View\<double\*\> | (nc) | — | state (in/out) |
| 31 | `frac_h2osfc` | View\<double\*\> | (nc) | — | state |
| 32 | `frac_h2osfc_act` | View\<double\*\> | (nc) | — | state |
| 33 | `frac_sno_eff` | View\<double\*\> | (nc) | — | state |
| **Flux inputs** | | | | | |
| 34 | `qflx_top_soil` | View\<double\*\> | (nc) | — | flux in/out |
| 35 | `qflx_evap_grnd` | View\<double\*\> | (nc) | — | flux input |
| 36 | `qflx_floodc` | View\<double\*\> | (nc) | — | flux input |
| 37 | `qflx_snow_h2osfc` | View\<double\*\> | (nc) | — | flux input |
| 38 | `qflx_ev_soil` | View\<double\*\> | (nc) | — | flux input |
| 39 | `qflx_ev_h2osfc` | View\<double\*\> | (nc) | — | flux input |
| **Gridcell** | | | | | |
| 40 | `fover` | View\<double\*\> | (ng) | — | gridcell |
| **Filters** | | | | | |
| 41 | `filter_hydrologyc` | View\<int\*\> | (nfc_h) | — | filter |
| 42 | `filter_urbanc` | View\<int\*\> | (nfc_u) | — | filter |
| **Outputs** | | | | | |
| 43 | `qflx_surf` | View\<double\*\> | (nc) | — | output |
| 44 | `fsat` | View\<double\*\> | (nc) | — | output |
| 45 | `fcov` | View\<double\*\> | (nc) | — | output |
| 46 | `fracice` | View\<double\*\*\> | (nc, NLEVGRND) | 15 | output |
| 47 | `icefrac` | View\<double\*\*\> | (nc, NLEVGRND) | 15 | output |
| 48 | `eff_porosity` | View\<double\*\*\> | (nc, NLEVGRND) | 15 | output |
| 49 | `qflx_infl` | View\<double\*\> | (nc) | — | output |
| 50 | `qflx_h2osfc_surf` | View\<double\*\> | (nc) | — | output |
| 51 | `qflx_gross_infl_soil` | View\<double\*\> | (nc) | — | output |
| 52 | `qflx_gross_evap_soil` | View\<double\*\> | (nc) | — | output |

**Total: 52 fields** (12 scalars, 40 Kokkos views)

---

## 6. `HydrologyDrainageData`

**File:** `HydrologyDrainageData.h` | **Index dim:** `numCols` | **Nested sub-structs:** None

Uses local macros: `HYDRODRAIN_DECLARE_VIEW(TYPE, DIM, NAME)`

| # | Field | Type | Dim | 2D Dim | Category |
|---|-------|------|-----|--------|----------|
| 1 | `numCols` | int scalar | — | — | metadata |
| 2 | `numTopounits` | int scalar | — | — | metadata |
| 3 | `numGridcells` | int scalar | — | — | metadata |
| 4 | `numFilterC` | int scalar | — | — | metadata |
| 5 | `dtime` | double scalar | — | — | metadata |
| **Column metadata** | | | | | |
| 6 | `ctype` | View\<int\*\> | (nc) | — | meta |
| 7 | `lun_itype` | View\<int\*\> | (nc) | — | meta |
| 8 | `lun_urbpoi` | View\<int\*\> | (nc) | — | meta |
| 9 | `col_is_soil` | View\<int\*\> | (nc) | — | meta |
| 10 | `col_is_crop` | View\<int\*\> | (nc) | — | meta |
| 11 | `col_active` | View\<int\*\> | (nc) | — | meta |
| 12 | `col_topounit` | View\<int\*\> | (nc) | — | meta |
| 13 | `col_gridcell` | View\<int\*\> | (nc) | — | meta |
| **Column state** | | | | | |
| 14 | `h2ocan` | View\<double\*\> | (nc) | — | state |
| 15 | `h2osno` | View\<double\*\> | (nc) | — | state |
| 16 | `h2osfc` | View\<double\*\> | (nc) | — | state |
| 17 | `wa` | View\<double\*\> | (nc) | — | state |
| 18 | `begwb` | View\<double\*\> | (nc) | — | state |
| 19 | `total_plant_stored_h2o` | View\<double\*\> | (nc) | — | state |
| 20 | `h2osoi_liq_depth_intg_in` | View\<double\*\> | (nc) | — | state |
| 21 | `h2osoi_ice_depth_intg_in` | View\<double\*\> | (nc) | — | state |
| **2D soil** | | | | | |
| 22 | `dz` | View\<double\*\*\> | (nc, NLEVGRND) | 15 | soil |
| 23 | `h2osoi_liq` | View\<double\*\*\> | (nc, NLEVGRND) | 15 | soil |
| 24 | `h2osoi_ice` | View\<double\*\*\> | (nc, NLEVGRND) | 15 | soil |
| **Flux inputs** | | | | | |
| 25 | `qflx_drain_in` | View\<double\*\> | (nc) | — | flux |
| 26 | `qflx_drain_perched_in` | View\<double\*\> | (nc) | — | flux |
| 27 | `qflx_surf_in` | View\<double\*\> | (nc) | — | flux |
| 28 | `qflx_h2osfc_surf_in` | View\<double\*\> | (nc) | — | flux |
| 29 | `qflx_infl_in` | View\<double\*\> | (nc) | — | flux |
| 30 | `qflx_rsub_sat_in` | View\<double\*\> | (nc) | — | flux |
| 31 | `qflx_lnd2ocn_in` | View\<double\*\> | (nc) | — | flux |
| 32 | `qflx_qrgwl_in` | View\<double\*\> | (nc) | — | flux |
| 33 | `qflx_evap_tot` | View\<double\*\> | (nc) | — | flux |
| 34 | `qflx_snwcp_ice_in` | View\<double\*\> | (nc) | — | flux |
| 35 | `qflx_irrig` | View\<double\*\> | (nc) | — | flux |
| 36 | `f_surf_col` | View\<double\*\> | (nc) | — | flux |
| **Topounit forcing** | | | | | |
| 37 | `forc_rain` | View\<double\*\> | (nt) | — | forcing |
| 38 | `forc_snow` | View\<double\*\> | (nt) | — | forcing |
| **Gridcell** | | | | | |
| 39 | `qflx_floodg` | View\<double\*\> | (ng) | — | gridcell |
| **Filter** | | | | | |
| 40 | `filter_nolakec` | View\<int\*\> | (nfc) | — | filter |
| **Outputs** | | | | | |
| 41 | `h2osoi_vol` | View\<double\*\*\> | (nc, NLEVGRND) | 15 | output |
| 42 | `endwb` | View\<double\*\> | (nc) | — | output |
| 43 | `h2osoi_liq_depth_intg` | View\<double\*\> | (nc) | — | output |
| 44 | `h2osoi_ice_depth_intg` | View\<double\*\> | (nc) | — | output |
| 45 | `qflx_drain` | View\<double\*\> | (nc) | — | output |
| 46 | `qflx_drain_perched` | View\<double\*\> | (nc) | — | output |
| 47 | `qflx_surf` | View\<double\*\> | (nc) | — | output |
| 48 | `qflx_h2osfc_surf` | View\<double\*\> | (nc) | — | output |
| 49 | `qflx_infl` | View\<double\*\> | (nc) | — | output |
| 50 | `qflx_rsub_sat` | View\<double\*\> | (nc) | — | output |
| 51 | `qflx_lnd2ocn` | View\<double\*\> | (nc) | — | output |
| 52 | `qflx_qrgwl` | View\<double\*\> | (nc) | — | output |
| 53 | `qflx_runoff` | View\<double\*\> | (nc) | — | output |
| 54 | `qflx_runoff_u` | View\<double\*\> | (nc) | — | output |
| 55 | `qflx_runoff_r` | View\<double\*\> | (nc) | — | output |
| 56 | `qflx_snwcp_ice` | View\<double\*\> | (nc) | — | output |
| 57 | `qflx_glcice_frz` | View\<double\*\> | (nc) | — | output |
| 58 | `qflx_irr_demand` | View\<double\*\> | (nc) | — | output |

**Total: 58 fields** (5 scalars, 53 Kokkos views)

---

## 7. `RootWaterUpdateData`

**File:** `RootWaterUpdateData.h` | **Index dims:** `numCols`, `numPatches` | **Nested sub-structs:** None

Uses local macros: `ROOTWU_DECLARE_VIEW(TYPE, DIM, NAME)`

| # | Field | Type | Dim | 2D Dim | Category |
|---|-------|------|-----|--------|----------|
| 1 | `numCols` | int scalar | — | — | metadata |
| 2 | `numPatches` | int scalar | — | — | metadata |
| 3 | `numFilterC` | int scalar | — | — | metadata |
| 4 | `nlevbed` | View\<int\*\> | (nc) | — | col meta |
| 5 | `npfts` | View\<int\*\> | (nc) | — | col meta |
| 6 | `pfti` | View\<int\*\> | (nc) | — | col meta |
| 7 | `rootr_patch` | View\<double\*\*\> | (np, NLEVGRND) | 15 | patch input |
| 8 | `qflx_tran_veg_patch` | View\<double\*\> | (np) | — | patch input |
| 9 | `patch_wtcol` | View\<double\*\> | (np) | — | patch input |
| 10 | `patch_active` | View\<int\*\> | (np) | — | patch input |
| 11 | `qflx_tran_veg_col` | View\<double\*\> | (nc) | — | col input |
| 12 | `filter_hydrologyc` | View\<int\*\> | (nfc) | — | filter |
| 13 | `rootr_col` | View\<double\*\*\> | (nc, NLEVGRND) | 15 | output |
| 14 | `qflx_rootsoi` | View\<double\*\*\> | (nc, NLEVGRND) | 15 | output |

**Total: 14 fields** (3 scalars, 11 Kokkos views)

---

## 8. `UrbanViewFactors`

**File:** `UrbanData.h` | **Index dim:** `numLandunits` | **Nested sub-structs:** None

| # | Field | Type | 2D Dim | Category |
|---|-------|------|--------|----------|
| 1 | `skyFromRoad` | Array1DReal | — | view factor |
| 2 | `skyFromWall` | Array1DReal | — | view factor |
| 3 | `wallFromRoad` | Array1DReal | — | view factor |
| 4 | `roadFromWall` | Array1DReal | — | view factor |
| 5 | `otherWallFromWall` | Array1DReal | — | view factor |

**Total: 5 fields**

---

## 9. `UrbanSurfaceRadData`

**File:** `UrbanData.h` | **Index dim:** `numLandunits` | **Nested sub-structs:** None

| # | Field | Type | 2D Dim | Category |
|---|-------|------|--------|----------|
| 1 | `emissivity` | Array1DReal | — | input |
| 2 | `temperature` | Array1DReal | — | input |
| 3 | `sabsDir` | Array2DReal | NUMRAD | input |
| 4 | `sabsDif` | Array2DReal | NUMRAD | input |
| 5 | `netLongwave` | Array1DReal | — | rad output |
| 6 | `upwardLongwave` | Array1DReal | — | rad output |
| 7 | `sabg` | Array1DReal | — | rad output |
| 8 | `fsa` | Array1DReal | — | rad output |
| 9 | `fsa_u` | Array1DReal | — | rad output |
| 10 | `cgrnds` | Array1DReal | — | flux output |
| 11 | `cgrndl` | Array1DReal | — | flux output |
| 12 | `eflxShGrnd` | Array1DReal | — | flux output |
| 13 | `qflxEvapSoil` | Array1DReal | — | flux output |
| 14 | `qflxTranEvap` | Array1DReal | — | flux output |

**Total: 14 fields** (12 × Array1DReal, 2 × Array2DReal)

---

## 10. `UrbanData`

**File:** `UrbanData.h` | **Index dim:** `numLandunits` | **Nested sub-structs:** YES

**Nested sub-structs:**
- `viewFactors` — `UrbanViewFactors` (5 fields)
- `roof` — `UrbanSurfaceRadData` (14 fields)
- `sunlitWall` — `UrbanSurfaceRadData` (14 fields)
- `shadedWall` — `UrbanSurfaceRadData` (14 fields)
- `imperviousRoad` — `UrbanSurfaceRadData` (14 fields)
- `perviousRoad` — `UrbanSurfaceRadData` (14 fields)

| # | Field | Type | 2D Dim | Category |
|---|-------|------|--------|----------|
| 1 | `numLandunits` | int scalar | — | metadata |
| 2 | `canyonHWR` | Array1DReal | — | canyon geom |
| 3 | `wtRoadPerv` | Array1DReal | — | canyon geom |
| 4 | `viewFactors` | UrbanViewFactors | — | nested (5 fields) |
| 5 | `forcLwDown` | Array1DReal | — | atm forcing |
| 6 | `forcSolad` | Array2DReal | NUMRAD | atm forcing |
| 7 | `forcSolai` | Array2DReal | NUMRAD | atm forcing |
| 8 | `roof` | UrbanSurfaceRadData | — | nested (14 fields) |
| 9 | `sunlitWall` | UrbanSurfaceRadData | — | nested (14 fields) |
| 10 | `shadedWall` | UrbanSurfaceRadData | — | nested (14 fields) |
| 11 | `imperviousRoad` | UrbanSurfaceRadData | — | nested (14 fields) |
| 12 | `perviousRoad` | UrbanSurfaceRadData | — | nested (14 fields) |
| 13 | `fracSnoRoof` | Array1DReal | — | snow frac |
| 14 | `fracSnoImproad` | Array1DReal | — | snow frac |
| 15 | `fracSnoPerroad` | Array1DReal | — | snow frac |
| 16 | `forcT` | Array1DReal | — | flux forcing |
| 17 | `forcTh` | Array1DReal | — | flux forcing |
| 18 | `forcQ` | Array1DReal | — | flux forcing |
| 19 | `forcPbot` | Array1DReal | — | flux forcing |
| 20 | `forcRho` | Array1DReal | — | flux forcing |
| 21 | `forcU` | Array1DReal | — | flux forcing |
| 22 | `forcV` | Array1DReal | — | flux forcing |
| 23 | `forcHgtU` | Array1DReal | — | flux forcing |
| 24 | `forcHgtT` | Array1DReal | — | flux forcing |
| 25 | `z0Town` | Array1DReal | — | urban geom |
| 26 | `zDTown` | Array1DReal | — | urban geom |
| 27 | `htRoof` | Array1DReal | — | urban geom |
| 28 | `wtRoof` | Array1DReal | — | urban geom |
| 29 | `windHgtCanyon` | Array1DReal | — | urban geom |
| 30 | `fwetRoof` | Array1DReal | — | wet frac |
| 31 | `fwetImproad` | Array1DReal | — | wet frac |
| 32 | `taf` | Array1DReal | — | canyon air in/out |
| 33 | `qaf` | Array1DReal | — | canyon air in/out |
| 34 | `ustarUrban` | Array1DReal | — | flux output |

**Direct fields: 34** (1 scalar, 31 × Array1DReal, 2 × Array2DReal)
**Including nested sub-structs: 34 + 5 + 5×14 = 109 leaf fields**

---

## 11. `LakeData`

**File:** `LakeData.h` | **Index dims:** `numCols`, `numPatches`, `numTopounits`, `numGridcells` | **Nested sub-structs:** None

| # | Field | Type | 2D Dim | Category |
|---|-------|------|--------|----------|
| 1 | `numCols` | int scalar | — | metadata |
| 2 | `numPatches` | int scalar | — | metadata |
| 3 | `numTopounits` | int scalar | — | metadata |
| 4 | `numGridcells` | int scalar | — | metadata |
| **Mapping** | | | | |
| 5 | `patchColumn` | Array1DI4 | — | mapping |
| 6 | `patchTopounit` | Array1DI4 | — | mapping |
| 7 | `colGridcell` | Array1DI4 | — | mapping |
| **Column 1D inputs** | | | | |
| 8 | `snl` | Array1DI4 | — | col input |
| 9 | `t_grnd_in` | Array1DReal | — | col input |
| 10 | `lakedepth` | Array1DReal | — | col input |
| 11 | `lakefetch` | Array1DReal | — | col input |
| 12 | `savedtke1` | Array1DReal | — | col input |
| 13 | `ust_lake_in` | Array1DReal | — | col input |
| 14 | `z0mg_col_in` | Array1DReal | — | col input |
| **Column 2D inputs** | | | | |
| 15 | `dz` | Array2DReal | NLEVTOT | col 2D |
| 16 | `dz_lake` | Array2DReal | NLEVLAK | col 2D |
| 17 | `t_lake` | Array2DReal | NLEVLAK | col 2D |
| 18 | `t_soisno` | Array2DReal | NLEVTOT | col 2D |
| 19 | `h2osoi_liq` | Array2DReal | NLEVTOT | col 2D |
| 20 | `h2osoi_ice` | Array2DReal | NLEVTOT | col 2D |
| **Patch 1D inputs** | | | | |
| 21 | `sabg` | Array1DReal | — | patch input |
| 22 | `forc_hgt_u_patch` | Array1DReal | — | patch input |
| 23 | `forc_hgt_t_patch` | Array1DReal | — | patch input |
| 24 | `forc_hgt_q_patch` | Array1DReal | — | patch input |
| 25 | `fsds_nir_d` | Array1DReal | — | patch input |
| 26 | `fsds_nir_i` | Array1DReal | — | patch input |
| 27 | `fsr_nir_d` | Array1DReal | — | patch input |
| 28 | `fsr_nir_i` | Array1DReal | — | patch input |
| **Patch 2D inputs** | | | | |
| 29 | `sabg_lyr` | Array2DReal | NLEVSNO+1 | patch 2D |
| **Topounit forcing** | | | | |
| 30 | `forc_t` | Array1DReal | — | forcing |
| 31 | `forc_th` | Array1DReal | — | forcing |
| 32 | `forc_q` | Array1DReal | — | forcing |
| 33 | `forc_pbot` | Array1DReal | — | forcing |
| 34 | `forc_rho` | Array1DReal | — | forcing |
| 35 | `forc_u` | Array1DReal | — | forcing |
| 36 | `forc_v` | Array1DReal | — | forcing |
| 37 | `forc_lwrad` | Array1DReal | — | forcing |
| 38 | `forc_rain` | Array1DReal | — | forcing |
| 39 | `forc_snow` | Array1DReal | — | forcing |
| **Gridcell** | | | | |
| 40 | `lat` | Array1DReal | — | gridcell |
| **Column outputs** | | | | |
| 41 | `t_grnd_out` | Array1DReal | — | col output |
| 42 | `z0mg_col_out` | Array1DReal | — | col output |
| 43 | `z0hg_col` | Array1DReal | — | col output |
| 44 | `z0qg_col` | Array1DReal | — | col output |
| 45 | `ust_lake_out` | Array1DReal | — | col output |
| 46 | `betaprime` | Array1DReal | — | col output |
| 47 | `ks` | Array1DReal | — | col output |
| 48 | `ws` | Array1DReal | — | col output |
| 49 | `lake_raw` | Array1DReal | — | col output |
| **Patch outputs** | | | | |
| 50 | `eflx_sh_grnd` | Array1DReal | — | patch output |
| 51 | `eflx_sh_tot` | Array1DReal | — | patch output |
| 52 | `eflx_lh_grnd` | Array1DReal | — | patch output |
| 53 | `eflx_lh_tot` | Array1DReal | — | patch output |
| 54 | `eflx_lwrad_out` | Array1DReal | — | patch output |
| 55 | `eflx_lwrad_net` | Array1DReal | — | patch output |
| 56 | `eflx_gnet` | Array1DReal | — | patch output |
| 57 | `eflx_soil_grnd` | Array1DReal | — | patch output |
| 58 | `taux` | Array1DReal | — | patch output |
| 59 | `tauy` | Array1DReal | — | patch output |
| 60 | `qflx_evap_soi` | Array1DReal | — | patch output |
| 61 | `qflx_evap_tot` | Array1DReal | — | patch output |
| 62 | `qflx_prec_grnd` | Array1DReal | — | patch output |
| 63 | `ram1` | Array1DReal | — | patch output |
| 64 | `ram1_lake` | Array1DReal | — | patch output |
| 65 | `t_ref2m` | Array1DReal | — | patch output |
| 66 | `q_ref2m` | Array1DReal | — | patch output |
| 67 | `rh_ref2m` | Array1DReal | — | patch output |
| 68 | `t_veg` | Array1DReal | — | patch output |
| 69 | `sabg_chk` | Array1DReal | — | patch output |

**Total: 69 fields** (4 scalars, 65 Kokkos views)

---

## 12. `LakeTemperatureData`

**File:** `LakeTemperatureData.h` | **Index dims:** `numCols`, `numPatches` | **Nested sub-structs:** None

| # | Field | Type | 2D Dim | Category |
|---|-------|------|--------|----------|
| 1 | `numCols` | int scalar | — | metadata |
| 2 | `numPatches` | int scalar | — | metadata |
| 3 | `dtime` | double scalar | — | metadata |
| **Mapping** | | | | |
| 4 | `patchColumn` | Array1DI4 | — | mapping |
| **Column 1D inputs** | | | | |
| 5 | `snl` | Array1DI4 | — | col input |
| 6 | `lakedepth` | Array1DReal | — | col input |
| 7 | `etal` | Array1DReal | — | col input |
| 8 | `ks` | Array1DReal | — | col input |
| 9 | `ws` | Array1DReal | — | col input |
| 10 | `lake_raw` | Array1DReal | — | col input |
| 11 | `t_grnd` | Array1DReal | — | col input |
| 12 | `h2osno_in` | Array1DReal | — | col input |
| 13 | `snow_depth_in` | Array1DReal | — | col input |
| **Column 2D inputs** | | | | |
| 14 | `dz_lake` | Array2DReal | NLEVLAK | col 2D |
| 15 | `z_lake` | Array2DReal | NLEVLAK | col 2D |
| 16 | `dz` | Array2DReal | NLEVTOT | col 2D |
| 17 | `z` | Array2DReal | NLEVTOT | col 2D |
| 18 | `zi` | Array2DReal | NLEVTOT | col 2D |
| 19 | `t_lake_in` | Array2DReal | NLEVLAK | col 2D |
| 20 | `t_soisno_in` | Array2DReal | NLEVTOT | col 2D |
| 21 | `lake_icefrac_in` | Array2DReal | NLEVLAK | col 2D |
| 22 | `h2osoi_liq_in` | Array2DReal | NLEVTOT | col 2D |
| 23 | `h2osoi_ice_in` | Array2DReal | NLEVTOT | col 2D |
| **Soil properties** | | | | |
| 24 | `watsat` | Array2DReal | NLEVGRND | soil prop |
| 25 | `tksatu` | Array2DReal | NLEVGRND | soil prop |
| 26 | `tkmg` | Array2DReal | NLEVGRND | soil prop |
| 27 | `tkdry` | Array2DReal | NLEVGRND | soil prop |
| 28 | `csol` | Array2DReal | NLEVGRND | soil prop |
| **Patch 1D inputs** | | | | |
| 29 | `sabg` | Array1DReal | — | patch input |
| 30 | `fsds_nir_d` | Array1DReal | — | patch input |
| 31 | `fsds_nir_i` | Array1DReal | — | patch input |
| 32 | `fsr_nir_d` | Array1DReal | — | patch input |
| 33 | `fsr_nir_i` | Array1DReal | — | patch input |
| 34 | `eflx_gnet_in` | Array1DReal | — | patch input |
| 35 | `eflx_sh_tot_in` | Array1DReal | — | patch input |
| 36 | `eflx_sh_grnd_in` | Array1DReal | — | patch input |
| 37 | `eflx_soil_grnd_in` | Array1DReal | — | patch input |
| **Patch 2D inputs** | | | | |
| 38 | `sabg_lyr` | Array2DReal | NLEVSNO+1 | patch 2D |
| **Column 1D outputs** | | | | |
| 39 | `lake_icethick` | Array1DReal | — | col output |
| 40 | `savedtke1` | Array1DReal | — | col output |
| 41 | `betaprime` | Array1DReal | — | col output |
| 42 | `lakeresist` | Array1DReal | — | col output |
| 43 | `hc_soi` | Array1DReal | — | col output |
| 44 | `hc_soisno` | Array1DReal | — | col output |
| 45 | `errsoi` | Array1DReal | — | col output |
| 46 | `h2osno_out` | Array1DReal | — | col output |
| 47 | `snow_depth_out` | Array1DReal | — | col output |
| 48 | `qflx_snofrz_col` | Array1DReal | — | col output |
| 49 | `qflx_snomelt` | Array1DReal | — | col output |
| 50 | `qflx_snow_melt` | Array1DReal | — | col output |
| 51 | `eflx_snomelt` | Array1DReal | — | col output |
| **Column 2D outputs** | | | | |
| 52 | `t_lake_out` | Array2DReal | NLEVLAK | col 2D out |
| 53 | `t_soisno_out` | Array2DReal | NLEVTOT | col 2D out |
| 54 | `lake_icefrac_out` | Array2DReal | NLEVLAK | col 2D out |
| 55 | `h2osoi_liq_out` | Array2DReal | NLEVTOT | col 2D out |
| 56 | `h2osoi_ice_out` | Array2DReal | NLEVTOT | col 2D out |
| 57 | `frac_iceold` | Array2DReal | NLEVTOT | col 2D out |
| **Patch 1D outputs** | | | | |
| 58 | `eflx_sh_tot_out` | Array1DReal | — | patch output |
| 59 | `eflx_sh_grnd_out` | Array1DReal | — | patch output |
| 60 | `eflx_soil_grnd_out` | Array1DReal | — | patch output |
| 61 | `eflx_gnet_out` | Array1DReal | — | patch output |

**Total: 61 fields** (3 scalars, 58 Kokkos views)

---

## 13. `LakeHydrologyData`

**File:** `LakeHydrologyData.h` | **Index dims:** `numCols`, `numPatches`, `numTopounits`, `numGridcells` | **Nested sub-structs:** None

**Static constexpr members:** `lsadz = 0.03`, `snow_bd = 250.0`

| # | Field | Type | 2D Dim | Category |
|---|-------|------|--------|----------|
| 1 | `numCols` | int scalar | — | metadata |
| 2 | `numPatches` | int scalar | — | metadata |
| 3 | `numTopounits` | int scalar | — | metadata |
| 4 | `numGridcells` | int scalar | — | metadata |
| 5 | `dtime` | double scalar | — | metadata |
| **Mapping** | | | | |
| 6 | `patchColumn` | Array1DI4 | — | mapping |
| 7 | `patchTopounit` | Array1DI4 | — | mapping |
| 8 | `colTopounit` | Array1DI4 | — | mapping |
| 9 | `colGridcell` | Array1DI4 | — | mapping |
| **Topounit forcing** | | | | |
| 10 | `forc_rain` | Array1DReal | — | forcing (nt) |
| 11 | `forc_snow` | Array1DReal | — | forcing (nt) |
| 12 | `forc_t` | Array1DReal | — | forcing (nt) |
| **Gridcell** | | | | |
| 13 | `qflx_floodg` | Array1DReal | — | gridcell (ng) |
| **Column 1D inputs** | | | | |
| 14 | `snl` | Array1DI4 | — | col input |
| 15 | `do_capsnow` | Array1DI4 | — | col input |
| 16 | `h2osno` | Array1DReal | — | col input |
| 17 | `snow_depth` | Array1DReal | — | col input |
| 18 | `t_grnd` | Array1DReal | — | col input |
| 19 | `begwb` | Array1DReal | — | col input |
| 20 | `h2osoi_liq_depth_intg` | Array1DReal | — | col input |
| 21 | `h2osoi_ice_depth_intg` | Array1DReal | — | col input |
| 22 | `qflx_snomelt` | Array1DReal | — | col input |
| 23 | `qflx_snow_melt` | Array1DReal | — | col input |
| 24 | `eflx_snomelt` | Array1DReal | — | col input |
| **Column 2D inputs** | | | | |
| 25 | `dz` | Array2DReal | NLEVTOT | col 2D |
| 26 | `z` | Array2DReal | NLEVTOT | col 2D |
| 27 | `zi` | Array2DReal | NLEVTOT+1 | col 2D |
| 28 | `h2osoi_liq` | Array2DReal | NLEVTOT | col 2D |
| 29 | `h2osoi_ice` | Array2DReal | NLEVTOT | col 2D |
| 30 | `t_soisno` | Array2DReal | NLEVTOT | col 2D |
| 31 | `frac_iceold` | Array2DReal | NLEVTOT | col 2D |
| 32 | `snw_rds` | Array2DReal | NLEVSNO | col 2D |
| 33 | `watsat` | Array2DReal | NLEVGRND | col 2D |
| 34 | `dz_lake` | Array2DReal | NLEVLAK | col 2D |
| 35 | `t_lake` | Array2DReal | NLEVLAK | col 2D |
| 36 | `lake_icefrac` | Array2DReal | NLEVLAK | col 2D |
| 37 | `imelt` | Array2DI4 | NLEVTOT | col 2D |
| **Patch 1D inputs** | | | | |
| 38 | `qflx_evap_soi` | Array1DReal | — | patch input |
| 39 | `qflx_evap_tot` | Array1DReal | — | patch input |
| 40 | `eflx_sh_tot` | Array1DReal | — | patch input |
| 41 | `eflx_sh_grnd` | Array1DReal | — | patch input |
| 42 | `eflx_soil_grnd` | Array1DReal | — | patch input |
| 43 | `eflx_gnet` | Array1DReal | — | patch input |
| **Column 1D outputs** | | | | |
| 44 | `endwb` | Array1DReal | — | col output |
| 45 | `qflx_qrgwl` | Array1DReal | — | col output |
| 46 | `qflx_runoff` | Array1DReal | — | col output |
| 47 | `qflx_surf` | Array1DReal | — | col output |
| 48 | `qflx_drain` | Array1DReal | — | col output |
| 49 | `qflx_top_soil` | Array1DReal | — | col output |
| 50 | `qflx_sl_top_soil` | Array1DReal | — | col output |
| 51 | `qflx_floodc` | Array1DReal | — | col output |
| 52 | `qflx_infl` | Array1DReal | — | col output |
| 53 | `snowice` | Array1DReal | — | col output |
| 54 | `snowliq` | Array1DReal | — | col output |
| 55 | `h2osno_top` | Array1DReal | — | col output |
| 56 | `frac_sno_eff` | Array1DReal | — | col output |
| 57 | `snot_top` | Array1DReal | — | col output |
| 58 | `dTdz_top` | Array1DReal | — | col output |
| 59 | `snw_rds_top` | Array1DReal | — | col output |
| 60 | `sno_liq_top` | Array1DReal | — | col output |
| **Column 2D outputs** | | | | |
| 61 | `h2osoi_vol` | Array2DReal | NLEVGRND | col 2D out |
| **Patch 1D outputs** | | | | |
| 62 | `qflx_prec_grnd` | Array1DReal | — | patch output |
| 63 | `qflx_snow_grnd_patch` | Array1DReal | — | patch output |
| 64 | `qflx_rain_grnd` | Array1DReal | — | patch output |
| 65 | `qflx_evap_grnd` | Array1DReal | — | patch output |
| 66 | `qflx_sub_snow` | Array1DReal | — | patch output |
| 67 | `qflx_dew_snow` | Array1DReal | — | patch output |
| 68 | `qflx_dew_grnd` | Array1DReal | — | patch output |
| 69 | `qflx_snwcp_ice` | Array1DReal | — | patch output |
| 70 | `qflx_snwcp_liq` | Array1DReal | — | patch output |
| 71 | `eflx_grnd_lake` | Array1DReal | — | patch output |

**Total: 71 fields** (5 scalars, 66 Kokkos views)

---

## Grand Summary

| Struct | File | Fields (incl. scalars) | Nested? |
|--------|------|----------------------|---------|
| NaturalColumnData | NaturalColumnData.h | 61 | No |
| NaturalPatchData | NaturalPatchData.h | 108 | No |
| SoilTemperatureData | SoilTemperatureData.h | 45 | No |
| SoilFluxesData | SoilFluxesData.h | 92 | No |
| SurfRunInfilData | SurfRunInfilData.h | 52 | No |
| HydrologyDrainageData | HydrologyDrainageData.h | 58 | No |
| RootWaterUpdateData | RootWaterUpdateData.h | 14 | No |
| UrbanViewFactors | UrbanData.h | 5 | No |
| UrbanSurfaceRadData | UrbanData.h | 14 | No |
| UrbanData | UrbanData.h | 34 (109 leaf) | Yes (6 sub-structs) |
| LakeData | LakeData.h | 69 | No |
| LakeTemperatureData | LakeTemperatureData.h | 61 | No |
| LakeHydrologyData | LakeHydrologyData.h | 71 | No |

### 2D Dimension Constants Used

| Constant | Value | Used in |
|----------|-------|---------|
| NUMRAD | 2 | albedos, solar forcing, urban sabs |
| NLEVSNO+1 | 6 | SNICAR flx_abs*, sabg_lyr |
| NLEVSNO | 5 | snw_rds |
| NLEVSOI | 10 | watsat, watfc, sucsat, bsw (NatCol) |
| NLEVGRND | 15 | soil properties, hydrology, rootr |
| NLEVTOT | 20 | t_soisno, h2osoi_liq/ice, dz |
| NLEVTOT+1 | 21 | zi (LakeHydrology) |
| NLEVTOT_P1 | 21 | SoilTemp extended (snow+SSW+soil) |
| NLEVTOT_P1+1 | 22 | zi (SoilTemp) |
| NLEVLAK | 10 | lake layers |
| NLEVURB | 5 | urban building layers |
| CANOPY_FLUX_ITMAX | 41 | rssun_iter, rssha_iter |

### Macro Styles

| Struct | Declare macro | Allocate macro |
|--------|--------------|----------------|
| NaturalColumnData | `DECLARE_DEVICE_VIEW(suffix, name)` | `ALLOCATE_DEVICE_VIEW(name, type, ...)` |
| NaturalPatchData | `DECLARE_DEVICE_VIEW(suffix, name)` | `ALLOCATE_DEVICE_VIEW(name, type, ...)` |
| UrbanData + subs | `DECLARE_DEVICE_VIEW(suffix, name)` | `ALLOCATE_DEVICE_VIEW(name, type, ...)` |
| LakeData | `DECLARE_DEVICE_VIEW(suffix, name)` | `ALLOCATE_DEVICE_VIEW(name, type, ...)` |
| LakeTemperatureData | `DECLARE_DEVICE_VIEW(suffix, name)` | `ALLOCATE_DEVICE_VIEW(name, type, ...)` |
| LakeHydrologyData | `DECLARE_DEVICE_VIEW(suffix, name)` | `ALLOCATE_DEVICE_VIEW(name, type, ...)` |
| SoilTemperatureData | `SOILTEMP_DECLARE_DEVICE_VIEW(TYPE, DIM, NAME)` | local (undef'd at end) |
| SoilFluxesData | `SOILFLX_DECLARE_DEVICE_VIEW(TYPE, DIM, NAME)` | local (undef'd at end) |
| SurfRunInfilData | `SURFRUNINFL_DECLARE_VIEW(TYPE, DIM, NAME)` | local (undef'd at end) |
| HydrologyDrainageData | `HYDRODRAIN_DECLARE_VIEW(TYPE, DIM, NAME)` | local (undef'd at end) |
| RootWaterUpdateData | `ROOTWU_DECLARE_VIEW(TYPE, DIM, NAME)` | local (undef'd at end) |
