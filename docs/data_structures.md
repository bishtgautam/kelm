# kELM data structures: surfaces, containers, and the kernels on them

This describes how kELM stores land-surface state and which kernels read
and write each piece. **Each landunit type is its own surface, with its own
packed containers.** ELM keeps one array per variable spanning every column
type and selects columns with filters and `col_pp%itype` tests. kELM keeps
separate containers per surface and runs a kernel over one surface at a
time. The only data the surfaces share is the cell-level container `cell`.
The validated kernels and their per-kernel data structs are shared code, but
each surface has its own builders that fill those structs from its own
containers.

---

## 1. The model object

Everything lives on `_p_kELM` (`src/main/ELMImpl.h`):

| Member | Type | Indexed by | Holds |
|---|---|---|---|
| `cell` | `CellData` | rank-local gridcell | the atmospheric forcing, air density and zenith angle derived from it, lat/lon, the cell's static surface parameters; the only data the surfaces share |
| `naturalCol` | `NaturalColumnData` | natural column (one per cell) | soil/snow column state of the vegetated landunit |
| `naturalPatch` | `NaturalPatchData` | natural patch (17 PFTs per column) | canopy, fluxes, radiation per PFT |
| `lakeCol` | `LakeColumnData` | lake column (its one patch, weight 1, merged in) | lake + sediment column state, and the lake patch's fluxes and radiation |
| `glacier` | `GlacierColumnData` | glacier column (its one bare-ice patch, weight 1, merged in) | snow over `NLEVGRND` ice layers, and the patch's fluxes and radiation (§4.5) |
| `urban` | `UrbanData` | packed urban landunit | canyon geometry, landunit forcing, canyon air, building state; and one record per surface (`roof`, `sunlitWall`, `shadedWall`, `imperviousRoad`, `perviousRoad`), each one ELM urban column and its patch; the roads' soil (`imperviousRoadSoil`, `perviousRoadSoil`) |
| `shared` | `SharedKernelMetadata` | natural filters | the natural surface's filters and kernel scratch |
| `urbanAux` | struct in `ELMImpl.h` | urban landunit | the active-landunit filter, constant topology, stand-ins for members a surface lacks, per-call scratch (never restarted) |
| `hist` | `HistoryData` | natural column (= cell) | h0 accumulators; per-cell landunit weights for the cell mean |

All are Kokkos views allocated once at init. Every persistent view is in the
restart registry (§7).

---

## 2. Packing and index maps

Packed order is the subgrid's (`kelmKokkosStateMod`): ascending subgrid
index, active or not. A 0%-weight landunit is **inactive, not absent**. It
holds state, and no physics runs on it.

```
cell g ── natural landunit ── 1 column (naturalCol c)  ── 17 patches (naturalPatch, pfti..pfti+16)
       ├─ lake landunit    ── 1 column (lakeCol k), its one patch merged in              [if any]
       └─ urban TBD/HD/MD  ── 1 landunit each (urban k) ── 5 surface records (urban.roof .. urban.perviousRoad), each indexed by k
```

Packed urban landunits are **density-class major**: all TBD landunits on
the rank, then all HD, then all MD. A cell's three urban landunits are not
adjacent. Every cross-surface lookup is an explicit map, never positional
arithmetic between surfaces:

| Map | Where | Meaning |
|---|---|---|
| `urban.gridcell(k)`, `lakeCol.col_gridcell(c)`, `naturalCol.col_gridcell(c)` | landunit / column | the cell (`cell`) each surface reads its forcing and statics from |
| `urban.<surface>.*(k)` | landunit | that surface's column and patch: column = patch = landunit inside a record |
| `hist.urb_lun_ptr/idx`, `hist.lake_of_natcol` | per cell | which urban landunits / lake column belong to a cell |

These are `TOPO` registry fields: rebuilt at init, never written to restarts.

---

## 3. The column layer layouts

Two structs hold the layer state every column-type surface uses
(`src/data_types/`):

- `ThermalLayerData thermal`: `nlev`, `t_soisno_soi`, `dz_soi`, `zc_soi`
  (n, nlev) and `zi_soi` (n, nlev+1). The layer count is a constructor
  argument.
- `SnowSoilColumnData snowsoil`: the snow layers and their aerosol masses,
  `snl`, `h2osno`, `snow_depth`, `int_snow`, `frac_sno`, `frac_sno_eff`,
  `n_melt`, `do_capsnow`; the combined `z`/`zi`; the layer water
  `h2osoi_liq_soi`/`h2osoi_ice_soi` (n, nlev); the water fluxes on them and
  `forc_t_col`. Constructed with `(n, nlev)`.

`NaturalColumnData` embeds both with `NLEVGRND` layers; so do the urban
roof and roads (§4). The snow kernels and `CanopyHydrologyColumn` take a
`const SnowSoilColumnData &`.

A column's layer stack exists in **four representations**. The split
views are the master copy.

| View family | Extent | Order | Used by |
|---|---|---|---|
| `*_sno` (`t_soisno_sno`, `h2osoi_liq_sno`, `dz_sno`, ...) | `NLEVSNO` = 5 | **reversed**: slot 0 is the snow layer touching the ground, slot `-snl-1` the top (`SnowIndexing.h`) | snow kernels (master copy) |
| `*_soi` (`thermal.t_soisno_soi`, `snowsoil.h2osoi_liq_soi`, `thermal.dz_soi`, ...) | `nlev` (`NLEVGRND` = 15 on natural columns) | layer j at slot j-1 | hydrology (master copy) |
| combined (`t_soisno`, `h2osoi_liq`, `dz`, `z`, `zi`) | `NLEVTOT` = 20 | ELM-ordered: snow ELM -4..0 at 0..4, soil 1..15 at 5..19 | CanopyTemperature, SoilFluxes, ground heat flux; refreshed from the split views before use (`RefreshCombinedFromSplitCol`) |
| `*_p1` (`t_soisno_p1`, `dz_p1`, `z_p1`, `zi_p1`) | `NLEVTOT_P1` = 21 | snow 0..4 ELM-ordered, **standing-water (SSW) node at 5**, soil at 6..20 | SoilTemperature only; expanded from the split views before the solve and collapsed back after |

In `_p1`, the slot after the bottom snow layer (4) is the SSW node (5), not
soil layer 1 (6). Code must use `SoilTempCon::below(j)`, never `j + 1`.

The BGC inputs (`BgcInputs`, `CH4ColumnIn`) hold copies of the snow layers in
ELM order, slot j+4 for ELM layer j (-4..0). They end in `*_sno_elm`
(`t_soisno_sno_elm`, `dz_sno_elm`, ...), because `*_sno` alone means reversed.

Lake columns use a fifth convention: ELM's combined snow + lake + ground
index (`LakeColumnData.h`), because the lake kernels were validated in it.

---

## 4. The urban surface

### 4.1 What ELM does

ELM's urban landunit has five columns, each an ordinary entry in the global
column arrays, distinguished by `col_pp%itype`:

| ELM column type | `itype` | layers that exist | water | snow |
|---|---|---|---|---|
| roof | 71 | 1..`nlevurb` (5), from `THICK_ROOF` | ponds to `pondmx_urban` | yes |
| sunlit wall | 72 | 1..5, from `THICK_WALL` | none | none (no precipitation) |
| shaded wall | 73 | 1..5 | none | none |
| impervious road | 74 | 1..15 (soil grid); top `NLEV_IMPROAD` with road thermal properties | ponds to `pondmx_urban` | yes |
| pervious road | 75 | 1..15 (soil grid), soil properties | full soil hydrology (infiltration, Richards, water table, drainage) | yes |

In ELM every urban column carries `t_soisno(c, -4:15)`,
`h2osoi_liq/ice(c, -4:15)`, `dz/z/zi`, `snl`, `h2osno`, `frac_sno`,
`t_grnd`, `qg`, and so on. These are **the same arrays as a vegetated soil
column**. Roof and wall layers below `nlevurb` are `spval`. The urban
kernels differ only in which layers they touch, their boundary conditions
(the building interior below the roof and walls), and their surface fluxes.

Some urban physics is per landunit in ELM: canyon radiation (UrbanAlbedo,
UrbanRadiation), the canyon air temperature and humidity and the surface
fluxes it couples (UrbanFluxes), and the building temperature. Those loops
walk a landunit's five columns together.

### 4.2 The urban container

All urban state is in one container, `urban` (`UrbanData`,
`src/data_types/UrbanData.h`), indexed by packed urban landunit k.

**Landunit fields:** canyon geometry and view factors; the landunit forcing
(`forcT`, `forcTh`, `forcQ`, `forcPbot`, `forcRho`, `forcLwDown`, `forcU`,
`forcV`, `forcRain`, `forcSnow`, `forcHgtU/T`, `forcSolad/Solai`), copied
from `cell` once per step; `coszen`; canyon air `taf`/`qaf`; building state
`tBuilding`, `coolOn`/`heatOn`; `itype` (density class), `nlevbed`,
`urbpoi`, `active`, `gridcell`; `fwetRoof`/`fwetImproad`, `ustarUrban`,
`ramu`; the landunit energy fluxes `eflx*`.

**One record per surface.** A record is one ELM urban column and its single
patch; inside a record column = patch = landunit index k. A record carries
only what its surface has:

| Record | Type | `rad` | `thermal` | `energy` | `snowsoil` | `water` | layers |
|---|---|---|---|---|---|---|---|
| `roof` | `UrbanSurfaceData` | yes | yes | yes | yes | yes | `NLEVURB` = 5 |
| `sunlitWall`, `shadedWall` | `UrbanWallData` | yes | yes | yes | — | — | `NLEVURB` = 5 |
| `imperviousRoad`, `perviousRoad` | `UrbanSurfaceData` | yes | yes | yes | yes | yes | `NLEVGRND` = 15 |

- `rad` (`UrbanSurfaceRadData`): the surface's radiative and material
  parameters and UrbanAlbedo's absorption factors: `baseAlbedoDir/Dif`,
  `sabsDir/Dif`, `tkLayer`/`cvLayer`.
- `thermal`, `snowsoil`: the layer structs of §3.
- `energy` (`UrbanSurfaceEnergyData`): the column and patch energy fields:
  the surface energy balance (`t_grnd`, `emg`, `htvp`, `qg`, `dqgdT`, ...),
  albedos, the heat solve's combined and `_p1` layouts, `thk_urban`/
  `cv_urban`, `t_building`, `eflx_urban_ac/heat`, and the patch's
  radiative and turbulent fluxes.
- `water` (`UrbanSurfaceWaterData`): the column water state and budget and
  the patch water fluxes.

The roads' soil is two more records, `urban.imperviousRoadSoil` and
`urban.perviousRoadSoil` (`UrbanRoadSoilData`): soil thermal properties, the
pervious road's hydraulic properties, roots, `soilalpha_u`, the water table
and aquifer, `hkdepth`.

ELM's urban/rural splits (`_u`, `_r`) do not exist, on the urban records
or on the natural columns: on an all-urban record each `_u` field equals its
base field and each `_r` field is zero, and on a natural column the reverse.
History's `FSH_U`, `FIRA_U` and `TSA_U` read the urban base fields.

### 4.3 One field per quantity

The landunit kernels (UrbanAlbedo, UrbanRadiation, UrbanFluxes) and the
column kernels share the record's fields, with no copies between them. The
landunit kernels' inputs are read-only and their outputs pure writes:

| Kernel | reads | writes |
|---|---|---|
| UrbanRadiation | `energy.t_grnd`, `energy.emg`, `snowsoil.frac_sno`, `rad.sabsDir/Dif` | `energy.eflx_lwrad_out`, `eflx_lwrad_net`, `sabg`, `fsa` |
| UrbanFluxes | `energy.t_grnd`, `qg`, `dqgdT`; `perviousRoad.snowsoil.frac_sno`, `perviousRoadSoil.soilalpha_u`; landunit `fwetRoof/Improad` | `energy.cgrnds`, `cgrndl`, `eflx_sh_grnd`; `water.qflx_evap_soi`, `qflx_tran_veg` (roof, roads) |
| UrbanAlbedo | `snowsoil.h2osno`, `frac_sno`, `rad.baseAlbedo*`, landunit `coszen` | `energy.albd/albi/albgrd/albgri`, `rad.sabsDir/Dif` |

The glue (`src/main/kELMUrban.cpp`) keeps only computation ELM's driver
does around the kernels: `fwet` from snow depth and layer-1 water,
`sabv`/`fsa`/`fsr`, the stress and 2 m values, the building temperature
and anthropogenic heat.

### 4.4 How the column kernels run on a record

The column kernels and their per-kernel data structs are shared with the
natural surface; their builders are not.

- Natural: `ColumnSurfaceRef` (`src/main/ColumnSurface.h`, natural types
  only) and the `Build*View` builders in `kELM.cpp`.
- Urban: `MakeUrbanSurfaceRef(e, s)` returns an `UrbanSurfaceRef`
  (`src/main/UrbanSurface.h`, urban types only): record s's `thermal`,
  `snowsoil`, `energy`, `water` and road soil; the surface's constant
  topology; the landunit forcing; filters over the active landunits; per-call
  scratch. The `Build*ViewUrban` builders, `Expand/CollapseSoilTemperature
  StateUrban` and `RefreshCombinedFromSplitUrban` (`kELMUrban.cpp`) fill the
  kernel structs from it.

Topology is not stored per surface. The column type (71..75) is a
per-surface constant; activity and gridcell come from `urban`.

`urbanAux` (`ELMImpl.h`, never restarted) holds what the records do not:

- `filter_active`/`numActive`: the active landunits;
- constant topology: `ident` (k → k), `itype[5]`, `oneI`/`zeroI`/`oneR`;
- stand-ins for members a surface lacks: `wallSnow[2]`, `wallWater[2]`
  (zero, `snl` 0, `frac_sno_eff` 1, as ELM's wall columns hold) and
  `noRoadSoil[3]` (the roof's and walls' road soil: ELM's `spval` soil
  properties). The heat solve reads them as "no water"; nothing reads them
  as state;
- per-call scratch: `t_grnd0`, `tinc`, `egsmax`, `topsoil_evap_tot`,
  `egirat`, `fact_out`, `fn_out`.

Each column stage runs once per surface. Walls skip precipitation, snow,
runoff, infiltration and the water balance; roof and impervious road skip
the soil-water stages.

**Layer counts.** `RefreshCombinedFromSplit*`, `Expand/CollapseSoil
TemperatureState*` run over `thermal.nlev`. The combined and `_p1` layouts
keep their fixed `NLEVGRND` soil slots; a roof's or wall's slots below its
layers hold `spval`, set at the first urban step (`UrbanCopyCellStatics`)
and never written. The wall heat solve is `SoilTemperatureUrban`'s
roof/wall branch, called per wall record; its work arrays are
`NLEVURB`-sized.

### 4.5 The glacier surface

ELM's plain `istice` landunit (no glacier MEC, no firn model): one column
and one bare-ice patch per glacier landunit. kELM keeps both in one
container, `glacier` (`GlacierColumnData`, `src/data_types/`), indexed by
packed glacier column, the patch merged in as on the lake surface.

- It embeds `thermal` and `snowsoil` with `NLEVGRND` layers and keeps the
  natural column's layouts: reversed snow slots, the combined `NLEVTOT`
  mirrors and the `_p1` SoilTemperature layout (§3).
- Field names match the natural containers', so the templated kernels
  (`BareGroundFluxesPatch`, `SurfaceRadiationPatch`,
  `CanopyTemperatureColumnGlacier`) run on it as both column and patch.
- No soil hydrology: ELM keeps glacier columns out of `filter_hydrologyc`.
  The builders (`Build*GlacierView`, `kELMGlacier.cpp`) take ELM's `spval`
  soil properties and zero aquifer, plant water and irrigation from
  `glacierAux` (never restarted).
- Glacier branches in the shared kernels are keyed on `lun_itype ==
  ISTICE` (column type 3): `SoilThermProp` (ice/water conductivity and heat
  capacity), CanopyTemperature (`soilbeta` 1, `qg` from `t_grnd`, `emg`
  0.97), `frac_sno_eff` 1, no standing water, non-soil compaction and
  layer removal, the snow balance's default branch.
- Runoff is `qflx_qrgwl`, the water-balance residual; capped snow is
  `qflx_snwcp_ice`. The diagnostics ELM writes to h0 without MEC
  (`QICE_FRZ`, `QICE_MELT`, `QICE`) are `qflx_glcice_{frz,melt}_diag` and
  `qflx_glcice_diag`.
- Each glacier stage runs when the natural kernel at the same ELM driver
  position is active (`kELMDriver.cpp`), and only when the driver
  allocated the surface. Registry tag `glccol:`, kind `GLCCOL`.

---

## 5. The coupled step

Natural and lake run as before. When `urbanrad,urbanflux` are active, each
urban stage runs **after** the natural kernel at the same ELM driver
position (`kelmKernelMod`). "Kernel" here means the function that runs on
the urban containers.

| ELM driver step | Urban stage (`kELMUrban.cpp`) | Kernel | Runs on |
|---|---|---|---|
| top of step | `UrbanGatherForcing`, `UrbanBeginWaterBalance` | (glue) / `BeginColWaterBalanceColumn` | `urban`; roof, roads |
| CanopyHydrology | `UrbanCanopyHydrology` | `CanopyHydrologyColumn(urbpoi=true)` on `snowsoil` | roof, roads |
| UrbanRadiation | `UrbanRadiationCoupled` | `UrbanLongwaveLandunit`, `UrbanShortwaveLandunit` | `urban` (`rad`) |
| CanopyTemperature | `UrbanCanopyTemperature` | ported urban branch | every surface |
| UrbanFluxes | `UrbanFluxesCoupled` | `UrbanFluxesLandunit` | `urban` (`rad`) |
| SoilTemperature | `UrbanSoilTemperature` | ported ground heat flux and thermal props; `SoilTemperatureUrban`, once per surface | every surface (`_p1`) |
| SoilFluxes | `UrbanSoilFluxes` | `SoilFluxesUrban` | every surface |
| SnowWater | `UrbanSnowWater` | `SnowWaterColumn`, `AerosolFluxesColumn` on `snowsoil` | roof, roads |
| SurfaceRunoff + Infiltration | `UrbanSurfaceRunoffInfiltration` | `SurfaceRunoff` (pervious road), `SurfaceRunoffUrban` (roof/road ponding), `Infiltration<RoadPerv>` | roof, roads |
| SoilWater | `UrbanSoilWater` | `RootWaterUpdate`, Richards solve | pervious road |
| WaterTable | `UrbanWaterTable` | `WaterTableColumn` (pervious road); condensation renewal | roof, roads |
| Compaction, Combine, Divide | `UrbanSnowLayers` | `SnowCompactionColumn(soil=false)`, `CombineSnowLayersColumn`, `DivideSnowLayersColumn`; then `h2osoi_vol`, Bonan `frac_sno`; `t_grnd` on every surface | roof, roads (+ walls' `t_grnd`) |
| HydrologyDrainage | `UrbanHydrologyDrainage` | `DrainageColumn` (pervious road), `HydrologyDrainageUrban` | roof, roads |
| BalanceCheck | `UrbanBalanceCheck` | `ColWaterBalanceCheckColumn` + urban `errh2o` (roof, roads); `errseb` (every surface) | every surface |
| SurfaceAlbedo (end) | `UrbanSurfaceAlbedo` | `UrbanAlbedoLandunit` | `urban` (`rad`) |

Every urban loop runs over `urbanAux.filter_active`, the active landunits.
The pervious road's references also give it as the hydrology filter. The
landunit kernels skip landunits with `urban.active == 0`. The column
kernels' builders take a `ColumnSurfaceRef` (`src/main/ColumnSurface.h`):
views, counts, filters and scratch. One builder therefore serves natural and
urban; `NaturalSurfaceRef` and `UrbanSurfaceRef(e, s)` build the two.

---

## 6. History: the cell mean

h0 is per cell: ELM's landunit-weighted mean. `HistoryAccumulate` runs per
natural column (= per cell). For each field it combines three parts:

- **natural:** the field's natural source (patch fields `wtcol`-averaged);
- **lake:** per its `LakeRule` (`HistData.h`);
- **urban:** per its `UrbanRule`. Each urban landunit's value is ELM's c2l
  over its five surface records, `Σ wtlunit·scale·v / Σ wtlunit`, with ELM's
  `unity`/`urbanf`/`urbans` scale factors. Landunits are then weighted by
  `wtgcell`. `UrbanView(e, rule, name, s)` resolves a field on surface s:
  a wall's snow and water fields read its zero stand-ins, as ELM's wall
  columns hold zero. The aerosol deposition totals are a cell flux that ELM
  writes on every column, so walls report the roof's.

The rules were read off ELM's own h0 over 100% lake / 100% urban cells
(`RegisterLakeRules`, `RegisterUrbanRules`, `History.cpp`).

---

## 7. Restart registry and driver seeding

Every persistent view is in the restart registry
(`src/main/RestartRegistry.inc`), generated by `tools/gen_restart_registry.py`
from the container headers. The generator follows nested structs across
`src/data_types/` includes. A field's name is its container tag and member
path:

| Tag | Container | Example |
|---|---|---|
| `cell:` | `cell` | `cell:forc_t` |
| `natcol:`, `natpatch:` | `naturalCol`, `naturalPatch` | `natcol:thermal.t_soisno_soi` |
| `lakecol:` | `lakeCol` | `lakecol:t_lake`, `lakecol:eflx_lh_tot` |
| `glccol:` | `glacier` | `glccol:thermal.t_soisno_soi`, `glccol:qflx_qrgwl` |
| `urban:` | `urban` (landunit fields and records) | `urban:roof.thermal.t_soisno_soi`, `urban:perviousRoadSoil.zwt` |
| `shared:` | `shared` | |

Each field has an entity kind, from the extent its declaring struct
allocates it with: `CELL`, `NATCOL`, `NATPATCH`, `LAKECOL`,
`URBLUN`, or `TOPO`. The Fortran writer uses the kind to give
every entity a global index, so a restart does not depend on the PE layout.
`TOPO` views hold rank-local topology (maps, filters); they are rebuilt at
init and never written.

The Fortran driver (parent repo, `components/kelm/src/main`) seeds state by
registry name:

- `kelmKokkosStateMod`: `push_forcing` sets `cell` per cell
  (`cell_set_1d/2d`), then `kELMGatherNaturalForcing` copies it to the
  natural columns and `kELMComputeForcingDerived` computes `forc_rho` and
  `coszen`; `push_latlon` sets `cell:lat_rad/lon_rad` and
  `natcol:col_gridcell`. The cell statics go to `cell` and are gathered by
  `kELMGatherNaturalStatics`.
- `kelmSoilKernelMod`: `cell_statics_push` for `wtfact`, `topo_slope`.
- `kelmUrbanMod`: seeds each record by surface path
  (`surf_set/get_1d/2d`).
- `kelmRestMod`: writes and reads the registry fields by kind.

---

## 8. Where to look

| Question | File |
|---|---|
| Containers | `src/data_types/CellData.h`, `{Natural,Lake}{Column,Patch}Data.h`, `UrbanData.h`, `ThermalLayerData.h`, `SnowSoilColumnData.h`, `SharedKernelMetadata.h` |
| Model object, allocation | `src/main/ELMImpl.h` |
| Snow index helpers | `src/main/SnowIndexing.h`; `SoilTempCon::below` in `src/biogeophys/SoilTemperatureImpl.h` |
| Natural column kernels and builders | `src/main/kELM.cpp`, `src/biogeophys/*Impl.h` |
| Lake surface glue | `src/main/kELMLake.cpp` |
| Urban surface glue | `src/main/kELMUrban.cpp` |
| Column-kernel references | `src/main/ColumnSurface.h` (natural), `src/main/UrbanSurface.h` (urban) |
| History rules | `src/main/HistData.h`, `src/main/History.cpp` |
| Restart registry | `src/main/RestartRegistry.inc`, `tools/gen_restart_registry.py` |
| Driver-side seeding | `components/kelm/src/main/kelm{Urban,Lake,SoilKernel,KokkosState}Mod.F90` (parent repo) |
