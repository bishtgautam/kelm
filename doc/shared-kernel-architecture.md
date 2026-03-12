# ELMxx Shared-Kernel Architecture

## Goal

Remove the shared-kernel scratch data structs and remove `src/ELMxxSharedKernels.cpp` as a distinct architectural layer.

The end state is:
- persistent memory is separated by surface
- the ELM-facing driver is responsible for pulling data out of ELM's combined memory and placing it into the correct ELMxx surface-specific memory
- `ELMxx.cpp` owns all compute entry points
- the driver calls separate natural and urban entry points where appropriate
- shared natural/urban physics use a common internal kernel interface
- temporary workspace exists only where a kernel genuinely needs local scratch

This document is intentionally high-level. It is a map for the refactor, not a line-by-line implementation plan.

## Current High-Level Layout

### Persistent surface state

These structs represent the long-lived model state and are the right long-term home for shared-kernel physics data.

- `NaturalColumnData`
  - dense per-natural-column storage
  - already contains most shared-kernel column state
  - should become the primary state carrier for natural shared-kernel kernels

- `NaturalPatchData`
  - dense per-natural-patch storage
  - already contains most patch-level state used by SoilFluxes and RootWaterUpdate

- `UrbanData`
  - dense per-urban-landunit storage
  - currently used by the urban radiation and urban flux kernels
  - should remain the home for landunit-level urban-only physics

- `UrbanColumnData`
  - target persistent storage for urban column-shaped state used by shared natural/urban physics
  - should be introduced as part of this refactor
  - should mirror the ownership pattern of `NaturalColumnData` where the physics is structurally column-based

- `UrbanPatchData`
  - target persistent storage for urban patch-shaped state used by shared natural/urban physics
  - should be introduced as part of this refactor if a shared common natural/urban patch interface is needed
  - should mirror the ownership pattern of `NaturalPatchData` where the physics is structurally patch-based

- Lake persistent structs
  - `LakeData`
  - `LakeTemperatureData`
  - `LakeHydrologyData`
  - lake is already separated as its own persistent path and does not use the same natural scratch pattern as the five natural/urban shared-kernel kernels

### shared-kernel scratch structs

These exist today mainly because shared-kernel was ported as standalone kernels with a binary-reader/setter boundary.

- `SoilTemperatureData`
- `SoilFluxesData`
- `SurfRunInfilData`
- `RootWaterUpdateData`
- `HydrologyDrainageData`

These scratch structs currently mix together four different concerns:

1. persistent physical state that really belongs in `NaturalColumnData` or `NaturalPatchData`
2. filters and configuration
3. cross-level indexing and forcing data
4. kernel-local temporaries

That mixing is the core architectural problem.

## What ELMxxSharedKernels.cpp Is Doing Today

`src/ELMxxSharedKernels.cpp` is not really physics. It is mostly an adapter layer.

It currently does three jobs:
- own shared-kernel init and allocation for scratch structs
- expose setter/getter APIs for the scratch structs
- dispatch compute calls into shared-kernel implementation headers

That made sense while the driver was loading binary data directly into standalone shared-kernel workspaces. It becomes the wrong shape once shared-kernel kernels operate on persistent memory.

Once scratch is removed, `ELMxxSharedKernels.cpp` should disappear and its surviving responsibilities should be redistributed as follows:
- compute entry points move into `ELMxx.cpp`
- persistent allocation/init stays with `_p_ELMxx` ownership
- any remaining non-state metadata moves onto `_p_ELMxx`
- shared-kernel-specific setter/getter APIs are deleted or folded into the same persistent API used by persistent

## Kernel Ownership Map

## persistent kernels

persistent already has the architecture we want more broadly: kernels work on persistent state directly.

- SurfaceRadiation
  - operates on `NaturalColumnData` and `NaturalPatchData`
- CanopyHydrology
  - operates on `NaturalColumnData` and `NaturalPatchData`
- CanopySunShadeFractions
  - operates on `NaturalPatchData`
- CanopyTemperature
  - operates on `NaturalColumnData`
- BareGroundFluxes
  - operates on `NaturalColumnData` and `NaturalPatchData`
- CanopyFluxes
  - operates on `NaturalColumnData` and `NaturalPatchData`
- UrbanRadiation
  - operates on `UrbanData`
- UrbanFluxes
  - operates on `UrbanData`

## shared-kernel kernels

These are the five kernels currently trapped behind scratch structs.

- SoilTemperature
  - current struct: `SoilTemperatureData`
  - long-term home: mostly `NaturalColumnData`
  - note: should use a permanent SSW slot at index 5, so 21-slot column storage is the preferred layout

- SoilFluxes
  - current struct: `SoilFluxesData`
  - long-term home: `NaturalColumnData` + `NaturalPatchData`

- SurfRunInfil
  - current struct: `SurfRunInfilData`
  - long-term home: mostly `NaturalColumnData`

- RootWaterUpdate
  - current struct: `RootWaterUpdateData`
  - long-term home: `NaturalColumnData` + `NaturalPatchData`

- HydrologyDrainage
  - current struct: `HydrologyDrainageData`
  - long-term home: mostly `NaturalColumnData`
  - the current Natural and Urban specializations are not a strong argument for keeping a separate scratch architecture

## Combined vs Split Structs

### Combined today

The current scratch structs are combined by kernel. Each one packages everything that one kernel needs, regardless of ownership level.

Examples:
- `SoilFluxesData` combines column state, patch state, filters, configuration, and temporary workspace
- `HydrologyDrainageData` combines column state, topounit forcing, gridcell forcing, filters, and output state

This is convenient for a standalone port, but it hides the real data model.

### Split in the target architecture

The target architecture should split data by ownership and lifetime instead of by kernel.

#### Persistent physics state
- natural column state
- natural patch state
- urban persistent state
- lake persistent state

#### Persistent metadata on `_p_ELMxx`
- filter arrays
- counts
- configuration scalars
- cross-level maps and forcing views that do not naturally belong to a column or patch

#### Local kernel workspace
- only values that are computed and consumed within a single compute call
- allocated inside the compute path, not stored as part of the model state

#### Common internal kernel views
- lightweight, non-owning structs assembled inside ELMxx from persistent surface-specific memory
- used only for kernels whose algorithm is shared across surfaces
- natural and urban wrapper entry points should both delegate to the same common implementation when the physics is actually the same

This is different from the current scratch structs.

The current scratch structs are long-lived, owning, per-kernel workspaces exposed through `ELMxxSharedKernels.cpp`.
The target common structs should instead be:
- non-owning aliases or views
- created inside the compute path
- not populated directly by the driver
- not part of the persistent state model
- not a separate architecture layer

## The Four Categories Behind Scratch

### 1. Persistent state already present in natural memory

Most shared-kernel fields are already in `NaturalColumnData` or `NaturalPatchData`.

This is the main reason scratch can be removed at all.

Examples:
- soil/snow temperatures and water
- runoff and infiltration state
- root uptake state
- many SoilFluxes inputs and outputs
- HydrologyDrainage bookkeeping fields

### 2. Filters and config

These do not belong in per-column or per-patch state.

Examples:
- `filter_nolakec`
- `filter_nolakep`
- `filter_hydrologyc`
- `filter_urbanc`
- `dtime`
- `origflag`
- `h2osfcflag`
- `use_modified_infil`
- `e_ice`
- `pc`
- `mu`
- `pondmx_urban`

These should move onto `_p_ELMxx` as persistent metadata.

### 3. Cross-level data

Some shared-kernel kernels use data that is not naturally column-level or patch-level.

Examples:
- topounit forcing used by HydrologyDrainage
- gridcell forcing used by HydrologyDrainage and SurfRunInfil
- column to topounit and gridcell maps
- patch to column maps

These should live on `_p_ELMxx` in dedicated views rather than being hidden inside kernel-specific scratch structs.

### 4. Kernel-local temporaries

A small number of arrays are true scratch and should remain scratch, but local scratch.

Examples:
- temporary arrays in SoilFluxes used only within one compute call
- any local work arrays needed by SoilTemperature solve orchestration

These should be allocated inside the compute path and not stored as part of the persistent state model.

## Structural Conclusions

### 1. Scratch is not the real abstraction

The current scratch structs are implementation artifacts from the standalone porting phase. They are not stable domain abstractions.

### 2. ELMxxSharedKernels.cpp is mostly an artifact of scratch

Once the compute path stops depending on standalone per-kernel workspaces, `ELMxxSharedKernels.cpp` no longer has a strong reason to exist.

### 3. The existing direct-persistent kernels already show the direction

The existing direct-persistent kernels already work directly on persistent structs. The shared-surface kernels should converge toward that same architecture instead of maintaining a second model.

### 4. Natural-first refactor is the right sequencing

Trying to preserve all surfaces while redesigning the architecture will slow the refactor and obscure the target shape.

It is acceptable to get the natural path structurally correct first, even if urban and lake are temporarily broken during the transition, as long as the sequence is explicit and controlled.

## Proposed Refactor Sequence

## Phase A: establish the persistent architecture for natural columns  ✅ DONE

Completed in commits up through `c8fbaf0` (A1–A6).

This phase is intentionally allowed to break urban and possibly lake while the architecture is simplified.

### A1. Expand natural column thermal layout

Adopt the 21-slot layout for the natural column thermal arrays so the SSW slot is always present at index 5.

Implication:
- the SoilTemperature 20-versus-21 mismatch goes away structurally
- unused SSW slots remain zero when not needed

### A2. Move shared-kernel metadata onto `_p_ELMxx`

Move the following out of per-kernel scratch structs:
- filter arrays
- counts
- config scalars
- cross-level forcing and maps

### A3. Convert shared kernels to persistent-surface wrappers plus common internal kernels

Natural and urban should have separate ELMxx entry points where both surfaces use the same class of physics.

Conceptually:
- `ELMxxComputeSoilFluxesNatural(...)`
- `ELMxxComputeSoilFluxesUrban(...)`

Both wrappers should assemble a lightweight common internal view struct from their surface-specific persistent memory and then call a shared implementation.

Conceptually:
- `ELMxx::SoilFluxesCommon(common)`

This preserves the user's desired architecture:
- separate memory by surface
- separate natural and urban driver calls
- shared implementation inside ELMxx for shared physics

The same pattern should be the default target for:
- SoilFluxes
- SurfRunInfil
- HydrologyDrainage

RootWaterUpdate is natural-only today, so it does not need a natural/urban split unless that changes later.

SoilTemperature may still have separate natural and urban orchestrators if their algorithms or layouts genuinely diverge, but even there the design question should be whether the shared pieces can be expressed through a common internal view instead of through long-lived scratch storage.

### A4. Remove natural-path setter/getter reliance on scratch structs

The driver should stop pushing natural shared-kernel data into standalone scratch workspaces.
Instead it should populate the persistent state directly.

### A5. Remove `run*` wrappers from the driver for the natural path

The timestep loop should call `ELMxxCompute*Natural` directly.

### A6. Collapse shared-kernel compute entry points into `ELMxx.cpp`

Once the natural path no longer depends on scratch structs, move the relevant compute entry points into the same architectural layer as persistent.

At this point `ELMxxSharedKernels.cpp` should shrink drastically or disappear for the natural path.

## Phase B: restore and refactor urban  ✅ DONE

Completed in the commit immediately after Phase A.

Key changes:
- `UrbanColumnData` expanded with SoilFluxes column fields (`do_capsnow`, `col_npfts`, `col_pfti`, thermal 1D state, `t_soisno`/`tssbef`/`fact` 2D NLEVTOT arrays, `errsoi_col`)
- `h2osoi_liq`, `h2osoi_ice`, `dz` changed from NLEVGRND to NLEVTOT in `UrbanColumnData` (the `_soi` variants remain NLEVGRND for SurfRunInfil / HydrologyDrainage)
- `UrbanPatchData` was already complete for SoilFluxes — no changes needed
- New `BuildSoilFluxesUrbanView` created in `ELMxx.cpp` mapping urbanCol + urbanPatch → `SoilFluxesData`
- `ELMxxComputeSoilFluxesUrban` rewritten to use persistent urban storage via `BuildSoilFluxesUrbanView` instead of legacy `elm->soilFluxes` scratch
- `BuildSurfRunInfilUrbanView` and `BuildHydrologyDrainageUrbanView` moved from `ELMxxSharedKernels.cpp` to `ELMxx.cpp`
- `ELMxxComputeSurfRunInfilUrban` and `ELMxxComputeHydrologyDrainageUrban` moved from `ELMxxSharedKernels.cpp` to `ELMxx.cpp`
- All three urban shared kernels (SoilFluxes, SurfRunInfil, HydrologyDrainage) now use the same Build*View + persistent pattern as natural

After natural is direct and stable:
- introduce `UrbanColumnData` as the persistent home for urban column-shaped shared physics state
- introduce `UrbanPatchData` where a shared natural/urban patch interface is needed
- keep `UrbanData` for urban-only landunit kernels instead of forcing all urban state into one struct
- wire SurfRunInfil, SoilFluxes, and HydrologyDrainage urban paths to persistent urban-compatible storage
- add urban wrapper entry points that assemble the same common internal structs used by the natural wrappers where the underlying physics is shared
- keep any urban-only temporaries local to the compute path

This resolves the remaining ambiguity in the previous plan.

The target urban model is not "extend `UrbanData` until it can do everything".
The target urban model is:
- `UrbanData` for urban-only landunit physics
- `UrbanColumnData` for shared column-oriented physics
- `UrbanPatchData` for shared patch-oriented physics when needed

Important note:
- duplicated Natural and Urban wrappers should remain thin wrappers only
- shared logic should live in common helpers or common internal kernels, not in duplicated standalone kernels
- if two surfaces really use the same algorithm, the design target is:
  - separate surface-specific persistent memory
  - separate surface-specific wrapper entry points
  - one common internal implementation

## Phase C: restore and refactor lake  ✅ DONE

Lake is already architecturally more self-contained.
The main work here is consistency, not necessarily forcing lake into the exact same storage model as natural.

The question for lake is not whether it needs to match natural one-for-one, but whether its compute ownership and API boundaries are consistent with the no-scratch model.

**Completed:**
- Moved `ELMxxComputeLakeFluxes`, `ELMxxComputeLakeTemperature`, and `ELMxxComputeLakeHydrology` from `ELMxxSharedKernels.cpp` to `ELMxx.cpp`, consistent with natural and urban compute entry points.
- Removed lake Impl includes (`LakeFluxesImpl.h`, `LakeTemperatureImpl.h`, `LakeHydrologyImpl.h`) from `ELMxxSharedKernels.cpp` — no longer needed since only Data constructors (available via `ELMImpl.h`) are used in the remaining Init functions.
- Lake Init/Set/Get APIs remain in `ELMxxSharedKernels.cpp` for standalone validation tests.
- Lake persistent data structs (`LakeData`, `LakeTemperatureData`, `LakeHydrologyData`) were already members of `_p_ELMxx` — no scratch removal needed.

## Concrete Common-Struct Targets

This section makes the intended design explicit for the shared natural/urban shared-kernel physics.

The pattern is:
- persistent memory remains surface-specific
- wrapper entry points remain surface-specific
- shared physics receives a short-lived non-owning common struct assembled inside ELMxx

Conceptually:
- `ELMxxComputeSoilFluxesNatural(...)` builds `SoilFluxesCommonView` from natural persistent state
- `ELMxxComputeSoilFluxesUrban(...)` builds `SoilFluxesCommonView` from urban persistent state
- both call `ELMXX::SoilFluxesCommon(common)`

The same applies to SurfRunInfil and HydrologyDrainage.

### Rules for Common Internal Structs

A common internal struct must satisfy all of the following:
- non-owning
- short-lived
- built inside the ELMxx compute wrapper
- never directly populated by the driver
- contains only the fields needed by the common algorithm
- may alias persistent views and metadata views
- may include references to local temporaries allocated within the wrapper

A common internal struct must not:
- allocate its own long-lived state
- become part of `_p_ELMxx`
- expose a setter/getter API
- replace the surface-specific persistent structs

### Proposed Member-Level Shape

The common structs below are not exact C++ declarations yet, but they are intended to be close enough to drive implementation.

The naming rule is:
- prefer physics names used by the common implementation
- bind those names to the backing persistent views inside the natural or urban wrapper
- avoid forcing persistent surface storage to rename itself just to satisfy the common kernel

## Proposed `SoilFluxesCommonView`

### Column metadata
- `snl`
- `col_itype`
- `do_capsnow`
- `col_npfts`
- `col_pfti`

### Column thermodynamic state
- `frac_sno_eff`
- `frac_sno`
- `frac_h2osfc`
- `h2osfc`
- `t_grnd`
- `t_h2osfc`
- `t_h2osfc_bef`
- `emg`
- `htvp`
- `xmf`
- `xmf_h2osfc`
- `c_h2osfc`
- `eflx_building_heat`
- `eflx_h2osfc_to_snow`
- `forc_lwrad`

### Column layered state
- `h2osoi_ice`
- `h2osoi_liq`
- `tssbef`
- `t_soisno`
- `fact`

### Patch connectivity and masks
- `patch_column`
- `patch_landunit`
- `frac_veg_nosno`
- `patch_active`
- `is_on_soil_col`
- `is_on_crop_col`
- `wtcol`

### Patch forcing and state
- `sabg_soil`
- `sabg_snow`
- `sabg`
- `dlrad`
- `ulrad`
- `cgrnds`
- `cgrndl`
- `eflx_sh_veg`
- `qflx_evap_veg`
- `qflx_tran_veg`
- `eflx_wasteheat`
- `eflx_heat_from_ac`
- `eflx_traffic`
- `urbpoi`

### Patch in/out fields
- `eflx_sh_grnd`
- `qflx_evap_soi`
- `qflx_ev_snow`
- `qflx_ev_soil`
- `qflx_ev_h2osfc`
- `eflx_lwrad_out`
- `eflx_lwrad_net`
- `eflx_lwrad_net_u`
- `qflx_snwcp_liq`
- `qflx_snwcp_ice`

### Patch outputs
- `eflx_sh_tot`
- `eflx_sh_tot_r`
- `eflx_sh_tot_u`
- `eflx_lh_tot`
- `eflx_lh_tot_r`
- `eflx_lh_tot_u`
- `eflx_lh_vege`
- `eflx_lh_vegt`
- `eflx_lh_grnd`
- `eflx_soil_grnd`
- `eflx_soil_grnd_r`
- `eflx_soil_grnd_u`
- `eflx_lwrad_net_r`
- `eflx_lwrad_out_r`
- `eflx_lwrad_out_u`
- `qflx_evap_tot`
- `qflx_evap_can`
- `qflx_evap_grnd`
- `qflx_sub_snow`
- `qflx_dew_snow`
- `qflx_dew_grnd`
- `errsoi_patch`
- `errsoi_col`

### Filters and temporaries
- `filter_nolakec`
- `filter_nolakep`
- `t_grnd0`
- `tinc`
- `egsmax`
- `topsoil_evap_tot`
- `egirat`

### Ownership mapping for `SoilFluxesCommonView`

Natural wrapper binds from:
- `NaturalColumnData`
- `NaturalPatchData`
- `_p_ELMxx` filter metadata
- local temporary arrays allocated in the wrapper

Urban wrapper binds from:
- `UrbanColumnData`
- `UrbanPatchData`
- `_p_ELMxx` filter metadata
- local temporary arrays allocated in the wrapper

Persistent-state requirement:
- all members above except filters and temporaries must come from persistent surface-specific memory

## Proposed `SurfRunInfilCommonView`

### Column metadata
- `ctype`
- `col_gridcell`
- `snl`
- `nlevbed`
- `col_is_soil`
- `col_is_crop`

### Column layered state
- `dz`
- `watsat`
- `hksat`
- `h2osoi_liq`
- `h2osoi_ice`

### Column scalar hydrology state
- `wtfact`
- `zwt`
- `zwt_perched`
- `frost_table`
- `h2osfc_thresh`
- `topo_slope`
- `h2osfc`
- `frac_h2osfc`
- `frac_h2osfc_act`
- `frac_sno_eff`

### Flux inputs and in/out state
- `qflx_top_soil`
- `qflx_evap_grnd`
- `qflx_floodc`
- `qflx_snow_h2osfc`
- `qflx_ev_soil`
- `qflx_ev_h2osfc`

### Cross-level forcing and filters
- `fover`
- `filter_hydrologyc`
- `filter_urbanc`

### Outputs
- `qflx_surf`
- `fsat`
- `fcov`
- `fracice`
- `icefrac`
- `eff_porosity`
- `qflx_infl`
- `qflx_h2osfc_surf`
- `qflx_gross_infl_soil`
- `qflx_gross_evap_soil`

### Scalar config passed by value or reference
- `origflag`
- `h2osfcflag`
- `e_ice`
- `pc`
- `mu`
- `dtime`
- `pondmx_urban`
- `use_modified_infil`

### Ownership mapping for `SurfRunInfilCommonView`

Natural wrapper binds from:
- `NaturalColumnData`
- `_p_ELMxx` gridcell forcing and filters
- `_p_ELMxx` config scalars

Urban wrapper binds from:
- `UrbanColumnData`
- `_p_ELMxx` gridcell forcing and filters
- `_p_ELMxx` config scalars

Persistent-state requirement:
- all column state and outputs above should live in `NaturalColumnData` or `UrbanColumnData`
- `fover`, filters, and config remain on `_p_ELMxx`

## Proposed `HydrologyDrainageCommonView`

### Column metadata
- `ctype`
- `lun_itype`
- `lun_urbpoi`
- `col_is_soil`
- `col_is_crop`
- `col_active`
- `col_topounit`
- `col_gridcell`

### Column scalar state
- `h2ocan`
- `h2osno`
- `h2osfc`
- `wa`
- `begwb`
- `total_plant_stored_h2o`

### Column layered state
- `dz`
- `h2osoi_liq`
- `h2osoi_ice`

### Read-only flux inputs
- `qflx_evap_tot`
- `qflx_irrig`
- `f_surf_col`

### Cross-level forcing and filters
- `forc_rain`
- `forc_snow`
- `qflx_floodg`
- `filter_nolakec`

### In/out state
- `h2osoi_liq_depth_intg`
- `h2osoi_ice_depth_intg`
- `qflx_drain`
- `qflx_drain_perched`
- `qflx_surf`
- `qflx_h2osfc_surf`
- `qflx_infl`
- `qflx_rsub_sat`
- `qflx_lnd2ocn`
- `qflx_qrgwl`
- `qflx_snwcp_ice`

### Pure outputs
- `h2osoi_vol`
- `endwb`
- `qflx_runoff`
- `qflx_runoff_u`
- `qflx_runoff_r`
- `qflx_glcice_frz`
- `qflx_irr_demand`

### Scalar config
- `dtime`

### Ownership mapping for `HydrologyDrainageCommonView`

Natural wrapper binds from:
- `NaturalColumnData`
- `_p_ELMxx` topounit forcing
- `_p_ELMxx` gridcell forcing
- `_p_ELMxx` active filter

Urban wrapper binds from:
- `UrbanColumnData`
- `_p_ELMxx` topounit forcing
- `_p_ELMxx` gridcell forcing
- `_p_ELMxx` active filter

Persistent-state requirement:
- all column state and outputs above should live in `NaturalColumnData` or `UrbanColumnData`
- topounit forcing, gridcell forcing, and filters remain on `_p_ELMxx`

### SoilFluxes

#### Surface-specific persistent ownership

Natural persistent storage:
- column-owned state stays in `NaturalColumnData`
- patch-owned state stays in `NaturalPatchData`

Urban persistent storage:
- use `UrbanColumnData` for urban column-owned SoilFluxes state
- use `UrbanPatchData` for urban patch-owned SoilFluxes state
- do not force SoilFluxes persistent state into `UrbanData` because that would make the common natural/urban interface less coherent

Shared metadata on `_p_ELMxx`:
- `filter_nolakec`
- `filter_nolakep`
- landunit or surface typing metadata needed to distinguish natural and urban branches when they genuinely differ

Local temporaries:
- `t_grnd0`
- `tinc`
- `egsmax`
- `egirat`
- `topsoil_evap_tot`

These should be allocated inside the SoilFluxes wrapper or common implementation, not stored as persistent model state unless later evidence shows they are needed across kernels.

#### Intended common struct

`SoilFluxesCommonView` should contain non-owning views or references to:
- common column thermodynamic state
- common patch flux state
- patch-to-column connectivity
- activity masks and weights
- any surface-type flags needed for branch behavior
- local temporary work arrays

The common struct should not care whether the backing storage came from natural memory or urban memory.

#### Intended wrapper responsibility

`ELMxxComputeSoilFluxesNatural(...)`:
- bind natural column and patch views into `SoilFluxesCommonView`
- allocate local temporaries
- call `ELMXX::SoilFluxesCommon(common)`

`ELMxxComputeSoilFluxesUrban(...)`:
- bind urban persistent views into the same `SoilFluxesCommonView`
- allocate local temporaries
- call `ELMXX::SoilFluxesCommon(common)`

If some branches are truly urban-only or natural-only, those branches still live inside the shared implementation unless separating them materially simplifies the code.

### SurfRunInfil

#### Surface-specific persistent ownership

Natural persistent storage:
- soil water and infiltration state remain in `NaturalColumnData`

Urban persistent storage:
- urban runoff and infiltration state should live in `UrbanColumnData`, separate from natural column storage

Shared metadata on `_p_ELMxx`:
- `filter_hydrologyc`
- `filter_urbanc`
- gridcell mappings
- gridcell forcing such as `fover`
- configuration such as `origflag`, `h2osfcflag`, `e_ice`, `pc`, `mu`, `pondmx_urban`, `use_modified_infil`

Local temporaries:
- none are currently important enough to justify a long-lived struct

#### Intended common struct

`SurfRunInfilCommonView` should contain non-owning views or references to:
- common column hydrology state
- the active filters relevant to the current wrapper
- cross-level forcing and mappings from `_p_ELMxx`
- config scalars from `_p_ELMxx`

The common struct should allow the implementation to run against natural columns or urban columns without knowing where the backing memory is stored.

#### Intended wrapper responsibility

`ELMxxComputeSurfRunInfilNatural(...)`:
- bind natural persistent state
- bind natural hydrology filter
- call `ELMXX::SurfRunInfilCommon(common)`

`ELMxxComputeSurfRunInfilUrban(...)`:
- bind urban persistent state
- bind urban and road-pervious filters as needed
- call `ELMXX::SurfRunInfilCommon(common)`

If the urban path continues to have extra branch logic for roof, wall, and impervious road handling, that should still be expressed through the common struct plus type flags, not through a separate long-lived scratch architecture.

### HydrologyDrainage

#### Surface-specific persistent ownership

Natural persistent storage:
- hydrology and bookkeeping state remain in `NaturalColumnData`

Urban persistent storage:
- urban hydrology and bookkeeping state should live in `UrbanColumnData`

Shared metadata on `_p_ELMxx`:
- `filter_nolakec`
- topounit forcing: `forc_rain`, `forc_snow`
- gridcell forcing: `qflx_floodg`
- column-to-topounit and column-to-gridcell maps

Local temporaries:
- none beyond per-pass scalar locals inside the kernel loops

#### Intended common struct

`HydrologyDrainageCommonView` should contain non-owning views or references to:
- common column hydrology state
- common flux inputs and outputs
- column type and landunit type flags
- topounit and gridcell mappings
- topounit and gridcell forcing
- the active filter for the current surface wrapper

This is the clearest example of the desired architecture.

The driver should call:
- `ELMxxComputeHydrologyDrainageNatural(...)`
- `ELMxxComputeHydrologyDrainageUrban(...)`

Both wrappers should assemble `HydrologyDrainageCommonView` and call:
- `ELMXX::HydrologyDrainageCommon(common)`

That achieves exactly the target model:
- separate persistent memory by surface
- separate surface-level driver calls
- one shared internal implementation

### What This Means for ELM Coupling

When ELMxx is coupled back into ELM, the ELM-side driver should continue to own the scatter/gather boundary.

That driver should:
- read from ELM's combined data structures
- populate natural persistent memory for natural calls
- populate urban persistent memory for urban calls
- invoke surface-specific ELMxx entry points

ELMxx itself should then:
- build short-lived common internal views from that persistent surface memory
- execute the shared implementation
- leave results in the corresponding persistent surface memory

This preserves a clean separation of responsibilities:
- ELM-side driver owns combined-to-separated memory translation
- ELMxx owns surface-specific persistent state and shared internal physics implementation

## What Must Exist After the Refactor

At a minimum, `_p_ELMxx` should own:
- persistent natural column state
- persistent natural patch state
- persistent urban column state
- persistent urban patch state where required
- persistent urban state
- persistent lake state
- filter arrays
- cross-level maps
- cross-level forcing views
- shared-kernel config scalars

And the compute layer should have only two kinds of inputs:
- persistent state
- local workspace allocated inside the compute path

There should no longer be a third category of long-lived per-kernel scratch state.

When a kernel is shared across surfaces, the compute layer may also use a third internal mechanism:
- a short-lived non-owning common view struct assembled from persistent state

That common view struct is acceptable because it is not long-lived scratch and not a driver-fed workspace.

## Short-Term Working Rule

During the refactor, optimize first for structural correctness, not for preserving every surface simultaneously.

Recommended order:
1. get natural columns working directly on persistent memory
2. remove the natural-path dependency on `ELMxxSharedKernels.cpp`
3. restore urban on top of the new architecture
4. restore lake and any remaining surfaces

That sequencing keeps the target architecture visible and avoids spending effort perfecting an intermediate adapter layer that will be deleted.

## Practical Checkpoints

A milestone is reached when all of the following are true for a kernel family:
- no scratch `*Data` struct is required for that family
- no shared-kernel-only setter/getter API is required for that family
- the driver calls surface-specific `ELMxxCompute*Natural` and `ELMxxCompute*Urban` entry points directly where appropriate
- the compute path reads and writes persistent state directly
- shared natural/urban physics delegate to a common internal implementation
- any temporary work arrays are local to the compute path

## Naming Cleanup Target

After the refactor, the repository should stop using `persistent` and `shared-kernel` as architectural terms.

Those names describe port history, not the intended long-term design.

### Terminology to remove

Remove or rename references such as:
- `persistent`
- `shared-kernel`
- `ELMxxSharedKernels.cpp`
- `ELMxxSetters.cpp`
- comments and test descriptions that describe APIs as persistent or shared-kernel

### Preferred replacement vocabulary

Use terminology based on ownership and API role instead:
- `persistent surface state`
- `surface-specific compute wrappers`
- `common internal kernel`
- `shared-surface physics`
- `urban-only kernel`
- `lake kernel`
- `driver-facing API`
- `internal common view`

### Concrete rename direction

Examples of the desired repo language:
- instead of `persistent kernels`, use `direct-persistent kernels`
- instead of `shared-kernel kernels`, use `shared-surface kernels` or the actual kernel family names
- instead of `ELMxxSharedKernels.cpp`, merge the surviving code into `ELMxx.cpp`
- instead of `ELMxxSetters.cpp`, either delete it or rename the surviving functionality around persistent state ownership

### Cleanup rule

The refactor is not complete until both of these are true:
- the architecture no longer depends on the old scratch-struct split
- the repository language no longer teaches that split as the intended model

## Bottom Line

The current problem is bigger than duplicated Natural and Urban wrappers.

The deeper issue is that the current shared-kernel path still reflects the standalone-port architecture:
- data is grouped by kernel instead of by ownership
- `ELMxxSharedKernels.cpp` exists as an adapter layer around scratch
- the driver is still feeding kernel workspaces rather than model state

The refactor should therefore target both of these outcomes together:
- remove scratch structs
- remove `ELMxxSharedKernels.cpp`
- remove persistent and shared-kernel terminology from the repository

The cleanest path is to make the natural persistent path correct first, accept temporary breakage elsewhere, and then rebuild urban and lake on the same architecture.

Most importantly, the target architecture is now explicitly:
- separate persistent memory by surface
- separate driver calls by surface
- one common internal implementation for shared natural/urban physics
- no long-lived scratch workspaces
- no persistent or shared-kernel architectural vocabulary in the finished repository
