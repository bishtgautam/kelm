# shared-kernel Redesign Plan — Separate Surfaces, Common Kernels

## Design Principles

1. **Separate persistent memory per surface type** — `naturalCol`/`naturalPatch`, `urban`, `lake` each own their state across timesteps.
2. **Only filter = active/inactive** — for LULCC transient simulations where surfaces come and go. No surface-type filters inside ELMxx.
3. **Surface-specific C-API entry points** — e.g. `ELMxxSoilFluxesNatural(...)`, `ELMxxSoilFluxesUrban(...)`.
4. **Common internal kernel** — both entry points call a shared function (e.g. `SoilFluxesCommon(scratch)`) operating on a generic struct.
5. **ELM driver handles extraction** — pulls data from combined Fortran arrays into surface-specific ELMxx workspaces.
6. **Binary driver mirrors ELM driver** — at init, reads combined data, builds index maps by surface type; at each timestep, scatters combined snapshot into surface-specific workspaces.

## Phase 0: Clean up filter/multi-level infrastructure + binary reader surface split

### Remove from `ELMImpl.h`
- Filter arrays: `filter_nolakec`, `filter_nolakep`, `filter_hydrologyc`, `filter_urbanc`
- Filter counts: `numFilterNolakeC`, `numFilterNolakeP`, `numFilterHydrologyC`, `numFilterUrbanC`
- `initSharedKernelFilters()` method
- Multi-level arrays: `landunit_urbpoi`, `gridcell_fover`, `gridcell_qflx_floodg`, `topo_forc_rain`, `topo_forc_snow`
- `initSharedKernelMultiLevel()` method, `numLandunits`

### Remove from `ELMxx.h`
- `ELMxxInitSharedKernelFilters`, `ELMxxInitSharedKernelMultiLevel` declarations
- 4 filter setter declarations (`ELMxxSetFilterNolakec`, etc.)
- 5 multi-level setter declarations (`ELMxxSetGridcellFover`, etc.)

### Remove from `ELMxxSetters.cpp`
- `ELMxxInitSharedKernelFilters`, `ELMxxInitSharedKernelMultiLevel` implementations
- 4 filter setter implementations
- 5 multi-level setter implementations

### Keep
- `col_active` / `patch_active` fields (active/inactive filter)
- Config scalars: `origflag`, `h2osfcflag`, `use_modified_infil`, `e_ice`, `pc`, `mu`, `pondmx_urban`
- All other field setters (column geometry, soil properties, fluxes, etc.)

### Binary driver update
- At init: read combined column metadata, identify surface types via `col_itype`/`lun_itype`, build index maps (`naturalColIdx[0..nNat-1]`, `urbanColIdx[0..nUrb-1]`)
- At each timestep: read combined snapshot, use index maps to scatter into `naturalCol`/`urban` workspaces
- Call surface-specific API entry points

## Phase 1: Common kernel refactoring

Remove urban-specific branching from kernel implementations:

| Kernel | Current state | Refactoring needed |
|--------|--------------|-------------------|
| SoilTemperature | Already has separate `NonUrban`/`Urban` orchestrators | Clean — no changes |
| SoilFluxes | Inline urban branches (waste heat, LW, building heat) | Moderate — extract urban logic |
| SurfRunInfil | Urban in separate passes (Pass 2, 4) | Clean — extract passes |
| RootWaterUpdate | No urban logic | None |
| HydrologyDrainage | Inline urban branches (wall/roof, water balance) | Moderate — extract urban logic |

- Urban-specific physics moves to urban entry point (pre/post common kernel)
- Existing shared-kernel data structs become the common scratch struct (unchanged kernel interface)

## Phase 2: New surface-specific C-API entry points

```
ELMxxComputeSoilTemperatureNatural(elm, dtime, status)
ELMxxComputeSoilFluxesNatural(elm, dtime, status)
ELMxxComputeSoilFluxesUrban(elm, dtime, status)
ELMxxComputeSurfRunInfilNatural(elm, dtime, status)
ELMxxComputeSurfRunInfilUrban(elm, dtime, status)
ELMxxComputeRootWaterUpdateNatural(elm, status)
ELMxxComputeHydrologyDrainageNatural(elm, dtime, status)
ELMxxComputeHydrologyDrainageUrban(elm, dtime, status)
```

Each implementation:
1. Copy from persistent workspace (`naturalCol` or `urban`) → scratch data struct
2. Call the common kernel
3. Copy outputs back to persistent workspace

## Phase 3: Update driver

- Remove `runSoilTemperature`, `runSoilFluxes`, `runSurfRunInfil`, `runRootWaterUpdate`, `runHydrologyDrainage` wrappers
- Move static field setup to `setupInitialState()`
- Timestep loop calls surface-specific entry points directly

## Phase 4: Build and test

## Key Dimension Issues

- SoilTemperature: 21-layer (`NLEVTOT_P1`) vs 20-layer (`NLEVTOT`) persistent — expand/contract during copy
- SRI/RWU/HD: `NLEVGRND`(15) soil-only — subsets of `NLEVTOT`(20) arrays
- `watsat`/`sucsat`/`bsw`/`watfc`: already changed from `NLEVSOI`(10) to `NLEVGRND`(15)
