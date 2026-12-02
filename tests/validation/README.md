# Validation tests: ELM mapping

Each `test_<label>_val` replays inputs recorded by an instrumented ELM run and
compares the kELM kernel's outputs with ELM's. The `<label>` is the prefix of
that test's records in the diagnostic binary (`bgflux_in:*`, `canflx_out:*`, …),
so the test names stay as they are even where the kernel was renamed to its ELM
subroutine (development plan, Part 5, §5.6).

| Test | ELM subroutine (module) | kELM kernel (`src/…`) |
|---|---|---|
| `test_bgflux_val` | `BareGroundFluxes` (BareGroundFluxesMod) | `BareGroundFluxesPatch` — `biogeophys/BareGroundFluxesImpl.h` |
| `test_canflx_val` | `CanopyFluxes` (CanopyFluxesMod) | `CanopyFluxesPatch` — `biogeophys/CanopyFluxesImpl.h` |
| `test_dust_val` | `InitDustVars`, `DustEmission`, `DustDryDep` (DUSTMod) | `InitDustVars`, `DustEmissionTotal/Bins`, `DustDryDepVelocity` — `biogeochem/DUSTImpl.h` |
| `test_canhydro_val` | `CanopyHydrology`, `FracWet`, `FracH2OSfc` (CanopyHydrologyMod) | `CanopyHydrologyColumn`, `FracWetPatch`, `FracH2OSfcColumn` — `biogeophys/CanopyHydrologyImpl.h` |
| `test_cantemp_val` | `CanopyTemperature` (CanopyTemperatureMod) | `CanopyTemperatureColumn/Patch` — `biogeophys/CanopyTemperatureImpl.h` |
| `test_groundheat_val` | `ComputeGroundHeatFluxAndDeriv` (SoilTemperatureMod) | `ComputeGroundHeatFluxAndDeriv` — `biogeophys/SoilTemperature_GroundHeatFluxImpl.h` |
| `test_hydrodrain_val` | `HydrologyDrainage` (HydrologyDrainageMod) | `HydrologyDrainageNatural` — `biogeophys/HydrologyDrainageImpl.h` |
| `test_lakeflux_val` | `LakeFluxes` (LakeFluxesMod) | `LakeFluxesPatch` — `biogeophys/LakeFluxesImpl.h` |
| `test_lakehydro_val` | `LakeHydrology` (LakeHydrologyMod) | `LakeHydrology` — `biogeophys/LakeHydrologyImpl.h` |
| `test_laketemp_val` | `LakeTemperature` (LakeTemperatureMod) | `LakeTemperatureColumn` — `biogeophys/LakeTemperatureImpl.h` |
| `test_photosyn_val` | `Photosynthesis` (PhotosynthesisMod) | `PhotosynthesisPatch` — `biogeophys/PhotosynthesisImpl.h` |
| `test_rootstress_val` | `calc_root_moist_stress` (SoilMoistStressMod) | `CalcRootMoistStress` — `biogeophys/SoilMoistStressImpl.h` |
| `test_rootwu_val` | `Compute_EffecRootFrac_And_VertTranSink_Default` (SoilWaterMovementMod) | `RootWaterUpdate` — `biogeophys/RootWaterUpdateImpl.h` |
| `test_snicar_val`, `test_snicar_aer_val` | `SNICAR_AD_RT` (SnowSnicarMod) | `SnicarAdRt` — `biogeophys/SnowSnicarRTImpl.h` |
| `test_snowage_val` | `SnowAge_grain` (SnowSnicarMod) | `SnowAgeGrain` — `biogeophys/SnowSnicarAgeImpl.h` |
| `test_snowcompaction_val` | `SnowCompaction` (SnowHydrologyMod) | `SnowCompactionColumn` — `biogeophys/SnowHydrologyImpl.h` |
| `test_snowlayers_val` | `CombineSnowLayers`, `DivideSnowLayers` (SnowHydrologyMod) | `CombineSnowLayersColumn`, `DivideSnowLayersColumn` — `biogeophys/SnowHydrologyImpl.h` |
| `test_snowwater_val` | `SnowWater` (SnowHydrologyMod) | `SnowWaterColumn` — `biogeophys/SnowHydrologyImpl.h` |
| `test_soilflx_val` | `SoilFluxes` (SoilFluxesMod) | `SoilFluxes` — `biogeophys/SoilFluxesImpl.h` |
| `test_soilhydro_val` | `WaterTable`, `Drainage` (SoilHydrologyMod) | `WaterTableColumn`, `DrainageColumn` — `biogeophys/SoilHydrologyImpl.h` |
| `test_soiltemp_val`, `test_soiltemp_collapse_val` | `SoilTemperature` (SoilTemperatureMod) | `SoilTemperatureNonUrban` — `biogeophys/SoilTemperatureImpl.h` |
| `test_soiltemp_urban_val` | `SoilTemperature`, urban columns (SoilTemperatureMod) | `SoilTemperatureUrban` — `biogeophys/SoilTemperatureImpl.h` |
| `test_soilwater_val` | `soilwater_zengdecker2009` (SoilWaterMovementMod) | `biogeophys/SoilWaterMovementImpl.h` |
| `test_sunshade_val` | `CanopySunShadeFractions` (SurfaceRadiationMod) | `CanopySunShadeFractionsPatch` — `biogeophys/CanopySunShadeFractionsImpl.h` |
| `test_surfrad_val` | `SurfaceRadiation` (SurfaceRadiationMod) | `SurfaceRadiationPatch` — `biogeophys/SurfaceRadiationImpl.h` |
| `test_surfruninf_val` | `SurfaceRunoff`, `Infiltration` (SoilHydrologyMod) | `SurfaceRunoffInfiltrationMixed` — `biogeophys/SoilHydrologyImpl.h` |
| `test_urbanflux_val` | `UrbanFluxes` (UrbanFluxesMod) | `UrbanFluxesLandunit` — `biogeophys/UrbanFluxesImpl.h` |
| `test_urbanrad_val` | `UrbanRadiation`, `net_longwave` (UrbanRadiationMod) | `UrbanShortwaveLandunit`, `UrbanLongwaveLandunit` — `biogeophys/UrbanRadiationImpl.h` |

Every kELM kernel also carries its ELM origin in a comment above its
definition (`// ELM: SoilTemperatureMod :: Phasechange_beta`), so
`grep -rn "ELM: .*:: <subroutine>" src/` finds the port of any ELM subroutine.
