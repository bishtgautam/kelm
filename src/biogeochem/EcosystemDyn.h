#ifndef KELM_ECOSYSTEM_DYN_H
#define KELM_ECOSYSTEM_DYN_H

/// @file EcosystemDyn.h
/// BGC drivers on the containers (BGC plan B3c): each runs one ELM
/// subroutine of groups (a)-(c) over every entry of bgcPatch / bgcColumn,
/// in ELM's order inside EcosystemDynNoLeaching1:
///
///   NitrogenDeposition, NitrogenFixation, PhosphorusDeposition,
///   MaintenanceResp, DecompRateConstantsCN, DecompVertProfiles,
///   Allocation1PlantNPDemand, SoilLittDecompAlloc (its potential fluxes,
///   NitrifDenitrif, Allocation2ResolveNPLimit, its actual fluxes),
///   SoilLittDecompAlloc2 (PlantCNPAllocRD, then the column sums).
///
/// Each driver gathers one entity's members into local arrays, calls the
/// validated per-entity kernel (biogeochem/*Impl.h) and scatters its
/// outputs, so the kernels do not depend on the views' layout. CNZero runs
/// first and zeroes exactly the members ELM's *_SetValues(0) zeroes.

#include "data_types/BgcColumnData.h"
#include "data_types/BgcPatchData.h"
#include "biogeochem/EcosystemDynData.h"

namespace KELM {

/// Zero the flux members ELM's CNZero zeroes, on every BGC patch and column,
/// and no others: the list (biogeochem/CNZero.inc) is generated from ELM's
/// veg_/col_ cf/nf/pf_SetValues by tools/gen_bgc_cnzero.py. N and P differ
/// (col_pf zeroes potential_immob_p_vr, col_nf leaves potential_immob_vr), so
/// the zeroing is per member, not per element base.
// ELM: EcosystemDynMod :: EcosystemDynNoLeaching1 (the CNZero block)
void CNZero(BgcPatchData &bgcPatch, BgcColumnData &bgcColumn, bool use_crop = false,
            const CropBgcRef &crop = CropBgcRef());

// Group (a).
// ELM: NitrogenDynamicsMod :: NitrogenDeposition
void NitrogenDeposition(BgcColumnData &col, const BgcInputs &in);
// ELM: PhosphorusDynamicsMod :: PhosphorusDeposition
void PhosphorusDeposition(BgcColumnData &col, const BgcInputs &in);
// ELM: NitrogenDynamicsMod :: NitrogenFixation
void NitrogenFixation(BgcColumnData &col, const BgcParams &p, const BgcClock &clk);
/// Crop fertilizer (N with manure, and P) to the column, from the rates
/// CropPhenology set in the previous step. ELM's FAN branches are not ported.
// ELM: NitrogenDynamicsMod :: NitrogenFert
void NitrogenFert(const BgcInputs &in, const CropBgcRef &crop);
// ELM: PhosphorusDynamicsMod :: PhosphorusFert
void PhosphorusFert(const BgcInputs &in, const CropBgcRef &crop);
/// Soybean N fixation, then its p2c.
// ELM: NitrogenDynamicsMod :: CNSoyfix
void CNSoyfix(const BgcPatchData &pat, const BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
              const CropBgcRef &crop);
/// leaf/froot/livestem/livecroot/grain_mr and xr are in/out (CNZero's 0).
// ELM: MaintenanceRespMod :: MaintenanceResp
void MaintenanceResp(BgcPatchData &pat, const BgcColumnData &col, const BgcInputs &in,
                     const BgcParams &p, const CropBgcRef &crop = CropBgcRef());

// Group (b).
// ELM: DecompCascadeCNMod :: decomp_rate_constants_cn
void DecompRateConstantsCN(BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                           const BgcClock &clk);
// ELM: VerticalProfileMod :: decomp_vertprofiles
void DecompVertProfiles(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in,
                        const BgcParams &p);
// ELM: AllocationMod :: Allocation1_PlantNPDemand
void Allocation1PlantNPDemand(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in,
                              const BgcParams &p, const BgcClock &clk, const CropBgcRef &crop = CropBgcRef());

// Group (c).
// ELM: SoilLittDecompMod :: SoilLittDecompAlloc (potential fluxes, before nitrif_denitrif)
void SoilLittDecompAllocPotential(BgcColumnData &col, SoilLittDecompAllocData &loc,
                                  const BgcParams &p);
// ELM: NitrifDenitrifMod :: nitrif_denitrif
void NitrifDenitrif(BgcColumnData &col, const BgcInputs &in, const BgcParams &p);
// ELM: AllocationMod :: Allocation2_ResolveNPLimit
void Allocation2ResolveNPLimit(BgcColumnData &col, const BgcParams &p, const BgcClock &clk);
/// net_nmin_vr and net_pmin_vr are in/out (CNZero's 0).
// ELM: SoilLittDecompMod :: SoilLittDecompAlloc (actual fluxes, after Allocation2_ResolveNPLimit)
void SoilLittDecompAllocActual(BgcColumnData &col, SoilLittDecompAllocData &loc,
                               const BgcParams &p);
/// The four above, in ELM's order.
// ELM: SoilLittDecompMod :: SoilLittDecompAlloc
void SoilLittDecompAlloc(BgcColumnData &col, SoilLittDecompAllocData &loc, const BgcInputs &in,
                         const BgcParams &p, const BgcClock &clk);
// ELM: AllocationMod :: PlantCNPAlloc_RD (DistributeN_RD per patch, the column rescale)
void PlantCNPAllocRD(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in,
                     const BgcParams &p, const CropBgcRef &crop = CropBgcRef());
// ELM: SoilLittDecompMod :: SoilLittDecompAlloc2 (the column sums)
void SoilLittDecompAlloc2Sums(BgcColumnData &col, const BgcParams &p);
/// PlantCNPAllocRD, then the sums.
// ELM: SoilLittDecompMod :: SoilLittDecompAlloc2
void SoilLittDecompAlloc2(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in,
                          const BgcParams &p, const CropBgcRef &crop = CropBgcRef());

// Group (d), bgc_s3 -> bgc_s4, in EcosystemDynNoLeaching2's order.
/// Phenology's per-patch subroutines in ELM's order (climate, evergreen,
/// seasonal and stress deciduous, onset growth, offset and background
/// litterfall, live wood turnover). Each is patch-local, so one pass per
/// patch gives what ELM's subroutine-by-subroutine loops give.
// ELM: PhenologyMod :: Phenology
void Phenology(BgcPatchData &pat, const BgcInputs &in, const BgcParams &p, const BgcClock &clk,
               const CropBgcRef &crop = CropBgcRef());
// ELM: GrowthRespMod :: GrowthResp
void GrowthResp(BgcPatchData &pat, const BgcInputs &in, const BgcParams &p,
                const CropBgcRef &crop = CropBgcRef());
/// veg_cf%rr per patch, then its p2c into col_cf%rr (patches with wtcol > 0).
// ELM: VegetationDataType :: veg_cf_summary_rr
void VegCfSummaryRr(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in);
// ELM: CarbonStateUpdate1Mod :: CarbonStateUpdate0
void CarbonStateUpdate0(BgcPatchData &pat, const BgcClock &clk);
/// phenology_*_to_litr_* are in/out (CNZero's 0).
// ELM: PhenologyMod :: CNLitterToColumn
void CNLitterToColumn(const BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                      const CropBgcRef &crop = CropBgcRef());
// ELM: CarbonStateUpdate1Mod :: CarbonStateUpdate1
void CarbonStateUpdate1(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                        const BgcClock &clk,
    const CropBgcRef &crop = CropBgcRef());
// ELM: NitrogenStateUpdate1Mod :: NitrogenStateUpdate1
void NitrogenStateUpdate1(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                          const BgcClock &clk,
    const CropBgcRef &crop = CropBgcRef());
// ELM: PhosphorusStateUpdate1Mod :: PhosphorusStateUpdate1
void PhosphorusStateUpdate1(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                            const BgcClock &clk,
    const CropBgcRef &crop = CropBgcRef());
/// Group (d) in ELM's order: Phenology, GrowthResp, veg_cf_summary_rr,
/// CarbonStateUpdate0, CNLitterToColumn, Carbon/Nitrogen/PhosphorusStateUpdate1.
// ELM: EcosystemDynMod :: EcosystemDynNoLeaching2 (from Phenology to PhosphorusStateUpdate1)
void EcosystemDynGroupD(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                        const BgcClock &clk,
    const CropBgcRef &crop = CropBgcRef());

// Group (e), bgc_s4 -> bgc_s5.
/// The mixing coefficients, then C, N and P transport with the step's
/// source/sink added to the decomposing pools.
// ELM: SoilLittVertTranspMod :: SoilLittVertTransp
void SoilLittVertTransp(BgcColumnData &col, const BgcInputs &in, const BgcParams &p, const BgcClock &clk);

// Group (f), bgc_s5 -> bgc_s6.
/// mortality_rate_soilorder (RD), the mortality fluxes, then their litter
/// onto the column (CNGapPftToColumn; gap_mortality_* are in/out, CNZero's 0).
// ELM: GapMortalityMod :: GapMortality
void GapMortality(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                  const BgcClock &clk, const CropBgcRef &crop = CropBgcRef());
/// C, N and P (column, then patch). The harvest updates (StateUpdate2h)
/// are the identity without harvest and are not ported.
// ELM: CarbonStateUpdate2Mod :: CarbonStateUpdate2, NitrogenStateUpdate2Mod :: NitrogenStateUpdate2, PhosphorusStateUpdate2Mod :: PhosphorusStateUpdate2
void StateUpdate2(BgcPatchData &pat, BgcColumnData &col, const BgcClock &clk, const BgcInputs &in,
                  const BgcParams &p, const CropBgcRef &crop = CropBgcRef());
// ELM: WoodProductsMod :: WoodProducts
void WoodProducts(BgcColumnData &col, const BgcInputs &in, const BgcClock &clk);
// ELM: CropHarvestPoolsMod :: CropHarvestPools
void CropHarvestPools(BgcColumnData &col, const BgcClock &clk, const CropBgcRef &crop = CropBgcRef());
/// Group (f) in ELM's order.
// ELM: EcosystemDynMod :: EcosystemDynNoLeaching2 (from GapMortality to CropHarvestPools)
void EcosystemDynGroupF(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                        const BgcClock &clk,
    const CropBgcRef &crop = CropBgcRef());

// Group (g), bgc_s6 -> bgc_s7.
// ELM: FireMod :: FireArea
void FireArea(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p, const BgcClock &clk);
// ELM: FireMod :: FireFluxes
void FireFluxes(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p, const BgcClock &clk);
/// Erosion (ero_ccycle) is off.
// ELM: CarbonStateUpdate3Mod :: CarbonStateUpdate3
void CarbonStateUpdate3(BgcPatchData &pat, BgcColumnData &col, const BgcClock &clk);
// ELM: VegetationDataType :: veg_cf_summary_for_ch4
void VegCfSummaryForCh4(BgcPatchData &pat, const BgcInputs &in, const BgcParams &p,
                        const CropBgcRef &crop = CropBgcRef());
// ELM: ColumnDataType :: col_cf_summary_for_ch4
void ColCfSummaryForCh4(BgcColumnData &col, const BgcParams &p);
/// Group (g) in ELM's order.
// ELM: EcosystemDynMod :: EcosystemDynNoLeaching2 (from FireArea to col_cf_summary_for_ch4)
void EcosystemDynGroupG(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                        const BgcClock &clk, const CropBgcRef &crop = CropBgcRef());

// Group (h), bgc_s10 -> bgc_s11: EcosystemDynLeaching, in ELM's order.
// ELM: PhosphorusDynamicsMod :: PhosphorusWeathering .. PhosphorusBiochemMin, NitrogenDynamicsMod ::
// NitrogenLeaching, PhosphorusDynamicsMod :: PhosphorusLeaching
void PhosphorusDynamicsLeaching(BgcColumnData &col, const BgcInputs &in, const BgcParams &p, const BgcClock &clk);
// ELM: NitrogenStateUpdate3Mod :: NitrogenStateUpdate3, PhosphorusStateUpdate3Mod :: PhosphorusStateUpdate3
void NutrientStateUpdate3(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                          const BgcClock &clk);
// ELM: PrecisionControlMod :: PrecisionControl
void PrecisionControl(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                      const CropBgcRef &crop = CropBgcRef());
// ELM: VegetationDataType :: veg_cf_summary_for_ch4, veg_cf/cs/nf/ns/pf/ps_Summary; ColumnDataType ::
// col_cf/cs/nf/ns/pf/ps_Summary
void BgcSummary(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p, const BgcClock &clk,
    const CropBgcRef &crop = CropBgcRef());
// ELM: EcosystemDynMod :: EcosystemDynLeaching
void EcosystemDynLeaching(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                          const BgcClock &clk,
    const CropBgcRef &crop = CropBgcRef());

// bgc_s11 -> bgc_s12, on albedo steps. dt stands for ELM's radiation step,
// which equals the model step in the supported configuration.
// ELM: VegStructUpdateMod :: VegStructUpdate
void VegStructUpdate(BgcPatchData &pat, const BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                     const BgcClock &clk,
    const CropBgcRef &crop = CropBgcRef());

/// bgc_s0 -> bgc_s3 in ELM's order: CNZero, NitrogenDeposition,
/// NitrogenFixation, MaintenanceResp, PhosphorusDeposition (s0 -> s1);
/// decomp_rate_constants_cn, decomp_vertprofiles, Allocation1_PlantNPDemand
/// (s1 -> s2); SoilLittDecompAlloc, SoilLittDecompAlloc2 (s2 -> s3). The
/// supported configuration only (nu_com RD, no crop, no FATES, no FAN).
// ELM: EcosystemDynMod :: EcosystemDynNoLeaching1, then EcosystemDynNoLeaching2 up to bgc_s3
void EcosystemDynNoLeaching1(BgcPatchData &pat, BgcColumnData &col, SoilLittDecompAllocData &loc,
                             const BgcInputs &in, const BgcParams &p, const BgcClock &clk,
    const CropBgcRef &crop = CropBgcRef());
/// bgc_s3 -> bgc_s7: groups (d), (e), (f) and (g).
// ELM: EcosystemDynMod :: EcosystemDynNoLeaching2 (from Phenology to the CH4 summaries)
void EcosystemDynNoLeaching2(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in,
                             const BgcParams &p, const BgcClock &clk,
    const CropBgcRef &crop = CropBgcRef());

/// The AD spinup transition, applied when a restart (or finidat) written with
/// spinup_state restart_spinup_state is read into a run with p.spinup_state.
/// Returns 0 (states equal, nothing done), 1 (exit AD: restart 1, run 0),
/// 2 (enter AD: restart 0, run 1) or -1 (another mismatch: ELM endruns).
/// ELM applies it only at nstep 1, and on exit it requires the surface file's
/// P pools (pdatasets_present): both are the host's checks.
/// ELM: ColumnDataType :: col_cs_restart, col_ns_restart, col_ps_restart and
/// VegetationDataType :: veg_cs_restart, veg_ns_restart, veg_ps_restart, the
/// spinup_state /= restart_file_spinup_state branches (nu_com 'RD',
/// use_vertsoilc; carbon isotopes off).
int SpinupTransition(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                     int restart_spinup_state);

/// The canopy views the biophysics reads, for one surface's patches. Natural
/// passes naturalPatch's; a crop surface would pass its own (B-13).
struct CanopyBiophysicsViews {
  Array1DReal elai, esai, tlai, tsai, htop;  // ELM: canopystate_vars%elai/esai/tlai/tsai/htop_patch
  Array1DI4 frac_veg_nosno;                  // ELM: canopystate_vars%frac_veg_nosno_patch
  Array1DI4 active;                          // ELM: veg_pp%active (kELM: phen_active)
};

/// BGC mode only, after VegStructUpdate (doalb steps): VegStructUpdate's
/// canopy becomes what the biophysics reads. In SP mode SatellitePhenology
/// writes these views instead, and this is never called.
/// kELM-only: ELM keeps one canopystate_vars, which VegStructUpdate writes and
/// the biophysics reads; plus elm_drv_init's frac_veg_nosno = frac_veg_nosno_alb
/// on active patches (0 elsewhere), done here rather than at the next step's top.
void CanopyStateToBiophysics(const CanopyStatePatch &cs, const CanopyBiophysicsViews &out);

/// ELM: ch4Mod :: CH4 on the BGC natural columns (bgc_s8 -> bgc_s9). Returns
/// ELM's endrun conditions as counts: ch4_tran's sink-over-source checks and
/// the driver's conservation check (skipped where totcolch4 was spval).
CH4StepCounts CH4(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                  const BgcClock &clk, const CropBgcRef &crop = CropBgcRef());

// The C/N/P column balance checks. BeginColBalance runs at the top of the
// step (before the biophysics); ColBalanceCheck at bgc_s12 -> bgc_s13. ELM
// aborts on an error above tolerance after the first step; here the counts
// come back and the host decides.
/// Columns whose C, N or P balance error exceeds the tolerance.
// kELM-only: ELM sets a local err_found and calls endrun
struct BgcBalanceErrors {
  int ncol_c = 0;
  int ncol_n = 0;
  int ncol_p = 0;
};
// ELM: EcosystemBalanceCheckMod :: BeginColCBalance, BeginColNBalance, BeginColPBalance
void BeginColBalance(BgcColumnData &col);
// ELM: elm_driver :: elm_drv (veg_cs/ns/ps%Summary with their p2c, then
// col_cs/ns/ps%Summary, at the top of the step: state totals only)
void BgcStateSummary(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
    const CropBgcRef &crop = CropBgcRef());
// ELM: EcosystemBalanceCheckMod :: ColCBalanceCheck, ColNBalanceCheck, ColPBalanceCheck
BgcBalanceErrors ColBalanceCheck(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcClock &clk,
                                 const CropBgcRef &crop = CropBgcRef());

// Group (i), bgc_s7 -> bgc_s8.
// ELM: AnnualUpdateMod :: AnnualUpdate
void AnnualUpdate(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcClock &clk);

/// The crop year counter, at the top of ecosysdyn on the crop surface.
// ELM: CropType :: CropIncrementYear
void CropIncrementYear(const CropBgcRef &crop, const BgcClock &clk);
/// CNCropHarvestPftToColumn: the patch harvest totals and their column sum.
// ELM: PhenologyMod :: CNCropHarvestPftToColumn
void CNCropHarvestPftToColumn(const BgcInputs &in, const CropBgcRef &crop);
/// The crop accumulators at the end of a step (nstep > 0), on every crop
/// patch: t_soi/dz are the crop columns' soil temperature and thickness.
// ELM: VegetationDataType :: update_acc_vars_veg_es (crop parts), CropType :: UpdateAccVars
void CropUpdateAccVars(const BgcInputs &in, const CropBgcRef &crop, const Array2DReal &t_soi,
                       const Array2DReal &dz, const BgcParams &p, const BgcClock &clk);

} // namespace KELM

#endif // KELM_ECOSYSTEM_DYN_H
