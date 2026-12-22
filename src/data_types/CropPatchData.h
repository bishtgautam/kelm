#ifndef KELM_CROP_PATCH_DATA_H
#define KELM_CROP_PATCH_DATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

namespace KELM {

/// Months in ELM's CropPlantDate monthly records (crop_vars%xt_patch, ...).
constexpr int CROP_NMON = 12;
/// ELM's huge(1): CropType's allocation value of harvdate_patch.
constexpr int CROP_HUGE_INT = 2147483647;
// ELM: shr_const_mod SHR_CONST_TKFRZ
constexpr double CROP_TKFRZ = 273.15;

/// Crop-only members ELM has once per element (R6a, CP-11): one base
/// struct, the same type for C, N and P. ELM's grain transfer pools
/// (grain*_xfer) and the fluxes grain*_xfer_to_grain*, grain*_storage_to_xfer
/// and grain*_to_food have no member: ELM never sets them but to 0.
// kELM-only: ELM keeps these on veg_cs/ns/ps and veg_cf/nf/pf of every patch
struct CropElementState {
  DECLARE_DEVICE_VIEW(1DReal, grain)             // ELM: veg_cs%grainc, veg_ns%grainn, veg_ps%grainp — grain pool [g/m2]
  DECLARE_DEVICE_VIEW(1DReal, grain_storage)     // ELM: veg_cs%grainc_storage, veg_ns%grainn_storage, veg_ps%grainp_storage — grain storage pool [g/m2]
  DECLARE_DEVICE_VIEW(1DReal, cropseed_deficit)  // ELM: veg_cs%cropseedc_deficit, veg_ns%cropseedn_deficit, veg_ps%cropseedp_deficit — seed used, to be repaid (negative) [g/m2]
  CropElementState() = default;
  explicit CropElementState(int n) {
    ALLOCATE_DEVICE_VIEW(grain, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(grain_storage, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(cropseed_deficit, Array1DReal, n)
  }
};

// kELM-only: ELM keeps these on veg_cf/nf/pf of every patch
struct CropElementFlux {
  DECLARE_DEVICE_VIEW(1DReal, pool_to_grain)          // ELM: veg_cf%cpool_to_grainc, veg_nf%npool_to_grainn, veg_pf%ppool_to_grainp — allocation to grain [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, pool_to_grain_storage)  // ELM: veg_cf%cpool_to_grainc_storage, veg_nf%npool_to_grainn_storage, veg_pf%ppool_to_grainp_storage — allocation to grain storage [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, crop_seed_to_leaf)      // ELM: veg_cf%crop_seedc_to_leaf, veg_nf%crop_seedn_to_leaf, veg_pf%crop_seedp_to_leaf — seed source to leaf transfer [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, livestem_to_litter)     // ELM: veg_cf%livestemc_to_litter, veg_nf%livestemn_to_litter, veg_pf%livestemp_to_litter — live stem litterfall at harvest [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, hrv_leaf_to_prod1)      // ELM: veg_cf%hrv_leafc_to_prod1c, veg_nf%hrv_leafn_to_prod1n, veg_pf%hrv_leafp_to_prod1p — leaf harvested to the 1-year product pool [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, hrv_livestem_to_prod1)  // ELM: veg_cf%hrv_livestemc_to_prod1c, veg_nf%hrv_livestemn_to_prod1n, veg_pf%hrv_livestemp_to_prod1p — live stem harvested [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, hrv_grain_to_prod1)     // ELM: veg_cf%hrv_grainc_to_prod1c, veg_nf%hrv_grainn_to_prod1n, veg_pf%hrv_grainp_to_prod1p — grain harvested [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, hrv_crop_to_prod1)      // ELM: veg_cf%hrv_cropc_to_prod1c, veg_nf%hrv_cropn_to_prod1n, veg_pf%hrv_cropp_to_prod1p — total crop harvest [g/m2/s]
  CropElementFlux() = default;
  explicit CropElementFlux(int n) {
    ALLOCATE_DEVICE_VIEW(pool_to_grain, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(pool_to_grain_storage, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(crop_seed_to_leaf, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(livestem_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hrv_leaf_to_prod1, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hrv_livestem_to_prod1, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hrv_grain_to_prod1, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hrv_crop_to_prod1, Array1DReal, n)
  }
};

/// Crop-only nutrient (N and P) flux members.
// kELM-only: ELM keeps these on veg_nf/veg_pf of every patch
struct CropNutrientFlux {
  DECLARE_DEVICE_VIEW(1DReal, froot_to_retrans)  // ELM: veg_nf%frootn_to_retransn, veg_pf%frootp_to_retransp — fine root nutrient to the retranslocation pool [g/m2/s]
  CropNutrientFlux() = default;
  explicit CropNutrientFlux(int n) { ALLOCATE_DEVICE_VIEW(froot_to_retrans, Array1DReal, n) }
};

// kELM-only: the crop part of ELM's veg_cs
struct CropCarbonState { CropElementState base; CropCarbonState() = default; explicit CropCarbonState(int n) : base(n) {} };
// kELM-only: the crop part of ELM's veg_ns
struct CropNitrogenState { CropElementState base; CropNitrogenState() = default; explicit CropNitrogenState(int n) : base(n) {} };
// kELM-only: the crop part of ELM's veg_ps
struct CropPhosphorusState { CropElementState base; CropPhosphorusState() = default; explicit CropPhosphorusState(int n) : base(n) {} };
// kELM-only: the crop part of ELM's veg_cf
struct CropCarbonFlux {
  CropElementFlux base;
  DECLARE_DEVICE_VIEW(1DReal, xsmrpool_to_atm)  // ELM: veg_cf%xsmrpool_to_atm — excess MR pool sent to the atmosphere after harvest [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, grain_mr)     // ELM: veg_cf%grain_mr — grain maintenance respiration [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, grain_curmr)  // ELM: veg_cf%grain_curmr — grain MR from current GPP [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, grain_xsmr)   // ELM: veg_cf%grain_xsmr — grain MR from storage [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, cpool_grain_gr)          // ELM: veg_cf%cpool_grain_gr — grain growth respiration [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, cpool_grain_storage_gr)  // ELM: veg_cf%cpool_grain_storage_gr — growth respiration of grain sent to storage [gC/m2/s]
  CropCarbonFlux() = default;
  explicit CropCarbonFlux(int n) : base(n) {
    ALLOCATE_DEVICE_VIEW(xsmrpool_to_atm, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(grain_mr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(grain_curmr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(grain_xsmr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(cpool_grain_gr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(cpool_grain_storage_gr, Array1DReal, n)
  }
};

// kELM-only: the crop part of ELM's veg_nf
struct CropNitrogenFlux {
  CropElementFlux base;
  CropNutrientFlux nutrient;
  DECLARE_DEVICE_VIEW(1DReal, fert_counter)  // ELM: veg_nf%fert_counter — fertilizer seconds left (> 0: fertilize) [s]
  DECLARE_DEVICE_VIEW(1DReal, synthfert)     // ELM: veg_nf%synthfert — synthetic N fertilizer applied each step [gN/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, manure)        // ELM: veg_nf%manure — manure N applied each step [gN/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, nfertilization) // ELM: veg_nf%nfertilization — synthetic N fertilizer plus manure [gN/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, soyfixn)       // ELM: veg_nf%soyfixn — N fixed by soybean [gN/m2/s]
  CropNitrogenFlux() = default;
  explicit CropNitrogenFlux(int n) : base(n), nutrient(n) {
    ALLOCATE_DEVICE_VIEW(fert_counter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(synthfert, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(manure, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(nfertilization, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(soyfixn, Array1DReal, n)
  }
};

// kELM-only: the crop part of ELM's veg_pf
struct CropPhosphorusFlux {
  CropElementFlux base;
  CropNutrientFlux nutrient;
  DECLARE_DEVICE_VIEW(1DReal, fert_p)  // ELM: veg_pf%fert_p — P fertilizer applied each step [gP/m2/s]
  CropPhosphorusFlux() = default;
  explicit CropPhosphorusFlux(int n) : base(n), nutrient(n) { ALLOCATE_DEVICE_VIEW(fert_p, Array1DReal, n) }
};

/// Crop-only column members ELM has once per element (R6a).
// kELM-only: ELM keeps these on col_cs/ns/ps and col_cf/nf/pf of every column
struct CropColElement {
  DECLARE_DEVICE_VIEW(1DReal, cropseed_deficit)   // ELM: col_cs%cropseedc_deficit, col_ns%cropseedn_deficit, col_ps%cropseedp_deficit — p2c of the patch seed deficit [g/m2]
  DECLARE_DEVICE_VIEW(1DReal, hrv_crop_to_prod1)  // ELM: col_cf%hrv_cropc_to_prod1c, col_nf%hrv_cropn_to_prod1n, col_pf%hrv_cropp_to_prod1p — crop harvest to the 1-year product pool [g/m2/s]
  CropColElement() = default;
  explicit CropColElement(int n) {
    ALLOCATE_DEVICE_VIEW(cropseed_deficit, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hrv_crop_to_prod1, Array1DReal, n)
  }
};

/// The crop-only column container (CP-9), indexed by crop column, the same
/// index as cropCol. Allocated with the crop surface; never swapped.
// kELM-only: ELM keeps these on every column (col_cs, col_cf, ...), unused off crop
struct CropColumnData {
  CropColElement c;  // carbon
  CropColElement n;  // nitrogen
  CropColElement p;  // phosphorus
  // Set each step before they are read (C9), so CNZero leaves them alone.
  DECLARE_DEVICE_VIEW(1DReal, fert_to_sminn)     // ELM: col_nf%fert_to_sminn — fertilizer and manure N to soil mineral N [gN/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, soyfixn_to_sminn)  // ELM: col_nf%soyfixn_to_sminn — soybean fixation to soil mineral N [gN/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, fert_p_to_sminp)   // ELM: col_pf%fert_p_to_sminp — fertilizer P to soil mineral P [gP/m2/s]
  CropColumnData() = default;
  explicit CropColumnData(int nc) : c(nc), n(nc), p(nc) {
    ALLOCATE_DEVICE_VIEW(fert_to_sminn, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(soyfixn_to_sminn, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(fert_p_to_sminp, Array1DReal, nc)
  }
};

/// The crop-only patch container (crop plan CP-9): members ELM has only on
/// crop patches, indexed by crop patch, the same index as cropPatch.
/// Natural patches never carry them. Allocated with the crop surface
/// (kELMAllocateCrop); empty otherwise, so the restart writer and reader
/// skip it. Irrigation (C6), then the crop climate and phenology state and
/// the crop parts of the C/N/P records (C7), the grain pools among them (CP-11).
///
/// Allocation values are ELM's cold-start values (veg_es_init, CropType
/// InitAllocate, and the accumulators' init_value in init_acc_buffer_veg_es
/// and CropType InitAccBuffer), so a cold start needs no seeding.
// kELM-only: ELM keeps these on every patch (veg_wf, veg_es, crop_vars), unused off crop
struct CropPatchData {
  // -- irrigation (C6): one-way, ELM's tw_irr = .false. The fluxes it
  // produces are on every patch in ELM (veg_wf, zero off crop), so they live
  // in NaturalPatchData; only the state and the per-patch inputs are here.
  DECLARE_DEVICE_VIEW(1DI4, irrigated)           // ELM: pftvarcon irrigated(veg_pp%itype), 0/1
  DECLARE_DEVICE_VIEW(1DI4, irrig_tz_offset)     // ELM: CanopyFluxes local nint(grc_pp%londeg/degpsec) [s]
  DECLARE_DEVICE_VIEW(1DI4, n_irrig_steps_left)  // ELM: veg_wf%n_irrig_steps_left — steps left to irrigate today
  DECLARE_DEVICE_VIEW(1DReal, irrig_rate)        // ELM: veg_wf%irrig_rate — current irrigation rate [mm/s]

  // -- which patches the crop model runs on (C7).
  DECLARE_DEVICE_VIEW(1DI4, pcrop)  // ELM: filterMod filter%pcropp — 1 on an active prognostic annual crop patch
  DECLARE_DEVICE_VIEW(1DI4, ppercrop)  // ELM: filterMod filter%ppercropp — 1 on an active prognostic perennial crop patch

  // -- 2-m temperature accumulators ELM keeps on veg_es under crop_prog (C7).
  DECLARE_DEVICE_VIEW(1DReal, trefav)            // ELM: accumulMod TREFAV_VALUE — hourly mean 2-m temperature, summed within the hour [K]
  DECLARE_DEVICE_VIEW(1DReal, t_ref2m_min)       // ELM: veg_es%t_ref2m_min — daily minimum of the hourly mean 2-m temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, t_ref2m_min_inst)  // ELM: veg_es%t_ref2m_min_inst — running minimum within the day [K]
  DECLARE_DEVICE_VIEW(1DReal, t_ref2m_max_inst)  // ELM: veg_es%t_ref2m_max_inst — running maximum within the day [K]
  DECLARE_DEVICE_VIEW(1DReal, t_a5min)           // ELM: veg_es%t_a5min — 5-day running mean of t_ref2m_min (TDM5) [K]
  DECLARE_DEVICE_VIEW(1DReal, t_a10min)          // ELM: veg_es%t_a10min — 10-day running mean of t_ref2m_min (TDM10) [K]
  DECLARE_DEVICE_VIEW(1DReal, gdd0)              // ELM: veg_es%gdd0 — growing degree-days base 0C [ddays]
  DECLARE_DEVICE_VIEW(1DReal, gdd8)              // ELM: veg_es%gdd8 — growing degree-days base 8C [ddays]
  DECLARE_DEVICE_VIEW(1DReal, gdd10)             // ELM: veg_es%gdd10 — growing degree-days base 10C [ddays]
  DECLARE_DEVICE_VIEW(1DReal, gdd020)            // ELM: veg_es%gdd020 — 20-year mean of gdd0 [ddays]
  DECLARE_DEVICE_VIEW(1DReal, gdd820)            // ELM: veg_es%gdd820 — 20-year mean of gdd8 [ddays]
  DECLARE_DEVICE_VIEW(1DReal, gdd1020)           // ELM: veg_es%gdd1020 — 20-year mean of gdd10 [ddays]

  // -- CropType (crop_vars).
  DECLARE_DEVICE_VIEW(1DI4, nyrs_crop_active)  // ELM: crop_vars%nyrs_crop_active_patch — years this crop patch has been active
  DECLARE_DEVICE_VIEW(1DI4, croplive)          // ELM: crop_vars%croplive_patch — 1 if planted and not harvested
  DECLARE_DEVICE_VIEW(1DI4, cropplant)         // ELM: crop_vars%cropplant_patch — 1 if planted this year
  DECLARE_DEVICE_VIEW(1DI4, harvdate)          // ELM: crop_vars%harvdate_patch — harvest day of year (>= 999: not harvested)
  DECLARE_DEVICE_VIEW(1DReal, gddplant)        // ELM: crop_vars%gddplant_patch — GDD since planting (GDDPLANT) [ddays]
  DECLARE_DEVICE_VIEW(1DReal, gddtsoi)         // ELM: crop_vars%gddtsoi_patch — GDD since planting, top two soil layers (GDDTSOI) [ddays]
  DECLARE_DEVICE_VIEW(1DReal, vf)              // ELM: crop_vars%vf_patch — vernalization factor [-]
  DECLARE_DEVICE_VIEW(1DReal, cphase)          // ELM: crop_vars%cphase_patch — phenology phase (1 planted .. 4 harvested)
  DECLARE_DEVICE_VIEW(1DReal, cvt)             // ELM: crop_vars%cvt_patch — coefficient of variation of the monthly temperature [-]
  DECLARE_DEVICE_VIEW(1DReal, cvp)             // ELM: crop_vars%cvp_patch — coefficient of variation of the monthly precipitation [-]
  DECLARE_DEVICE_VIEW(1DReal, plantmonth)      // ELM: crop_vars%plantmonth_patch — month to plant
  DECLARE_DEVICE_VIEW(1DReal, plantday)        // ELM: crop_vars%plantday_patch — planting day of year
  DECLARE_DEVICE_VIEW(1DReal, harvday)         // ELM: crop_vars%harvday_patch — harvest day of year
  DECLARE_DEVICE_VIEW(1DReal, crpyld)          // ELM: crop_vars%crpyld_patch — harvested yield [bu/acre]
  DECLARE_DEVICE_VIEW(1DReal, dmyield)         // ELM: crop_vars%dmyield_patch — harvested dry matter [t/ha]
  DECLARE_DEVICE_VIEW(1DReal, lt50)            // ELM: crop_vars%lt50_patch — lethal temperature for 50% damage [C]
  DECLARE_DEVICE_VIEW(1DReal, wdd)             // ELM: crop_vars%wdd_patch — winter cereal weighted degree days
  DECLARE_DEVICE_VIEW(1DReal, accfsurv)        // ELM: crop_vars%accfsurv_patch — accumulated winter cereal survival rate
  DECLARE_DEVICE_VIEW(1DReal, countfsurv)      // ELM: crop_vars%countfsurv_patch — count of accfsurv's terms
  DECLARE_DEVICE_VIEW(1DReal, fsurv)           // ELM: crop_vars%fsurv_patch — winter cereal survival rate [-]
  DECLARE_DEVICE_VIEW(1DReal, tcrown)          // ELM: crop_vars%tcrown_patch — crown temperature [C]
  DECLARE_DEVICE_VIEW(1DReal, rateh)           // ELM: crop_vars%rateh_patch — tolerance gained by cold hardening
  DECLARE_DEVICE_VIEW(1DReal, rated)           // ELM: crop_vars%rated_patch — tolerance lost by dehardening
  DECLARE_DEVICE_VIEW(1DReal, rater)           // ELM: crop_vars%rater_patch — tolerance lost by respiration under snow
  DECLARE_DEVICE_VIEW(1DReal, rates)           // ELM: crop_vars%rates_patch — tolerance lost by low temperature
  DECLARE_DEVICE_VIEW(2DReal, xt)              // ELM: crop_vars%xt_patch — monthly mean temperature (n, 12) [K]
  DECLARE_DEVICE_VIEW(2DReal, xp)              // ELM: crop_vars%xp_patch — monthly precipitation (n, 12) [mm]
  DECLARE_DEVICE_VIEW(2DReal, xt_bar)          // ELM: crop_vars%xt_bar_patch — exponentially weighted mean of xt (n, 12)
  DECLARE_DEVICE_VIEW(2DReal, xp_bar)          // ELM: crop_vars%xp_bar_patch — exponentially weighted mean of xp (n, 12)
  DECLARE_DEVICE_VIEW(2DReal, prev_xt_bar)     // ELM: crop_vars%prev_xt_bar_patch — last year's xt_bar (n, 12)
  DECLARE_DEVICE_VIEW(2DReal, prev_xp_bar)     // ELM: crop_vars%prev_xp_bar_patch — last year's xp_bar (n, 12)
  DECLARE_DEVICE_VIEW(2DReal, p2ETo)           // ELM: crop_vars%p2ETo_patch — precipitation : reference ET (n, 12)
  DECLARE_DEVICE_VIEW(2DReal, p2ETo_bar)       // ELM: crop_vars%p2ETo_bar_patch — exponentially weighted mean of p2ETo (n, 12)
  DECLARE_DEVICE_VIEW(2DReal, prev_p2ETo_bar)  // ELM: crop_vars%prev_p2ETo_bar_patch — last year's p2ETo_bar (n, 12)
  DECLARE_DEVICE_VIEW(2DReal, P2E_rm)          // ELM: crop_vars%P2E_rm_patch — 4-month running sum of p2ETo_bar (n, 12)
  DECLARE_DEVICE_VIEW(2DReal, ETo)             // ELM: crop_vars%ETo_patch — monthly reference ET (n, 12) [mm]

  // -- cnstate_vars' crop members.
  DECLARE_DEVICE_VIEW(1DI4, idop)          // ELM: cnstate_vars%idop_patch — planting day of year
  DECLARE_DEVICE_VIEW(1DReal, gddmaturity) // ELM: cnstate_vars%gddmaturity_patch — GDD needed to harvest [ddays]
  DECLARE_DEVICE_VIEW(1DReal, huileaf)     // ELM: cnstate_vars%huileaf_patch — heat units from planting to leaf emergence [ddays]
  DECLARE_DEVICE_VIEW(1DReal, huigrain)    // ELM: cnstate_vars%huigrain_patch — heat units from planting to grain fill [ddays]
  DECLARE_DEVICE_VIEW(1DReal, cumvd)       // ELM: cnstate_vars%cumvd_patch — cumulative vernalization days
  DECLARE_DEVICE_VIEW(1DReal, hdidx)       // ELM: cnstate_vars%hdidx_patch — cold hardening index

  // -- allocation coefficients (C8). ELM's aroot and arepr are AllocationMod
  // module arrays, set by TotalNPDemand and read by DistributeN_RD.
  DECLARE_DEVICE_VIEW(1DReal, aleafi)      // ELM: cnstate_vars%aleafi_patch — leaf allocation coefficient saved from phase 2
  DECLARE_DEVICE_VIEW(1DReal, astemi)      // ELM: cnstate_vars%astemi_patch — stem allocation coefficient saved from phase 2
  DECLARE_DEVICE_VIEW(1DReal, aleaf)       // ELM: cnstate_vars%aleaf_patch — leaf allocation coefficient
  DECLARE_DEVICE_VIEW(1DReal, astem)       // ELM: cnstate_vars%astem_patch — stem allocation coefficient
  DECLARE_DEVICE_VIEW(1DReal, aroot)       // ELM: AllocationMod aroot — root allocation coefficient
  DECLARE_DEVICE_VIEW(1DReal, arepr)       // ELM: AllocationMod arepr — reproductive allocation coefficient
  DECLARE_DEVICE_VIEW(1DReal, grain_flag)  // ELM: cnstate_vars%grain_flag_patch — 1 once grain fill has moved tissue N to retransn

  // -- per-patch fertilizer inputs (CropType InitCold, from the surface file).
  DECLARE_DEVICE_VIEW(1DReal, fertnitro)   // ELM: crop_vars%fertnitro_patch — N fertilizer for the season (fert_cft) [gN/m2/yr]
  DECLARE_DEVICE_VIEW(1DReal, fertphosp)   // ELM: crop_vars%fertphosp_patch — P fertilizer for the season (fert_p_cft) [gP/m2/yr]

  // -- the crop parts of the C/N/P records (R6a).
  CropCarbonState cs;
  CropNitrogenState ns;
  CropPhosphorusState ps;
  CropCarbonFlux cf;
  CropNitrogenFlux nf;
  CropPhosphorusFlux pf;

  CropPatchData() = default;
  explicit CropPatchData(int n) : cs(n), ns(n), ps(n), cf(n), nf(n), pf(n) {
    ALLOCATE_DEVICE_VIEW_INT(irrigated, Array1DI4, n)
    ALLOCATE_DEVICE_VIEW_INT(irrig_tz_offset, Array1DI4, n)
    ALLOCATE_DEVICE_VIEW_INT(n_irrig_steps_left, Array1DI4, n)
    ALLOCATE_DEVICE_VIEW(irrig_rate, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_INT(pcrop, Array1DI4, n)
    ALLOCATE_DEVICE_VIEW_INT(ppercrop, Array1DI4, n)
    // Accumulators at their init_value (TREFAV, GDD*: 0; TDM5/TDM10: TKFRZ).
    ALLOCATE_DEVICE_VIEW(trefav, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(t_ref2m_min, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(t_ref2m_min_inst, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_UNINIT(t_ref2m_max_inst, Array1DReal, n)
    Kokkos::deep_copy(t_ref2m_max_inst, -SPVAL);
    ALLOCATE_DEVICE_VIEW_UNINIT(t_a5min, Array1DReal, n)
    Kokkos::deep_copy(t_a5min, CROP_TKFRZ);
    ALLOCATE_DEVICE_VIEW_UNINIT(t_a10min, Array1DReal, n)
    Kokkos::deep_copy(t_a10min, CROP_TKFRZ);
    ALLOCATE_DEVICE_VIEW(gdd0, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(gdd8, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(gdd10, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(gdd020, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(gdd820, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(gdd1020, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_INT(nyrs_crop_active, Array1DI4, n)
    ALLOCATE_DEVICE_VIEW_INT(croplive, Array1DI4, n)
    ALLOCATE_DEVICE_VIEW_INT(cropplant, Array1DI4, n)
    ALLOCATE_DEVICE_VIEW_UNINIT(harvdate, Array1DI4, n)
    Kokkos::deep_copy(harvdate, CROP_HUGE_INT);
    ALLOCATE_DEVICE_VIEW(gddplant, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(gddtsoi, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(vf, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(cphase, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(cvt, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(cvp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(plantmonth, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(plantday, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(harvday, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(crpyld, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(dmyield, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(lt50, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(wdd, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(accfsurv, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(countfsurv, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(fsurv, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(tcrown, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(rateh, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(rated, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(rater, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(rates, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(xt, Array2DReal, n, CROP_NMON)
    ALLOCATE_DEVICE_VIEW_SPVAL(xp, Array2DReal, n, CROP_NMON)
    ALLOCATE_DEVICE_VIEW_SPVAL(xt_bar, Array2DReal, n, CROP_NMON)
    ALLOCATE_DEVICE_VIEW_SPVAL(xp_bar, Array2DReal, n, CROP_NMON)
    ALLOCATE_DEVICE_VIEW_SPVAL(prev_xt_bar, Array2DReal, n, CROP_NMON)
    ALLOCATE_DEVICE_VIEW_SPVAL(prev_xp_bar, Array2DReal, n, CROP_NMON)
    ALLOCATE_DEVICE_VIEW_SPVAL(p2ETo, Array2DReal, n, CROP_NMON)
    ALLOCATE_DEVICE_VIEW_SPVAL(p2ETo_bar, Array2DReal, n, CROP_NMON)
    ALLOCATE_DEVICE_VIEW_SPVAL(prev_p2ETo_bar, Array2DReal, n, CROP_NMON)
    ALLOCATE_DEVICE_VIEW_SPVAL(P2E_rm, Array2DReal, n, CROP_NMON)
    ALLOCATE_DEVICE_VIEW_SPVAL(ETo, Array2DReal, n, CROP_NMON)
    ALLOCATE_DEVICE_VIEW_UNINIT(idop, Array1DI4, n)
    Kokkos::deep_copy(idop, CROP_HUGE_INT);
    ALLOCATE_DEVICE_VIEW_SPVAL(gddmaturity, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(huileaf, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(huigrain, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(cumvd, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(hdidx, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(aleafi, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(astemi, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(aleaf, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(astem, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(aroot, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(arepr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(grain_flag, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(fertnitro, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(fertphosp, Array1DReal, n)
  }
};

} // namespace KELM

#endif // KELM_CROP_PATCH_DATA_H
