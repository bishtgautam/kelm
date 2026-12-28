#ifndef KELM_ECOSYSTEM_DYN_DATA_H
#define KELM_ECOSYSTEM_DYN_DATA_H

/// @file EcosystemDynData.h
/// What the BGC container drivers (EcosystemDyn.cpp, ELM EcosystemDynMod's
/// calls of groups (a)-(c)) read besides the BGC containers: parameters,
/// the clock, the inputs from outside BGC, and ELM's SoilLittDecompAlloc
/// locals, which kELM keeps between that subroutine's phases.
///
/// Kept out of data_types/ on purpose, so the restart registry does not see
/// them: parameters are read at init, the inputs belong to the biophysics
/// (BGC plan §4, B3a Q5: binary-fed until coupling, then the natural
/// containers or `cell`), and the locals live inside one step.
///
/// Every view is indexed like the BGC containers: natural patch or natural
/// column. Level j-1 is ELM level j; soil arrays hold the NLEVGRND soil
/// layers only (no snow).

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"
#include "data_types/BgcElementData.h"
#include "biogeochem/AllocationImpl.h"
#include "biogeochem/DecompCascadeCNImpl.h"
#include "biogeochem/NitrifDenitrifImpl.h"
#include "biogeochem/FireImpl.h"
#include "biogeochem/GapMortalityImpl.h"
#include "biogeochem/PhenologyImpl.h"
#include "biogeochem/PhosphorusDynamicsImpl.h"
#include "biogeochem/SoilLittVertTranspImpl.h"
#include "biogeochem/VegStructUpdateImpl.h"
#include "biogeochem/CropImpl.h"
#include "data_types/CropPatchData.h"
#include "data_types/DynPftBgcData.h"
#include "biogeochem/CH4Impl.h"
#include "biogeochem/SoilLittDecompImpl.h"
#include "biogeochem/VerticalProfileImpl.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Parameters of the ported groups, read once.
// kELM-only: ELM reads these into many parameter instances and module variables
struct BgcParams {
  double br_mr = 0.0;           // ELM: br_mr_Inst (MaintenanceResp base rate) [gC/gN/s]
  double q10_mr = 0.0;          // ELM: ParamsShareInst%Q10_mr
  double nfix_timeconst = 0.0;  // ELM: elm_varctl nfix_timeconst [days]
  double dayscrecover = 0.0;    // ELM: AllocParamsInst%dayscrecover [days]
  int spinup_state = 0;         // ELM: elm_varctl spinup_state (0 normal, 1 AD)
  bool use_crop = false;        // ELM: elm_varctl use_crop (set with the crop step, crop plan C5)
  DecompRateParamsCN decomp{};  // decomp_rate_constants_cn
  VertProfileParams vert{};     // decomp_vertprofiles
  DecompCascadeCon con{};       // ELM: decomp_cascade_con
  Alloc2Params alloc2{};        // Allocation2_ResolveNPLimit
  NitrifDenitrifParams nitr{};  // nitrif_denitrif
  PhenologyParams phen{};       // ELM: PhenolParamsInst
  SoilLittVertTranspParams svt{};  // ELM: SoilLittVertTranspParamsInst
  GapMortalityParams gapm{};       // GapMortality (CNGapMortParamsInst, r_mort_soilorder)
  FireParams fire{};               // FireArea, FireFluxes (elm_varctl switches)
  SoilorderConParams so{};         // the mineral-P transforms and PhosphorusStateUpdate3 (soilordercon)
  double sf_no3 = 0.0;             // ELM: CNNDynamicsParamsInst%sf_no3 (soluble fraction of NO3) [-]
  DECLARE_DEVICE_VIEW(1DReal, zsoi)           // ELM: elm_varcon zsoi [m] (nlevdecomp_full)
  DECLARE_DEVICE_VIEW(1DReal, zisoi)          // ELM: elm_varcon zisoi(0:) [m]; index j is ELM level j
  DECLARE_DEVICE_VIEW(1DReal, dzsoi_decomp)   // ELM: elm_varcon dzsoi_decomp [m] (nlevdecomp_full)
  DECLARE_DEVICE_VIEW(1DReal, rootprof_beta)  // ELM: pftvarcon rootprof_beta(0:mxpft), by itype
  Kokkos::View<AllocPftParams *> pft;         // ELM: veg_vp / pftvarcon, by itype
  Kokkos::View<PhenologyPftParams *> phen_pft;  // ELM: veg_vp, by itype (phenology, litter split)
  Kokkos::View<GapMortalityPftParams *> gapm_pft;  // ELM: veg_vp, by itype (mortality_rate_soilorder)
  Kokkos::View<FirePftParams *> fire_pft;          // ELM: veg_vp / pftvarcon, by itype (fire)
  Kokkos::View<VegStructPftParams *> vegstruct_pft;  // ELM: veg_vp / pftvarcon, by itype (VegStructUpdate)
  CH4Params ch4;                                   // ELM: CH4ParamsInst, CH4varcon, ParamsShareInst (CH4)
  Kokkos::View<CH4PftParams *> ch4_pft;            // ELM: veg_vp, by itype (ch4_aere)
  Kokkos::View<CropPftParams *> crop_pft;          // ELM: pftvarcon crop parameters, by itype (crop plan C7)

  BgcParams() = default;
  /// Allocates the arrays: nfull = nlevdecomp_full, npft = mxpft + 1.
  BgcParams(int nfull, int npft) {
    ALLOCATE_DEVICE_VIEW(zsoi, Array1DReal, nfull)
    ALLOCATE_DEVICE_VIEW(zisoi, Array1DReal, nfull + 1)
    ALLOCATE_DEVICE_VIEW(dzsoi_decomp, Array1DReal, nfull)
    ALLOCATE_DEVICE_VIEW(rootprof_beta, Array1DReal, npft)
    pft = Kokkos::View<AllocPftParams *>("pft", npft);
    phen_pft = Kokkos::View<PhenologyPftParams *>("phen_pft", npft);
    gapm_pft = Kokkos::View<GapMortalityPftParams *>("gapm_pft", npft);
    fire_pft = Kokkos::View<FirePftParams *>("fire_pft", npft);
    vegstruct_pft = Kokkos::View<VegStructPftParams *>("vegstruct_pft", npft);
    ch4_pft = Kokkos::View<CH4PftParams *>("ch4_pft", npft);
    crop_pft = Kokkos::View<CropPftParams *>("crop_pft", npft);
  }
};

/// The crop surface's crop-only containers, handed to the BGC drivers while
/// the crop surface is swapped in (crop plan C7). `on` is false for the
/// natural surface, and every crop branch is then skipped.
// kELM-only: ELM reaches crop_vars and the crop members of veg_cs etc. through module instances
struct CropBgcRef {
  bool on = false;
  CropPatchData patch;    // by crop patch: the index of the BgcPatchData passed with it
  CropColumnData column;  // by crop column
};

/// Transient land use on the surface the drivers run on: `on` turns on the
/// harvest and deforestation-fire branches. Never on for the crop surface.
// kELM-only: ELM asks run_has_transient_landcover and get_do_harvest
struct DynPftBgcRef {
  bool on = false;
  DynPftBgcPatchData patch;    // by natural patch
  DynPftBgcColumnData column;  // by natural column
};

/// The step's clock.
struct BgcClock {
  double dt = 0.0;       // ELM: get_step_size [s]
  double dayspyr = 0.0;  // ELM: get_days_per_year
  int year = 0;          // ELM: get_curr_date year
  int month = 0;         // ELM: get_curr_date mon (timeinfoMod mon_curr)
  int day = 0;           // ELM: get_curr_date day (timeinfoMod day_curr)
  int secs = 0;          // ELM: get_curr_date tod (timeinfoMod secs_curr) [s]
  int nstep = 0;         // ELM: get_nstep (timeinfoMod nstep_mod)
  int jday = 0;          // ELM: timeinfoMod jday_mod = int(get_curr_calday()), day of year (no-leap)
  bool doalb = false;    // ELM: elm_driver doalb (CropPhenology runs on albedo steps)
};

/// Inputs from outside BGC: subgrid topology, forcing and biophysical state.
// kELM-only: ELM reads these from the biophysics instances (col_es, soilstate_vars, ch4_vars, ...)
struct BgcInputs {
  // Topology. Natural patches of a column are contiguous, as in ELM.
  DECLARE_DEVICE_VIEW(1DI4, col_pfirst)    // ELM: col_pp%pfirst, as a natural patch index
  DECLARE_DEVICE_VIEW(1DI4, col_npatches)  // ELM: col_pp%npatches
  DECLARE_DEVICE_VIEW(1DI4, patch_column)  // ELM: veg_pp%column, as an index into the BgcColumnData passed with it (B-13)
  DECLARE_DEVICE_VIEW(1DI4, itype)         // ELM: veg_pp%itype
  DECLARE_DEVICE_VIEW(1DReal, wtcol)       // ELM: veg_pp%wtcol

  // Columns.
  DECLARE_DEVICE_VIEW(1DReal, forc_ndep)   // ELM: atm2lnd_vars%forc_ndep_grc, of the column's gridcell [gN/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_pdep)   // ELM: atm2lnd_vars%forc_pdep_grc, of the column's gridcell [gP/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, finundated)  // ELM: ch4_vars%finundated_col [-]
  DECLARE_DEVICE_VIEW(1DI4, nlevbed)       // ELM: col_pp%nlevbed
  DECLARE_DEVICE_VIEW(1DI4, altmax_lastyear_indx)  // ELM: canopystate_vars%altmax_lastyear_indx_col
  DECLARE_DEVICE_VIEW(1DReal, altmax)              // ELM: canopystate_vars%altmax_col [m]
  DECLARE_DEVICE_VIEW(1DI4, isoilorder)            // ELM: cnstate_vars%isoilorder (soil order, from the surface file)
  // The surface file's soil P pools, read by the AD-exit transform (SpinupTransition).
  DECLARE_DEVICE_VIEW(1DReal, labp)   // ELM: cnstate_vars%labp_col — labile P [gP/m2]
  DECLARE_DEVICE_VIEW(1DReal, secp)   // ELM: cnstate_vars%secp_col — secondary P [gP/m2]
  DECLARE_DEVICE_VIEW(1DReal, occp)   // ELM: cnstate_vars%occp_col — occluded P [gP/m2]
  DECLARE_DEVICE_VIEW(1DReal, prip)   // ELM: cnstate_vars%prip_col — primary P [gP/m2]
  DECLARE_DEVICE_VIEW(1DReal, altmax_lastyear)     // ELM: canopystate_vars%altmax_lastyear_col [m]
  // FireArea's column inputs (the gridcell and topounit values of the column's).
  DECLARE_DEVICE_VIEW(1DReal, forc_t)      // ELM: top_as%tbot [K]
  DECLARE_DEVICE_VIEW(1DReal, forc_rh)     // ELM: top_as%rhbot [%]
  DECLARE_DEVICE_VIEW(1DReal, forc_wind)   // ELM: top_as%windbot [m/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_rain)   // ELM: top_af%rain [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_snow)   // ELM: top_af%snow [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, prec60)      // ELM: top_af%prec60d [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_hdm)    // ELM: FireMod forc_hdm (population density) [counts/km2]
  DECLARE_DEVICE_VIEW(1DReal, forc_lnfm)   // ELM: FireMod forc_lnfm (lightning) [flashes/km2/hr]
  DECLARE_DEVICE_VIEW(1DReal, lat)         // ELM: grc_pp%lat [radians]
  DECLARE_DEVICE_VIEW(1DReal, latdeg)      // ELM: grc_pp%latdeg [degrees]
  DECLARE_DEVICE_VIEW(1DReal, wttopounit)  // ELM: col_pp%wttopounit
  DECLARE_DEVICE_VIEW(1DReal, fsat)        // ELM: soilhydrology_vars%fsat_col
  DECLARE_DEVICE_VIEW(1DReal, wf)          // ELM: col_ws%wf
  DECLARE_DEVICE_VIEW(1DReal, wf2)         // ELM: col_ws%wf2
  DECLARE_DEVICE_VIEW(1DReal, t_soi17cm)   // ELM: col_es%t_soi17cm [K]
  DECLARE_DEVICE_VIEW(1DReal, qflx_drain)  // ELM: col_wf%qflx_drain (subsurface drainage) [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_surf)   // ELM: col_wf%qflx_surf (surface runoff) [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, snow_depth)  // ELM: col_ws%snow_depth [m]
  DECLARE_DEVICE_VIEW(1DReal, forc_hgt_u_patch)  // ELM: frictionvel_vars%forc_hgt_u_patch — wind observation height [m]
  // CH4 (B4 (k)): biophysical state the methane model reads
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_ice)      // ELM: col_ws%h2osoi_ice, soil layers [kg/m2] (nc, ng)
  DECLARE_DEVICE_VIEW(2DReal, smp_l)           // ELM: soilstate_vars%smp_l_col — soil matric potential [mm] (nc, ng)
  DECLARE_DEVICE_VIEW(2DReal, rootr)           // ELM: soilstate_vars%rootr_patch — effective root water uptake fraction (np, ng)
  DECLARE_DEVICE_VIEW(1DReal, qflx_tran_veg)   // ELM: veg_wf%qflx_tran_veg — transpiration [mm/s] (np)
  DECLARE_DEVICE_VIEW(1DReal, grnd_ch4_cond_patch)  // ELM: ch4_vars%grnd_ch4_cond_patch — boundary-layer tracer conductance [m/s] (np)
  DECLARE_DEVICE_VIEW(1DReal, t_grnd)          // ELM: col_es%t_grnd [K]
  DECLARE_DEVICE_VIEW(1DReal, t_h2osfc)        // ELM: col_es%t_h2osfc [K]
  DECLARE_DEVICE_VIEW(1DReal, frac_h2osfc)     // ELM: col_ws%frac_h2osfc [-]
  DECLARE_DEVICE_VIEW(1DReal, h2osfc)          // ELM: col_ws%h2osfc [mm]
  DECLARE_DEVICE_VIEW(1DReal, zwt)             // ELM: soilhydrology_vars%zwt_col [m]
  DECLARE_DEVICE_VIEW(1DReal, zwt_perched)     // ELM: soilhydrology_vars%zwt_perched_col [m]
  DECLARE_DEVICE_VIEW(1DReal, forc_pbot)       // ELM: top_as%pbot, by the column's topounit [Pa]
  DECLARE_DEVICE_VIEW(1DReal, forc_po2)        // ELM: top_as%po2bot, by the column's topounit [Pa]
  DECLARE_DEVICE_VIEW(1DReal, forc_pco2)       // ELM: top_as%pco2bot, by the column's topounit [Pa]
  DECLARE_DEVICE_VIEW(1DI4, snl)               // ELM: col_pp%snl — minus the number of snow layers
  DECLARE_DEVICE_VIEW(2DReal, t_soisno_sno_elm)   // ELM: col_es%t_soisno(-4:0), slot j+4 is ELM layer j [K] (nc, NLEVSNO)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_ice_sno_elm) // ELM: col_ws%h2osoi_ice(-4:0), slot j+4 [kg/m2] (nc, NLEVSNO)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_liq_sno_elm) // ELM: col_ws%h2osoi_liq(-4:0), slot j+4 [kg/m2] (nc, NLEVSNO)
  DECLARE_DEVICE_VIEW(2DReal, dz_sno_elm)         // ELM: col_pp%dz(-4:0), slot j+4 [m] (nc, NLEVSNO)
  DECLARE_DEVICE_VIEW(2DReal, t_soisno)    // ELM: col_es%t_soisno, soil layers [K] (n, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_vol)  // ELM: col_ws%h2osoi_vol [m3/m3] (n, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_liq)  // ELM: col_ws%h2osoi_liq, soil layers [kg/m2] (n, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, watsat)      // ELM: soilstate_vars%watsat_col (n, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, watfc)       // ELM: soilstate_vars%watfc_col (n, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, bd)          // ELM: soilstate_vars%bd_col [kg/m3] (n, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, bsw)         // ELM: soilstate_vars%bsw_col (n, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, cellorg)     // ELM: soilstate_vars%cellorg_col [kg/m3] (n, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, sucsat)      // ELM: soilstate_vars%sucsat_col [mm] (n, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, soilpsi)     // ELM: soilstate_vars%soilpsi_col [MPa] (n, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, o2stress_unsat)         // ELM: ch4_vars%o2stress_unsat_col (n, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, o2stress_sat)           // ELM: ch4_vars%o2stress_sat_col (n, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, o2_decomp_depth_unsat)  // ELM: ch4_vars%o2_decomp_depth_unsat_col (n, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, o2_decomp_depth_sat)    // ELM: ch4_vars%o2_decomp_depth_sat_col (n, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, conc_o2_unsat)          // ELM: ch4_vars%conc_o2_unsat_col (n, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, conc_o2_sat)            // ELM: ch4_vars%conc_o2_sat_col (n, NLEVGRND)

  // Patches.
  DECLARE_DEVICE_VIEW(1DI4, frac_veg_nosno)  // ELM: canopystate_vars%frac_veg_nosno_patch
  DECLARE_DEVICE_VIEW(1DReal, laisun)        // ELM: canopystate_vars%laisun_patch
  DECLARE_DEVICE_VIEW(1DReal, laisha)        // ELM: canopystate_vars%laisha_patch
  DECLARE_DEVICE_VIEW(1DReal, lmrsun)        // ELM: photosyns_vars%lmrsun_patch [umol CO2/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, lmrsha)        // ELM: photosyns_vars%lmrsha_patch [umol CO2/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, psnsun)        // ELM: photosyns_vars%psnsun_patch [umol CO2/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, psnsha)        // ELM: photosyns_vars%psnsha_patch [umol CO2/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, t_ref2m)       // ELM: veg_es%t_ref2m [K]
  DECLARE_DEVICE_VIEW(2DReal, rootfr)        // ELM: soilstate_vars%rootfr_patch (n, NLEVGRND)
  DECLARE_DEVICE_VIEW(1DReal, dayl)          // ELM: grc_pp%dayl, of the patch's gridcell [s]
  DECLARE_DEVICE_VIEW(1DReal, prev_dayl)     // ELM: grc_pp%prev_dayl, of the patch's gridcell [s]
  DECLARE_DEVICE_VIEW(1DReal, prec10)        // ELM: top_af%prec10d, of the patch's topounit [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, btran2)        // ELM: energyflux_vars%btran2_patch (in the model, bgcPatch.biophys.btran2, which is restarted)
  // Crop phenology inputs (crop plan C7), read on crop patches only.
  DECLARE_DEVICE_VIEW(1DReal, t10)             // ELM: veg_es%t_a10 — 10-day running mean of the 2-m temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, fsa)             // ELM: solarabs_vars%fsa_patch — absorbed solar radiation [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lwrad_net)  // ELM: veg_ef%eflx_lwrad_net — net longwave radiation [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_soil_grnd)  // ELM: veg_ef%eflx_soil_grnd — soil heat flux [W/m2]

  // Transient land use: null unless kELMSetDynPftSlices ran. Host only, so
  // the kernels that capture BgcInputs do not carry its views.
  const DynPftBgcRef *dynPft = nullptr;  // kELM-only: the model's land-use containers

  BgcInputs() = default;
  BgcInputs(int numPatches, int numColumns) {
    const int np = numPatches, nc = numColumns, ng = NLEVGRND;
    ALLOCATE_DEVICE_VIEW_INT(col_pfirst, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_INT(col_npatches, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_INT(patch_column, Array1DI4, np)
    ALLOCATE_DEVICE_VIEW_INT(itype, Array1DI4, np)
    ALLOCATE_DEVICE_VIEW(wtcol, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(forc_ndep, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_pdep, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(finundated, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW_INT(nlevbed, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_INT(altmax_lastyear_indx, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW(altmax, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW_INT(isoilorder, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW(labp, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(secp, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(occp, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(prip, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(altmax_lastyear, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_t, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_rh, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_wind, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_rain, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_snow, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(prec60, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_hdm, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_lnfm, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(lat, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(latdeg, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(wttopounit, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(fsat, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(wf, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(wf2, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(t_soi17cm, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_drain, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_surf, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(snow_depth, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_hgt_u_patch, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice, Array2DReal, nc, ng)
    ALLOCATE_DEVICE_VIEW(smp_l, Array2DReal, nc, ng)
    ALLOCATE_DEVICE_VIEW(rootr, Array2DReal, np, ng)
    ALLOCATE_DEVICE_VIEW(qflx_tran_veg, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(grnd_ch4_cond_patch, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(t_grnd, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(t_h2osfc, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(frac_h2osfc, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(h2osfc, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(zwt, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(zwt_perched, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_pbot, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_po2, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_pco2, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(snl, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW(t_soisno_sno_elm, Array2DReal, nc, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice_sno_elm, Array2DReal, nc, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq_sno_elm, Array2DReal, nc, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(dz_sno_elm, Array2DReal, nc, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(t_soisno, Array2DReal, nc, ng)
    ALLOCATE_DEVICE_VIEW(h2osoi_vol, Array2DReal, nc, ng)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq, Array2DReal, nc, ng)
    ALLOCATE_DEVICE_VIEW(watsat, Array2DReal, nc, ng)
    ALLOCATE_DEVICE_VIEW(watfc, Array2DReal, nc, ng)
    ALLOCATE_DEVICE_VIEW(bd, Array2DReal, nc, ng)
    ALLOCATE_DEVICE_VIEW(bsw, Array2DReal, nc, ng)
    ALLOCATE_DEVICE_VIEW(cellorg, Array2DReal, nc, ng)
    ALLOCATE_DEVICE_VIEW(sucsat, Array2DReal, nc, ng)
    ALLOCATE_DEVICE_VIEW(soilpsi, Array2DReal, nc, ng)
    ALLOCATE_DEVICE_VIEW(o2stress_unsat, Array2DReal, nc, ng)
    ALLOCATE_DEVICE_VIEW(o2stress_sat, Array2DReal, nc, ng)
    ALLOCATE_DEVICE_VIEW(o2_decomp_depth_unsat, Array2DReal, nc, ng)
    ALLOCATE_DEVICE_VIEW(o2_decomp_depth_sat, Array2DReal, nc, ng)
    ALLOCATE_DEVICE_VIEW(conc_o2_unsat, Array2DReal, nc, ng)
    ALLOCATE_DEVICE_VIEW(conc_o2_sat, Array2DReal, nc, ng)
    ALLOCATE_DEVICE_VIEW_INT(frac_veg_nosno, Array1DI4, np)
    ALLOCATE_DEVICE_VIEW(laisun, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(laisha, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(lmrsun, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(lmrsha, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(psnsun, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(psnsha, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(t_ref2m, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(rootfr, Array2DReal, np, ng)
    ALLOCATE_DEVICE_VIEW(dayl, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(prev_dayl, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(prec10, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW_SPVAL(btran2, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(t10, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(fsa, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_net, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(eflx_soil_grnd, Array1DReal, np)
  }
};

/// SoilLittDecompAlloc's locals that its later phase reads: ELM calls
/// nitrif_denitrif and Allocation2_ResolveNPLimit inside that subroutine,
/// between its potential and actual fluxes; kELM runs those as separate
/// drivers, so it keeps these locals between them.
// kELM-only: ELM SoilLittDecompMod :: SoilLittDecompAlloc locals
struct SoilLittDecompAllocData {
  DECLARE_DEVICE_VIEW(3DReal, p_decomp_cpool_loss)  // ELM: SoilLittDecompAlloc local p_decomp_cpool_loss [gC/m3/s] (n, nlevdecomp, ndecomp_cascade_transitions)
  DECLARE_DEVICE_VIEW(3DReal, cn_decomp_pools)      // ELM: SoilLittDecompAlloc local cn_decomp_pools (n, nlevdecomp, ndecomp_pools)
  DECLARE_DEVICE_VIEW(3DReal, cp_decomp_pools)      // ELM: SoilLittDecompAlloc local cp_decomp_pools (n, nlevdecomp, ndecomp_pools)

  SoilLittDecompAllocData() = default;
  SoilLittDecompAllocData(int numColumns, const BgcDims &d) {
    ALLOCATE_DEVICE_VIEW(p_decomp_cpool_loss, Array3DReal, numColumns, d.nlevdecomp, d.ndecomp_cascade_transitions)
    ALLOCATE_DEVICE_VIEW(cn_decomp_pools, Array3DReal, numColumns, d.nlevdecomp, d.ndecomp_pools)
    ALLOCATE_DEVICE_VIEW(cp_decomp_pools, Array3DReal, numColumns, d.nlevdecomp, d.ndecomp_pools)
  }
};

} // namespace KELM

#endif // KELM_ECOSYSTEM_DYN_DATA_H
