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
#include "biogeochem/SoilLittDecompImpl.h"
#include "biogeochem/VerticalProfileImpl.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Parameters of groups (a)-(c), read once.
// kELM-only: ELM reads these into many parameter instances and module variables
struct BgcParams {
  double br_mr = 0.0;           // ELM: br_mr_Inst (MaintenanceResp base rate) [gC/gN/s]
  double q10_mr = 0.0;          // ELM: ParamsShareInst%Q10_mr
  double nfix_timeconst = 0.0;  // ELM: elm_varctl nfix_timeconst [days]
  double dayscrecover = 0.0;    // ELM: AllocParamsInst%dayscrecover [days]
  int spinup_state = 0;         // ELM: elm_varctl spinup_state (0 normal, 1 AD)
  DecompRateParamsCN decomp{};  // decomp_rate_constants_cn
  VertProfileParams vert{};     // decomp_vertprofiles
  DecompCascadeCon con{};       // ELM: decomp_cascade_con
  Alloc2Params alloc2{};        // Allocation2_ResolveNPLimit
  NitrifDenitrifParams nitr{};  // nitrif_denitrif
  DECLARE_DEVICE_VIEW(1DReal, zsoi)           // ELM: elm_varcon zsoi [m] (nlevdecomp_full)
  DECLARE_DEVICE_VIEW(1DReal, zisoi)          // ELM: elm_varcon zisoi(0:) [m]; index j is ELM level j
  DECLARE_DEVICE_VIEW(1DReal, dzsoi_decomp)   // ELM: elm_varcon dzsoi_decomp [m] (nlevdecomp_full)
  DECLARE_DEVICE_VIEW(1DReal, rootprof_beta)  // ELM: pftvarcon rootprof_beta(0:mxpft), by itype
  Kokkos::View<AllocPftParams *> pft;         // ELM: veg_vp / pftvarcon, by itype

  BgcParams() = default;
  /// Allocates the arrays: nfull = nlevdecomp_full, npft = mxpft + 1.
  BgcParams(int nfull, int npft) {
    ALLOCATE_DEVICE_VIEW(zsoi, Array1DReal, nfull)
    ALLOCATE_DEVICE_VIEW(zisoi, Array1DReal, nfull + 1)
    ALLOCATE_DEVICE_VIEW(dzsoi_decomp, Array1DReal, nfull)
    ALLOCATE_DEVICE_VIEW(rootprof_beta, Array1DReal, npft)
    pft = Kokkos::View<AllocPftParams *>("pft", npft);
  }
};

/// The step's clock.
struct BgcClock {
  double dt = 0.0;       // ELM: get_step_size [s]
  double dayspyr = 0.0;  // ELM: get_days_per_year
  int year = 0;          // ELM: get_curr_date year
};

/// Inputs from outside BGC: subgrid topology, forcing and biophysical state.
// kELM-only: ELM reads these from the biophysics instances (col_es, soilstate_vars, ch4_vars, ...)
struct BgcInputs {
  // Topology. Natural patches of a column are contiguous, as in ELM.
  DECLARE_DEVICE_VIEW(1DI4, col_pfirst)    // ELM: col_pp%pfirst, as a natural patch index
  DECLARE_DEVICE_VIEW(1DI4, col_npatches)  // ELM: col_pp%npatches
  DECLARE_DEVICE_VIEW(1DI4, patch_column)  // ELM: veg_pp%column, as a natural column index
  DECLARE_DEVICE_VIEW(1DI4, itype)         // ELM: veg_pp%itype
  DECLARE_DEVICE_VIEW(1DReal, wtcol)       // ELM: veg_pp%wtcol

  // Columns.
  DECLARE_DEVICE_VIEW(1DReal, forc_ndep)   // ELM: atm2lnd_vars%forc_ndep_grc, of the column's gridcell [gN/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_pdep)   // ELM: atm2lnd_vars%forc_pdep_grc, of the column's gridcell [gP/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, finundated)  // ELM: ch4_vars%finundated_col [-]
  DECLARE_DEVICE_VIEW(1DI4, nlevbed)       // ELM: col_pp%nlevbed
  DECLARE_DEVICE_VIEW(1DI4, altmax_lastyear_indx)  // ELM: canopystate_vars%altmax_lastyear_indx_col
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
