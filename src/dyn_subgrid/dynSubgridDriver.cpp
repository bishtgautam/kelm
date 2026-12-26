/// @file dynSubgridDriver.cpp
/// Transient land use: the natural patches' weights change every step.
///
/// ELM's order (elm_driver.F90): BeginGridWaterBalance, dynSubgrid_driver,
/// BeginColWaterBalance. kELM has no grid balance; RunStep calls
/// DynSubgridBegin first, so every kernel, the column balance included, sees
/// the new weights. Only natural-vegetation patch weights change (ELM's
/// dynpftFileMod): one column per landunit, so soil and snow states need no
/// adjustment, and of the conserved stores only canopy water moves.
///
/// With BGC, RunStep also moves C, N and P (kELMBgc.cpp BgcDynSubgridInit
/// before the weights change, BgcDynCnbalPatchStage after). With prognostic
/// crop the crop columns' areas change too (dynCropDriver.cpp).

#include "kELM.h"
#include "main/ELMImpl.h"
#include "dyn_subgrid/dynSubgridDriver.h"
#include "dyn_subgrid/dynVarTimeInterpImpl.h"
#include "utils/SetViewHelpers.h"
#include "utils/Validation.h"

#include <Kokkos_Core.hpp>

struct _p_kELM : public KELM::_p_kELM {
  using KELM::_p_kELM::_p_kELM;
};

namespace KELM {

namespace {

/// Canopy water of every natural column's active patches [mm].
// ELM: TotalWaterAndHeatMod :: ComputeLiqIceMassNonLake (the h2ocan term)
KOKKOS_INLINE_FUNCTION
double CanopyWaterColumn(int p0, int np, const Array1DReal &h2ocan, const Array1DReal &wtcol) {
  double sum = 0.0;
  for (int p = p0; p < p0 + np; ++p)
    if (wtcol(p) > 0.0) sum += h2ocan(p) * wtcol(p);
  return sum;
}

/// BGC: save every patch's prior weight and what an inactive one keeps, or
/// (save false) give it back to the inactive patches.
// kELM-only: ELM's filters skip an inactive patch
void KeepBgcPatch(_p_kELM &e, bool save) {
  const DynPftBgcPatchData d = e.dynPftBgcPatch;
  const Array1DReal wtcol = e.naturalPatch.wtcol;
  const Array1DI4 active = e.naturalPatch.patch_active;
  const auto cs = e.bgcPatch.canopy;
  const VegCarbonFlux cf = e.bgcPatch.cf;
  Kokkos::parallel_for("DynPftKeepBgc", e.numNaturalPatches, KOKKOS_LAMBDA(const int p) {
    if (save)
      d.prior_wtcol(p) = wtcol(p);
    else if (active(p) != 0)
      return;
    auto keep = [&](const Array1DReal &copy, const Array1DReal &v) {
      if (save)
        copy(p) = v(p);
      else
        v(p) = copy(p);
    };
    keep(d.keep_tlai, cs.tlai);
    keep(d.keep_tsai, cs.tsai);
    keep(d.keep_htop, cs.htop);
    keep(d.keep_hbot, cs.hbot);
    keep(d.keep_elai, cs.elai);
    keep(d.keep_esai, cs.esai);
    keep(d.keep_tempavg_agnpp, cf.tempavg_agnpp);
    keep(d.keep_tempavg_bgnpp, cf.tempavg_bgnpp);
    keep(d.keep_annavg_agnpp, cf.annavg_agnpp);
    keep(d.keep_annavg_bgnpp, cf.annavg_bgnpp);
    if (save)
      d.keep_frac_veg_nosno_alb(p) = cs.frac_veg_nosno_alb(p);
    else
      cs.frac_veg_nosno_alb(p) = d.keep_frac_veg_nosno_alb(p);
  });
}

} // namespace

void DynSubgridBegin(_p_kELM &e, int month, int day, int tod, double dtime) {
  const int np = e.numNaturalPatches, nc = e.numNaturalColumns;
  const DynPftData d = e.dynPft;
  const NaturalPatchData &P = e.naturalPatch;
  const Array1DReal wtcol = P.wtcol, h2ocan = P.h2ocan;
  const Array1DI4 pfti = e.naturalCol.col_pfti, npfts = e.naturalCol.col_npfts;
  const Array1DReal dynbal = d.qflx_liq_dynbal;
  const bool crop = e.dynCropWork.weightsSet;

  // ELM: dynConsBiogeophysMod :: dyn_hwcontent_init (old weights)
  if (crop) DynCropBegin(e);
  Kokkos::parallel_for("DynHwcontentInit", nc, KOKKOS_LAMBDA(const int c) {
    dynbal(c) = CanopyWaterColumn(pfti(c), npfts(c), h2ocan, wtcol);
  });

  // ELM: dynpftFileMod :: dynpft_interp; subgridWeightsMod :: compute_higher_order_weights,
  // is_active_p. Every copy of the weights and of the flags follows.
  const double wt1 = 1.0 - CurrYearFrac(month, day, tod);
  const Array1DReal l2a_wt = e.lnd2atm.mapped ? e.lnd2atm.wtcol : Array1DReal();
  const bool l2a = l2a_wt.data() != nullptr && l2a_wt.data() != wtcol.data();
  const Array1DI4 patch_active = P.patch_active, phen_active = P.phen_active;
  const Array1DI4 itype = P.patch_itype, fvn = P.frac_veg_nosno;
  const Array1DReal elai = P.elai, esai = P.esai, tlai = P.tlai, tsai = P.tsai, htop = P.htop;
  const Array1DReal fwet = P.fwet, fsun = P.fsun, t_veg = P.t_veg, t_ref2m = P.t_ref2m;
  if (e.bgcAllocated) KeepBgcPatch(e, true);
  Kokkos::parallel_for("DynPftInterp", np, KOKKOS_LAMBDA(const int p) {
    const double wt = InterpSlices(d.wt_lower(p), d.wt_upper(p), wt1);
    const int active = wt > 0.0 ? 1 : 0;
    wtcol(p) = wt;
    if (l2a) l2a_wt(p) = wt;
    patch_active(p) = active;
    phen_active(p) = (active != 0 && itype(p) != 0) ? 1 : 0;
    d.keep_elai(p) = elai(p);
    d.keep_esai(p) = esai(p);
    d.keep_tlai(p) = tlai(p);
    d.keep_tsai(p) = tsai(p);
    d.keep_htop(p) = htop(p);
    d.keep_h2ocan(p) = h2ocan(p);
    d.keep_fwet(p) = fwet(p);
    d.keep_fsun(p) = fsun(p);
    d.keep_t_veg(p) = t_veg(p);
    d.keep_t_ref2m(p) = t_ref2m(p);
    d.keep_frac_veg_nosno(p) = fvn(p);
    // ELM: elm_drv_init, frac_veg_nosno = 0 on an inactive patch.
    if (active == 0) fvn(p) = 0;
  });

  if (crop) DynCropWeights(e);

  // ELM: dynConsBiogeophysMod :: dyn_hwcontent_final (new weights)
  if (crop) DynCropFinal(e, dtime);
  Kokkos::parallel_for("DynHwcontentFinal", nc, KOKKOS_LAMBDA(const int c) {
    dynbal(c) = (CanopyWaterColumn(pfti(c), npfts(c), h2ocan, wtcol) - dynbal(c)) / dtime;
  });

  // The h1 tape samples active patches only, on active columns.
  const HistorySubgridData &h = e.hist.sub;
  if (h.npatch > 0) {
    const Array1DI4 surf = h.pch_surf, idx = h.pch_idx, act = h.pch_active;
    const Array1DI4 pcol = h.pch_col, col_active = h.col_active;
    Kokkos::parallel_for("DynPftHistActive", h.npatch, KOKKOS_LAMBDA(const int i) {
      if (surf(i) == HIST_SURF_NATURAL)
        act(i) = (col_active(pcol(i)) != 0 && patch_active(idx(i)) != 0) ? 1 : 0;
    });
  }
  Kokkos::fence();
}

void DynSubgridRestoreInactive(_p_kELM &e) {
  const DynPftData d = e.dynPft;
  const NaturalPatchData &P = e.naturalPatch;
  const Array1DI4 patch_active = P.patch_active, fvn = P.frac_veg_nosno;
  const Array1DReal elai = P.elai, esai = P.esai, tlai = P.tlai, tsai = P.tsai, htop = P.htop;
  const Array1DReal h2ocan = P.h2ocan, fwet = P.fwet, fsun = P.fsun, t_veg = P.t_veg,
                    t_ref2m = P.t_ref2m;
  Kokkos::parallel_for("DynPftRestoreInactive", e.numNaturalPatches, KOKKOS_LAMBDA(const int p) {
    if (patch_active(p) != 0) return;
    elai(p) = d.keep_elai(p);
    esai(p) = d.keep_esai(p);
    tlai(p) = d.keep_tlai(p);
    tsai(p) = d.keep_tsai(p);
    htop(p) = d.keep_htop(p);
    h2ocan(p) = d.keep_h2ocan(p);
    fwet(p) = d.keep_fwet(p);
    fsun(p) = d.keep_fsun(p);
    t_veg(p) = d.keep_t_veg(p);
    t_ref2m(p) = d.keep_t_ref2m(p);
    fvn(p) = d.keep_frac_veg_nosno(p);
  });
  if (e.bgcAllocated) KeepBgcPatch(e, false);
  if (e.dynCropWork.weightsSet) DynCropKeepInactive(e, false);
  // ELM: lnd2atmMod :: lnd2atm, qflx_rofliq_grc = c2g(qflx_runoff) - qflx_liq_dynbal.
  // History only: the coupler's runoff components do not carry it, as in ELM.
  const Array1DReal runoff = e.naturalCol.qflx_runoff;
  Kokkos::parallel_for("DynPftRofliq", e.numNaturalColumns, KOKKOS_LAMBDA(const int c) {
    d.qflx_rofliq(c) = runoff(c) - d.qflx_liq_dynbal(c);
  });
  Kokkos::fence();
}

} // namespace KELM

extern "C" {

void kELMSetDynPftSlices(kELMType elm, const double *lower, const double *upper, int np,
                         kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, lower, status)) return;
  if (upper == nullptr) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  if (np != elm->numNaturalPatches) {
    *status = KELM_ERR_SIZE_MISMATCH;
    return;
  }
  try {
    if (!elm->dynPftOn) {
      elm->dynPft = KELM::DynPftData(elm->numNaturalColumns, elm->numNaturalPatches);
      // ELM: TemperatureType :: InitCold, t_ref2m = 283 K. An inactive patch
      // keeps it, and its 10-day mean runs on it.
      Kokkos::deep_copy(elm->naturalPatch.t_ref2m, 283.0);
      if (elm->bgcAllocated) {
        elm->dynPftBgcPatch = KELM::DynPftBgcPatchData(elm->numNaturalPatches);
        elm->dynPftBgcColumn = KELM::DynPftBgcColumnData(elm->numNaturalColumns, elm->bgcDims.nlevdecomp_full);
        elm->dynPftBgcRef.on = true;
        elm->dynPftBgcRef.patch = elm->dynPftBgcPatch;
        elm->dynPftBgcRef.column = elm->dynPftBgcColumn;
        elm->bgcIn.dynPft = &elm->dynPftBgcRef;
        if (elm->cropAllocated) {
          elm->dynCrop = KELM::DynCropData(elm->numNaturalColumns, elm->numCropColumns);
          elm->dynCropWork = KELM::DynCropWork(elm->numNaturalColumns, elm->numCropColumns,
                                               elm->bgcDims.nlevdecomp_full);
          Kokkos::deep_copy(elm->cropPatch.t_ref2m, 283.0);
        }
        KELM::RegisterBgcHistoryDynPft(*elm);
      }
      KELM::HistoryEnableDynPft(*elm);
      elm->dynPftOn = true;
    }
    KELM::SetView1D(elm->dynPft.wt_lower, lower, np, status);
    if (*status != KELM_SUCCESS) return;
    KELM::SetView1D(elm->dynPft.wt_upper, upper, np, status);
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMSetDynPftBgcForcing(kELMType elm, const double *wtgcell, const double *harvest_rate, int nc,
                             kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, wtgcell, status)) return;
  if (harvest_rate == nullptr || !elm->dynPftOn || !elm->bgcAllocated) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  if (nc != elm->numNaturalColumns) {
    *status = KELM_ERR_SIZE_MISMATCH;
    return;
  }
  KELM::SetView1D(elm->dynPftBgcColumn.wtgcell, wtgcell, nc, status);
  if (*status != KELM_SUCCESS) return;
  KELM::SetView1D(elm->dynPftBgcColumn.harvest_rate, harvest_rate, nc, status);
}

void kELMInterpDynPftWeights(const double *lower, const double *upper, int n, int month,
                             int day, int tod, double *wt, kELMErrorCode *status) {
  if (status == nullptr) return;
  *status = KELM_ERR_INVALID_ARGUMENT;
  if (n < 0 || month < 1 || month > 12 || day < 1 || day > 31 || tod < 0 || tod > 86400) return;
  if (n > 0 && (lower == nullptr || upper == nullptr || wt == nullptr)) return;
  const double wt1 = 1.0 - KELM::CurrYearFrac(month, day, tod);
  for (int i = 0; i < n; ++i) wt[i] = KELM::InterpSlices(lower[i], upper[i], wt1);
  *status = KELM_SUCCESS;
}

void kELMGetDynPftWeights(kELMType elm, int mean, double *wt, int np, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, wt, status)) return;
  if (!elm->dynPftOn) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  if (np != elm->numNaturalPatches) {
    *status = KELM_ERR_SIZE_MISMATCH;
    return;
  }
  try {
    Kokkos::fence();
    const bool avg = mean != 0 && elm->hist.nacs > 0;
    const auto h = Kokkos::create_mirror_view_and_copy(
        Kokkos::HostSpace(), avg ? elm->dynPft.wtcol_hist : elm->naturalPatch.wtcol);
    for (int p = 0; p < np; ++p) wt[p] = avg ? h(p) / elm->hist.nacs : h(p);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

} // extern "C"
