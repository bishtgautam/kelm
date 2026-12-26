/// @file dynCropDriver.cpp
/// Transient crop areas: the natural and crop landunits of a cell trade area.
///
/// The host reads the yearly areas and applies ELM's landunit adjustment
/// (kelmDynCropMod); kELMSetDynCropWeights hands them over and the next step
/// moves to them. Within a step (dynSubgridDriver.cpp, kELMDriver.cpp):
///   DynCropBegin    the cell's water, ice and heat on the old weights;
///   DynCropWeights  the new weights, the flags, and a start for new columns;
///   DynCropFinal    what the change moved, as fluxes to runoff and heat;
/// then kELMBgc.cpp moves C, N and P. The rest of the step runs every crop
/// column, area or not; DynCropKeepInactive undoes it on those without.

#include "kELM.h"
#include "main/ELMImpl.h"
#include "biogeophys/TotalWaterAndHeatImpl.h"
#include "dyn_subgrid/dynSubgridDriver.h"
#include "utils/SetViewHelpers.h"
#include "utils/Validation.h"

#include <Kokkos_Core.hpp>

#include <stdexcept>
#include <vector>

struct _p_kELM : public KELM::_p_kELM {
  using KELM::_p_kELM::_p_kELM;
};

namespace KELM {

namespace {

TotalWaterAndHeatData WaterAndHeatOf(const NaturalColumnData &C, const NaturalPatchData &P) {
  TotalWaterAndHeatData d;
  d.snl = C.snowsoil.snl;
  d.h2osoi_liq_sno = C.snowsoil.h2osoi_liq_sno;
  d.h2osoi_ice_sno = C.snowsoil.h2osoi_ice_sno;
  d.t_soisno_sno = C.snowsoil.t_soisno_sno;
  d.h2osno = C.snowsoil.h2osno;
  d.h2osoi_liq = C.snowsoil.h2osoi_liq_soi;
  d.h2osoi_ice = C.snowsoil.h2osoi_ice_soi;
  d.t_soisno = C.thermal.t_soisno_soi;
  d.dz = C.thermal.dz_soi;
  d.csol = C.csol;
  d.watsat = C.watsat_soi;
  d.wa = C.wa;
  d.h2osfc = C.h2osfc;
  d.t_h2osfc = C.t_h2osfc;
  d.pfti = C.col_pfti;
  d.npfts = C.col_npfts;
  d.h2ocan = P.h2ocan;
  d.wtcol = P.wtcol;
  return d;
}

/// The cell's water, ice and heat on its natural and crop columns, with the
/// weights in force, into (after = false) or against (after = true: the
/// change over dtime, as fluxes) the stored ones. The other landunits do not
/// change area and drop out of the difference.
// ELM: dynConsBiogeophysMod :: dyn_hwcontent_init, dyn_hwcontent_final (dyn_water_content, dyn_heat_content)
void CellWaterAndHeat(_p_kELM &e, bool after, double dtime) {
  const TotalWaterAndHeatData n = WaterAndHeatOf(e.naturalCol, e.naturalPatch);
  const TotalWaterAndHeatData k = WaterAndHeatOf(e.cropCol, e.cropPatch);
  const DynCropWork &w = e.dynCropWork;
  const Array1DReal wn = e.dynCrop.wt_nat, wc = e.dynCrop.wt_crop;
  const Array1DI4 ptr = w.crop_ptr, idx = w.crop_idx;
  const Array1DReal liq = w.liq, ice = w.ice, heat = w.heat;
  const Array1DReal qliq = w.qflx_liq_dynbal, qice = w.qflx_ice_dynbal, eflx = w.eflx_dynbal;
  Kokkos::parallel_for("DynCropWaterAndHeat", e.numNaturalColumns, KOKKOS_LAMBDA(const int c) {
    double l = 0.0, i = 0.0, h = 0.0;
    if (wn(c) > 0.0) {
      double cl, ci;
      ComputeLiqIceMassNonLakeColumn(c, n, cl, ci);
      l = l + cl * wn(c);
      i = i + ci * wn(c);
      h = h + ComputeHeatNonLakeColumn(c, n) * wn(c);
    }
    for (int q = ptr(c); q < ptr(c + 1); ++q) {
      const int kc = idx(q);
      if (!(wc(kc) > 0.0)) continue;
      double cl, ci;
      ComputeLiqIceMassNonLakeColumn(kc, k, cl, ci);
      l = l + cl * wc(kc);
      i = i + ci * wc(kc);
      h = h + ComputeHeatNonLakeColumn(kc, k) * wc(kc);
    }
    if (after) {
      qliq(c) = (l - liq(c)) / dtime;
      qice(c) = (i - ice(c)) / dtime;
      eflx(c) = (h - heat(c)) / dtime;
    } else {
      liq(c) = l;
      ice(c) = i;
      heat(c) = h;
    }
  });
}

/// Every copy of the weights in force, and the flags that follow them.
// ELM: subgridWeightsMod :: compute_higher_order_weights, set_active (is_active_c, is_active_p)
void ApplyWeights(_p_kELM &e) {
  const Array1DReal wn = e.dynCrop.wt_nat, wc = e.dynCrop.wt_crop;
  Kokkos::deep_copy(e.dynPftBgcColumn.wtgcell, wn);
  Kokkos::deep_copy(e.bgcColumn.biophys.wttopounit, wn);
  Kokkos::deep_copy(e.cropBgcColumn.biophys.wttopounit, wc);
  Kokkos::deep_copy(e.hist.wt_nat, wn);
  const Array1DI4 col_active = e.cropCol.col_active;
  Kokkos::parallel_for("DynCropColActive", e.numCropColumns,
                       KOKKOS_LAMBDA(const int c) { col_active(c) = wc(c) > 0.0 ? 1 : 0; });
  const NaturalPatchData &P = e.cropPatch;
  const Array1DI4 pcol = P.patch_column, itype = P.patch_itype, patch_active = P.patch_active,
                  phen_active = P.phen_active;
  const Array1DReal wtcol = P.wtcol;
  Kokkos::parallel_for("DynCropPatchActive", e.numCropPatches, KOKKOS_LAMBDA(const int p) {
    const int active = (col_active(pcol(p)) != 0 && wtcol(p) > 0.0) ? 1 : 0;
    patch_active(p) = active;
    phen_active(p) = (active != 0 && itype(p) != 0) ? 1 : 0;
  });
  // The h1 tape samples active crop columns and patches only.
  const HistorySubgridData &h = e.hist.sub;
  if (h.ncol > 0) {
    const Array1DI4 surf = h.col_surf, idx = h.col_idx, act = h.col_active;
    Kokkos::parallel_for("DynCropHistColActive", h.ncol, KOKKOS_LAMBDA(const int i) {
      if (surf(i) == HIST_SURF_CROP) act(i) = col_active(idx(i));
    });
  }
  if (h.npatch > 0) {
    const Array1DI4 surf = h.pch_surf, idx = h.pch_idx, act = h.pch_active;
    Kokkos::parallel_for("DynCropHistPatchActive", h.npatch, KOKKOS_LAMBDA(const int i) {
      if (surf(i) == HIST_SURF_CROP) act(i) = patch_active(idx(i));
    });
  }
}

/// Each cell's crop columns, active or not, by its natural column. Both are
/// in host subgrid order, so within a cell the list is in ELM's order.
void BuildCropOfCell(_p_kELM &e) {
  const int nn = e.numNaturalColumns, nk = e.numCropColumns;
  const auto gn = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), e.naturalCol.col_gridcell);
  const auto gk = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), e.cropCol.col_gridcell);
  int ncell = 0;
  for (int c = 0; c < nn; ++c) ncell = Kokkos::max(ncell, gn(c) + 1);
  std::vector<int> nat_of(ncell, -1), count(nn, 0);
  for (int c = 0; c < nn; ++c) nat_of[gn(c)] = c;
  for (int k = 0; k < nk; ++k) {
    if (gk(k) < 0 || gk(k) >= ncell || nat_of[gk(k)] < 0)
      throw std::runtime_error("transient crop: a crop column's cell has no natural column");
    ++count[nat_of[gk(k)]];
  }
  const auto ptr = Kokkos::create_mirror_view(e.dynCropWork.crop_ptr);
  const auto idx = Kokkos::create_mirror_view(e.dynCropWork.crop_idx);
  ptr(0) = 0;
  for (int c = 0; c < nn; ++c) ptr(c + 1) = ptr(c) + count[c];
  std::vector<int> next(nn);
  for (int c = 0; c < nn; ++c) next[c] = ptr(c);
  for (int k = 0; k < nk; ++k) idx(next[nat_of[gk(k)]]++) = k;
  Kokkos::deep_copy(e.dynCropWork.crop_ptr, ptr);
  Kokkos::deep_copy(e.dynCropWork.crop_idx, idx);
}

} // namespace

void DynCropBegin(_p_kELM &e) { CellWaterAndHeat(e, false, 1.0); }

void DynCropFinal(_p_kELM &e, double dtime) { CellWaterAndHeat(e, true, dtime); }

void DynCropWeights(_p_kELM &e) {
  const DynCropWork &w = e.dynCropWork;
  Kokkos::deep_copy(w.wt_nat_old, e.dynCrop.wt_nat);
  Kokkos::deep_copy(w.wt_crop_old, e.dynCrop.wt_crop);
  Kokkos::deep_copy(e.dynCrop.wt_nat, w.wt_nat_next);
  Kokkos::deep_copy(e.dynCrop.wt_crop, w.wt_crop_next);
  ApplyWeights(e);

  // A crop column that gains its first area starts from the cell's natural
  // column, which ELM keeps active whatever its area. Its snow and the rest
  // of its state are what it last had.
  // ELM: dynInitColumnsMod :: initialize_new_columns (initial_template_col_crop, copy_state)
  const Array1DI4 ptr = w.crop_ptr, idx = w.crop_idx;
  const Array1DReal wo = w.wt_crop_old, wc = e.dynCrop.wt_crop;
  struct Soil {
    Array2DReal t_sno, t_soi, liq, ice, vol;
    Array1DReal wa;
  };
  auto soil = [](const NaturalColumnData &C) {
    return Soil{C.snowsoil.t_soisno_sno, C.thermal.t_soisno_soi, C.snowsoil.h2osoi_liq_soi, C.snowsoil.h2osoi_ice_soi,
                C.h2osoi_vol, C.wa};
  };
  const Soil n = soil(e.naturalCol), k = soil(e.cropCol);
  const Array1DI4 snl_nat = e.naturalCol.snowsoil.snl;
  Kokkos::parallel_for("DynCropInitNewColumns", e.numNaturalColumns, KOKKOS_LAMBDA(const int c) {
    for (int q = ptr(c); q < ptr(c + 1); ++q) {
      const int kc = idx(q);
      if (!(wc(kc) > 0.0) || wo(kc) > 0.0) continue;
      auto copy = [&](const Array2DReal &to, const Array2DReal &from) {
        for (int j = 0; j < static_cast<int>(to.extent(1)); ++j) to(kc, j) = from(c, j);
      };
      // ELM copies every snow slot, and its empty ones hold 0 K. A crop column
      // with more snow layers than natural therefore gets layers of 0 K, which
      // enter eflx_dynbal and the step that follows. kELM's empty slots keep
      // old values, so write the zero.
      const int nsno = -snl_nat(c);
      for (int j = 0; j < static_cast<int>(k.t_sno.extent(1)); ++j) k.t_sno(kc, j) = j < nsno ? n.t_sno(c, j) : 0.0;
      copy(k.t_soi, n.t_soi);
      copy(k.liq, n.liq);
      copy(k.ice, n.ice);
      copy(k.vol, n.vol);
      k.wa(kc) = n.wa(c);
    }
  });
}

void DynCropHistWeights(_p_kELM &e) {
  const DynCropData d = e.dynCrop;
  const Array1DReal wtlunit = e.cropAux.wtlunit;
  Kokkos::parallel_for("DynCropHistNat", e.numNaturalColumns,
                       KOKKOS_LAMBDA(const int c) { d.wt_nat_hist(c) += d.wt_nat(c); });
  Kokkos::parallel_for("DynCropHistCrop", e.numCropColumns, KOKKOS_LAMBDA(const int c) {
    d.wt_crop_hist(c) += d.wt_crop(c);
    d.wtlunit_hist(c) += wtlunit(c);
  });
}

void DynCropKeepInactive(_p_kELM &e, bool save) {
  DynCropKeep &k = e.dynCropWork.keep;
  if (!k.built) BuildCropKeep(e);
  const Array1DReal wc = e.dynCrop.wt_crop;
  const Array1DI4 pcol = e.cropPatch.patch_column;
  const auto copy = k.copy;
  auto pass = [&](const char *name, const Kokkos::View<RestartRawField *> &f, int nf, int n, bool patch) {
    Kokkos::parallel_for(name, static_cast<long>(nf) * n, KOKKOS_LAMBDA(const long q) {
      const int i = static_cast<int>(q % n);
      if (wc(patch ? pcol(i) : i) > 0.0) return;
      const RestartRawField &v = f(static_cast<int>(q / n));
      long at = v.offset + static_cast<long>(i) * v.n2 * v.n3;
      for (int a = 0; a < v.n2; ++a)
        for (int b = 0; b < v.n3; ++b, ++at) {
          const long s = i * v.s0 + a * v.s1 + b * v.s2;
          if (save)
            copy(at) = v.r != nullptr ? static_cast<double>(v.r[s]) : static_cast<double>(v.i[s]);
          else if (v.r != nullptr)
            v.r[s] = copy(at);
          else
            v.i[s] = static_cast<int>(copy(at));
        }
    });
  };
  pass("DynCropKeepCol", k.col, k.ncolf, e.numCropColumns, false);
  pass("DynCropKeepPatch", k.pch, k.npchf, e.numCropPatches, true);
  if (save) {
    // ELM: elm_driver :: elm_drv_init, frac_veg_nosno = 0 on an inactive patch
    const Array1DI4 fvn = e.cropPatch.frac_veg_nosno;
    Kokkos::parallel_for("DynCropInactiveBare", e.numCropPatches, KOKKOS_LAMBDA(const int p) {
      if (!(wc(pcol(p)) > 0.0)) fvn(p) = 0;
    });
  }
  Kokkos::fence();
}

} // namespace KELM

extern "C" {

void kELMSetDynCropWeights(kELMType elm, const double *wt_nat, int nnat, const double *wt_crop, int ncrop,
                           kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, wt_nat, status)) return;
  if (wt_crop == nullptr || !elm->dynCropWork.on || elm->soilSurface != 0 || elm->hist.wt_nat.size() == 0) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  if (nnat != elm->numNaturalColumns || ncrop != elm->numCropColumns) {
    *status = KELM_ERR_SIZE_MISMATCH;
    return;
  }
  KELM::SetView1D(elm->dynCropWork.wt_nat_next, wt_nat, nnat, status);
  if (*status != KELM_SUCCESS) return;
  KELM::SetView1D(elm->dynCropWork.wt_crop_next, wt_crop, ncrop, status);
  if (*status != KELM_SUCCESS || elm->dynCropWork.weightsSet) return;
  try {
    KELM::BuildCropOfCell(*elm);
    Kokkos::deep_copy(elm->dynCrop.wt_nat, elm->dynCropWork.wt_nat_next);
    Kokkos::deep_copy(elm->dynCrop.wt_crop, elm->dynCropWork.wt_crop_next);
    KELM::ApplyWeights(*elm);
    Kokkos::fence();
    elm->dynCropWork.weightsSet = true;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMGetDynCropNaturalWeight(kELMType elm, double *wt_nat, int nnat, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, wt_nat, status)) return;
  if (!elm->dynCropWork.weightsSet) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  if (nnat != elm->numNaturalColumns) {
    *status = KELM_ERR_SIZE_MISMATCH;
    return;
  }
  Kokkos::fence();
  const auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), elm->dynCrop.wt_nat);
  for (int c = 0; c < nnat; ++c) wt_nat[c] = h(c);
  *status = KELM_SUCCESS;
}

void kELMGetDynCropHistWeights(kELMType elm, double *wt_nat, int nnat, double *wt_crop, double *wtlunit, int ncrop,
                               kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, wt_nat, status)) return;
  if (wt_crop == nullptr || wtlunit == nullptr || !elm->dynCropWork.weightsSet || elm->hist.nacs <= 0) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  if (nnat != elm->numNaturalColumns || ncrop != elm->numCropColumns) {
    *status = KELM_ERR_SIZE_MISMATCH;
    return;
  }
  Kokkos::fence();
  auto mean = [&](const KELM::Array1DReal &v, double *out) {
    const auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), v);
    for (size_t i = 0; i < h.extent(0); ++i) out[i] = h(i) / elm->hist.nacs;
  };
  mean(elm->dynCrop.wt_nat_hist, wt_nat);
  mean(elm->dynCrop.wt_crop_hist, wt_crop);
  mean(elm->dynCrop.wtlunit_hist, wtlunit);
  *status = KELM_SUCCESS;
}

} // extern "C"
