/// @file Lnd2Atm.cpp
/// The coupler export's gridcell means.
///
/// ELM: lnd2atmMod :: lnd2atm (and lnd2atm_minimal), for the fields kELM
/// produces. Each field is ELM's p2g/c2g over every landunit of the cell --
/// natural, lake and urban -- with the c2l_scale_type lnd2atm gives it, in
/// lnd2atm's own sign (positive up for the turbulent and longwave fluxes).
/// The coupler's signs and units are applied on the Fortran side
/// (kelm_lnd_export), next to ELM's lnd_export lines.
///
/// The averaging is history's (HistKernel1D, RunHistKernel1D): the same
/// landunit and urban column weights, the same urbanf/urbans factors, one
/// INST value per field and cell. The rules are NOT history's: h0 drops a
/// landunit where ELM's h0 shows spval, while lnd2atm averages over every
/// landunit, so each field's lake and urban source is written out here,
/// line for line from lnd2atmMod.
///
/// kELM-only: the table and its patch map. The patch map is the export's own
/// copy because naturalCol's (col_npfts, col_pfti, wtcol) reaches the device
/// only at the first step, and the coupler takes an export at init.

#include "kELM.h"
#include "main/ELMImpl.h"
#include "main/UrbanSurface.h"
#include "main/HistData.h"
#include "utils/Validation.h"
#include "utils/Timers.h"

#include <Kokkos_Core.hpp>

#include <cstring>
#include <stdexcept>
#include <vector>

// Complete the opaque handle type (same bridge as kELM.cpp / History.cpp).
struct _p_kELM : public KELM::_p_kELM {
  using KELM::_p_kELM::_p_kELM;
};

namespace KELM {

namespace {

/// Copy band b of a (n, NUMRAD) view into a contiguous 1-D view, so the
/// shared kernel can read it as a field.
void CopyBand(const Array2DReal &src, const Array1DReal &dst, int b) {
  const int n = static_cast<int>(dst.extent(0));
  if (n == 0) return;
  Kokkos::parallel_for(
      "Lnd2AtmCopyBand", n, KOKKOS_LAMBDA(const int i) { dst(i) = src(i, b); });
}

Array1DReal Alloc(const char *label, int n) {
  return Array1DReal(Kokkos::view_alloc(Kokkos::WithoutInitializing, std::string(label)), n);
}

/// One field's sources. `nat` is a natural column view (patch == false) or
/// a natural patch view summed by wtcol (patch == true). Lake: COL/PATCH
/// read `lake` (one lake patch per lake column, p == c), ZERO is 0. Urban:
/// `urb[s]` per surface, indexed by urban landunit, averaged over the
/// landunit's five columns with `scale` (ELM's c2l_scale_type).
struct Source {
  Array1DReal nat;
  bool patch = false;
  LakeRule lake_rule = LakeRule::ZERO;
  Array1DReal lake;
  UrbanRule urban_rule = UrbanRule::ZERO;
  UrbanScale scale = UrbanScale::UNITY;
  Array1DReal urb[5];
};

} // namespace

/// Build the per-field kernel table. Pointers only: every view it points at
/// is allocated once and never resized, so the table holds still.
void Lnd2AtmBuildTable(_p_kELM &e) {
  Lnd2AtmData &d = e.lnd2atm;
  const int nc = e.numNaturalColumns;
  const int np = e.numNaturalPatches;
  const bool lake = e.lakeSurfaceAllocated && e.hist.wt_nat.size() > 0;
  const bool urb = e.urbanSurfaceAllocated && e.hist.wt_nat.size() > 0 &&
                   e.hist.urb_lun_ptr.size() > 0;
  const int nl = lake ? e.numLakeColumns : 0;
  const int nu = urb ? e.numUrbanLandunits : 0;

  d.out = Array1DReal("lnd2atm_out", static_cast<size_t>(L2A::NFIELD) * nc);
  for (int k = 0; k < 4; ++k) {
    d.nat_alb[k] = Alloc("lnd2atm_nat_alb", np);
    d.lake_alb[k] = Alloc("lnd2atm_lake_alb", nl);
    for (int s = 0; s < 5; ++s) d.urb_alb[k][s] = Alloc("lnd2atm_urb_alb", nu);
  }

  UrbanSurfaceRef r[5];
  if (urb)
    for (int s = 0; s < 5; ++s) r[s] = MakeUrbanSurfaceRef(e, s);

  auto &P = e.naturalPatch;
  auto &C = e.naturalCol;
  auto &LP = e.lakePatch;
  auto &LC = e.lakeCol;
  using R = LakeRule;
  using U = UrbanRule;
  using S = UrbanScale;

  // A patch-level field: natural patches, lake patch, urban surface patches.
  auto patchField = [&](Array1DReal nat, Array1DReal lk, S sc, auto urbOf) {
    Source s;
    s.nat = nat; s.patch = true;
    s.lake_rule = R::PATCH; s.lake = lk;
    s.urban_rule = U::PATCH; s.scale = sc;
    if (urb) for (int i = 0; i < 5; ++i) s.urb[i] = urbOf(r[i]);
    return s;
  };
  // A column-level field. lake_rule ZERO where lnd2atm's lake value is 0.
  auto colField = [&](Array1DReal nat, R lr, Array1DReal lk, S sc, auto urbOf) {
    Source s;
    s.nat = nat; s.patch = false;
    s.lake_rule = lr; s.lake = lk;
    s.urban_rule = U::COL; s.scale = sc;
    if (urb) for (int i = 0; i < 5; ++i) s.urb[i] = urbOf(r[i]);
    return s;
  };

  std::vector<Source> src(L2A::NFIELD);
  // lnd2atm_minimal
  src[L2A::FIRE] = patchField(P.eflx_lwrad_out, LP.eflx_lwrad_out, S::URBANF,
                              [](UrbanSurfaceRef &u) { return u.energy.eflx_lwrad_out; });
  src[L2A::H2OSNO] = colField(C.snowsoil.h2osno, R::COL, LC.h2osno, S::URBANF,
                              [](UrbanSurfaceRef &u) { return u.snowsoil.h2osno; });
  for (int k = 0; k < 4; ++k) {
    const int f = L2A::ALBD_VIS + k;
    src[f] = patchField(d.nat_alb[k], d.lake_alb[k], S::URBANF,
                        [&](UrbanSurfaceRef &u) { return d.urb_alb[k][u.surface]; });
  }
  // lnd2atm
  src[L2A::TREF] = patchField(P.t_ref2m, LP.t_ref2m, S::UNITY,
                              [](UrbanSurfaceRef &u) { return u.energy.t_ref2m; });
  src[L2A::QREF] = patchField(P.q_ref2m, LP.q_ref2m, S::UNITY,
                              [](UrbanSurfaceRef &u) { return u.energy.q_ref2m; });
  src[L2A::RAM1] = patchField(P.ram1, LP.ram1, S::UNITY,
                              [](UrbanSurfaceRef &u) { return u.energy.ram1; });
  src[L2A::TAUX] = patchField(P.taux, LP.taux, S::UNITY,
                              [](UrbanSurfaceRef &u) { return u.energy.taux; });
  src[L2A::TAUY] = patchField(P.tauy, LP.tauy, S::UNITY,
                              [](UrbanSurfaceRef &u) { return u.energy.tauy; });
  src[L2A::LH] = patchField(P.eflx_lh_tot, LP.eflx_lh_tot, S::URBANF,
                            [](UrbanSurfaceRef &u) { return u.energy.eflx_lh_tot; });
  // eflx_dynbal is 0 without dynamic land use.
  src[L2A::SH] = patchField(P.eflx_sh_tot, LP.eflx_sh_tot, S::URBANF,
                            [](UrbanSurfaceRef &u) { return u.energy.eflx_sh_tot; });
  // ELM's p2g of the patch qflx_evap_tot; kELM's column total is that sum.
  {
    Source s = colField(C.qflx_evap_tot_col, R::PATCH, LP.qflx_evap_tot, S::URBANF,
                        [](UrbanSurfaceRef &u) { return u.water.qflx_evap_tot_col; });
    src[L2A::EVAP] = s;
  }
  src[L2A::FSA] = patchField(P.fsa, LP.fsa, S::URBANF,
                             [](UrbanSurfaceRef &u) { return u.energy.fsa; });
  // Runoff to ROF, c2g urbanf. Lake columns have no h2osfc and no perched
  // drainage (0 in ELM).
  src[L2A::QSUR] = colField(C.qflx_surf, R::COL, LC.qflx_surf, S::URBANF,
                            [](UrbanSurfaceRef &u) { return u.water.qflx_surf; });
  src[L2A::QSURP] = colField(C.qflx_h2osfc_surf, R::ZERO, Array1DReal(), S::URBANF,
                             [](UrbanSurfaceRef &u) { return u.water.qflx_h2osfc_surf; });
  src[L2A::QSUB] = colField(C.qflx_drain, R::COL, LC.qflx_drain, S::URBANF,
                            [](UrbanSurfaceRef &u) { return u.water.qflx_drain; });
  src[L2A::QSUBP] = colField(C.qflx_drain_perched, R::ZERO, Array1DReal(), S::URBANF,
                             [](UrbanSurfaceRef &u) { return u.water.qflx_drain_perched; });
  src[L2A::QGWL] = colField(C.qflx_qrgwl, R::COL, LC.qflx_qrgwl, S::URBANF,
                            [](UrbanSurfaceRef &u) { return u.water.qflx_qrgwl; });
  // qflx_snwcp_ice + qflx_ice_runoff_xs; the second is SnowCapping's,
  // which kELM does not port (0). Lake: its patch copy (p == c).
  src[L2A::QICE] = colField(C.qflx_snwcp_ice_col, R::PATCH, LP.qflx_snwcp_ice, S::URBANF,
                            [](UrbanSurfaceRef &u) { return u.water.qflx_snwcp_ice_col; });
  // FrictionVelocity's fv and u10_elm, p2g unity. Urban: one value per
  // landunit, on every surface's patch (ELM's landunit_index form).
  src[L2A::FV] = patchField(P.fvdiag.fv, LP.fvdiag.fv, S::UNITY,
                            [&](UrbanSurfaceRef &) { return e.urban.fvdiag.fv; });
  src[L2A::U10] = patchField(P.fvdiag.u10_elm, LP.fvdiag.u10_elm, S::UNITY,
                             [&](UrbanSurfaceRef &) { return e.urban.fvdiag.u10_elm; });
  // coszen_col: urban columns all carry their landunit's.
  {
    Array1DReal ucz = urb ? e.urban.coszen : Array1DReal();
    src[L2A::COSZEN] = colField(C.coszen, R::COL, LC.coszen, S::URBANF,
                                [&](UrbanSurfaceRef &) { return ucz; });
  }

  // The kernel table.
  std::vector<HistKernel1D> t(L2A::NFIELD);
  for (int f = 0; f < L2A::NFIELD; ++f) {
    const Source &s = src[f];
    HistKernel1D &k = t[f];
    std::memset(&k, 0, sizeof(k));
    k.hbuf = d.out.data() + static_cast<size_t>(f) * nc;
    k.src = s.nat.data();
    k.flag = static_cast<int>(AvgFlag::INST);
    k.patch_level = s.patch;
    k.rule = static_cast<int>(lake ? s.lake_rule : LakeRule::NATURAL_ONLY);
    if (lake && (s.lake_rule == R::COL || s.lake_rule == R::PATCH)) k.lsrc = s.lake.data();
    k.urule = static_cast<int>(s.urban_rule);
    if (urb)
      for (int i = 0; i < 5; ++i) k.usrc[i] = s.urb[i].data();
    k.uscale = (s.scale == S::URBANF) ? e.hist.urb_col_sf.data()
             : (s.scale == S::URBANS) ? e.hist.urb_col_ss.data()
             : nullptr;
    k.scaled = (k.uscale != nullptr);
  }
  d.k1d = Kokkos::View<HistKernel1D *>("lnd2atm_k1d", L2A::NFIELD);
  Kokkos::View<HistKernel1D *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>
      h(t.data(), t.size());
  Kokkos::deep_copy(d.k1d, h);
  d.lake = lake;
  d.urb = urb;
  d.built = true;
}

void ComputeLnd2Atm(_p_kELM &e) {
  KELM_TIMER("kELM::Lnd2Atm", 1);
  Lnd2AtmData &d = e.lnd2atm;
  if (!d.mapped) throw std::logic_error("ComputeLnd2Atm: patch map not set");
  const bool lake = e.lakeSurfaceAllocated && e.hist.wt_nat.size() > 0;
  const bool urb = e.urbanSurfaceAllocated && e.hist.wt_nat.size() > 0 &&
                   e.hist.urb_lun_ptr.size() > 0;
  if (!d.built || d.lake != lake || d.urb != urb) Lnd2AtmBuildTable(e);

  // The albedo bands, this step's.
  for (int b = 0; b < 2; ++b) {
    CopyBand(e.naturalPatch.albd, d.nat_alb[b], b);
    CopyBand(e.naturalPatch.albi, d.nat_alb[2 + b], b);
    if (d.lake) {
      CopyBand(e.lakePatch.albd, d.lake_alb[b], b);
      CopyBand(e.lakePatch.albi, d.lake_alb[2 + b], b);
    }
    if (d.urb)
      for (int s = 0; s < 5; ++s) {
        const UrbanSurfaceRef r = MakeUrbanSurfaceRef(e, s);
        CopyBand(r.energy.albd, d.urb_alb[b][s], b);
        CopyBand(r.energy.albi, d.urb_alb[2 + b][s], b);
      }
  }
  RunHistKernel1D(e, d.k1d, L2A::NFIELD, 0, d.col_npfts, d.col_pfti, d.wtcol);
}

} // namespace KELM

extern "C" {

int kELMLnd2AtmFieldCount(void) { return KELM::L2A::NFIELD; }

void kELMLnd2AtmSetPatchMap(kELMType elm, const int *col_npfts, const int *col_pfti,
                             int ncol, const double *wtcol, int npatch,
                             kELMErrorCode *status) {
  if (!KELM::ValidateInputs(elm, status)) return;
  if (col_npfts == nullptr || col_pfti == nullptr || wtcol == nullptr ||
      ncol != elm->numNaturalColumns || npatch != elm->numNaturalPatches) {
    *status = KELM_ERR_SIZE_MISMATCH;
    return;
  }
  try {
    KELM::Lnd2AtmData &d = elm->lnd2atm;
    d.col_npfts = KELM::Array1DI4("lnd2atm_col_npfts", ncol);
    d.col_pfti = KELM::Array1DI4("lnd2atm_col_pfti", ncol);
    d.wtcol = KELM::Array1DReal("lnd2atm_wtcol", npatch);
    auto hn = Kokkos::create_mirror_view(d.col_npfts);
    auto hp = Kokkos::create_mirror_view(d.col_pfti);
    auto hw = Kokkos::create_mirror_view(d.wtcol);
    for (int c = 0; c < ncol; ++c) { hn(c) = col_npfts[c]; hp(c) = col_pfti[c]; }
    for (int p = 0; p < npatch; ++p) hw(p) = wtcol[p];
    Kokkos::deep_copy(d.col_npfts, hn);
    Kokkos::deep_copy(d.col_pfti, hp);
    Kokkos::deep_copy(d.wtcol, hw);
    d.mapped = true;
    d.built = false;
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

void kELMComputeLnd2Atm(kELMType elm, kELMErrorCode *status) {
  if (!KELM::ValidateInputs(elm, status)) return;
  try {
    KELM::ComputeLnd2Atm(*elm);
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

void kELMGetLnd2Atm(kELMType elm, double *values, int ncell, int nfield,
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  const KELM::Lnd2AtmData &d = elm->lnd2atm;
  if (!d.built || ncell != elm->numNaturalColumns || nfield != KELM::L2A::NFIELD) {
    *status = KELM_ERR_SIZE_MISMATCH;
    return;
  }
  try {
    // values(cell, field) in Fortran order = out(field*ncell + cell).
    Kokkos::View<double *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>
        h(values, static_cast<size_t>(ncell) * nfield);
    Kokkos::deep_copy(h, d.out);
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

} // extern "C"
