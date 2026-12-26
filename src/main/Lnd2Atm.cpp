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
#include "utils/FortranPow.h"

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

/// ELM: lnd2atm's nee_grc source. ELM sends 0 in SP and, because
/// initialization calls only lnd2atm_minimal, at init in BGC mode too, where
/// col_cf%nee is still spval. CNZero clears nee every step, so a spval here
/// can only mean that no BGC step has run.
void Lnd2AtmCopyNee(_p_kELM &e) {
  const auto dst = e.lnd2atm.nat_nee;
  if (!e.bgcAllocated) return;   // SP: stays 0
  const auto nee = e.bgcColumn.cf.nee;
  Kokkos::parallel_for(
      "Lnd2AtmCopyNee", e.numNaturalColumns, KOKKOS_LAMBDA(const int c) {
        dst(c) = (nee(c) == SPVAL) ? 0.0 : nee(c);
      });
  if (!e.lnd2atm.crop) return;
  const auto cdst = e.lnd2atm.crop_nee;
  const auto cnee = e.cropBgcColumn.cf.nee;
  Kokkos::parallel_for(
      "Lnd2AtmCopyNeeCrop", e.numCropColumns, KOKKOS_LAMBDA(const int c) {
        cdst(c) = (cnee(c) == SPVAL) ? 0.0 : cnee(c);
      });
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
  // Glacier: COL reads `glc` (one bare-ice patch per glacier column, p == c),
  // ZERO is 0. lnd2atm averages over every landunit, glacier included.
  GlacierRule glc_rule = GlacierRule::ZERO;
  Array1DReal glc;
  // Crop: the crop surface's twin of `nat` (crop plan C5), a vegetated
  // landunit read exactly as the natural one.
  Array1DReal crp;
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
  const bool glc = e.glacierSurfaceAllocated && e.hist.wt_nat.size() > 0 &&
                   e.hist.wt_glc.size() > 0;
  const int nl = lake ? e.numLakeColumns : 0;
  const int nu = urb ? e.numUrbanLandunits : 0;
  const int ng = glc ? e.numGlacierColumns : 0;
  const bool crop = e.cropAllocated && e.hist.wt_nat.size() > 0 &&
                    e.hist.crop_col_ptr.size() > 0;
  const int ncp = crop ? e.numCropPatches : 0;

  d.out = Array1DReal("lnd2atm_out", static_cast<size_t>(L2A::NFIELD) * nc);
  d.nat_nee = Array1DReal("lnd2atm_nat_nee", nc);   // zero
  d.crop_nee = Array1DReal("lnd2atm_crop_nee", crop ? e.numCropColumns : 0);
  for (int k = 0; k < 4; ++k) {
    d.nat_alb[k] = Alloc("lnd2atm_nat_alb", np);
    d.lake_alb[k] = Alloc("lnd2atm_lake_alb", nl);
    d.glc_alb[k] = Alloc("lnd2atm_glc_alb", ng);
    d.crop_alb[k] = Alloc("lnd2atm_crop_alb", ncp);
    for (int s = 0; s < 5; ++s) d.urb_alb[k][s] = Alloc("lnd2atm_urb_alb", nu);
  }

  UrbanSurfaceRef r[5];
  if (urb)
    for (int s = 0; s < 5; ++s) r[s] = MakeUrbanSurfaceRef(e, s);

  auto &P = e.naturalPatch;
  auto &C = e.naturalCol;
  auto &LC = e.lakeCol;
  using R = LakeRule;
  using U = UrbanRule;
  using S = UrbanScale;

  // A patch-level field: natural patches, the lake column (its one patch),
  // urban surface patches.
  auto patchField = [&](Array1DReal nat, Array1DReal lk, S sc, auto urbOf) {
    Source s;
    s.nat = nat; s.patch = true;
    s.lake_rule = R::COL; s.lake = lk;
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
  src[L2A::FIRE] = patchField(P.eflx_lwrad_out, LC.eflx_lwrad_out, S::URBANF,
                              [](UrbanSurfaceRef &u) { return u.energy.eflx_lwrad_out; });
  src[L2A::H2OSNO] = colField(C.snowsoil.h2osno, R::COL, LC.h2osno, S::URBANF,
                              [](UrbanSurfaceRef &u) { return u.snowsoil.h2osno; });
  for (int k = 0; k < 4; ++k) {
    const int f = L2A::ALBD_VIS + k;
    src[f] = patchField(d.nat_alb[k], d.lake_alb[k], S::URBANF,
                        [&](UrbanSurfaceRef &u) { return d.urb_alb[k][u.surface]; });
  }
  // lnd2atm
  src[L2A::TREF] = patchField(P.t_ref2m, LC.t_ref2m, S::UNITY,
                              [](UrbanSurfaceRef &u) { return u.energy.t_ref2m; });
  src[L2A::QREF] = patchField(P.q_ref2m, LC.q_ref2m, S::UNITY,
                              [](UrbanSurfaceRef &u) { return u.energy.q_ref2m; });
  src[L2A::RAM1] = patchField(P.ram1, LC.ram1, S::UNITY,
                              [](UrbanSurfaceRef &u) { return u.energy.ram1; });
  src[L2A::TAUX] = patchField(P.taux, LC.taux, S::UNITY,
                              [](UrbanSurfaceRef &u) { return u.energy.taux; });
  src[L2A::TAUY] = patchField(P.tauy, LC.tauy, S::UNITY,
                              [](UrbanSurfaceRef &u) { return u.energy.tauy; });
  src[L2A::LH] = patchField(P.eflx_lh_tot, LC.eflx_lh_tot, S::URBANF,
                            [](UrbanSurfaceRef &u) { return u.energy.eflx_lh_tot; });
  // eflx_dynbal is 0 without dynamic land use.
  src[L2A::SH] = patchField(P.eflx_sh_tot, LC.eflx_sh_tot, S::URBANF,
                            [](UrbanSurfaceRef &u) { return u.energy.eflx_sh_tot; });
  // ELM's p2g of the patch qflx_evap_tot; kELM's column total is that sum.
  {
    Source s = colField(C.qflx_evap_tot_col, R::COL, LC.qflx_evap_tot, S::URBANF,
                        [](UrbanSurfaceRef &u) { return u.water.qflx_evap_tot_col; });
    src[L2A::EVAP] = s;
  }
  src[L2A::FSA] = patchField(P.fsa, LC.fsa, S::URBANF,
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
  src[L2A::QICE] = colField(C.qflx_snwcp_ice_col, R::COL, LC.qflx_snwcp_ice, S::URBANF,
                            [](UrbanSurfaceRef &u) { return u.water.qflx_snwcp_ice_col; });
  // FrictionVelocity's fv and u10_elm, p2g unity. Urban: one value per
  // landunit, on every surface's patch (ELM's landunit_index form).
  src[L2A::FV] = patchField(P.fvdiag.fv, LC.fvdiag.fv, S::UNITY,
                            [&](UrbanSurfaceRef &) { return e.urban.fvdiag.fv; });
  src[L2A::U10] = patchField(P.fvdiag.u10_elm, LC.fvdiag.u10_elm, S::UNITY,
                             [&](UrbanSurfaceRef &) { return e.urban.fvdiag.u10_elm; });
  // DUSTMod's flx_mss_vrt_dst, p2g unity (ELM: lnd2atm flxdst_grc). Natural
  // patches only: ELM zeroes every patch's emission and fills soil and crop
  // ones, so lake, urban and glacier patches carry 0 into the mean.
  {
    const Array1DReal dst[4] = {e.dustNat.flx_mss_vrt_dst1, e.dustNat.flx_mss_vrt_dst2,
                                e.dustNat.flx_mss_vrt_dst3, e.dustNat.flx_mss_vrt_dst4};
    for (int n = 0; n < 4; ++n) {
      Source s;
      s.nat = dst[n]; s.patch = true;
      s.lake_rule = R::ZERO; s.urban_rule = U::ZERO; s.glc_rule = GlacierRule::ZERO;
      src[L2A::FLXDST1 + n] = s;
    }
  }
  // Net ecosystem exchange, c2g unity, in gC/m2/s [+ = to atm]; the Fortran
  // side converts to kgCO2. ELM's InitCold sets nee to 0 on every special
  // landunit and only soil (and crop) columns are summed, so lake, urban and
  // glacier columns carry 0 into the mean. ELM adds nem_grc (net CH4
  // correction) only when ch4offline is false; kELM has CH4 offline only, as
  // ELM's default (the Fortran side refuses Fall_methane).
  {
    Source s;
    s.nat = d.nat_nee; s.patch = false;
    s.lake_rule = R::ZERO; s.urban_rule = U::ZERO; s.glc_rule = GlacierRule::ZERO;
    src[L2A::NEE] = s;
  }
  // coszen_col: urban columns all carry their landunit's.
  {
    Array1DReal ucz = urb ? e.urban.coszen : Array1DReal();
    src[L2A::COSZEN] = colField(C.coszen, R::COL, LC.coszen, S::URBANF,
                                [&](UrbanSurfaceRef &) { return ucz; });
  }

  // The crop landunit (crop plan C5): every field reads the crop surface's
  // member twin of its natural source, as lnd2atm's p2g/c2g over soil and
  // crop landunits alike.
  if (crop) {
    auto &CP = e.cropPatch;
    auto &CC = e.cropCol;
    auto twin = [&](int f, Array1DReal v) { src[f].crp = v; };
    twin(L2A::FIRE, CP.eflx_lwrad_out);
    twin(L2A::H2OSNO, CC.snowsoil.h2osno);
    for (int k = 0; k < 4; ++k) twin(L2A::ALBD_VIS + k, d.crop_alb[k]);
    twin(L2A::TREF, CP.t_ref2m);
    twin(L2A::QREF, CP.q_ref2m);
    twin(L2A::RAM1, CP.ram1);
    twin(L2A::TAUX, CP.taux);
    twin(L2A::TAUY, CP.tauy);
    twin(L2A::LH, CP.eflx_lh_tot);
    twin(L2A::SH, CP.eflx_sh_tot);
    twin(L2A::EVAP, CC.qflx_evap_tot_col);
    twin(L2A::FSA, CP.fsa);
    twin(L2A::QSUR, CC.qflx_surf);
    twin(L2A::QSURP, CC.qflx_h2osfc_surf);
    twin(L2A::QSUB, CC.qflx_drain);
    twin(L2A::QSUBP, CC.qflx_drain_perched);
    twin(L2A::QGWL, CC.qflx_qrgwl);
    twin(L2A::QICE, CC.qflx_snwcp_ice_col);
    twin(L2A::FV, CP.fvdiag.fv);
    twin(L2A::U10, CP.fvdiag.u10_elm);
    twin(L2A::COSZEN, CC.coszen);
    const Array1DReal cdst[4] = {e.cropAux.dust.flx_mss_vrt_dst1, e.cropAux.dust.flx_mss_vrt_dst2,
                                 e.cropAux.dust.flx_mss_vrt_dst3, e.cropAux.dust.flx_mss_vrt_dst4};
    for (int n = 0; n < 4; ++n) twin(L2A::FLXDST1 + n, cdst[n]);
    twin(L2A::NEE, d.crop_nee);
  }

  // fineTOP: reflected solar, for the apparent albedo (ELM's p2g urbanf).
  // The glacier column's (and its patch's) value for each field, from
  // lnd2atmMod's p2g/c2g over the glacier landunit. Its surface runoff,
  // drainage and pond runoff are zero: the glacier's runoff is qflx_qrgwl.
  if (glc) {
    auto &G = e.glacier;
    auto set = [&](int f, Array1DReal v) { src[f].glc_rule = GlacierRule::COL; src[f].glc = v; };
    set(L2A::FIRE, G.eflx_lwrad_out);
    set(L2A::H2OSNO, G.snowsoil.h2osno);
    for (int k = 0; k < 4; ++k) set(L2A::ALBD_VIS + k, d.glc_alb[k]);
    set(L2A::TREF, G.t_ref2m);
    set(L2A::QREF, G.q_ref2m);
    set(L2A::RAM1, G.ram1);
    set(L2A::TAUX, G.taux);
    set(L2A::TAUY, G.tauy);
    set(L2A::LH, G.eflx_lh_tot);
    set(L2A::SH, G.eflx_sh_tot);
    set(L2A::EVAP, G.qflx_evap_tot_col);
    set(L2A::FSA, G.fsa);
    set(L2A::QGWL, G.qflx_qrgwl);
    set(L2A::QICE, G.qflx_snwcp_ice_col);
    set(L2A::FV, G.fvdiag.fv);
    set(L2A::U10, G.fvdiag.u10_elm);
    set(L2A::COSZEN, G.coszen);
  }

  std::vector<Source> fsrc;
  if (e.useFinetopRad) {
    fsrc.push_back(patchField(P.fsr_vis_d, LC.fsr_vis_d, S::URBANF,
                              [](UrbanSurfaceRef &u) { return u.energy.fsr_vis_d; }));
    fsrc.push_back(patchField(P.fsr_vis_i, LC.fsr_vis_i, S::URBANF,
                              [](UrbanSurfaceRef &u) { return u.energy.fsr_vis_i; }));
    fsrc.push_back(patchField(P.fsr_nir_d, LC.fsr_nir_d, S::URBANF,
                              [](UrbanSurfaceRef &u) { return u.energy.fsr_nir_d; }));
    fsrc.push_back(patchField(P.fsr_nir_i, LC.fsr_nir_i, S::URBANF,
                              [](UrbanSurfaceRef &u) { return u.energy.fsr_nir_i; }));
    if (crop) {
      fsrc[0].crp = e.cropPatch.fsr_vis_d;
      fsrc[1].crp = e.cropPatch.fsr_vis_i;
      fsrc[2].crp = e.cropPatch.fsr_nir_d;
      fsrc[3].crp = e.cropPatch.fsr_nir_i;
    }
    d.fsr_out = Array1DReal("lnd2atm_fsr_out", static_cast<size_t>(4) * nc);
  }

  // The kernel tables.
  auto makeKernel = [&](const Source &s, double *hbuf) {
    HistKernel1D k;
    std::memset(&k, 0, sizeof(k));
    k.hbuf = hbuf;
    k.src = s.nat.data();
    k.flag = static_cast<int>(AvgFlag::INST);
    k.patch_level = s.patch;
    k.rule = static_cast<int>(lake ? s.lake_rule : LakeRule::NATURAL_ONLY);
    if (lake && s.lake_rule == R::COL) k.lsrc = s.lake.data();
    k.grule = static_cast<int>(glc ? s.glc_rule : GlacierRule::NATURAL_ONLY);
    if (glc && s.glc_rule == GlacierRule::COL) k.gsrc = s.glc.data();
    k.urule = static_cast<int>(s.urban_rule);
    if (urb)
      for (int i = 0; i < 5; ++i) k.usrc[i] = s.urb[i].data();
    k.uscale = (s.scale == S::URBANF) ? e.hist.urb_col_sf.data()
             : (s.scale == S::URBANS) ? e.hist.urb_col_ss.data()
             : nullptr;
    k.scaled = (k.uscale != nullptr);
    if (crop) { k.csrc = s.crp.data(); k.csst = 1; }
    return k;
  };
  if (!fsrc.empty()) {
    std::vector<HistKernel1D> tf;
    for (size_t f = 0; f < fsrc.size(); ++f)
      tf.push_back(makeKernel(fsrc[f], d.fsr_out.data() + f * nc));
    d.k1d_fsr = Kokkos::View<HistKernel1D *>("lnd2atm_k1d_fsr", tf.size());
    Kokkos::View<HistKernel1D *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>
        hf(tf.data(), tf.size());
    Kokkos::deep_copy(d.k1d_fsr, hf);
    d.fsr_built = true;
  }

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
    if (lake && s.lake_rule == R::COL) k.lsrc = s.lake.data();
    k.grule = static_cast<int>(glc ? s.glc_rule : GlacierRule::NATURAL_ONLY);
    if (glc && s.glc_rule == GlacierRule::COL) k.gsrc = s.glc.data();
    k.urule = static_cast<int>(s.urban_rule);
    if (urb)
      for (int i = 0; i < 5; ++i) k.usrc[i] = s.urb[i].data();
    k.uscale = (s.scale == S::URBANF) ? e.hist.urb_col_sf.data()
             : (s.scale == S::URBANS) ? e.hist.urb_col_ss.data()
             : nullptr;
    k.scaled = (k.uscale != nullptr);
    if (crop) { k.csrc = s.crp.data(); k.csst = 1; }
  }
  d.k1d = Kokkos::View<HistKernel1D *>("lnd2atm_k1d", L2A::NFIELD);
  Kokkos::View<HistKernel1D *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>
      h(t.data(), t.size());
  Kokkos::deep_copy(d.k1d, h);
  d.lake = lake;
  d.urb = urb;
  d.glc = glc;
  d.crop = crop;
  d.built = true;
}

/// fineTOP's part of lnd2atm: the outgoing longwave scaled by the sky view
/// factor (what the atmosphere sees of a cell in a valley), and the apparent
/// albedo -- reflected solar over the plane-parallel incident, x sky view --
/// in place of the albedo the coupler gets. Before the albedo is replaced,
/// it and the scaled longwave are kept on the cell for the next step's
/// forcing adjustment, which reads lnd2atm's albd_grc and eflx_lwrad_out_grc.
// ELM: lnd2atmMod :: lnd2atm_minimal (use_finetop_rad blocks)
void Lnd2AtmFinetop(_p_kELM &e) {
  Lnd2AtmData &d = e.lnd2atm;
  const int nc = e.numNaturalColumns;
  if (d.fsr_built)
    RunHistKernel1D(e, d.k1d_fsr, 4, 0, d.col_npfts, d.col_pfti, d.wtcol);
  const auto out = d.out;
  const auto fsr = d.fsr_out;
  const auto cell = e.cell;
  const auto col_gridcell = e.naturalCol.col_gridcell;
  const bool have_fsr = d.fsr_built;
  Kokkos::parallel_for("Lnd2AtmFinetop", nc, KOKKOS_LAMBDA(const int c) {
    const int g = col_gridcell(c);
    const double svf = cell.sky_view_factor(g);
    auto o = [&](int f) -> double & { return out(static_cast<size_t>(f) * nc + c); };
    o(L2A::FIRE) = o(L2A::FIRE) * svf;
    // Last step's gridcell albedo and longwave, for the forcing adjustment.
    for (int b = 0; b < NUMRAD; ++b) {
      cell.l2a_albd(g, b) = o(L2A::ALBD_VIS + b);
      cell.l2a_albi(g, b) = o(L2A::ALBI_VIS + b);
    }
    cell.l2a_lwup(g) = o(L2A::FIRE);
    // Apparent albedo; 1 where there is no incident radiation.
    double fv[4] = {0.0, 0.0, 0.0, 0.0};   // vis_d, vis_i, nir_d, nir_i
    if (have_fsr)
      for (int f = 0; f < 4; ++f) fv[f] = fsr(static_cast<size_t>(f) * nc + c);
    double ad[NUMRAD] = {1.0, 1.0}, ai[NUMRAD] = {1.0, 1.0};
    if (cell.forc_solad_pp(g, 0) > 0.0) ad[0] = fv[0] / cell.forc_solad_pp(g, 0) * svf;
    if (cell.forc_solad_pp(g, 1) > 0.0) ad[1] = fv[2] / cell.forc_solad_pp(g, 1) * svf;
    if (cell.forc_solai_pp(g, 0) > 0.0) ai[0] = fv[1] / cell.forc_solai_pp(g, 0) * svf;
    if (cell.forc_solai_pp(g, 1) > 0.0) ai[1] = fv[3] / cell.forc_solai_pp(g, 1) * svf;
    for (int b = 0; b < NUMRAD; ++b) {
      if (ad[b] > 1.0) ad[b] = 1.0;
      if (ai[b] > 1.0) ai[b] = 1.0;
      o(L2A::ALBD_VIS + b) = ad[b];
      o(L2A::ALBI_VIS + b) = ai[b];
    }
  });
  Kokkos::fence();
}

void ComputeLnd2Atm(_p_kELM &e) {
  KELM_TIMER("kELM::Lnd2Atm", 1);
  Lnd2AtmData &d = e.lnd2atm;
  if (!d.mapped) throw std::logic_error("ComputeLnd2Atm: patch map not set");
  const bool lake = e.lakeSurfaceAllocated && e.hist.wt_nat.size() > 0;
  const bool urb = e.urbanSurfaceAllocated && e.hist.wt_nat.size() > 0 &&
                   e.hist.urb_lun_ptr.size() > 0;
  const bool glc = e.glacierSurfaceAllocated && e.hist.wt_nat.size() > 0 &&
                   e.hist.wt_glc.size() > 0;
  const bool crop = e.cropAllocated && e.hist.wt_nat.size() > 0 &&
                    e.hist.crop_col_ptr.size() > 0;
  if (!d.built || d.lake != lake || d.urb != urb || d.glc != glc || d.crop != crop ||
      (e.useFinetopRad && !d.fsr_built))
    Lnd2AtmBuildTable(e);

  Lnd2AtmCopyNee(e);

  // The albedo bands, this step's.
  for (int b = 0; b < 2; ++b) {
    CopyBand(e.naturalPatch.albd, d.nat_alb[b], b);
    CopyBand(e.naturalPatch.albi, d.nat_alb[2 + b], b);
    if (d.lake) {
      CopyBand(e.lakeCol.albd, d.lake_alb[b], b);
      CopyBand(e.lakeCol.albi, d.lake_alb[2 + b], b);
    }
    if (d.glc) {
      CopyBand(e.glacier.albd, d.glc_alb[b], b);
      CopyBand(e.glacier.albi, d.glc_alb[2 + b], b);
    }
    if (d.crop) {
      CopyBand(e.cropPatch.albd, d.crop_alb[b], b);
      CopyBand(e.cropPatch.albi, d.crop_alb[2 + b], b);
    }
    if (d.urb)
      for (int s = 0; s < 5; ++s) {
        const UrbanSurfaceRef r = MakeUrbanSurfaceRef(e, s);
        CopyBand(r.energy.albd, d.urb_alb[b][s], b);
        CopyBand(r.energy.albi, d.urb_alb[2 + b][s], b);
      }
  }
  RunHistKernel1D(e, d.k1d, L2A::NFIELD, 0, d.col_npfts, d.col_pfti, d.wtcol);
  if (e.dynCropWork.weightsSet) {
    // The heat and ice a change of crop areas leaves over. ELM sends no liquid
    // counterpart to the coupler.
    // ELM: lnd2atmMod :: lnd2atm (eflx_sh_tot_grc, qflx_rofice_grc)
    const int nc = e.numNaturalColumns;
    const auto out = d.out;
    const Array1DReal eflx = e.dynCropWork.eflx_dynbal, qice = e.dynCropWork.qflx_ice_dynbal;
    Kokkos::parallel_for("Lnd2AtmDynbal", nc, KOKKOS_LAMBDA(const int c) {
      out(L2A::SH * nc + c) -= eflx(c);
      out(L2A::QICE * nc + c) -= qice(c);
    });
  }
  if (e.useFinetopRad) Lnd2AtmFinetop(e);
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

// ELM: VegetationDataType :: veg_ef_init (eflx_lwrad_out = sb * t_grnd**4)
void kELMSeedEflxLwradOutColdStart(kELMType elm, double sb, kELMErrorCode *status) {
  if (!KELM::ValidateInputs(elm, status)) return;
  try {
    // The first lnd2atm of a startup -- the coupler's export at init, and
    // under fineTOP the terrain longwave of the first step -- reads every
    // patch's outgoing longwave before any step has computed it. ELM's cold
    // start sets it to the ground's black-body emission; kELM's views start
    // at zero.
    const auto np = elm->naturalPatch;
    const auto nc = elm->naturalCol;
    Kokkos::parallel_for("ColdLwradNatural", elm->numNaturalPatches, KOKKOS_LAMBDA(const int p) {
      const double tg = nc.t_grnd(np.patch_column(p));
      np.eflx_lwrad_out(p) = sb * KELM::ElmPow4(tg);
    });
    if (elm->cropAllocated) {
      const auto cp = elm->cropPatch;
      const auto cc = elm->cropCol;
      Kokkos::parallel_for("ColdLwradCrop", elm->numCropPatches, KOKKOS_LAMBDA(const int p) {
        const double tg = cc.t_grnd(cp.patch_column(p));
        cp.eflx_lwrad_out(p) = sb * KELM::ElmPow4(tg);
      });
    }
    if (elm->lakeSurfaceAllocated) {
      const auto lc = elm->lakeCol;
      Kokkos::parallel_for("ColdLwradLake", elm->numLakeColumns, KOKKOS_LAMBDA(const int c) {
        const double tg = lc.t_grnd(c);
        lc.eflx_lwrad_out(c) = sb * KELM::ElmPow4(tg);
      });
    }
    if (elm->glacierSurfaceAllocated) {
      const auto g = elm->glacier;
      Kokkos::parallel_for("ColdLwradGlacier", elm->numGlacierColumns, KOKKOS_LAMBDA(const int c) {
        const double tg = g.t_grnd(c);
        g.eflx_lwrad_out(c) = sb * KELM::ElmPow4(tg);
      });
    }
    if (elm->urbanSurfaceAllocated) {
      for (int sf = 0; sf < 5; ++sf) {
        const KELM::UrbanSurfaceRef r = KELM::MakeUrbanSurfaceRef(*elm, sf);
        const auto en = r.energy;
        Kokkos::parallel_for("ColdLwradUrban", elm->numUrbanLandunits, KOKKOS_LAMBDA(const int k) {
          const double tg = en.t_grnd(k);
          en.eflx_lwrad_out(k) = sb * KELM::ElmPow4(tg);
        });
      }
    }
    Kokkos::fence();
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
