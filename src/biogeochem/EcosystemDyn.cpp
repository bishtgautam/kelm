/// @file EcosystemDyn.cpp
/// BGC drivers on the containers (EcosystemDyn.h). One parallel_for per
/// ELM subroutine; a column driver that needs its patches (DecompVertProfiles,
/// Allocation1PlantNPDemand, PlantCNPAllocRD) loops over them inside the
/// column, in patch order, which is ELM's p2c summation order.

#include "biogeochem/EcosystemDyn.h"

#include "biogeochem/CarbonStateUpdate1Impl.h"
#include "biogeochem/CropPhenologyImpl.h"
#include "biogeochem/AnnualUpdateImpl.h"
#include "biogeochem/CarbonStateUpdate3Impl.h"
#include "biogeochem/CropHarvestPoolsImpl.h"
#include "biogeochem/FireImpl.h"
#include "data_types/ColumnDataTypeImpl.h"
#include "data_types/VegetationDataTypeImpl.h"
#include "biogeochem/GapMortalityImpl.h"
#include "biogeochem/NitrogenStateUpdate2Impl.h"
#include "biogeochem/PhosphorusStateUpdate2Impl.h"
#include "biogeochem/WoodProductsImpl.h"
#include "dyn_subgrid/dynHarvest.h"
#include "dyn_subgrid/dynHarvestImpl.h"
#include "biogeochem/GrowthRespImpl.h"
#include "biogeochem/MaintenanceRespImpl.h"
#include "biogeochem/PhosphorusStateUpdate1Impl.h"
#include "biogeochem/NitrogenDynamicsImpl.h"
#include "biogeochem/PhosphorusDynamicsImpl.h"
#include "biogeochem/NitrogenStateUpdate3Impl.h"
#include "biogeochem/PhosphorusStateUpdate3Impl.h"
#include "biogeochem/PrecisionControlImpl.h"
#include "biogeochem/VegStructUpdateImpl.h"
#include "biogeochem/EcosystemBalanceCheckImpl.h"

#include <Kokkos_Core.hpp>
#include <stdexcept>

namespace KELM {

namespace {

constexpr int NP = DECOMP_CN_NPOOLS, NT = DECOMP_CN_NTRANS;
constexpr int MAXLEV = NLEVGRND;  // local arrays hold up to nlevdecomp_full levels

/// Level row c of v into a[0..n).
KOKKOS_INLINE_FUNCTION
void GetLev(const Array2DReal &v, int c, int n, double *a) {
  for (int j = 0; j < n; ++j) a[j] = v(c, j);
}
KOKKOS_INLINE_FUNCTION
void PutLev(const Array2DReal &v, int c, int n, const double *a) {
  for (int j = 0; j < n; ++j) v(c, j) = a[j];
}
/// Level-by-index block c of v into a[j * nk + k], the kernels' layout.
KOKKOS_INLINE_FUNCTION
void GetLevK(const Array3DReal &v, int c, int n, int nk, double *a) {
  for (int j = 0; j < n; ++j)
    for (int k = 0; k < nk; ++k) a[j * nk + k] = v(c, j, k);
}
KOKKOS_INLINE_FUNCTION
void PutLevK(const Array3DReal &v, int c, int n, int nk, const double *a) {
  for (int j = 0; j < n; ++j)
    for (int k = 0; k < nk; ++k) v(c, j, k) = a[j * nk + k];
}

int NumColumns(const BgcColumnData &col) { return static_cast<int>(col.cf.lag_npp.extent(0)); }
int NumPatches(const BgcPatchData &pat) { return static_cast<int>(pat.cf.leaf_mr.extent(0)); }

/// The local arrays are sized for the CN cascade on NLEVGRND levels.
void CheckDims(const BgcColumnData &col) {
  const BgcDims &d = col.dims;
  if (d.nlevdecomp_full > MAXLEV || d.nlevdecomp > d.nlevdecomp_full || d.ndecomp_pools != NP ||
      d.ndecomp_cascade_transitions != NT)
    throw std::runtime_error("kELM BGC drivers: dims beyond the CN cascade on NLEVGRND levels");
}

}  // namespace

// ------------------------------------------------------------------ CNZero

namespace {
void Zero1(const Array1DReal &v) {
  Kokkos::parallel_for("CNZero", static_cast<int>(v.extent(0)),
                       KOKKOS_LAMBDA(int i) { v(i) = 0.0; });
}
/// Levels/indices [0, n) of the second index: ELM's loop bound, which
/// gen_bgc_cnzero.py checked is the view's allocated extent.
void Zero2(const Array2DReal &v, int n) {
  Kokkos::parallel_for("CNZero", static_cast<int>(v.extent(0)), KOKKOS_LAMBDA(int i) {
    for (int j = 0; j < n; ++j) v(i, j) = 0.0;
  });
}
void Zero3(const Array3DReal &v, int n, int m) {
  Kokkos::parallel_for("CNZero", static_cast<int>(v.extent(0)), KOKKOS_LAMBDA(int i) {
    for (int j = 0; j < n; ++j)
      for (int k = 0; k < m; ++k) v(i, j, k) = 0.0;
  });
}
}  // namespace

void CNZero(BgcPatchData &bgcPatch, BgcColumnData &bgcColumn, bool use_crop, const CropBgcRef &crop) {
  const BgcDims &dims = bgcColumn.dims;
  (void)bgcPatch;
#define KELM_CNZERO_1(name, label, view) Zero1(view);
#define KELM_CNZERO_2(name, label, view, n) Zero2(view, dims.n);
#define KELM_CNZERO_3(name, label, view, n, m) Zero3(view, dims.n, dims.m);
#define KELM_CNZERO_KEEP(name, label, view)
#include "biogeochem/CNZero.inc"
#undef KELM_CNZERO_1
#undef KELM_CNZERO_2
#undef KELM_CNZERO_3
#undef KELM_CNZERO_KEEP
  // ELM's use_crop blocks of col_cf_setvalues and col_nf_setvalues, on
  // every column. CNZero.inc is generated for use_crop = .false.
  // (gen_bgc_cnzero.py CONFIG), which keeps these members. The veg_*
  // crop_prog blocks zero grain fluxes, added with crop phenology (C7).
  if (use_crop) {
    const BgcColumnData &c = bgcColumn;
    for (const Array1DReal &v : {c.cf.somc_fire, c.cf.base.product_loss, c.cf.sr, c.cf.litfire, c.cf.somfire,
                                 c.cf.totfire, c.cf.nep, c.cf.nbp, c.cf.cwdc_loss, c.cf.base.som_erode,
                                 c.cf.base.som_deposit, c.cf.base.som_yield})
      Zero1(v);
    Zero2(bgcColumn.nf.f_nit_vr, dims.nlevdecomp_full);
    Zero2(bgcColumn.nf.f_denit_vr, dims.nlevdecomp_full);
  }
  // ELM's crop_prog blocks of veg_cf/nf/pf_setvalues and the hrv_* members
  // (zeroed always; crop-only in kELM), on the crop surface. fert_counter,
  // synthfert, manure and fert_p are not zeroed: CropPhenology carries them.
  // The column harvest flux is col_cf/nf/pf_setvalues' hrv_crop*_to_prod1*.
  if (crop.on) {
    const CropPatchData &cr = crop.patch;
    for (const CropElementFlux *f : {&cr.cf.base, &cr.nf.base, &cr.pf.base})
      for (const Array1DReal &v : {f->pool_to_grain, f->pool_to_grain_storage, f->crop_seed_to_leaf, f->livestem_to_litter, f->hrv_leaf_to_prod1,
                                   f->hrv_livestem_to_prod1, f->hrv_grain_to_prod1, f->hrv_crop_to_prod1})
        Zero1(v);
    Zero1(cr.cf.xsmrpool_to_atm);
    Zero1(cr.cf.grain_mr);
    Zero1(cr.cf.grain_curmr);
    Zero1(cr.cf.grain_xsmr);
    Zero1(cr.cf.cpool_grain_gr);
    Zero1(cr.cf.cpool_grain_storage_gr);
    Zero1(cr.nf.nutrient.froot_to_retrans);
    Zero1(cr.pf.nutrient.froot_to_retrans);
    Zero1(crop.column.c.hrv_crop_to_prod1);
    Zero1(crop.column.n.hrv_crop_to_prod1);
    Zero1(crop.column.p.hrv_crop_to_prod1);
  }
}

// --------------------------------------------------------------- group (a)

void NitrogenDeposition(BgcColumnData &col, const BgcInputs &in) {
  auto out = col.nf.nutrient.dep_to_smin;
  auto forc = in.forc_ndep;
  Kokkos::parallel_for("NitrogenDeposition", NumColumns(col), KOKKOS_LAMBDA(int c) {
    out(c) = NitrogenDepositionColumn(forc(c));
  });
}

void PhosphorusDeposition(BgcColumnData &col, const BgcInputs &in) {
  auto out = col.pf.nutrient.dep_to_smin;
  auto forc = in.forc_pdep;
  Kokkos::parallel_for("PhosphorusDeposition", NumColumns(col), KOKKOS_LAMBDA(int c) {
    out(c) = PhosphorusDepositionColumn(forc(c));
  });
}

void NitrogenFixation(BgcColumnData &col, const BgcParams &p, const BgcClock &clk) {
  auto out = col.nf.nfix_to_sminn;
  auto lag = col.cf.lag_npp;
  auto ann = col.cf.annsum_npp;
  const double tc = p.nfix_timeconst, dayspyr = clk.dayspyr;
  Kokkos::parallel_for("NitrogenFixation", NumColumns(col), KOKKOS_LAMBDA(int c) {
    out(c) = NitrogenFixationColumn(tc, dayspyr, lag(c), ann(c));
  });
}

void NitrogenFert(const BgcInputs &in, const CropBgcRef &crop) {
  if (!crop.on) return;
  const CropPatchData cr = crop.patch;
  const CropColumnData cc = crop.column;
  const BgcInputs bi = in;
  Kokkos::parallel_for("NitrogenFert", static_cast<int>(cc.fert_to_sminn.extent(0)), KOKKOS_LAMBDA(int c) {
    const int k0 = bi.col_pfirst(c), np = bi.col_npatches(c);
    cc.fert_to_sminn(c) = P2CColumn(k0, np, bi.wtcol, cr.nf.synthfert);
    cc.fert_to_sminn(c) = cc.fert_to_sminn(c) + P2CColumn(k0, np, bi.wtcol, cr.nf.manure);
    for (int k = k0; k < k0 + np; ++k)
      if (cr.pcrop(k) != 0 || cr.ppercrop(k) != 0) cr.nf.nfertilization(k) = cr.nf.synthfert(k) + cr.nf.manure(k);
  });
}

void PhosphorusFert(const BgcInputs &in, const CropBgcRef &crop) {
  if (!crop.on) return;
  const CropPatchData cr = crop.patch;
  const CropColumnData cc = crop.column;
  const BgcInputs bi = in;
  Kokkos::parallel_for("PhosphorusFert", static_cast<int>(cc.fert_p_to_sminp.extent(0)), KOKKOS_LAMBDA(int c) {
    cc.fert_p_to_sminp(c) = P2CColumn(bi.col_pfirst(c), bi.col_npatches(c), bi.wtcol, cr.pf.fert_p);
  });
}

void CNSoyfix(const BgcPatchData &pat, const BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
              const CropBgcRef &crop) {
  if (!crop.on) return;
  const CropPatchData cr = crop.patch;
  const CropColumnData cc = crop.column;
  const BgcInputs bi = in;
  const auto crop_pft = p.crop_pft;
  const auto fpg = col.cnstate.fpg;
  const auto sminn = col.ns.sminn;
  const auto plant_ndemand = pat.nf.nutrient.plant_demand;
  Kokkos::parallel_for("CNSoyfix", static_cast<int>(cc.soyfixn_to_sminn.extent(0)), KOKKOS_LAMBDA(int c) {
    const int k0 = bi.col_pfirst(c), np = bi.col_npatches(c);
    for (int k = k0; k < k0 + np; ++k)
      cr.nf.soyfixn(k) =
          CNSoyfixPatch(crop_pft(bi.itype(k)).nsoybean == 1.0 && cr.croplive(k) != 0, fpg(c), plant_ndemand(k),
                        bi.wf(c), sminn(c), cr.gddplant(k), cr.gddmaturity(k));
    cc.soyfixn_to_sminn(c) = P2CColumn(k0, np, bi.wtcol, cr.nf.soyfixn);
  });
}

void MaintenanceResp(BgcPatchData &pat, const BgcColumnData &col, const BgcInputs &in,
                     const BgcParams &p, const CropBgcRef &crop) {
  (void)col;
  const bool crop_on = crop.on;
  const CropPatchData cr = crop.patch;
  const VegCarbonFlux cf = pat.cf;
  const VegCarbonState cs = pat.cs;
  const VegNitrogenState ns = pat.ns;
  const BgcInputs bi = in;
  const auto pft = p.pft;
  const double br_mr = p.br_mr, q10 = p.q10_mr;
  const auto cpft = p.crop_pft;
  // NLEVGRND, as a runtime count: with the constant, clang compiles the
  // froot_mr sum differently and moves it by an ULP from the replay's.
  const int ng = static_cast<int>(in.rootfr.extent(1));
  Kokkos::parallel_for("MaintenanceResp", NumPatches(pat), KOKKOS_LAMBDA(int k) {
    const int c = bi.patch_column(k);
    const AllocPftParams &f = pft(bi.itype(k));
    double tsoi[MAXLEV], rootfr[MAXLEV];
    GetLev(bi.t_soisno, c, ng, tsoi);
    GetLev(bi.rootfr, k, ng, rootfr);
    double leaf_mr = cf.leaf_mr(k), froot_mr = cf.froot_mr(k), livestem_mr = cf.livestem_mr(k),
           livecroot_mr = cf.livecroot_mr(k), grain_mr = crop_on ? cr.cf.grain_mr(k) : 0.0, xr = cf.xr(k);
    MaintenanceRespPatch(br_mr, q10, f.woody, cpft(bi.itype(k)).iscft == 1.0, f.br_xr, bi.frac_veg_nosno(k),
                         bi.laisun(k), bi.laisha(k), bi.lmrsun(k), bi.lmrsha(k), bi.t_ref2m(k),
                         cs.base.pool(k), ns.base.froot(k), ns.base.livestem(k),
                         ns.base.livecroot(k), crop_on ? cr.ns.base.grain(k) : 0.0, tsoi, rootfr, ng, leaf_mr,
                         froot_mr, livestem_mr, livecroot_mr, grain_mr, xr);
    cf.leaf_mr(k) = leaf_mr;
    cf.froot_mr(k) = froot_mr;
    cf.livestem_mr(k) = livestem_mr;
    cf.livecroot_mr(k) = livecroot_mr;
    if (crop_on) cr.cf.grain_mr(k) = grain_mr;
    cf.xr(k) = xr;
  });
}

// --------------------------------------------------------------- group (b)

void DecompRateConstantsCN(BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                           const BgcClock &clk) {
  CheckDims(col);
  const ColCarbonFlux cf = col.cf;
  const auto scalaravg = col.cnstate.scalaravg;
  const BgcInputs bi = in;
  const DecompRateParamsCN dp = p.decomp;
  const auto zsoi = p.zsoi;
  const int spinup = p.spinup_state, year = clk.year;
  const double dt = clk.dt;
  const int nlev = col.dims.nlevdecomp, nfull = col.dims.nlevdecomp_full;
  Kokkos::parallel_for("DecompRateConstantsCN", NumColumns(col), KOKKOS_LAMBDA(int c) {
    double tsoi[MAXLEV], sucsat[MAXLEV], soilpsi[MAXLEV], o2u[MAXLEV], o2s[MAXLEV];
    double tsc[MAXLEV], wsc[MAXLEV], osc[MAXLEV], sav[MAXLEV], dk[MAXLEV * NP];
    GetLev(bi.t_soisno, c, nlev, tsoi);
    GetLev(bi.sucsat, c, nlev, sucsat);
    GetLev(bi.soilpsi, c, nlev, soilpsi);
    GetLev(bi.o2stress_unsat, c, nlev, o2u);
    GetLev(bi.o2stress_sat, c, nlev, o2s);
    GetLev(scalaravg, c, nfull, sav);
    DecompRateConstantsCNColumn(dp, spinup, year, dt, nlev, nfull, tsoi, sucsat, soilpsi, o2u, o2s,
                                bi.finundated(c), zsoi.data(), tsc, wsc, osc, sav, dk);
    PutLev(cf.t_scalar, c, nlev, tsc);
    PutLev(cf.w_scalar, c, nlev, wsc);
    PutLev(cf.o_scalar, c, nlev, osc);
    PutLev(scalaravg, c, nfull, sav);
    // decomp_k is allocated over transitions, as in ELM; the CN cascade
    // fills its first ndecomp_pools entries.
    for (int j = 0; j < nlev; ++j)
      for (int q = 0; q < NP; ++q) cf.decomp_k(c, j, q) = dk[j * NP + q];
  });
}

void DecompVertProfiles(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in,
                        const BgcParams &p) {
  CheckDims(col);
  const CNStatePatch cp = pat.cnstate;
  const CNStateColumn cc = col.cnstate;
  const BgcInputs bi = in;
  const VertProfileParams vp = p.vert;
  const auto zsoi = p.zsoi, zisoi = p.zisoi, dz = p.dzsoi_decomp, beta = p.rootprof_beta;
  const int nlev = col.dims.nlevdecomp, nfull = col.dims.nlevdecomp_full;
  Kokkos::parallel_for("DecompVertProfiles", NumColumns(col), KOKKOS_LAMBDA(int c) {
    const int nlevbed = bi.nlevbed(c), alt = bi.altmax_lastyear_indx(c);
    double col_rootfr[MAXLEV];
    for (int j = 0; j < nfull; ++j) col_rootfr[j] = 0.0;
    const int p0 = bi.col_pfirst(c), p1 = p0 + bi.col_npatches(c);
    for (int k = p0; k < p1; ++k) {
      double rootfr[MAXLEV], cin[MAXLEV], lp[MAXLEV], fp[MAXLEV], crp[MAXLEV], sp[MAXLEV];
      for (int j = 0; j < MAXLEV; ++j) rootfr[j] = 0.0;
      GetLev(bi.rootfr, k, nlev, rootfr);
      const int ivt = bi.itype(k);
      DecompVertProfilesPatch(vp, ivt, beta(ivt), nlevbed, alt, nlev, nfull, zsoi.data(),
                              zisoi.data(), dz.data(), rootfr, cin, lp, fp, crp, sp);
      for (int j = 0; j < nlev; ++j) col_rootfr[j] = col_rootfr[j] + cin[j] * bi.wtcol(k);
      PutLev(cp.leaf_prof, k, nfull, lp);
      PutLev(cp.froot_prof, k, nfull, fp);
      PutLev(cp.croot_prof, k, nfull, crp);
      PutLev(cp.stem_prof, k, nfull, sp);
    }
    double nfp[MAXLEV], ndp[MAXLEV], pdp[MAXLEV];
    DecompVertProfilesColumn(vp, nlevbed, alt, nlev, nfull, zsoi.data(), dz.data(), col_rootfr,
                             nfp, ndp, pdp);
    PutLev(cc.nfixation_prof, c, nfull, nfp);
    PutLev(cc.ndep_prof, c, nfull, ndp);
    PutLev(cc.pdep_prof, c, nfull, pdp);
  });
}

void Allocation1PlantNPDemand(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in,
                              const BgcParams &p, const BgcClock &clk, const CropBgcRef &crop) {
  const bool crop_on = crop.on;
  const CropPatchData cr = crop.patch;
  const BgcPatchData v = pat;
  const auto col_ndemand = col.nf.nutrient.plant_demand;
  const auto col_pdemand = col.pf.nutrient.plant_demand;
  const BgcInputs bi = in;
  const auto pft = p.pft;
  auto crop_pft = p.crop_pft;
  const double dayscrecover = p.dayscrecover, dt = clk.dt;
  Kokkos::parallel_for("Allocation1PlantNPDemand", NumColumns(col), KOKKOS_LAMBDA(int c) {
    double ncol = 0.0, pcol = 0.0;
    const int p0 = bi.col_pfirst(c), p1 = p0 + bi.col_npatches(c);
    for (int k = p0; k < p1; ++k) {
      NPDemandPatch s{};
      s.psnsun = bi.psnsun(k);
      s.psnsha = bi.psnsha(k);
      s.laisun = bi.laisun(k);
      s.laisha = bi.laisha(k);
      s.leafc = v.cs.base.leaf(k);
      s.xsmrpool = v.cs.xsmrpool(k);
      s.leaf_mr = v.cf.leaf_mr(k);
      s.froot_mr = v.cf.froot_mr(k);
      s.livestem_mr = v.cf.livestem_mr(k);
      s.livecroot_mr = v.cf.livecroot_mr(k);
      s.grain_mr = crop_on ? cr.cf.grain_mr(k) : 0.0;
      s.annsum_npp = v.cf.annsum_npp(k);
      s.retransn = v.ns.nutrient.retrans(k);
      s.retransp = v.ps.nutrient.retrans(k);
      s.annsum_potential_gpp = v.cnstate.annsum_potential_gpp(k);
      s.annmax_retransn = v.cnstate.annmax_retransn(k);
      s.annmax_retransp = v.cnstate.annmax_retransp(k);
      s.tempsum_potential_gpp = v.cnstate.tempsum_potential_gpp(k);
      s.tempmax_retransn = v.cnstate.tempmax_retransn(k);
      s.tempmax_retransp = v.cnstate.tempmax_retransp(k);
      s.xsmrpool_recover = v.cf.xsmrpool_recover(k);
      s.cpool_to_xsmrpool = v.cf.cpool_to_xsmrpool(k);
      const bool iscft = crop_on && crop_pft(bi.itype(k)).iscft == 1.0;
      CropAllocPatch a{};
      if (iscft) {
        a.croplive = cr.croplive(k) != 0;
        a.peaklai = v.cnstate.peaklai(k);
        a.hui = cr.gddplant(k);
        a.leafout = cr.gddtsoi(k);
        a.huileaf = cr.huileaf(k);
        a.huigrain = cr.huigrain(k);
        a.gddmaturity = cr.gddmaturity(k);
        a.vf = cr.vf(k);
        a.cphase = cr.cphase(k);
        a.leafc = v.cs.base.leaf(k);
        a.livestemc = v.cs.base.livestem(k);
        a.frootc = v.cs.base.froot(k);
        a.onset_gdd = v.cnstate.onset_gdd(k);
        a.nyrs_crop_active = cr.nyrs_crop_active(k);
        a.aleafi = cr.aleafi(k);
        a.astemi = cr.astemi(k);
        a.aleaf = cr.aleaf(k);
        a.astem = cr.astem(k);
        a.aroot = cr.aroot(k);
        a.arepr = cr.arepr(k);
        a.grain_flag = cr.grain_flag(k);
        a.leafn_to_retransn = v.nf.nutrient.leaf_to_retrans(k);
        a.livestemn_to_retransn = v.nf.nutrient.livestem_to_retrans(k);
        a.frootn_to_retransn = cr.nf.nutrient.froot_to_retrans(k);
      }
      TotalNPDemandPatch(pft(bi.itype(k)), dayscrecover, dt, s, iscft, crop_pft(bi.itype(k)), a);
      if (iscft) {
        cr.aleafi(k) = a.aleafi;
        cr.astemi(k) = a.astemi;
        cr.aleaf(k) = a.aleaf;
        cr.astem(k) = a.astem;
        cr.aroot(k) = a.aroot;
        cr.arepr(k) = a.arepr;
        cr.grain_flag(k) = a.grain_flag;
        v.nf.nutrient.leaf_to_retrans(k) = a.leafn_to_retransn;
        v.nf.nutrient.livestem_to_retrans(k) = a.livestemn_to_retransn;
        cr.nf.nutrient.froot_to_retrans(k) = a.frootn_to_retransn;
      }
      v.cnstate.tempsum_potential_gpp(k) = s.tempsum_potential_gpp;
      v.cnstate.tempmax_retransn(k) = s.tempmax_retransn;
      v.cnstate.tempmax_retransp(k) = s.tempmax_retransp;
      v.cf.xsmrpool_recover(k) = s.xsmrpool_recover;
      v.cf.cpool_to_xsmrpool(k) = s.cpool_to_xsmrpool;
      v.cf.psnsun_to_cpool(k) = s.psnsun_to_cpool;
      v.cf.psnshade_to_cpool(k) = s.psnshade_to_cpool;
      v.cf.gpp_before_downreg(k) = s.gpp;
      v.ns.benefit_pgpp_pleafc(k) = s.benefit_pgpp_pleafc;
      v.cf.availc(k) = s.availc;
      v.cf.leaf_curmr(k) = s.leaf_curmr;
      v.cf.leaf_xsmr(k) = s.leaf_xsmr;
      v.cf.froot_curmr(k) = s.froot_curmr;
      v.cf.froot_xsmr(k) = s.froot_xsmr;
      v.cf.livestem_curmr(k) = s.livestem_curmr;
      v.cf.livestem_xsmr(k) = s.livestem_xsmr;
      v.cf.livecroot_curmr(k) = s.livecroot_curmr;
      v.cf.livecroot_xsmr(k) = s.livecroot_xsmr;
      if (crop_on) {
        cr.cf.grain_curmr(k) = s.grain_curmr;
        cr.cf.grain_xsmr(k) = s.grain_xsmr;
      }
      v.cnstate.c_allometry(k) = s.c_allometry;
      v.cnstate.n_allometry(k) = s.n_allometry;
      v.cnstate.p_allometry(k) = s.p_allometry;
      v.nf.nutrient.plant_demand(k) = s.plant_ndemand;
      v.pf.nutrient.plant_demand(k) = s.plant_pdemand;
      v.nf.nutrient.avail_retrans(k) = s.avail_retransn;
      v.pf.nutrient.avail_retrans(k) = s.avail_retransp;
      v.nf.nutrient.retrans_to_pool(k) = s.retransn_to_npool;
      v.pf.nutrient.retrans_to_pool(k) = s.retransp_to_ppool;
      if (bi.wtcol(k) > 0.0) {  // ELM: subgridAveMod :: p2c_1d_filter
        ncol = ncol + s.plant_ndemand * bi.wtcol(k);
        pcol = pcol + s.plant_pdemand * bi.wtcol(k);
      }
    }
    col_ndemand(c) = ncol;
    col_pdemand(c) = pcol;
  });
}

// --------------------------------------------------------------- group (c)

void SoilLittDecompAllocPotential(BgcColumnData &col, SoilLittDecompAllocData &loc,
                                  const BgcParams &p) {
  CheckDims(col);
  const BgcColumnData v = col;
  const SoilLittDecompAllocData l = loc;
  const DecompCascadeCon con = p.con;
  const int nlev = col.dims.nlevdecomp;
  Kokkos::parallel_for("SoilLittDecompAllocPotential", NumColumns(col), KOKKOS_LAMBDA(int c) {
    double cpl[MAXLEV * NP], npl[MAXLEV * NP], ppl[MAXLEV * NP], dk[MAXLEV * NP];
    double rf[MAXLEV * NT], pf[MAXLEV * NT];
    double pmnf[MAXLEV * NT], pmpf[MAXLEV * NT], loss[MAXLEV * NT], cn[MAXLEV * NP],
        cp[MAXLEV * NP], pimm[MAXLEV], pimmp[MAXLEV], gn[MAXLEV], gp[MAXLEV], phr[MAXLEV];
    GetLevK(v.cs.base.decomp_pools_vr, c, nlev, NP, cpl);
    GetLevK(v.ns.base.decomp_pools_vr, c, nlev, NP, npl);
    GetLevK(v.ps.base.decomp_pools_vr, c, nlev, NP, ppl);
    for (int j = 0; j < nlev; ++j)
      for (int q = 0; q < NP; ++q) dk[j * NP + q] = v.cf.decomp_k(c, j, q);
    GetLevK(v.cnstate.rf_decomp_cascade, c, nlev, NT, rf);
    GetLevK(v.cnstate.pathfrac_decomp_cascade, c, nlev, NT, pf);
    SoilLittDecompAllocPotentialColumn(con, nlev, cpl, npl, ppl, dk, rf, pf, pmnf, pmpf, loss, cn,
                                       cp, pimm, pimmp, gn, gp, phr);
    PutLevK(v.nf.nutrient.pmf_decomp_cascade, c, nlev, NT, pmnf);
    PutLevK(v.pf.nutrient.pmf_decomp_cascade, c, nlev, NT, pmpf);
    PutLevK(l.p_decomp_cpool_loss, c, nlev, NT, loss);
    PutLevK(l.cn_decomp_pools, c, nlev, NP, cn);
    PutLevK(l.cp_decomp_pools, c, nlev, NP, cp);
    PutLev(v.nf.nutrient.potential_immob_vr, c, nlev, pimm);
    PutLev(v.pf.nutrient.potential_immob_vr, c, nlev, pimmp);
    PutLev(v.nf.nutrient.gross_min_vr, c, nlev, gn);
    PutLev(v.pf.nutrient.gross_min_vr, c, nlev, gp);
    PutLev(v.cf.phr_vr, c, nlev, phr);
  });
}

void NitrifDenitrif(BgcColumnData &col, const BgcInputs &in, const BgcParams &p) {
  CheckDims(col);
  const BgcColumnData v = col;
  const BgcInputs bi = in;
  const NitrifDenitrifParams np = p.nitr;
  const auto dzsoi = p.dzsoi_decomp;
  const int nlev = col.dims.nlevdecomp;
  Kokkos::parallel_for("NitrifDenitrif", NumColumns(col), KOKKOS_LAMBDA(int c) {
    double watsat[MAXLEV], bd[MAXLEV], watfc[MAXLEV], bsw[MAXLEV], cellorg[MAXLEV],
        sucsat[MAXLEV], soilpsi[MAXLEV], vol[MAXLEV], liq[MAXLEV], tsoi[MAXLEV], o2du[MAXLEV],
        co2u[MAXLEV], o2ds[MAXLEV], co2s[MAXLEV], phr[MAXLEV], wsc[MAXLEV], tsc[MAXLEV],
        nh4[MAXLEV], no3[MAXLEV];
    GetLev(bi.watsat, c, nlev, watsat);
    GetLev(bi.bd, c, nlev, bd);
    GetLev(bi.watfc, c, nlev, watfc);
    GetLev(bi.bsw, c, nlev, bsw);
    GetLev(bi.cellorg, c, nlev, cellorg);
    GetLev(bi.sucsat, c, nlev, sucsat);
    GetLev(bi.soilpsi, c, nlev, soilpsi);
    GetLev(bi.h2osoi_vol, c, nlev, vol);
    GetLev(bi.h2osoi_liq, c, nlev, liq);
    GetLev(bi.t_soisno, c, nlev, tsoi);
    GetLev(bi.o2_decomp_depth_unsat, c, nlev, o2du);
    GetLev(bi.conc_o2_unsat, c, nlev, co2u);
    GetLev(bi.o2_decomp_depth_sat, c, nlev, o2ds);
    GetLev(bi.conc_o2_sat, c, nlev, co2s);
    GetLev(v.cf.phr_vr, c, nlev, phr);
    GetLev(v.cf.w_scalar, c, nlev, wsc);
    GetLev(v.cf.t_scalar, c, nlev, tsc);
    GetLev(v.ns.smin_nh4_vr, c, nlev, nh4);
    GetLev(v.ns.smin_no3_vr, c, nlev, no3);
    // col_pp%dz: on soil columns it is dzsoi (initVertical), which equals
    // dzsoi_decomp on the decomposing layers.
    NitrifDenitrifIn nin{watsat, bd, watfc, bsw, cellorg, sucsat, soilpsi, vol, liq, tsoi,
                         dzsoi.data(), o2du, co2u, o2ds, co2s, phr, wsc, tsc, nh4, no3,
                         bi.finundated(c)};
    double o[20][MAXLEV];
    NitrifDenitrifOut no{o[0],  o[1],  o[2],  o[3],  o[4],  o[5],  o[6],  o[7],  o[8],  o[9],
                         o[10], o[11], o[12], o[13], o[14], o[15], o[16], o[17], o[18], o[19]};
    NitrifDenitrifColumn(np, nlev, nin, no);
    const ColNitrogenFlux &nf = v.nf;
    PutLev(nf.r_psi, c, nlev, o[0]);
    PutLev(nf.anaerobic_frac, c, nlev, o[1]);
    PutLev(nf.smin_no3_massdens_vr, c, nlev, o[2]);
    PutLev(nf.k_nitr_t_vr, c, nlev, o[3]);
    PutLev(nf.k_nitr_ph_vr, c, nlev, o[4]);
    PutLev(nf.k_nitr_h2o_vr, c, nlev, o[5]);
    PutLev(nf.k_nitr_vr, c, nlev, o[6]);
    PutLev(nf.wfps_vr, c, nlev, o[7]);
    PutLev(nf.fmax_denit_carbonsubstrate_vr, c, nlev, o[8]);
    PutLev(nf.fmax_denit_nitrate_vr, c, nlev, o[9]);
    PutLev(nf.f_denit_base_vr, c, nlev, o[10]);
    PutLev(nf.diffus, c, nlev, o[11]);
    PutLev(nf.ratio_k1, c, nlev, o[12]);
    PutLev(nf.ratio_no3_co2, c, nlev, o[13]);
    PutLev(nf.soil_co2_prod, c, nlev, o[14]);
    PutLev(nf.fr_WFPS, c, nlev, o[15]);
    PutLev(nf.soil_bulkdensity, c, nlev, o[16]);
    PutLev(nf.pot_f_nit_vr, c, nlev, o[17]);
    PutLev(nf.pot_f_denit_vr, c, nlev, o[18]);
    PutLev(nf.n2_n2o_ratio_denit_vr, c, nlev, o[19]);
  });
}

void Allocation2ResolveNPLimit(BgcColumnData &col, const BgcParams &p, const BgcClock &clk) {
  CheckDims(col);
  const BgcColumnData v = col;
  const Alloc2Params ap = p.alloc2;
  const auto dzsoi = p.dzsoi_decomp;
  const double dt = clk.dt;
  const int nlev = col.dims.nlevdecomp;
  Kokkos::parallel_for("Allocation2ResolveNPLimit", NumColumns(col), KOKKOS_LAMBDA(int c) {
    const ColNitrogenFlux &nf = v.nf;
    const ColPhosphorusFlux &pf = v.pf;
    double nh4[MAXLEV], no3[MAXLEV], solp[MAXLEV], nfix[MAXLEV], pimm[MAXLEV], pimmp[MAXLEV],
        fnit[MAXLEV], fdenit[MAXLEV], n2n2o[MAXLEV], pmnf[MAXLEV * NT], pmpf[MAXLEV * NT];
    GetLev(v.ns.smin_nh4_vr, c, nlev, nh4);
    GetLev(v.ns.smin_no3_vr, c, nlev, no3);
    GetLev(v.ps.solutionp_vr, c, nlev, solp);
    GetLev(v.cnstate.nfixation_prof, c, nlev, nfix);
    GetLev(nf.nutrient.potential_immob_vr, c, nlev, pimm);
    GetLev(pf.nutrient.potential_immob_vr, c, nlev, pimmp);
    GetLev(nf.pot_f_nit_vr, c, nlev, fnit);
    GetLev(nf.pot_f_denit_vr, c, nlev, fdenit);
    GetLev(nf.n2_n2o_ratio_denit_vr, c, nlev, n2n2o);
    GetLevK(nf.nutrient.pmf_decomp_cascade, c, nlev, NT, pmnf);
    GetLevK(pf.nutrient.pmf_decomp_cascade, c, nlev, NT, pmpf);
    Alloc2In ain{dt, dzsoi.data(), nf.nutrient.plant_demand(c), pf.nutrient.plant_demand(c), nh4,
                 no3, solp, nfix, pimm, pimmp, fnit, fdenit, n2n2o, pmnf, pmpf};
    double lay[17][MAXLEV];
    Alloc2Out o{};
    o.col_plant_ndemand_vr = lay[0];
    o.col_plant_pdemand_vr = lay[1];
    o.actual_immob_nh4_vr = lay[2];
    o.actual_immob_no3_vr = lay[3];
    o.smin_nh4_to_plant_vr = lay[4];
    o.smin_no3_to_plant_vr = lay[5];
    o.f_nit_vr = lay[6];
    o.f_denit_vr = lay[7];
    o.f_n2o_nit_vr = lay[8];
    o.f_n2o_denit_vr = lay[9];
    o.supplement_to_sminn_vr = lay[10];
    o.sminn_to_plant_vr = lay[11];
    o.actual_immob_vr = lay[12];
    o.fpi_vr = lay[13];
    o.fpi_p_vr = lay[14];
    o.actual_immob_p_vr = lay[15];
    o.sminp_to_plant_vr = lay[16];
    Allocation2ResolveNPLimitColumn(ap, nlev, NT, ain, o);
    PutLev(nf.nutrient.col_plant_demand_vr, c, nlev, lay[0]);
    PutLev(pf.nutrient.col_plant_demand_vr, c, nlev, lay[1]);
    PutLev(nf.actual_immob_nh4_vr, c, nlev, lay[2]);
    PutLev(nf.actual_immob_no3_vr, c, nlev, lay[3]);
    PutLev(nf.smin_nh4_to_plant_vr, c, nlev, lay[4]);
    PutLev(nf.smin_no3_to_plant_vr, c, nlev, lay[5]);
    PutLev(nf.f_nit_vr, c, nlev, lay[6]);
    PutLev(nf.f_denit_vr, c, nlev, lay[7]);
    PutLev(nf.f_n2o_nit_vr, c, nlev, lay[8]);
    PutLev(nf.f_n2o_denit_vr, c, nlev, lay[9]);
    PutLev(nf.nutrient.supplement_to_smin_vr, c, nlev, lay[10]);
    PutLev(nf.nutrient.smin_to_plant_vr, c, nlev, lay[11]);
    PutLev(nf.nutrient.actual_immob_vr, c, nlev, lay[12]);
    PutLev(v.cnstate.fpi_vr, c, nlev, lay[13]);
    PutLev(v.cnstate.fpi_p_vr, c, nlev, lay[14]);
    PutLev(pf.nutrient.actual_immob_vr, c, nlev, lay[15]);
    PutLev(pf.nutrient.smin_to_plant_vr, c, nlev, lay[16]);
    nf.nutrient.smin_to_plant(c) = o.sminn_to_plant;
    pf.nutrient.smin_to_plant(c) = o.sminp_to_plant;
    nf.nutrient.actual_immob(c) = o.actual_immob;
    nf.nutrient.potential_immob(c) = o.potential_immob;
    nf.actual_immob_no3(c) = o.actual_immob_no3;
    nf.actual_immob_nh4(c) = o.actual_immob_nh4;
    pf.nutrient.actual_immob(c) = o.actual_immob_p;
    pf.nutrient.potential_immob(c) = o.potential_immob_p;
    v.cnstate.fpg(c) = o.fpg;
    v.cnstate.fpi(c) = o.fpi;
    v.cnstate.fpg_p(c) = o.fpg_p;
    v.cnstate.fpi_p(c) = o.fpi_p;
  });
}

void SoilLittDecompAllocActual(BgcColumnData &col, SoilLittDecompAllocData &loc,
                               const BgcParams &p) {
  CheckDims(col);
  const BgcColumnData v = col;
  const SoilLittDecompAllocData l = loc;
  const DecompCascadeCon con = p.con;
  const int nlev = col.dims.nlevdecomp;
  Kokkos::parallel_for("SoilLittDecompAllocActual", NumColumns(col), KOKKOS_LAMBDA(int c) {
    double cpl[MAXLEV * NP], npl[MAXLEV * NP], ppl[MAXLEV * NP], rf[MAXLEV * NT],
        cn[MAXLEV * NP], cp[MAXLEV * NP], fpi[MAXLEV], fpip[MAXLEV], phr[MAXLEV], wsc[MAXLEV];
    double loss[MAXLEV * NT], pmnf[MAXLEV * NT], pmpf[MAXLEV * NT], hr[MAXLEV * NT],
        ctr[MAXLEV * NT], ntr[MAXLEV * NT], ptr[MAXLEV * NT], smn[MAXLEV * NT], smp[MAXLEV * NT];
    double netn[MAXLEV], netp[MAXLEV], gn[MAXLEV], gp[MAXLEV], fphr[MAXLEV];
    GetLevK(v.cs.base.decomp_pools_vr, c, nlev, NP, cpl);
    GetLevK(v.ns.base.decomp_pools_vr, c, nlev, NP, npl);
    GetLevK(v.ps.base.decomp_pools_vr, c, nlev, NP, ppl);
    GetLevK(v.cnstate.rf_decomp_cascade, c, nlev, NT, rf);
    GetLevK(l.cn_decomp_pools, c, nlev, NP, cn);
    GetLevK(l.cp_decomp_pools, c, nlev, NP, cp);
    GetLev(v.cnstate.fpi_vr, c, nlev, fpi);
    GetLev(v.cnstate.fpi_p_vr, c, nlev, fpip);
    GetLev(v.cf.phr_vr, c, nlev, phr);
    GetLev(v.cf.w_scalar, c, nlev, wsc);
    GetLevK(l.p_decomp_cpool_loss, c, nlev, NT, loss);
    GetLevK(v.nf.nutrient.pmf_decomp_cascade, c, nlev, NT, pmnf);
    GetLevK(v.pf.nutrient.pmf_decomp_cascade, c, nlev, NT, pmpf);
    GetLev(v.nf.nutrient.net_min_vr, c, nlev, netn);
    GetLev(v.pf.nutrient.net_min_vr, c, nlev, netp);
    SoilLittDecompAllocActualColumn(con, nlev, cpl, npl, ppl, rf, cn, cp, fpi, fpip, phr, wsc,
                                    loss, pmnf, pmpf, hr, ctr, ntr, ptr, smn, smp, netn, netp, gn,
                                    gp, fphr);
    PutLevK(l.p_decomp_cpool_loss, c, nlev, NT, loss);
    PutLevK(v.nf.nutrient.pmf_decomp_cascade, c, nlev, NT, pmnf);
    PutLevK(v.pf.nutrient.pmf_decomp_cascade, c, nlev, NT, pmpf);
    PutLevK(v.cf.decomp_cascade_hr_vr, c, nlev, NT, hr);
    PutLevK(v.cf.base.decomp_cascade_transfer_vr, c, nlev, NT, ctr);
    PutLevK(v.nf.base.decomp_cascade_transfer_vr, c, nlev, NT, ntr);
    PutLevK(v.pf.base.decomp_cascade_transfer_vr, c, nlev, NT, ptr);
    PutLevK(v.nf.nutrient.decomp_cascade_smin_flux_vr, c, nlev, NT, smn);
    PutLevK(v.pf.nutrient.decomp_cascade_smin_flux_vr, c, nlev, NT, smp);
    PutLev(v.nf.nutrient.net_min_vr, c, nlev, netn);
    PutLev(v.pf.nutrient.net_min_vr, c, nlev, netp);
    PutLev(v.nf.nutrient.gross_min_vr, c, nlev, gn);
    PutLev(v.pf.nutrient.gross_min_vr, c, nlev, gp);
    PutLev(v.cf.fphr, c, nlev, fphr);
  });
}

void SoilLittDecompAlloc(BgcColumnData &col, SoilLittDecompAllocData &loc, const BgcInputs &in,
                         const BgcParams &p, const BgcClock &clk) {
  SoilLittDecompAllocPotential(col, loc, p);
  NitrifDenitrif(col, in, p);
  Allocation2ResolveNPLimit(col, p, clk);
  SoilLittDecompAllocActual(col, loc, p);
}

void PlantCNPAllocRD(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in,
                     const BgcParams &p, const CropBgcRef &crop) {
  CheckDims(col);
  const bool crop_on = crop.on;
  const CropPatchData cr = crop.patch;
  auto crop_pft = p.crop_pft;
  const BgcPatchData v = pat;
  const BgcColumnData w = col;
  const BgcInputs bi = in;
  const auto pft = p.pft;
  const int nlev = col.dims.nlevdecomp;
  Kokkos::parallel_for("PlantCNPAllocRD", NumColumns(col), KOKKOS_LAMBDA(int c) {
    const double fpg = w.cnstate.fpg(c), fpg_p = w.cnstate.fpg_p(c);
    double nup = 0.0, pup = 0.0, n_new = 0.0, p_new = 0.0;
    const int p0 = bi.col_pfirst(c), p1 = p0 + bi.col_npatches(c);
    for (int k = p0; k < p1; ++k) {
      const int ivt = bi.itype(k);
      const VegElementFlux &cb = v.cf.base, &nb = v.nf.base, &pb = v.pf.base;
      DistributeNPatch s{};
      s.annsum_npp = v.cf.annsum_npp(k);
      s.plant_ndemand = v.nf.nutrient.plant_demand(k);
      s.plant_pdemand = v.pf.nutrient.plant_demand(k);
      s.fpg = fpg;
      s.fpg_p = fpg_p;
      s.c_allometry = v.cnstate.c_allometry(k);
      s.n_allometry = v.cnstate.n_allometry(k);
      s.p_allometry = v.cnstate.p_allometry(k);
      s.npool = v.ns.base.pool(k);
      s.ppool = v.ps.base.pool(k);
      s.availc = v.cf.availc(k);
      s.gpp = v.cf.gpp_before_downreg(k);
      // In/out, and the outputs a PFT may leave unwritten (woody fluxes of
      // a non-woody PFT, downreg where gpp <= 0) keep their values.
      s.retransn_to_npool = v.nf.nutrient.retrans_to_pool(k);
      s.retransp_to_ppool = v.pf.nutrient.retrans_to_pool(k);
      s.psnsun_to_cpool = v.cf.psnsun_to_cpool(k);
      s.psnshade_to_cpool = v.cf.psnshade_to_cpool(k);
      s.downreg = v.cnstate.downreg(k);
      s.sminn_to_npool = v.nf.nutrient.smin_to_pool(k);
      s.sminp_to_ppool = v.pf.nutrient.smin_to_pool(k);
      s.plant_nalloc = nb.plant_alloc(k);
      s.plant_palloc = pb.plant_alloc(k);
      s.plant_calloc = cb.plant_alloc(k);
      s.excess_cflux = v.cf.excess_cflux(k);
      s.cpool_to_gresp_storage = v.cf.cpool_to_gresp_storage(k);
      s.cpool_to_leafc = cb.pool_to_leaf(k);
      s.cpool_to_leafc_storage = cb.pool_to_leaf_storage(k);
      s.cpool_to_frootc = cb.pool_to_froot(k);
      s.cpool_to_frootc_storage = cb.pool_to_froot_storage(k);
      s.cpool_to_livestemc = cb.pool_to_livestem(k);
      s.cpool_to_livestemc_storage = cb.pool_to_livestem_storage(k);
      s.cpool_to_deadstemc = cb.pool_to_deadstem(k);
      s.cpool_to_deadstemc_storage = cb.pool_to_deadstem_storage(k);
      s.cpool_to_livecrootc = cb.pool_to_livecroot(k);
      s.cpool_to_livecrootc_storage = cb.pool_to_livecroot_storage(k);
      s.cpool_to_deadcrootc = cb.pool_to_deadcroot(k);
      s.cpool_to_deadcrootc_storage = cb.pool_to_deadcroot_storage(k);
      s.npool_to_leafn = nb.pool_to_leaf(k);
      s.npool_to_leafn_storage = nb.pool_to_leaf_storage(k);
      s.npool_to_frootn = nb.pool_to_froot(k);
      s.npool_to_frootn_storage = nb.pool_to_froot_storage(k);
      s.npool_to_livestemn = nb.pool_to_livestem(k);
      s.npool_to_livestemn_storage = nb.pool_to_livestem_storage(k);
      s.npool_to_deadstemn = nb.pool_to_deadstem(k);
      s.npool_to_deadstemn_storage = nb.pool_to_deadstem_storage(k);
      s.npool_to_livecrootn = nb.pool_to_livecroot(k);
      s.npool_to_livecrootn_storage = nb.pool_to_livecroot_storage(k);
      s.npool_to_deadcrootn = nb.pool_to_deadcroot(k);
      s.npool_to_deadcrootn_storage = nb.pool_to_deadcroot_storage(k);
      s.ppool_to_leafp = pb.pool_to_leaf(k);
      s.ppool_to_leafp_storage = pb.pool_to_leaf_storage(k);
      s.ppool_to_frootp = pb.pool_to_froot(k);
      s.ppool_to_frootp_storage = pb.pool_to_froot_storage(k);
      s.ppool_to_livestemp = pb.pool_to_livestem(k);
      s.ppool_to_livestemp_storage = pb.pool_to_livestem_storage(k);
      s.ppool_to_deadstemp = pb.pool_to_deadstem(k);
      s.ppool_to_deadstemp_storage = pb.pool_to_deadstem_storage(k);
      s.ppool_to_livecrootp = pb.pool_to_livecroot(k);
      s.ppool_to_livecrootp_storage = pb.pool_to_livecroot_storage(k);
      s.ppool_to_deadcrootp = pb.pool_to_deadcroot(k);
      s.ppool_to_deadcrootp_storage = pb.pool_to_deadcroot_storage(k);
      // PlantCNPAlloc_RD's column uptake, before DistributeN_RD (itype != noveg).
      if (ivt != 0) {
        nup = nup + s.plant_ndemand * fpg * bi.wtcol(k);
        pup = pup + s.plant_pdemand * fpg_p * bi.wtcol(k);
      }
      const bool iscft = crop_on && crop_pft(ivt).iscft == 1.0;
      CropAllocPatch a{};
      if (iscft) {
        a.croplive = cr.croplive(k) != 0;
        a.aleaf = cr.aleaf(k);
        a.astem = cr.astem(k);
        a.aroot = cr.aroot(k);
        a.arepr = cr.arepr(k);
      }
      DistributeNRDPatch(pft(ivt), s, iscft, crop_pft(ivt), a);
      if (iscft) {
        cr.cf.base.pool_to_grain(k) = a.cpool_to_grainc;
        cr.cf.base.pool_to_grain_storage(k) = a.cpool_to_grainc_storage;
        cr.nf.base.pool_to_grain(k) = a.npool_to_grainn;
        cr.nf.base.pool_to_grain_storage(k) = a.npool_to_grainn_storage;
        cr.pf.base.pool_to_grain(k) = a.ppool_to_grainp;
        cr.pf.base.pool_to_grain_storage(k) = a.ppool_to_grainp_storage;
      }
      if (bi.wtcol(k) > 0.0) {  // ELM: subgridAveMod :: p2c_1d_filter
        n_new = n_new + s.sminn_to_npool * bi.wtcol(k);
        p_new = p_new + s.sminp_to_ppool * bi.wtcol(k);
      }
      v.nf.nutrient.retrans_to_pool(k) = s.retransn_to_npool;
      v.pf.nutrient.retrans_to_pool(k) = s.retransp_to_ppool;
      v.cf.psnsun_to_cpool(k) = s.psnsun_to_cpool;
      v.cf.psnshade_to_cpool(k) = s.psnshade_to_cpool;
      v.cnstate.downreg(k) = s.downreg;
      v.nf.nutrient.smin_to_pool(k) = s.sminn_to_npool;
      v.pf.nutrient.smin_to_pool(k) = s.sminp_to_ppool;
      nb.plant_alloc(k) = s.plant_nalloc;
      pb.plant_alloc(k) = s.plant_palloc;
      cb.plant_alloc(k) = s.plant_calloc;
      v.cf.excess_cflux(k) = s.excess_cflux;
      v.cf.cpool_to_gresp_storage(k) = s.cpool_to_gresp_storage;
      cb.pool_to_leaf(k) = s.cpool_to_leafc;
      cb.pool_to_leaf_storage(k) = s.cpool_to_leafc_storage;
      cb.pool_to_froot(k) = s.cpool_to_frootc;
      cb.pool_to_froot_storage(k) = s.cpool_to_frootc_storage;
      cb.pool_to_livestem(k) = s.cpool_to_livestemc;
      cb.pool_to_livestem_storage(k) = s.cpool_to_livestemc_storage;
      cb.pool_to_deadstem(k) = s.cpool_to_deadstemc;
      cb.pool_to_deadstem_storage(k) = s.cpool_to_deadstemc_storage;
      cb.pool_to_livecroot(k) = s.cpool_to_livecrootc;
      cb.pool_to_livecroot_storage(k) = s.cpool_to_livecrootc_storage;
      cb.pool_to_deadcroot(k) = s.cpool_to_deadcrootc;
      cb.pool_to_deadcroot_storage(k) = s.cpool_to_deadcrootc_storage;
      nb.pool_to_leaf(k) = s.npool_to_leafn;
      nb.pool_to_leaf_storage(k) = s.npool_to_leafn_storage;
      nb.pool_to_froot(k) = s.npool_to_frootn;
      nb.pool_to_froot_storage(k) = s.npool_to_frootn_storage;
      nb.pool_to_livestem(k) = s.npool_to_livestemn;
      nb.pool_to_livestem_storage(k) = s.npool_to_livestemn_storage;
      nb.pool_to_deadstem(k) = s.npool_to_deadstemn;
      nb.pool_to_deadstem_storage(k) = s.npool_to_deadstemn_storage;
      nb.pool_to_livecroot(k) = s.npool_to_livecrootn;
      nb.pool_to_livecroot_storage(k) = s.npool_to_livecrootn_storage;
      nb.pool_to_deadcroot(k) = s.npool_to_deadcrootn;
      nb.pool_to_deadcroot_storage(k) = s.npool_to_deadcrootn_storage;
      pb.pool_to_leaf(k) = s.ppool_to_leafp;
      pb.pool_to_leaf_storage(k) = s.ppool_to_leafp_storage;
      pb.pool_to_froot(k) = s.ppool_to_frootp;
      pb.pool_to_froot_storage(k) = s.ppool_to_frootp_storage;
      pb.pool_to_livestem(k) = s.ppool_to_livestemp;
      pb.pool_to_livestem_storage(k) = s.ppool_to_livestemp_storage;
      pb.pool_to_deadstem(k) = s.ppool_to_deadstemp;
      pb.pool_to_deadstem_storage(k) = s.ppool_to_deadstemp_storage;
      pb.pool_to_livecroot(k) = s.ppool_to_livecrootp;
      pb.pool_to_livecroot_storage(k) = s.ppool_to_livecrootp_storage;
      pb.pool_to_deadcroot(k) = s.ppool_to_deadcrootp;
      pb.pool_to_deadcroot_storage(k) = s.ppool_to_deadcrootp_storage;
    }
    w.nf.nutrient.plant_uptake_flux(c) = nup;
    w.pf.nutrient.plant_uptake_flux(c) = pup;
    double ns[MAXLEV], nh4[MAXLEV], no3[MAXLEV], ps[MAXLEV];
    GetLev(w.nf.nutrient.smin_to_plant_vr, c, nlev, ns);
    GetLev(w.nf.smin_nh4_to_plant_vr, c, nlev, nh4);
    GetLev(w.nf.smin_no3_to_plant_vr, c, nlev, no3);
    GetLev(w.pf.nutrient.smin_to_plant_vr, c, nlev, ps);
    double nto = w.nf.nutrient.smin_to_plant(c), pto = w.pf.nutrient.smin_to_plant(c);
    PlantCNPAllocRDRescaleColumn(nlev, n_new, p_new, nto, pto, ns, nh4, no3, ps);
    w.nf.nutrient.smin_to_plant(c) = nto;
    w.pf.nutrient.smin_to_plant(c) = pto;
    PutLev(w.nf.nutrient.smin_to_plant_vr, c, nlev, ns);
    PutLev(w.nf.smin_nh4_to_plant_vr, c, nlev, nh4);
    PutLev(w.nf.smin_no3_to_plant_vr, c, nlev, no3);
    PutLev(w.pf.nutrient.smin_to_plant_vr, c, nlev, ps);
  });
}

void SoilLittDecompAlloc2Sums(BgcColumnData &col, const BgcParams &p) {
  CheckDims(col);
  const ColNutrientFlux n = col.nf.nutrient, q = col.pf.nutrient;
  const auto dzsoi = p.dzsoi_decomp;
  const int nlev = col.dims.nlevdecomp;
  Kokkos::parallel_for("SoilLittDecompAlloc2Sums", NumColumns(col), KOKKOS_LAMBDA(int c) {
    double netn[MAXLEV], gn[MAXLEV], netp[MAXLEV], gp[MAXLEV];
    GetLev(n.net_min_vr, c, nlev, netn);
    GetLev(n.gross_min_vr, c, nlev, gn);
    GetLev(q.net_min_vr, c, nlev, netp);
    GetLev(q.gross_min_vr, c, nlev, gp);
    double a, b, e, f;
    SoilLittDecompAlloc2SumsColumn(nlev, dzsoi.data(), netn, gn, netp, gp, a, b, e, f);
    n.net_min(c) = a;
    n.gross_min(c) = b;
    q.net_min(c) = e;
    q.gross_min(c) = f;
  });
}

void SoilLittDecompAlloc2(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in,
                          const BgcParams &p, const CropBgcRef &crop) {
  PlantCNPAllocRD(pat, col, in, p, crop);
  SoilLittDecompAlloc2Sums(col, p);
}

// --------------------------------------------------------------- group (d)

void Phenology(BgcPatchData &pat, const BgcInputs &in, const BgcParams &p, const BgcClock &clk,
               const CropBgcRef &crop) {
  auto pft = p.pft;
  auto phen_pft = p.phen_pft;
  auto crop_pft = p.crop_pft;
  auto itype = in.itype;
  auto pcol = in.patch_column;
  auto t_soisno = in.t_soisno;
  auto soilpsi = in.soilpsi;
  auto t_ref2m = in.t_ref2m;
  auto dayl = in.dayl;
  auto prev_dayl = in.prev_dayl;
  auto prec10 = in.prec10;
  const PhenologyParams ph = p.phen;
  const double dt = clk.dt, dayspyr = clk.dayspyr;
  const double fracday = dt / PHEN_SECSPDAY;     // ELM: PhenologyInit fracday = dt/secspday
  const double lwtop = ph.lwtop / 31536000.0;    // ELM: PhenologyInit lwtop
  const BgcPatchData P = pat;
  const BgcInputs I = in;
  const bool crop_on = crop.on, use_crop = p.use_crop;
  const CropPatchData cr = crop.patch;
  const int kmo = clk.month, kda = clk.day, mcsec = clk.secs, jday = clk.jday;
  const bool doalb = clk.doalb;
  // ELM runs each phenology routine over all patches before the next; a
  // patch's routines read only the patch (and its column/topounit inputs),
  // so per-patch fusion keeps ELM's results.
  Kokkos::parallel_for("Phenology", NumPatches(pat), KOKKOS_LAMBDA(int k) {
    const int c = pcol(k);
    const AllocPftParams &a = pft(itype(k));
    const PhenologyPftParams &pp = phen_pft(itype(k));
    const CropPftParams &cp = crop_pft(itype(k));
    const bool woody = a.woody >= 1.0;
    const bool pcrop = crop_on && cr.pcrop(k) != 0;
    const bool ppercrop = crop_on && cr.ppercrop(k) != 0;
    // ELM soil layer 3.
    const double t3 = t_soisno(c, 2), psi3 = soilpsi(c, 2);
    PhenologyClimatePatch(k, P.cnstate, t_ref2m(k), fracday, dayspyr);
    if (pcrop) PhenologyClimateCropPatch(k, cr, kmo, kda, mcsec);
    CNEvergreenPhenologyPatch(k, P.cnstate, pp, dayspyr);
    CNSeasonDecidPhenologyPatch(k, P, pp, woody, ph, t3, dayl(k), prev_dayl(k), dt, fracday);
    CNStressDecidPhenologyPatch(k, P, pp, woody, ph, t3, psi3, dayl(k), prec10(k), dt, fracday, dayspyr);
    if (pcrop) {
      CropPlantDatePatch(k, cr, cp, I.latdeg(c), kmo, kda, mcsec, dt, t_ref2m(k), I.forc_rain(c), I.forc_snow(c),
                         I.fsa(k), I.eflx_lwrad_net(k), I.eflx_soil_grnd(k), I.forc_pbot(c), I.forc_rh(c),
                         I.forc_wind(c));
      if (doalb)
        CropPhenologyPatch(k, cr, P, cp, a.leafcn, a.leafcp, pp.leaf_long, pp.froot_long, pp.lflitcn, I.latdeg(c),
                           jday, kmo, mcsec, dt, dayspyr, I.t10(k), t_ref2m(k), I.snow_depth(c), I.wf2(c),
                           I.forc_rain(c), /*fan_to_bgc_crop=*/false);
    }
    if (ppercrop && doalb)
      PerennialCropPhenologyPatch(k, cr, P, cp, a.leafcn, a.leafcp, pp.leaf_long, pp.froot_long, I.latdeg(c), jday, dt,
                                  dayspyr, fracday, I.t10(k), t3, /*fan_to_bgc_crop=*/false);
    CNOnsetGrowthPatch(k, P, woody, dt, use_crop && cp.percrop == 1.0);
    if (pcrop) CNCropHarvestPatch(k, cr, P, cp, dt);
    if (ppercrop) CNPerennialCropHarvestPatch(k, cr, P, cp, dt);
    if (crop_on && cp.iscft == 1.0)
      CNOffsetLitterfallCropPatch(k, cr, P, cp, dt);
    else
      CNOffsetLitterfallPatch(k, P, pp, a.leafcn, a.frootcn, a.leafcp, a.frootcp, dt);
    CNBackgroundLitterfallPatch(k, P, pp, a.leafcn, a.frootcn, a.leafcp, a.frootcp);
    CNLivewoodTurnoverPatch(k, P, woody, lwtop, a.livewdcn, a.deadwdcn, a.livewdcp, a.deadwdcp);
  });
  if (crop_on) CNCropHarvestPftToColumn(in, crop);
}

void GrowthResp(BgcPatchData &pat, const BgcInputs &in, const BgcParams &p, const CropBgcRef &crop) {
  const bool crop_on = crop.on;
  const CropCarbonFlux ccf = crop.patch.cf;
  auto crop_pft = p.crop_pft;
  auto pft = p.pft;
  auto itype = in.itype;
  const VegCarbonFlux cf = pat.cf;
  Kokkos::parallel_for("GrowthResp", NumPatches(pat), KOKKOS_LAMBDA(int k) {
    const AllocPftParams &a = pft(itype(k));
    GrowthRespPatch(k, cf, a.woody >= 1.0, a.grperc, a.grpnow, crop_on && crop_pft(itype(k)).iscft == 1.0, ccf);
  });
}

void VegCfSummaryRr(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in) {
  const VegCarbonFlux cf = pat.cf;
  Kokkos::parallel_for("veg_cf_summary_rr", NumPatches(pat), KOKKOS_LAMBDA(int k) { VegCfSummaryRrPatch(k, cf); });
  auto rr_col = col.cf.rr;
  auto rr = pat.cf.rr;
  auto pfirst = in.col_pfirst;
  auto npatch = in.col_npatches;
  auto wtcol = in.wtcol;
  // ELM: subgridAveMod :: p2c_1d_filter
  Kokkos::parallel_for("veg_cf_summary_rr_p2c", NumColumns(col), KOKKOS_LAMBDA(int c) {
    double sum_patch = 0.0;
    for (int k = pfirst(c); k < pfirst(c) + npatch(c); ++k)
      if (wtcol(k) > 0) sum_patch = sum_patch + rr(k) * wtcol(k);
    rr_col(c) = sum_patch;
  });
}

void CarbonStateUpdate0(BgcPatchData &pat, const BgcClock &clk) {
  const BgcPatchData P = pat;
  const double dt = clk.dt;
  Kokkos::parallel_for("CarbonStateUpdate0", NumPatches(pat), KOKKOS_LAMBDA(int k) { CarbonStateUpdate0Patch(k, P, dt); });
}

void CNLitterToColumn(const BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                      const CropBgcRef &crop) {
  auto phen_pft = p.phen_pft;
  auto itype = in.itype;
  auto pfirst = in.col_pfirst;
  auto npatch = in.col_npatches;
  auto wtcol = in.wtcol;
  const BgcPatchData P = pat;
  const BgcColumnData C = col;
  const int nlevdecomp = col.dims.nlevdecomp;
  const bool crop_on = crop.on;
  const CropPatchData cr = crop.patch;
  auto crop_pft = p.crop_pft;
  // ELM loops levels, then soil patches; per column that is patch order.
  Kokkos::parallel_for("CNLitterToColumn", NumColumns(col), KOKKOS_LAMBDA(int c) {
    for (int j = 0; j < nlevdecomp; ++j)
      for (int k = pfirst(c); k < pfirst(c) + npatch(c); ++k)
      {
        CNLitterToColumnPatch(c, j, k, P, C, phen_pft(itype(k)), wtcol(k));
        if (crop_on && crop_pft(itype(k)).iscft == 1.0) {
          // agroibis puts crop stem litter with the leaf litter (leaf_prof, lf_f*)
          const double lp = P.cnstate.leaf_prof(k, j);
          const PhenologyPftParams &pp = phen_pft(itype(k));
          StemLitterToColumnElement(c, j, k, pp, wtcol(k), lp, cr.cf.base, C.cf.base);
          StemLitterToColumnElement(c, j, k, pp, wtcol(k), lp, cr.nf.base, C.nf.base);
          StemLitterToColumnElement(c, j, k, pp, wtcol(k), lp, cr.pf.base, C.pf.base);
        }
      }
  });
}

void CarbonStateUpdate1(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                        const BgcClock &clk, const CropBgcRef &crop) {
  CheckDims(col);
  const BgcColumnData C = col;
  const DecompCascadeCon con = p.con;
  const int nlevdecomp = col.dims.nlevdecomp, ntrans = col.dims.ndecomp_cascade_transitions;
  const double dt = clk.dt;
  Kokkos::parallel_for("CarbonStateUpdate1Column", NumColumns(col),
                       KOKKOS_LAMBDA(int c) { CarbonStateUpdate1Column(c, C, con, nlevdecomp, ntrans, dt); });
  auto pft = p.pft;
  auto itype = in.itype;
  const BgcPatchData P = pat;
  const bool crop_on = crop.on;
  const CropPatchData cr = crop.patch;
  auto crop_pft = p.crop_pft;
  Kokkos::parallel_for("CarbonStateUpdate1Patch", NumPatches(pat), KOKKOS_LAMBDA(int k) {
    CarbonStateUpdate1Patch(k, P, pft(itype(k)).woody >= 1.0, dt, crop_on && crop_pft(itype(k)).iscft == 1.0, cr);
  });
}

void NitrogenStateUpdate1(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                          const BgcClock &clk, const CropBgcRef &crop) {
  CheckDims(col);
  const BgcColumnData C = col;
  const DecompCascadeCon con = p.con;
  const int nlevdecomp = col.dims.nlevdecomp, ntrans = col.dims.ndecomp_cascade_transitions;
  const double dt = clk.dt;
  const bool crop_on = crop.on;
  const CropColumnData cc = crop.column;
  Kokkos::parallel_for("NitrogenStateUpdate1Column", NumColumns(col),
                       KOKKOS_LAMBDA(int c) { NitrogenStateUpdate1Column(c, C, con, nlevdecomp, ntrans, dt, crop_on, cc); });
  auto pft = p.pft;
  auto itype = in.itype;
  const BgcPatchData P = pat;
  const CropPatchData cr = crop.patch;
  auto crop_pft = p.crop_pft;
  Kokkos::parallel_for("NitrogenStateUpdate1Patch", NumPatches(pat), KOKKOS_LAMBDA(int k) {
    NitrogenStateUpdate1Patch(k, P, pft(itype(k)).woody >= 1.0, dt, crop_on && crop_pft(itype(k)).iscft == 1.0, cr);
  });
}

void PhosphorusStateUpdate1(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                            const BgcClock &clk, const CropBgcRef &crop) {
  CheckDims(col);
  const BgcColumnData C = col;
  const DecompCascadeCon con = p.con;
  const int nlevdecomp = col.dims.nlevdecomp, ntrans = col.dims.ndecomp_cascade_transitions;
  const double dt = clk.dt;
  const bool crop_on = crop.on;
  const CropColumnData cc = crop.column;
  Kokkos::parallel_for("PhosphorusStateUpdate1Column", NumColumns(col),
                       KOKKOS_LAMBDA(int c) { PhosphorusStateUpdate1Column(c, C, con, nlevdecomp, ntrans, dt, crop_on, cc); });
  auto pft = p.pft;
  auto itype = in.itype;
  const BgcPatchData P = pat;
  const CropPatchData cr = crop.patch;
  auto crop_pft = p.crop_pft;
  Kokkos::parallel_for("PhosphorusStateUpdate1Patch", NumPatches(pat), KOKKOS_LAMBDA(int k) {
    PhosphorusStateUpdate1Patch(k, P, pft(itype(k)).woody >= 1.0, dt, crop_on && crop_pft(itype(k)).iscft == 1.0, cr);
  });
}

void EcosystemDynGroupD(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                        const BgcClock &clk, const CropBgcRef &crop) {
  Phenology(pat, in, p, clk, crop);
  GrowthResp(pat, in, p, crop);
  VegCfSummaryRr(pat, col, in);
  CarbonStateUpdate0(pat, clk);
  CNLitterToColumn(pat, col, in, p, crop);
  CarbonStateUpdate1(pat, col, in, p, clk, crop);
  NitrogenStateUpdate1(pat, col, in, p, clk, crop);
  PhosphorusStateUpdate1(pat, col, in, p, clk, crop);
}

// --------------------------------------------------------------- group (e)

void SoilLittVertTransp(BgcColumnData &col, const BgcInputs &in, const BgcParams &p, const BgcClock &clk) {
  CheckDims(col);
  const BgcColumnData C = col;
  const SoilLittVertTranspParams sp = p.svt;
  const DecompCascadeCon con = p.con;
  const DecompRateParamsCN dp = p.decomp;
  const int spinup_state = p.spinup_state, year = clk.year;
  const int n = col.dims.nlevdecomp, npools = col.dims.ndecomp_pools;
  const double dt = clk.dt;
  auto altmax = in.altmax;
  auto altmax_lastyear = in.altmax_lastyear;
  auto zsoi = p.zsoi;
  auto zisoi = p.zisoi;
  auto dzsoi_decomp = p.dzsoi_decomp;
  Kokkos::parallel_for("SoilLittVertTransp", NumColumns(col), KOKKOS_LAMBDA(int c) {
    SoilLittVertTranspCoefColumn(c, C.cnstate, sp, n, altmax(c), altmax_lastyear(c), zisoi);
    SoilLittVertTranspColumn(c, C.cs.base, C.cf.base, C.cnstate, con, dp.spinup_factor, spinup_state, year, n,
                             npools, dt, zsoi, zisoi, dzsoi_decomp);
    SoilLittVertTranspColumn(c, C.ns.base, C.nf.base, C.cnstate, con, dp.spinup_factor, spinup_state, year, n,
                             npools, dt, zsoi, zisoi, dzsoi_decomp);
    SoilLittVertTranspColumn(c, C.ps.base, C.pf.base, C.cnstate, con, dp.spinup_factor, spinup_state, year, n,
                             npools, dt, zsoi, zisoi, dzsoi_decomp);
  });
}

// --------------------------------------------------------------- group (f)

void GapMortality(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                  const BgcClock &clk, const CropBgcRef &crop) {
  const bool crop_on = crop.on;
  const CropPatchData cr = crop.patch;
  auto crop_pft = p.crop_pft;
  auto gapm_pft = p.gapm_pft;
  auto phen_pft = p.phen_pft;
  auto itype = in.itype;
  auto pcol = in.patch_column;
  auto isoilorder = in.isoilorder;
  auto pfirst = in.col_pfirst;
  auto npatch = in.col_npatches;
  auto wtcol = in.wtcol;
  const GapMortalityParams gp = p.gapm;
  const int spinup_state = p.spinup_state;
  const double dayspyr = clk.dayspyr;
  const BgcPatchData P = pat;
  const BgcColumnData C = col;
  Kokkos::parallel_for("mortality_rate_soilorder", NumPatches(pat), KOKKOS_LAMBDA(int k) {
    MortalityRateSoilorderPatch(k, P.cnstate, gapm_pft(itype(k)), gp, isoilorder(pcol(k)));
  });
  Kokkos::parallel_for("GapMortality", NumPatches(pat), KOKKOS_LAMBDA(int k) {
    const bool iscft = crop_on && crop_pft(itype(k)).iscft == 1.0;
    GapMortalityPatch(k, P, gp, spinup_state, dayspyr, iscft, iscft && cr.croplive(k) != 0);
  });
  const int nlevdecomp = col.dims.nlevdecomp;
  // ELM loops levels, then the column's patches in order.
  Kokkos::parallel_for("CNGapPftToColumn", NumColumns(col), KOKKOS_LAMBDA(int c) {
    for (int j = 0; j < nlevdecomp; ++j)
      for (int k = pfirst(c); k < pfirst(c) + npatch(c); ++k)
        CNGapPftToColumnPatch(c, j, k, P, C, phen_pft(itype(k)), wtcol(k));
  });
}

void StateUpdate2(BgcPatchData &pat, BgcColumnData &col, const BgcClock &clk, const BgcInputs &in,
                  const BgcParams &p, const CropBgcRef &crop) {
  const BgcPatchData P = pat;
  const BgcColumnData C = col;
  const int nlevdecomp = col.dims.nlevdecomp;
  const double dt = clk.dt;
  Kokkos::parallel_for("CarbonStateUpdate2", NumColumns(col),
                       KOKKOS_LAMBDA(int c) { StateUpdate2Column(c, nlevdecomp, dt, C.cs.base, C.cf.base); });
  Kokkos::parallel_for("CarbonStateUpdate2Patch", NumPatches(pat),
                       KOKKOS_LAMBDA(int k) { CarbonStateUpdate2Patch(k, P, dt); });
  Kokkos::parallel_for("NitrogenStateUpdate2", NumColumns(col),
                       KOKKOS_LAMBDA(int c) { StateUpdate2Column(c, nlevdecomp, dt, C.ns.base, C.nf.base); });
  Kokkos::parallel_for("NitrogenStateUpdate2Patch", NumPatches(pat),
                       KOKKOS_LAMBDA(int k) { NitrogenStateUpdate2Patch(k, P, dt); });
  Kokkos::parallel_for("PhosphorusStateUpdate2", NumColumns(col),
                       KOKKOS_LAMBDA(int c) { StateUpdate2Column(c, nlevdecomp, dt, C.ps.base, C.pf.base); });
  Kokkos::parallel_for("PhosphorusStateUpdate2Patch", NumPatches(pat),
                       KOKKOS_LAMBDA(int k) { PhosphorusStateUpdate2Patch(k, P, dt); });
  // The crop lines of CarbonStateUpdate2h, NitrogenStateUpdate2h and
  // PhosphorusStateUpdate2h; their wood harvest is dynHarvest.cpp's.
  if (crop.on) {
    const CropPatchData cr = crop.patch;
    auto crop_pft = p.crop_pft;
    auto itype = in.itype;
    Kokkos::parallel_for("StateUpdate2hCrop", NumPatches(pat), KOKKOS_LAMBDA(int k) {
      if (crop_pft(itype(k)).iscft != 1.0) return;
      CropHarvestStateUpdate2h(k, dt, P.cs.base, cr.cs.base, cr.cf.base);
      CropHarvestStateUpdate2h(k, dt, P.ns.base, cr.ns.base, cr.nf.base);
      CropHarvestStateUpdate2h(k, dt, P.ps.base, cr.ps.base, cr.pf.base);
    });
  }
}

void WoodProducts(BgcColumnData &col, const BgcInputs &in, const BgcClock &clk) {
  const BgcColumnData C = col;
  const double dt = clk.dt;
  if (in.dynPft && in.dynPft->on) {
    const DynPftBgcColumnData d = in.dynPft->column;
    Kokkos::parallel_for("WoodProductsHarvest", NumColumns(col), KOKKOS_LAMBDA(int c) {
      WoodProductsColumn(c, dt, C.cs.base, C.cf.base, d.c.hrv_deadstem_to_prod10(c), d.c.hrv_deadstem_to_prod100(c));
      WoodProductsColumn(c, dt, C.ns.base, C.nf.base, d.n.hrv_deadstem_to_prod10(c), d.n.hrv_deadstem_to_prod100(c));
      WoodProductsColumn(c, dt, C.ps.base, C.pf.base, d.p.hrv_deadstem_to_prod10(c), d.p.hrv_deadstem_to_prod100(c));
    });
    return;
  }
  Kokkos::parallel_for("WoodProducts", NumColumns(col), KOKKOS_LAMBDA(int c) {
    WoodProductsColumn(c, dt, C.cs.base, C.cf.base);
    WoodProductsColumn(c, dt, C.ns.base, C.nf.base);
    WoodProductsColumn(c, dt, C.ps.base, C.pf.base);
  });
}

void CropHarvestPools(BgcColumnData &col, const BgcClock &clk, const CropBgcRef &crop) {
  const BgcColumnData C = col;
  const double dt = clk.dt;
  if (crop.on) {
    const CropColumnData cc = crop.column;
    Kokkos::parallel_for("CropHarvestPools", NumColumns(col), KOKKOS_LAMBDA(int c) {
      CropHarvestPoolsColumn(c, dt, C.cs.base, C.cf.base, cc.c.hrv_crop_to_prod1(c));
      CropHarvestPoolsColumn(c, dt, C.ns.base, C.nf.base, cc.n.hrv_crop_to_prod1(c));
      CropHarvestPoolsColumn(c, dt, C.ps.base, C.pf.base, cc.p.hrv_crop_to_prod1(c));
    });
    return;
  }
  Kokkos::parallel_for("CropHarvestPools", NumColumns(col), KOKKOS_LAMBDA(int c) {
    CropHarvestPoolsColumn(c, dt, C.cs.base, C.cf.base);
    CropHarvestPoolsColumn(c, dt, C.ns.base, C.nf.base);
    CropHarvestPoolsColumn(c, dt, C.ps.base, C.pf.base);
  });
}

void EcosystemDynGroupF(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                        const BgcClock &clk, const CropBgcRef &crop) {
  GapMortality(pat, col, in, p, clk, crop);
  StateUpdate2(pat, col, clk, in, p, crop);
  if (in.dynPft && in.dynPft->on) CNHarvest(pat, col, in, p, clk);  // with the StateUpdate2h routines
  WoodProducts(col, in, clk);
  CropHarvestPools(col, clk, crop);
}

// --------------------------------------------------------------- group (g)

void FireArea(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p, const BgcClock &clk) {
  const BgcPatchData P = pat;
  const BgcColumnData C = col;
  const BgcInputs I = in;
  auto fire_pft = p.fire_pft;
  auto dz = p.dzsoi_decomp;
  const FireParams fp = p.fire;
  const DecompCascadeCon con = p.con;
  const DecompRateParamsCN dec = p.decomp;
  const int spinup_state = p.spinup_state;
  const int nlevdecomp = col.dims.nlevdecomp;
  FireClock fc{clk.year, clk.month, clk.day, clk.secs, clk.nstep};
  fc.transient = in.dynPft && in.dynPft->on;
  fc.dt = clk.dt;
  fc.dayspyr = clk.dayspyr;
  const auto prec10 = col.biophys.prec10d;
  Kokkos::parallel_for("FireArea", NumColumns(col), KOKKOS_LAMBDA(int c) {
    FireColumnForcing fo{I.forc_t(c),    I.forc_rh(c),   I.forc_wind(c), I.forc_rain(c), I.forc_snow(c),
                               I.prec60(c),    I.forc_hdm(c),  I.forc_lnfm(c), I.lat(c),       I.latdeg(c),
                               I.wttopounit(c), I.fsat(c),     I.wf(c),        I.wf2(c),       I.t_soi17cm(c)};
    if (fc.transient) fo.prec10 = prec10(c);
    FireAreaColumn(c, I.col_pfirst(c), I.col_npatches(c), P, C, fire_pft, I.itype, I.wtcol, I.btran2, fo, fc, fp,
                   spinup_state, nlevdecomp, dz, con, dec);
  });
}

void FireFluxes(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p, const BgcClock &clk) {
  const BgcPatchData P = pat;
  const BgcColumnData C = col;
  const BgcInputs I = in;
  auto fire_pft = p.fire_pft;
  const DecompCascadeCon con = p.con;
  const DecompRateParamsCN dec = p.decomp;
  const int spinup_state = p.spinup_state;
  const double smf = p.fire.spinup_mortality_factor;
  const int nlevdecomp = col.dims.nlevdecomp;
  const int kyr = clk.year;
  const bool transient = in.dynPft && in.dynPft->on;
  Kokkos::parallel_for("FireFluxes", NumPatches(pat), KOKKOS_LAMBDA(int k) {
    FireFluxesPatch(k, I.patch_column(k), fire_pft(I.itype(k)), P, C.cnstate, spinup_state, smf, transient);
  });
  // ELM loops patches, then levels; per (column, level) that is patch order.
  Kokkos::parallel_for("FireFluxesLitter", NumColumns(col), KOKKOS_LAMBDA(int c) {
    for (int k = I.col_pfirst(c); k < I.col_pfirst(c) + I.col_npatches(c); ++k)
      for (int j = 0; j < nlevdecomp; ++j) FireLitterToColumnPatch(c, j, k, fire_pft(I.itype(k)), I.wtcol(k), P, C);
  });
  Kokkos::parallel_for("FireFluxesColumn", NumColumns(col), KOKKOS_LAMBDA(int c) {
    FireFluxesColumn(c, nlevdecomp, I.latdeg(c), spinup_state, kyr, con, dec, C);
  });
  if (transient) {
    FireClock fc{clk.year, clk.month, clk.day, clk.secs, clk.nstep};
    fc.transient = true;
    fc.dt = clk.dt;
    fc.dayspyr = clk.dayspyr;
    const auto lfc2 = in.dynPft->column.lfc2;
    Kokkos::parallel_for("FireDeforestation", NumColumns(col),
                         KOKKOS_LAMBDA(int c) { FireDeforestationColumn(c, fc, C.cnstate, lfc2); });
  }
}

void CarbonStateUpdate3(BgcPatchData &pat, BgcColumnData &col, const BgcClock &clk) {
  const BgcPatchData P = pat;
  const BgcColumnData C = col;
  const int nlevdecomp = col.dims.nlevdecomp;
  const double dt = clk.dt;
  Kokkos::parallel_for("CarbonStateUpdate3", NumColumns(col),
                       KOKKOS_LAMBDA(int c) { StateUpdate3Column(c, nlevdecomp, dt, C.cs.base, C.cf.base); });
  Kokkos::parallel_for("CarbonStateUpdate3Patch", NumPatches(pat),
                       KOKKOS_LAMBDA(int k) { CarbonStateUpdate3Patch(k, P, dt); });
}

void VegCfSummaryForCh4(BgcPatchData &pat, const BgcInputs &in, const BgcParams &p, const CropBgcRef &crop) {
  const VegCarbonFlux cf = pat.cf;
  const bool crop_on = crop.on;
  const CropElementFlux crf = crop.patch.cf.base;
  auto crop_pft = p.crop_pft;
  auto itype = in.itype;
  Kokkos::parallel_for("veg_cf_summary_for_ch4", NumPatches(pat), KOKKOS_LAMBDA(int k) {
    VegCfSummaryForCh4Patch(k, cf, crop_on && crop_pft(itype(k)).iscft == 1.0, crf);
  });
}

void ColCfSummaryForCh4(BgcColumnData &col, const BgcParams &p) {
  const ColCarbonFlux cf = col.cf;
  const DecompCascadeCon con = p.con;
  auto dz = p.dzsoi_decomp;
  const int nlevdecomp = col.dims.nlevdecomp, ntrans = col.dims.ndecomp_cascade_transitions;
  Kokkos::parallel_for("col_cf_summary_for_ch4", NumColumns(col),
                       KOKKOS_LAMBDA(int c) { ColCfSummaryForCh4Column(c, nlevdecomp, ntrans, con, dz, cf); });
}

void EcosystemDynGroupG(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                        const BgcClock &clk, const CropBgcRef &crop) {
  FireArea(pat, col, in, p, clk);
  FireFluxes(pat, col, in, p, clk);
  CarbonStateUpdate3(pat, col, clk);
  VegCfSummaryForCh4(pat, in, p, crop);
  ColCfSummaryForCh4(col, p);
}

// --------------------------------------------------------------- group (h)

void PhosphorusDynamicsLeaching(BgcColumnData &col, const BgcInputs &in, const BgcParams &p, const BgcClock &clk) {
  const BgcColumnData C = col;
  const BgcInputs I = in;
  const SoilorderConParams so = p.so;
  const double sf_no3 = p.sf_no3, dt = clk.dt;
  auto dz = p.dzsoi_decomp;
  auto zisoi = p.zisoi;
  const int nlevdecomp = col.dims.nlevdecomp, npools = col.dims.ndecomp_pools;
  Kokkos::parallel_for("EcosystemDynLeaching_transforms", NumColumns(col), KOKKOS_LAMBDA(int c) {
    const int iso = I.isoilorder(c);
    PhosphorusWeatheringColumn(c, nlevdecomp, iso, so, dt, C.ps, C.pf);
    PhosphorusAdsportionColumn(c, nlevdecomp, iso, so, dt, C.ps, C.pf);
    PhosphorusDesoprtionColumn(c, nlevdecomp, iso, so, dt, C.ps, C.pf);
    PhosphorusOcclusionColumn(c, nlevdecomp, iso, so, dt, C.ps, C.pf);
    PhosphorusBiochemMinColumn(c, nlevdecomp, npools, iso, so, dt, C.ps.base, C.cnstate, C.pf);
    NitrogenLeachingColumn(c, nlevdecomp, I.nlevbed(c), sf_no3, zisoi, dz, I.h2osoi_liq, I.qflx_drain(c),
                           I.qflx_surf(c), dt, C.ns, C.nf);
    PhosphorusLeachingColumn(c, nlevdecomp, I.nlevbed(c), dz, I.h2osoi_liq, I.qflx_drain(c), dt, C.ps, C.pf);
  });
}

void NutrientStateUpdate3(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                          const BgcClock &clk) {
  const BgcPatchData P = pat;
  const BgcColumnData C = col;
  const BgcInputs I = in;
  const SoilorderConParams so = p.so;
  const DecompCascadeCon con = p.con;
  const double dt = clk.dt;
  const int nlevdecomp = col.dims.nlevdecomp, npools = col.dims.ndecomp_pools;
  const int ntrans = col.dims.ndecomp_cascade_transitions;
  Kokkos::parallel_for("NutrientStateUpdate3", NumColumns(col), KOKKOS_LAMBDA(int c) {
    NitrogenStateUpdate3Column(c, nlevdecomp, dt, C.ns, C.nf);
    PhosphorusStateUpdate3Column(c, nlevdecomp, npools, ntrans, con, I.isoilorder(c), so, dt, C.ps, C.pf, C.cnstate);
  });
  Kokkos::parallel_for("NutrientStateUpdate3Patch", NumPatches(pat), KOKKOS_LAMBDA(int k) {
    NutrientStateUpdate3Patch(k, dt, P.ns.base, P.nf.base, P.ns.nutrient, P.nf.nutrient);
    NutrientStateUpdate3Patch(k, dt, P.ps.base, P.pf.base, P.ps.nutrient, P.pf.nutrient);
  });
}

void PrecisionControl(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                      const CropBgcRef &crop) {
  const bool crop_on = crop.on;
  const CropPatchData cr = crop.patch;
  auto crop_pft = p.crop_pft;
  auto itype = in.itype;
  const BgcPatchData P = pat;
  const BgcColumnData C = col;
  const int nfull = col.dims.nlevdecomp_full, npools = col.dims.ndecomp_pools;
  Kokkos::parallel_for("PrecisionControlPatch", NumPatches(pat), KOKKOS_LAMBDA(int k) {
    PrecisionControlPatch(k, P, crop_on && crop_pft(itype(k)).iscft == 1.0, cr);
  });
  Kokkos::parallel_for("PrecisionControlColumn", NumColumns(col),
                       KOKKOS_LAMBDA(int c) { PrecisionControlColumn(c, nfull, npools, C); });
}

void BgcSummary(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p, const BgcClock &clk,
                const CropBgcRef &crop) {
  const BgcPatchData P = pat;
  const bool crop_on = crop.on, use_crop = p.use_crop;
  const CropPatchData cr = crop.patch;
  const CropColumnData cc = crop.column;
  auto crop_pft = p.crop_pft;
  const BgcColumnData C = col;
  const BgcInputs I = in;
  const DecompCascadeCon con = p.con;
  auto dz = p.dzsoi_decomp;
  auto zisoi = p.zisoi;
  const double nfix_timeconst = p.nfix_timeconst, dt = clk.dt;
  const int nlevdecomp = col.dims.nlevdecomp, npools = col.dims.ndecomp_pools;
  const int ntrans = col.dims.ndecomp_cascade_transitions;
  Kokkos::parallel_for("veg_summary", NumPatches(pat), KOKKOS_LAMBDA(int k) {
    const bool iscft = crop_on && crop_pft(I.itype(k)).iscft == 1.0;
    VegCfSummaryForCh4Patch(k, P.cf, iscft, cr.cf.base);
    VegCfSummaryPatch(k, P.cf, iscft, cr.cf);
    VegCsSummaryPatch(k, P.cs, iscft, cr.cs.base);
    VegNutrientFluxSummaryPatch(k, P.nf.base, P.nf.nutrient, crop_on, cr.nf.base);
    VegNutrientStateSummaryPatch(k, P.ns.base, P.ns.nutrient, iscft, cr.ns.base);
    VegNutrientFluxSummaryPatch(k, P.pf.base, P.pf.nutrient, crop_on, cr.pf.base);
    VegNutrientStateSummaryPatch(k, P.ps.base, P.ps.nutrient, iscft, cr.ps.base);
  });
  if (in.dynPft && in.dynPft->on) VegSummaryHarvest(pat, col, in);
  Kokkos::parallel_for("veg_summary_p2c", NumColumns(col), KOKKOS_LAMBDA(int c) {
    const int k0 = I.col_pfirst(c), np = I.col_npatches(c);
    const auto &w = I.wtcol;
    C.cf.gpp(c) = P2CColumn(k0, np, w, P.cf.gpp);
    C.cf.ar(c) = P2CColumn(k0, np, w, P.cf.ar);
    C.cf.npp(c) = P2CColumn(k0, np, w, P.cf.npp);
    C.cf.vegfire(c) = P2CColumn(k0, np, w, P.cf.vegfire);
    C.cf.base.fire_loss_p2c(c) = P2CColumn(k0, np, w, P.cf.fire_closs);
    C.cf.litfall(c) = P2CColumn(k0, np, w, P.cf.litfall);
    C.cs.base.totpft(c) = P2CColumn(k0, np, w, P.cs.base.totpft);
    C.cs.base.totveg(c) = P2CColumn(k0, np, w, P.cs.base.totveg);
    C.cs.totvegc_abg(c) = P2CColumn(k0, np, w, P.cs.totvegc_abg);
    C.nf.base.fire_loss_p2c(c) = P2CColumn(k0, np, w, P.nf.nutrient.fire_loss);
    C.ns.plant_n_buffer(c) = P2CColumn(k0, np, w, P.ns.plant_n_buffer);
    C.ns.base.totveg(c) = P2CColumn(k0, np, w, P.ns.base.totveg);
    C.ns.base.totpft(c) = P2CColumn(k0, np, w, P.ns.base.totpft);
    C.pf.base.fire_loss_p2c(c) = P2CColumn(k0, np, w, P.pf.nutrient.fire_loss);
    C.ps.base.totveg(c) = P2CColumn(k0, np, w, P.ps.base.totveg);
    C.ps.base.totpft(c) = P2CColumn(k0, np, w, P.ps.base.totpft);
    if (crop_on) CropSeedDeficitP2C(c, k0, np, w, cr, cc);
  });
  Kokkos::parallel_for("col_summary", NumColumns(col), KOKKOS_LAMBDA(int c) {
    const bool uc = use_crop && crop_on;
    ColCfSummaryColumn(c, nlevdecomp, npools, ntrans, con, dz, nfix_timeconst, dt, C.cf);
    ColCsSummaryColumn(c, nlevdecomp, npools, dz, zisoi, C.cs, uc, uc ? cc.c.cropseed_deficit(c) : 0.0);
    ColNfSummaryColumn(c, nlevdecomp, npools, ntrans, dz, C.nf);
    ColNsSummaryColumn(c, nlevdecomp, npools, dz, zisoi, C.ns, uc, uc ? cc.n.cropseed_deficit(c) : 0.0);
    ColPfSummaryColumn(c, nlevdecomp, npools, ntrans, dz, C.pf);
    ColPsSummaryColumn(c, nlevdecomp, npools, dz, zisoi, C.ps, uc, uc ? cc.p.cropseed_deficit(c) : 0.0);
  });
}

// The state half of BgcSummary: what elm_drv runs at the top of every step
// (cnpvegsumm, begcnpbal) before the balance starts. No flux summary: those
// update running sums and run once, at the end of the step.
void BgcStateSummary(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                     const CropBgcRef &crop) {
  const BgcPatchData P = pat;
  const bool crop_on = crop.on, use_crop = p.use_crop;
  const CropPatchData cr = crop.patch;
  const CropColumnData cc = crop.column;
  auto crop_pft = p.crop_pft;
  const BgcColumnData C = col;
  const BgcInputs I = in;
  auto dz = p.dzsoi_decomp;
  auto zisoi = p.zisoi;
  const int nlevdecomp = col.dims.nlevdecomp, npools = col.dims.ndecomp_pools;
  Kokkos::parallel_for("veg_state_summary", NumPatches(pat), KOKKOS_LAMBDA(int k) {
    const bool iscft = crop_on && crop_pft(I.itype(k)).iscft == 1.0;
    VegCsSummaryPatch(k, P.cs, iscft, cr.cs.base);
    VegNutrientStateSummaryPatch(k, P.ns.base, P.ns.nutrient, iscft, cr.ns.base);
    VegNutrientStateSummaryPatch(k, P.ps.base, P.ps.nutrient, iscft, cr.ps.base);
  });
  Kokkos::parallel_for("veg_state_summary_p2c", NumColumns(col), KOKKOS_LAMBDA(int c) {
    const int k0 = I.col_pfirst(c), np = I.col_npatches(c);
    const auto &w = I.wtcol;
    C.cs.base.totpft(c) = P2CColumn(k0, np, w, P.cs.base.totpft);
    C.cs.base.totveg(c) = P2CColumn(k0, np, w, P.cs.base.totveg);
    C.cs.totvegc_abg(c) = P2CColumn(k0, np, w, P.cs.totvegc_abg);
    C.ns.plant_n_buffer(c) = P2CColumn(k0, np, w, P.ns.plant_n_buffer);
    C.ns.base.totveg(c) = P2CColumn(k0, np, w, P.ns.base.totveg);
    C.ns.base.totpft(c) = P2CColumn(k0, np, w, P.ns.base.totpft);
    C.ps.base.totveg(c) = P2CColumn(k0, np, w, P.ps.base.totveg);
    C.ps.base.totpft(c) = P2CColumn(k0, np, w, P.ps.base.totpft);
    if (crop_on) CropSeedDeficitP2C(c, k0, np, w, cr, cc);
  });
  Kokkos::parallel_for("col_state_summary", NumColumns(col), KOKKOS_LAMBDA(int c) {
    const bool uc = use_crop && crop_on;
    ColCsSummaryColumn(c, nlevdecomp, npools, dz, zisoi, C.cs, uc, uc ? cc.c.cropseed_deficit(c) : 0.0);
    ColNsSummaryColumn(c, nlevdecomp, npools, dz, zisoi, C.ns, uc, uc ? cc.n.cropseed_deficit(c) : 0.0);
    ColPsSummaryColumn(c, nlevdecomp, npools, dz, zisoi, C.ps, uc, uc ? cc.p.cropseed_deficit(c) : 0.0);
  });
  Kokkos::fence();
}

void EcosystemDynLeaching(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                          const BgcClock &clk, const CropBgcRef &crop) {
  PhosphorusDynamicsLeaching(col, in, p, clk);
  NutrientStateUpdate3(pat, col, in, p, clk);
  PrecisionControl(pat, col, in, p, crop);
  ColCfSummaryForCh4(col, p);
  BgcSummary(pat, col, in, p, clk, crop);
}

// --------------------------------------------------------------- VegStructUpdate

void VegStructUpdate(BgcPatchData &pat, const BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                     const BgcClock &clk, const CropBgcRef &crop) {
  const bool crop_on = crop.on;
  const CropPatchData cr = crop.patch;
  const BgcPatchData P = pat;
  const BgcColumnData C = col;
  const BgcInputs I = in;
  auto pft = p.vegstruct_pft;
  const int spinup_state = p.spinup_state;
  const double smf = p.fire.spinup_mortality_factor, dt = clk.dt;
  Kokkos::parallel_for("VegStructUpdate", NumPatches(pat), KOKKOS_LAMBDA(int k) {
    const int ivt = I.itype(k);
    // harvdate: the crop's (crop plan C7); a natural patch is never harvested.
    const int harvdate = crop_on ? cr.harvdate(k) : VEGSTRUCT_NOT_HARVESTED;
    VegStructUpdatePatch(k, ivt, pft(ivt), spinup_state, smf, dt, P.cs.base.leaf(k), P.cs.base.deadstem(k),
                         I.snow_depth(I.patch_column(k)), I.forc_hgt_u_patch(k), P.canopy, P.cnstate,
                         harvdate, C.cnstate.farea_burned(I.patch_column(k)));
  });
}

int SpinupTransition(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                     int restart_spinup_state) {
  if (p.spinup_state == restart_spinup_state) return 0;
  int mode;
  if (p.spinup_state == 0 && restart_spinup_state == 1) mode = 1;       // exit
  else if (p.spinup_state == 1 && restart_spinup_state == 0) mode = 2;  // enter
  else return -1;
  const bool exitm = (mode == 1);
  const BgcColumnData C = col;
  const BgcPatchData P = pat;
  const BgcInputs I = in;
  const DecompRateParamsCN dec = p.decomp;
  const SoilorderConParams so = p.so;
  const int nlev = col.dims.nlevdecomp, npool = col.dims.ndecomp_pools;
  const double smf = p.fire.spinup_mortality_factor;

  // Decomposing pools, C/N/P: exit multiplies by spinup_factor (divided by
  // scalaravg where the factor is > 1), enter by the inverse.
  Kokkos::parallel_for("SpinupTransitionColumn", NumColumns(col), KOKKOS_LAMBDA(int c) {
    for (int k = 0; k < npool; ++k)
      for (int j = 0; j < nlev; ++j) {
        double m;
        if (exitm) {
          m = dec.spinup_factor[k];
          if (dec.spinup_factor[k] > 1.0) m = m / C.cnstate.scalaravg(c, j);
        } else {
          m = 1.0 / dec.spinup_factor[k];
          if (dec.spinup_factor[k] > 1.0) m = m * C.cnstate.scalaravg(c, j);
        }
        C.cs.base.decomp_pools_vr(c, j, k) *= m;
        C.ns.base.decomp_pools_vr(c, j, k) *= m;
        C.ps.base.decomp_pools_vr(c, j, k) *= m;
      }
    // ELM: col_ps_restart, "soil phosphorus initialization when exit AD
    // spinup" (nu_com 'RD', use_vertsoilc): every level from the surface
    // file's top-50-cm pools, gP/m2 / 0.5 m. (ELM also builds a pinit_prof
    // profile there, which the RD branch does not use.)
    if (exitm) {
      const int so_c = I.isoilorder(c);
      const double smax_c = so.smax[so_c], ks_c = so.ks_sorption[so_c];
      for (int j = 0; j < nlev; ++j) {
        C.ps.solutionp_vr(c, j) = (I.labp(c) / 0.5 * ks_c) / (smax_c - I.labp(c) / 0.5);
        C.ps.labilep_vr(c, j) = I.labp(c) / 0.5;
        C.ps.secondp_vr(c, j) = I.secp(c) / 0.5;
        C.ps.occlp_vr(c, j) = I.occp(c) / 0.5;
        C.ps.primp_vr(c, j) = I.prip(c) / 0.5;
      }
    }
  });

  // Dead wood, C/N/P: exit multiplies by spinup_mortality_factor, enter
  // divides. On exit under 'RD', the plant P pool is raised to leafp, else
  // to leafp_storage, where it is below them (in that order, as ELM's
  // if / else if).
  Kokkos::parallel_for("SpinupTransitionPatch", NumPatches(pat), KOKKOS_LAMBDA(int i) {
    const double m_veg = exitm ? smf : 1.0 / smf;
    P.cs.base.deadstem(i) *= m_veg;
    P.cs.base.deadcroot(i) *= m_veg;
    P.ns.base.deadstem(i) *= m_veg;
    P.ns.base.deadcroot(i) *= m_veg;
    P.ps.base.deadstem(i) *= m_veg;
    P.ps.base.deadcroot(i) *= m_veg;
    if (exitm) {
      if (P.ps.base.pool(i) < P.ps.base.leaf(i)) P.ps.base.pool(i) = P.ps.base.leaf(i);
      else if (P.ps.base.pool(i) < P.ps.base.leaf_storage(i)) P.ps.base.pool(i) = P.ps.base.leaf_storage(i);
    }
  });
  return mode;
}

void CanopyStateToBiophysics(const CanopyStatePatch &cs, const CanopyBiophysicsViews &out) {
  const CanopyStatePatch C = cs;
  const CanopyBiophysicsViews O = out;
  Kokkos::parallel_for("CanopyStateToBiophysics", C.elai.extent(0), KOKKOS_LAMBDA(int k) {
    O.elai(k) = C.elai(k);
    O.esai(k) = C.esai(k);
    O.tlai(k) = C.tlai(k);
    O.tsai(k) = C.tsai(k);
    O.htop(k) = C.htop(k);
    O.frac_veg_nosno(k) = O.active(k) ? C.frac_veg_nosno_alb(k) : 0;
  });
}

// --------------------------------------------------------------- balance checks

void BeginColBalance(BgcColumnData &col) {
  const BgcColumnData C = col;
  Kokkos::parallel_for("BeginColBalance", NumColumns(col), KOKKOS_LAMBDA(int c) {
    BeginColBalance(c, C.cs.base);
    BeginColBalance(c, C.ns.base);
    BeginColBalance(c, C.ps.base);
  });
}

BgcBalanceErrors ColBalanceCheck(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcClock &clk,
                                 const CropBgcRef &crop) {
  const bool crop_on = crop.on;
  const CropColumnData cc = crop.column;
  const BgcPatchData P = pat;
  const BgcColumnData C = col;
  const BgcInputs I = in;
  const double dt = clk.dt;
  BgcBalanceErrors e;
  Kokkos::parallel_reduce(
      "ColBalanceCheck", NumColumns(col),
      KOKKOS_LAMBDA(int c, int &ec, int &en, int &ep) {
        if (crop_on && !(I.wttopounit(c) > 0.0)) return;  // ELM's filter: a crop column with area
        const int k0 = I.col_pfirst(c), np = I.col_npatches(c);
        ec += ColCBalanceCheck(c, dt, C.cs, C.cf) ? 1 : 0;
        en += ColNBalanceCheck(c, k0, np, dt, I.itype, I.wtcol, P.nf, C.ns, C.nf, crop_on, cc) ? 1 : 0;
        ep += ColPBalanceCheck(c, k0, np, dt, I.itype, I.wtcol, P.pf, C.ps, C.pf, crop_on, cc) ? 1 : 0;
      },
      e.ncol_c, e.ncol_n, e.ncol_p);
  return e;
}

// --------------------------------------------------------------- group (i)

void AnnualUpdate(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcClock &clk) {
  const BgcPatchData P = pat;
  const BgcColumnData C = col;
  const BgcInputs I = in;
  const double dt = clk.dt, dayspyr = clk.dayspyr;
  Kokkos::parallel_for("AnnualUpdate", NumColumns(col), KOKKOS_LAMBDA(int c) {
    AnnualUpdateColumn(c, I.col_pfirst(c), I.col_npatches(c), P, C, I.wtcol, dt, dayspyr);
  });
}

// --------------------------------------------------------------- group (k)

CH4StepCounts CH4(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &prm,
                  const BgcClock &clk, const CropBgcRef &crop) {
  const BgcPatchData P = pat;
  const BgcColumnData C = col;
  const BgcInputs I = in;
  const CH4Params q = prm.ch4;
  const auto pft = prm.ch4_pft;
  const auto zsoi = prm.zsoi, zisoi = prm.zisoi, dzsoi = prm.dzsoi_decomp;
  const int nlevdecomp = col.dims.nlevdecomp, nlevdecomp_full = col.dims.nlevdecomp_full;
  const double dt = clk.dt, dayspyr = clk.dayspyr;
  const int nc = NumColumns(col);

  // ELM's ch4_annualupdate newrun: any active column's annsum_counter at
  // spval. ELM never sets it on a 0-weight crop column, which is inactive.
  const bool crop_on = crop.on;
  int nnew = 0;
  Kokkos::parallel_reduce(
      "CH4NewRun", nc, KOKKOS_LAMBDA(int c, int &k) {
        k += C.ch4.annsum_counter(c) == SPVAL && (!crop_on || I.wttopounit(c) > 0.0) ? 1 : 0;
      },
      nnew);
  const bool newrun = nnew > 0;

  CH4StepCounts n;
  Kokkos::parallel_reduce(
      "CH4", nc,
      KOKKOS_LAMBDA(int c, int &ntran, int &nbal) {
        CH4ColumnIn x;
        const int nl = q.nlevsoi;
        x.zi[0] = zisoi(0);
        for (int j = 1; j <= NLEVGRND; ++j) {
          const bool s = j <= nl + 1 && j <= nlevdecomp_full;
          x.z[j] = s ? zsoi(j - 1) : 0.0;
          x.dz[j] = s ? dzsoi(j - 1) : 0.0;
          x.zi[j] = s ? zisoi(j) : 0.0;
          x.t_soisno[j] = I.t_soisno(c, j - 1);
          x.h2osoi_vol[j] = I.h2osoi_vol(c, j - 1);
          x.h2osoi_liq[j] = I.h2osoi_liq(c, j - 1);
          x.h2osoi_ice[j] = I.h2osoi_ice(c, j - 1);
          x.watsat[j] = I.watsat(c, j - 1);
          x.bsw[j] = I.bsw(c, j - 1);
          x.cellorg[j] = I.cellorg(c, j - 1);
          x.smp_l[j] = I.smp_l(c, j - 1);
        }
        x.snl = I.snl(c);
        for (int k = 0; k < NLEVSNO; ++k) {
          x.t_soisno_sno_elm[k] = I.t_soisno_sno_elm(c, k);
          x.h2osoi_ice_sno_elm[k] = I.h2osoi_ice_sno_elm(c, k);
          x.h2osoi_liq_sno_elm[k] = I.h2osoi_liq_sno_elm(c, k);
          x.dz_sno_elm[k] = I.dz_sno_elm(c, k);
        }
        x.t_grnd = I.t_grnd(c);
        x.t_h2osfc = I.t_h2osfc(c);
        x.frac_h2osfc = I.frac_h2osfc(c);
        x.h2osfc = I.h2osfc(c);
        x.forc_pbot = I.forc_pbot(c);
        x.forc_t = I.forc_t(c);
        const double rgasm = RGAS / 1000.0;
        x.c_atm[0] = q.atmch4 * x.forc_pbot / rgasm / x.forc_t;  // ch4offline
        x.c_atm[1] = I.forc_po2(c) / rgasm / x.forc_t;
        x.c_atm[2] = I.forc_pco2(c) / rgasm / x.forc_t;
        CH4StepCounts k;
        CH4Column(c, I.col_pfirst(c), I.col_npatches(c), newrun, dt, dayspyr, I.latdeg(c), I.qflx_surf(c), I.zwt(c),
                  I.zwt_perched(c), q, nlevdecomp, nlevdecomp_full, x, I.itype, I.wtcol, pft, I.rootfr, I.rootr,
                  I.qflx_tran_veg, I.grnd_ch4_cond_patch, P.canopy.elai, P.cs.base.froot, P.cf, C.cf, C.nf, C.ch4, k);
        if (crop_on && !(I.wttopounit(c) > 0.0)) return;
        ntran += k.ntran;
        nbal += k.nbal;
      },
      n.ntran, n.nbal);
  return n;
}

// ELM: EcosystemDynMod :: EcosystemDynNoLeaching1, then EcosystemDynNoLeaching2 up to bgc_s3
void EcosystemDynNoLeaching1(BgcPatchData &pat, BgcColumnData &col, SoilLittDecompAllocData &loc,
                             const BgcInputs &in, const BgcParams &p, const BgcClock &clk, const CropBgcRef &crop) {
  // bgc_s0 -> bgc_s1
  CNZero(pat, col, p.use_crop, crop);
  NitrogenDeposition(col, in);
  NitrogenFixation(col, p, clk);
  NitrogenFert(in, crop);
  PhosphorusFert(in, crop);
  CNSoyfix(pat, col, in, p, crop);
  MaintenanceResp(pat, col, in, p, crop);
  PhosphorusDeposition(col, in);
  // bgc_s1 -> bgc_s2
  DecompRateConstantsCN(col, in, p, clk);
  DecompVertProfiles(pat, col, in, p);
  Allocation1PlantNPDemand(pat, col, in, p, clk, crop);
  // bgc_s2 -> bgc_s3
  SoilLittDecompAlloc(col, loc, in, p, clk);
  SoilLittDecompAlloc2(pat, col, in, p, crop);
}

// ELM: EcosystemDynMod :: EcosystemDynNoLeaching2 (from Phenology to the CH4 summaries)
void EcosystemDynNoLeaching2(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in,
                             const BgcParams &p, const BgcClock &clk, const CropBgcRef &crop) {
  EcosystemDynGroupD(pat, col, in, p, clk, crop);  // bgc_s3 -> bgc_s4
  SoilLittVertTransp(col, in, p, clk);             // bgc_s4 -> bgc_s5
  EcosystemDynGroupF(pat, col, in, p, clk, crop);  // bgc_s5 -> bgc_s6
  EcosystemDynGroupG(pat, col, in, p, clk, crop);  // bgc_s6 -> bgc_s7
}

// --------------------------------------------------------------- crop (crop plan C7)

void CropIncrementYear(const CropBgcRef &crop, const BgcClock &clk) {
  if (!crop.on) return;
  // ELM: (kmo == 1 .and. kda == 1 .and. mcsec == 0) .and. .not. is_first_step()
  if (!(clk.month == 1 && clk.day == 1 && clk.secs == 0) || clk.nstep == 0) return;
  const CropPatchData cr = crop.patch;
  Kokkos::parallel_for("CropIncrementYear", static_cast<int>(cr.pcrop.extent(0)), KOKKOS_LAMBDA(int k) {
    if (cr.pcrop(k) != 0 || cr.ppercrop(k) != 0) cr.nyrs_crop_active(k) = cr.nyrs_crop_active(k) + 1;
  });
}

void CNCropHarvestPftToColumn(const BgcInputs &in, const CropBgcRef &crop) {
  if (!crop.on) return;
  const CropPatchData cr = crop.patch;
  const CropColumnData cc = crop.column;
  auto pfirst = in.col_pfirst;
  auto npatch = in.col_npatches;
  auto wtcol = in.wtcol;
  Kokkos::parallel_for("CNCropHarvestPftToColumn", static_cast<int>(cc.c.hrv_crop_to_prod1.extent(0)),
                       KOKKOS_LAMBDA(int c) {
    // ELM sums active patches; an inactive one's harvest fluxes are CNZero's
    // 0 (the harvests run on pcropp and ppercropp only), which adds nothing.
    for (int k = pfirst(c); k < pfirst(c) + npatch(c); ++k) {
      CropHarvestPftToColumnElement(c, k, wtcol(k), cr.cf.base, cc.c);
      CropHarvestPftToColumnElement(c, k, wtcol(k), cr.nf.base, cc.n);
      CropHarvestPftToColumnElement(c, k, wtcol(k), cr.pf.base, cc.p);
    }
  });
}

void CropUpdateAccVars(const BgcInputs &in, const CropBgcRef &crop, const Array2DReal &t_soi, const Array2DReal &dz,
                       const BgcParams &p, const BgcClock &clk) {
  if (!crop.on || clk.nstep <= 0) return;  // ELM: UpdateAccVars only when nstep > 0
  const CropPatchData cr = crop.patch;
  auto crop_pft = p.crop_pft;
  auto itype = in.itype;
  auto pcol = in.patch_column;
  auto t_ref2m = in.t_ref2m;
  auto latdeg = in.latdeg;
  const int nstep = clk.nstep, dtime = static_cast<int>(clk.dt);
  const int month = clk.month, day = clk.day, secs = clk.secs;
  // ELM accumulates veg_es's crop fields and CropType's on every patch.
  Kokkos::parallel_for("CropUpdateAccVars", static_cast<int>(cr.pcrop.extent(0)), KOKKOS_LAMBDA(int k) {
    const int c = pcol(k);
    CropAccumulatorsPatch(k, cr, crop_pft(itype(k)), t_ref2m(k), latdeg(c), t_soi(c, 0), t_soi(c, 1), dz(c, 0),
                          dz(c, 1), nstep, dtime, month, day, secs);
  });
}

}  // namespace KELM
