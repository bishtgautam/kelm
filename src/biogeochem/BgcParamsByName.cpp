/// @file BgcParamsByName.cpp
/// SetBgcParam: ELM's parameter names onto BgcParams' members.

#include "biogeochem/BgcParamsByName.h"
#include "biogeochem/SoilLittDecompImpl.h"

#include <Kokkos_Core.hpp>
#include <cmath>

namespace KELM {

namespace {

/// One scalar destination: a double, a logical or an integer member.
struct Slot {
  double *d = nullptr;
  bool *b = nullptr;
  int *i = nullptr;
};
Slot D(double &x) { Slot s; s.d = &x; return s; }
Slot B(bool &x) { Slot s; s.b = &x; return s; }
Slot I(int &x) { Slot s; s.i = &x; return s; }

void Put(const Slot &s, double v) {
  if (s.d) *s.d = v;
  if (s.b) *s.b = v != 0.0;
  if (s.i) *s.i = static_cast<int>(std::lround(v));
}

/// A scalar name and every member it sets (ELM reads some once and
/// several kernels keep their own copy).
struct ScalarName {
  const char *name;
  std::vector<Slot> to;
};

std::vector<ScalarName> Scalars(BgcParams &p) {
  DecompRateParamsCN &dc = p.decomp;
  NitrifDenitrifParams &nt = p.nitr;
  Alloc2Params &a2 = p.alloc2;
  PhenologyParams &ph = p.phen;
  CH4Params &q = p.ch4;
  return {
      // ELM: br_mr_Inst, ParamsShareInst, elm_varctl, AllocParamsInst
      {"br_mr_Inst", {D(p.br_mr)}},
      {"share%Q10_mr", {D(p.q10_mr)}},
      {"nfix_timeconst", {D(p.nfix_timeconst)}},
      {"alloc%dayscrecover", {D(p.dayscrecover)}},
      {"spinup_state", {I(p.spinup_state)}},
      // ELM: DecompCNParamsInst, ParamsShareInst, elm_varctl
      {"dcn%k_l1_cn", {D(dc.k_l1)}},
      {"dcn%k_l2_cn", {D(dc.k_l2)}},
      {"dcn%k_l3_cn", {D(dc.k_l3)}},
      {"dcn%k_s1_cn", {D(dc.k_s1)}},
      {"dcn%k_s2_cn", {D(dc.k_s2)}},
      {"dcn%k_s3_cn", {D(dc.k_s3)}},
      {"dcn%k_s4_cn", {D(dc.k_s4)}},
      {"dcn%k_frag_cn", {D(dc.k_frag)}},
      {"dcn%minpsi_cn", {D(dc.minpsi)}},
      {"share%Q10_hr", {D(dc.q10)}},
      {"share%froz_q10", {D(dc.froz_q10)}},
      {"share%decomp_depth_efolding", {D(dc.decomp_depth_efolding)}},
      {"share%mino2lim", {D(dc.mino2lim), D(q.mino2lim)}},
      {"share%organic_max", {D(nt.organic_max), D(q.organic_max)}},
      {"anoxia", {B(dc.anoxia), B(q.anoxia)}},
      {"anoxia_wtsat", {B(dc.anoxia_wtsat), B(nt.anoxia_wtsat)}},
      // ELM: VerticalProfileMod module variables, elm_varctl
      {"surfprof_exp", {D(p.vert.surfprof_exp)}},
      {"rootprof_exp", {D(p.vert.rootprof_exp)}},
      {"exponential_rooting_profile", {B(p.vert.exponential_rooting_profile)}},
      {"pftspecific_rootingprofile", {B(p.vert.pftspecific_rootingprofile)}},
      // ELM: AllocParamsInst
      {"alloc%compet_plant_nh4", {D(a2.compet_plant_nh4)}},
      {"alloc%compet_decomp_nh4", {D(a2.compet_decomp_nh4)}},
      {"alloc%compet_plant_no3", {D(a2.compet_plant_no3)}},
      {"alloc%compet_decomp_no3", {D(a2.compet_decomp_no3)}},
      {"alloc%compet_nit", {D(a2.compet_nit)}},
      {"alloc%compet_denit", {D(a2.compet_denit)}},
      // ELM: NitrifDenitrifParamsInst, elm_varctl
      {"nitr%surface_tension_water", {D(nt.surface_tension_water)}},
      {"nitr%rij_kro_a", {D(nt.rij_kro_a)}},
      {"nitr%rij_kro_alpha", {D(nt.rij_kro_alpha)}},
      {"nitr%rij_kro_beta", {D(nt.rij_kro_beta)}},
      {"nitr%rij_kro_gamma", {D(nt.rij_kro_gamma)}},
      {"nitr%rij_kro_delta", {D(nt.rij_kro_delta)}},
      {"no_frozen_nitrif_denitrif", {B(nt.no_frozen_nitrif_denitrif)}},
      // ELM: PhenolParamsInst
      {"phen%crit_dayl", {D(ph.crit_dayl)}},
      {"phen%crit_dayl_stress", {D(ph.crit_dayl_stress)}},
      {"phen%cumprec_onset", {D(ph.cumprec_onset)}},
      {"phen%ndays_on", {D(ph.ndays_on)}},
      {"phen%ndays_off", {D(ph.ndays_off)}},
      {"phen%fstor2tran", {D(ph.fstor2tran)}},
      {"phen%crit_onset_fdd", {D(ph.crit_onset_fdd)}},
      {"phen%crit_onset_swi", {D(ph.crit_onset_swi)}},
      {"phen%soilpsi_on", {D(ph.soilpsi_on)}},
      {"phen%crit_offset_fdd", {D(ph.crit_offset_fdd)}},
      {"phen%crit_offset_swi", {D(ph.crit_offset_swi)}},
      {"phen%soilpsi_off", {D(ph.soilpsi_off)}},
      {"phen%lwtop", {D(ph.lwtop)}},
      // ELM: SoilLittVertTranspParamsInst
      {"svt%som_diffus", {D(p.svt.som_diffus)}},
      {"svt%cryoturb_diffusion_k", {D(p.svt.cryoturb_diffusion_k)}},
      {"svt%max_altdepth_cryoturbation", {D(p.svt.max_altdepth_cryoturbation)}},
      // ELM: CNGapMortParamsInst, elm_varctl
      {"gapm%am", {D(p.gapm.am)}},
      {"spinup_mortality_factor", {D(p.gapm.spinup_mortality_factor), D(p.fire.spinup_mortality_factor)}},
      {"use_nofire", {I(p.fire.use_nofire)}},
      // ELM: NitrogenDynamicsParamsInst
      {"ndyn%sf_no3", {D(p.sf_no3)}},
      // ELM: CH4ParamsInst, ch4par_in namelist
      {"ch4p%q10ch4", {D(q.q10ch4)}},
      {"ch4p%q10ch4base", {D(q.q10ch4base)}},
      {"ch4p%f_ch4", {D(q.f_ch4)}},
      {"ch4p%rootlitfrac", {D(q.rootlitfrac)}},
      {"ch4p%cnscalefactor", {D(q.cnscalefactor)}},
      {"ch4p%redoxlag", {D(q.redoxlag)}},
      {"ch4p%redoxlag_vertical", {D(q.redoxlag_vertical)}},
      {"ch4p%oxinhib", {D(q.oxinhib)}},
      {"ch4p%vmax_ch4_oxid", {D(q.vmax_ch4_oxid)}},
      {"ch4p%k_m", {D(q.k_m)}},
      {"ch4p%q10_ch4oxid", {D(q.q10_ch4oxid)}},
      {"ch4p%smp_crit", {D(q.smp_crit)}},
      {"ch4p%k_m_o2", {D(q.k_m_o2)}},
      {"ch4p%k_m_unsat", {D(q.k_m_unsat)}},
      {"ch4p%vmax_oxid_unsat", {D(q.vmax_oxid_unsat)}},
      {"ch4p%aereoxid", {D(q.aereoxid)}},
      {"ch4p%scale_factor_aere", {D(q.scale_factor_aere)}},
      {"ch4p%nongrassporosratio", {D(q.nongrassporosratio)}},
      {"ch4p%unsat_aere_ratio", {D(q.unsat_aere_ratio)}},
      {"ch4p%porosmin", {D(q.porosmin)}},
      {"ch4p%rob", {D(q.rob)}},
      {"ch4p%vgc_max", {D(q.vgc_max)}},
      {"ch4p%satpow", {D(q.satpow)}},
      {"ch4p%scale_factor_gasdiff", {D(q.scale_factor_gasdiff)}},
      {"ch4p%scale_factor_liqdiff", {D(q.scale_factor_liqdiff)}},
      {"ch4p%capthick", {D(q.capthick)}},
      {"ch4p%f_sat", {D(q.f_sat)}},
      {"ch4p%qflxlagd", {D(q.qflxlagd)}},
      {"ch4p%highlatfact", {D(q.highlatfact)}},
      {"ch4p%atmch4", {D(q.atmch4)}},
      {"fin_use_fsat", {B(q.fin_use_fsat)}},
      {"use_aereoxid_prog", {B(q.use_aereoxid_prog)}},
      {"transpirationloss", {B(q.transpirationloss)}},
      {"usefrootc", {B(q.usefrootc)}},
      {"ch4rmcnlim", {B(q.ch4rmcnlim)}},
      {"anoxicmicrosites", {B(q.anoxicmicrosites)}},
      {"ch4frzout", {B(q.ch4frzout)}},
  };
}

/// A fixed-size array name: destination, its size, and the ELM index of
/// destination 0 (dcc%spinup_factor is 0:ndecomp_pools, kELM's by pool 1:).
struct ArrayName {
  const char *name;
  double *d;
  int *i;
  int size;
  int first;
};

std::vector<ArrayName> Arrays(BgcParams &p) {
  constexpr int NP = DECOMP_CN_NPOOLS, NT = DECOMP_CN_NTRANS, NS = GAPM_MAX_SOILORDER;
  SoilorderConParams &so = p.so;
  return {
      {"dcn%spinup_vector", p.decomp.spinup_vector, nullptr, NP, 0},
      {"dcc%spinup_factor", p.decomp.spinup_factor, nullptr, NP, 1},
      {"dcc%initial_cn_ratio", p.con.initial_cn_ratio, nullptr, NP + 1, 0},
      {"dcc%initial_cp_ratio", p.con.initial_cp_ratio, nullptr, NP + 1, 0},
      {"dcc%cascade_donor_pool", nullptr, p.con.cascade_donor_pool, NT, 0},
      {"dcc%cascade_receiver_pool", nullptr, p.con.cascade_receiver_pool, NT, 0},
      {"r_mort_soilorder", p.gapm.r_mort_soilorder, nullptr, NS, 0},
      {"soc%r_weather", so.r_weather, nullptr, NS, 0},
      {"soc%r_adsorp", so.r_adsorp, nullptr, NS, 0},
      {"soc%r_desorp", so.r_desorp, nullptr, NS, 0},
      {"soc%r_occlude", so.r_occlude, nullptr, NS, 0},
      {"soc%k_s1_biochem", so.k_s1_biochem, nullptr, NS, 0},
      {"soc%smax", so.smax, nullptr, NS, 0},
      {"soc%ks_sorption", so.ks_sorption, nullptr, NS, 0},
  };
}

/// A level or PFT array held in a 1-D view.
struct ViewName {
  const char *name;
  Array1DReal v;
};

std::vector<ViewName> Views(BgcParams &p) {
  return {{"zsoi", p.zsoi},                    // ELM: elm_varcon zsoi
          {"zisoi", p.zisoi},                  // ELM: elm_varcon zisoi(0:)
          {"dzsoi_decomp", p.dzsoi_decomp},    // ELM: elm_varcon dzsoi_decomp
          {"rootprof_beta", p.rootprof_beta}}; // ELM: pftvarcon rootprof_beta(0:mxpft)
}

// The per-PFT tables: one field of an array of structs, by PFT. Plain
// overloads, one per table.
int SetPftField(const Kokkos::View<AllocPftParams *> &t, double AllocPftParams::*m, const double *v, int n) {
  auto h = Kokkos::create_mirror_view(t);
  Kokkos::deep_copy(h, t);
  for (int i = 0; i < n && i < static_cast<int>(t.extent(0)); ++i) h(i).*m = v[i];
  Kokkos::deep_copy(t, h);
  return 0;
}
int SetPftField(const Kokkos::View<PhenologyPftParams *> &t, double PhenologyPftParams::*m, const double *v, int n) {
  auto h = Kokkos::create_mirror_view(t);
  Kokkos::deep_copy(h, t);
  for (int i = 0; i < n && i < static_cast<int>(t.extent(0)); ++i) h(i).*m = v[i];
  Kokkos::deep_copy(t, h);
  return 0;
}
int SetPftField(const Kokkos::View<GapMortalityPftParams *> &t, double GapMortalityPftParams::*m, const double *v,
                int n) {
  auto h = Kokkos::create_mirror_view(t);
  Kokkos::deep_copy(h, t);
  for (int i = 0; i < n && i < static_cast<int>(t.extent(0)); ++i) h(i).*m = v[i];
  Kokkos::deep_copy(t, h);
  return 0;
}
int SetPftField(const Kokkos::View<FirePftParams *> &t, double FirePftParams::*m, const double *v, int n) {
  auto h = Kokkos::create_mirror_view(t);
  Kokkos::deep_copy(h, t);
  for (int i = 0; i < n && i < static_cast<int>(t.extent(0)); ++i) h(i).*m = v[i];
  Kokkos::deep_copy(t, h);
  return 0;
}
int SetPftField(const Kokkos::View<VegStructPftParams *> &t, double VegStructPftParams::*m, const double *v,
                int n) {
  auto h = Kokkos::create_mirror_view(t);
  Kokkos::deep_copy(h, t);
  for (int i = 0; i < n && i < static_cast<int>(t.extent(0)); ++i) h(i).*m = v[i];
  Kokkos::deep_copy(t, h);
  return 0;
}
int SetPftField(const Kokkos::View<CH4PftParams *> &t, double CH4PftParams::*m, const double *v, int n) {
  auto h = Kokkos::create_mirror_view(t);
  Kokkos::deep_copy(h, t);
  for (int i = 0; i < n && i < static_cast<int>(t.extent(0)); ++i) h(i).*m = v[i];
  Kokkos::deep_copy(t, h);
  return 0;
}

int SetPftField(const Kokkos::View<CropPftParams *> &t, double CropPftParams::*m, const double *v, int n) {
  auto h = Kokkos::create_mirror_view(t);
  Kokkos::deep_copy(h, t);
  for (int i = 0; i < n && i < static_cast<int>(t.extent(0)); ++i) h(i).*m = v[i];
  Kokkos::deep_copy(t, h);
  return 0;
}

/// ELM's per-PFT names (veg_vp / pftvarcon member, without the prefix).
const char *const kPftNames[] = {
    "woody",     "froot_leaf", "croot_stem", "stem_leaf", "flivewd",   "grperc",    "leafcn",
    "frootcn",   "livewdcn",   "deadwdcn",   "leafcp",    "frootcp",   "livewdcp",  "deadwdcp",
    "grpnow",    "fcur",       "nstor",      "br_xr",     "evergreen", "season_decid", "stress_decid",
    "leaf_long", "froot_long", "lflitcn",    "lflitcp",   "lf_flab",   "lf_fcel",   "lf_flig",
    "fr_flab",   "fr_fcel",    "fr_flig",    "needleleaf", "climatezone", "graminoid", "crop",
    "fsr_pft",   "fd_pft",     "cc_leaf",    "cc_lstem",  "cc_dstem",  "cc_other",  "fm_leaf",
    "fm_lstem",  "fm_lroot",   "fm_root",    "fm_droot",  "fm_other",  "slatop",    "dsladlai",
    "z0mr",      "displar",    "dwood",      "bendresist", "vegshape", "stocking",  "taper",
    "iscft",     "laimx",      "ztopmx",     "sai_lai",
    // Transient land use: AllocPftParams.
    "pconv",     "pprod10",    "pprod100",   "pprodharv10",
    // Crop phenology (crop plan C7): CropPftParams.
    "percrop",   "planttemp",  "minplanttemp", "gddmin",  "hybgdd",    "lfemerg",   "grnfill",
    "mxmat",     "baset",      "mxtmp",      "manunitro", "presharv",  "fyield",    "convfact",
    "minplantjday_nh", "minplantjday_sh", "maxplantjday_nh", "maxplantjday_sh",
    "crop_wcereal", "crop_corn", "crop_scereal", "crop_soybean", "crop_nsoybean",
    "senestemp", "min_days_senes", "crop_sugarcane",
    // Crop allocation (crop plan C8): CropPftParams.
    "arooti", "arootf", "aleaff", "astemf", "fleafi", "bfact", "declfact",
    "allconsl", "allconss", "fleafcn", "ffrootcn", "fstemcn", "graincn", "graincp"};

/// Set per-PFT member m (no prefix) in every table that holds it. The
/// tables hold every paramfile PFT (kELMSetNumPft), so more values than
/// that is a size error. Returns BGC_PARAM_UNKNOWN when no table does.
BgcParamStatus SetPft(BgcParams &p, const std::string &m, const double *v, int n) {
  int hit = 0, bad = 0;
  auto a = [&](double AllocPftParams::*f) { ++hit; bad += SetPftField(p.pft, f, v, n); };
  auto ph = [&](double PhenologyPftParams::*f) { ++hit; bad += SetPftField(p.phen_pft, f, v, n); };
  auto g = [&](double GapMortalityPftParams::*f) { ++hit; bad += SetPftField(p.gapm_pft, f, v, n); };
  auto fi = [&](double FirePftParams::*f) { ++hit; bad += SetPftField(p.fire_pft, f, v, n); };
  auto vs = [&](double VegStructPftParams::*f) { ++hit; bad += SetPftField(p.vegstruct_pft, f, v, n); };
  auto c4 = [&](double CH4PftParams::*f) { ++hit; bad += SetPftField(p.ch4_pft, f, v, n); };
  auto cr = [&](double CropPftParams::*f) { ++hit; bad += SetPftField(p.crop_pft, f, v, n); };
  // AllocPftParams
  if (m == "woody") { a(&AllocPftParams::woody); g(&GapMortalityPftParams::woody); fi(&FirePftParams::woody); vs(&VegStructPftParams::woody); }
  if (m == "froot_leaf") a(&AllocPftParams::froot_leaf);
  if (m == "croot_stem") a(&AllocPftParams::croot_stem);
  if (m == "stem_leaf") a(&AllocPftParams::stem_leaf);
  if (m == "flivewd") a(&AllocPftParams::flivewd);
  if (m == "grperc") a(&AllocPftParams::grperc);
  if (m == "leafcn") a(&AllocPftParams::leafcn);
  if (m == "frootcn") a(&AllocPftParams::frootcn);
  if (m == "livewdcn") a(&AllocPftParams::livewdcn);
  if (m == "deadwdcn") a(&AllocPftParams::deadwdcn);
  if (m == "leafcp") a(&AllocPftParams::leafcp);
  if (m == "frootcp") a(&AllocPftParams::frootcp);
  if (m == "livewdcp") a(&AllocPftParams::livewdcp);
  if (m == "deadwdcp") a(&AllocPftParams::deadwdcp);
  if (m == "grpnow") a(&AllocPftParams::grpnow);
  if (m == "fcur") a(&AllocPftParams::fcur);
  if (m == "nstor") a(&AllocPftParams::nstor);
  if (m == "br_xr") a(&AllocPftParams::br_xr);
  if (m == "pconv") a(&AllocPftParams::pconv);
  if (m == "pprod10") a(&AllocPftParams::pprod10);
  if (m == "pprod100") a(&AllocPftParams::pprod100);
  if (m == "pprodharv10") a(&AllocPftParams::pprodharv10);
  // PhenologyPftParams (the litter split also in FirePftParams)
  if (m == "evergreen") { ph(&PhenologyPftParams::evergreen); fi(&FirePftParams::evergreen); }
  if (m == "season_decid") ph(&PhenologyPftParams::season_decid);
  if (m == "stress_decid") ph(&PhenologyPftParams::stress_decid);
  if (m == "leaf_long") ph(&PhenologyPftParams::leaf_long);
  if (m == "froot_long") ph(&PhenologyPftParams::froot_long);
  if (m == "lflitcn") ph(&PhenologyPftParams::lflitcn);
  if (m == "lflitcp") ph(&PhenologyPftParams::lflitcp);
  if (m == "lf_flab") { ph(&PhenologyPftParams::lf_flab); fi(&FirePftParams::lf_flab); }
  if (m == "lf_fcel") { ph(&PhenologyPftParams::lf_fcel); fi(&FirePftParams::lf_fcel); }
  if (m == "lf_flig") { ph(&PhenologyPftParams::lf_flig); fi(&FirePftParams::lf_flig); }
  if (m == "fr_flab") { ph(&PhenologyPftParams::fr_flab); fi(&FirePftParams::fr_flab); }
  if (m == "fr_fcel") { ph(&PhenologyPftParams::fr_fcel); fi(&FirePftParams::fr_fcel); }
  if (m == "fr_flig") { ph(&PhenologyPftParams::fr_flig); fi(&FirePftParams::fr_flig); }
  // GapMortalityPftParams, FirePftParams, CH4PftParams
  if (m == "needleleaf") { g(&GapMortalityPftParams::needleleaf); fi(&FirePftParams::needleleaf); }
  if (m == "climatezone") { g(&GapMortalityPftParams::climatezone); fi(&FirePftParams::climatezone); }
  if (m == "graminoid") { fi(&FirePftParams::graminoid); c4(&CH4PftParams::graminoid); }
  if (m == "crop") { fi(&FirePftParams::crop); vs(&VegStructPftParams::crop); c4(&CH4PftParams::crop); }
  if (m == "fsr_pft") fi(&FirePftParams::fsr_pft);
  if (m == "fd_pft") fi(&FirePftParams::fd_pft);
  if (m == "cc_leaf") fi(&FirePftParams::cc_leaf);
  if (m == "cc_lstem") fi(&FirePftParams::cc_lstem);
  if (m == "cc_dstem") fi(&FirePftParams::cc_dstem);
  if (m == "cc_other") fi(&FirePftParams::cc_other);
  if (m == "fm_leaf") fi(&FirePftParams::fm_leaf);
  if (m == "fm_lstem") fi(&FirePftParams::fm_lstem);
  if (m == "fm_lroot") fi(&FirePftParams::fm_lroot);
  if (m == "fm_root") fi(&FirePftParams::fm_root);
  if (m == "fm_droot") fi(&FirePftParams::fm_droot);
  if (m == "fm_other") fi(&FirePftParams::fm_other);
  // VegStructPftParams
  if (m == "slatop") vs(&VegStructPftParams::slatop);
  if (m == "dsladlai") vs(&VegStructPftParams::dsladlai);
  if (m == "z0mr") vs(&VegStructPftParams::z0mr);
  if (m == "displar") vs(&VegStructPftParams::displar);
  if (m == "dwood") vs(&VegStructPftParams::dwood);
  if (m == "bendresist") vs(&VegStructPftParams::bendresist);
  if (m == "vegshape") vs(&VegStructPftParams::vegshape);
  if (m == "stocking") vs(&VegStructPftParams::stocking);
  if (m == "taper") vs(&VegStructPftParams::taper);
  if (m == "iscft") { fi(&FirePftParams::iscft); vs(&VegStructPftParams::iscft); cr(&CropPftParams::iscft); }
  if (m == "laimx") vs(&VegStructPftParams::laimx);
  if (m == "ztopmx") vs(&VegStructPftParams::ztopmx);
  if (m == "sai_lai") vs(&VegStructPftParams::sai_lai);
  // CropPftParams
  if (m == "percrop") cr(&CropPftParams::percrop);
  if (m == "planttemp") cr(&CropPftParams::planttemp);
  if (m == "minplanttemp") cr(&CropPftParams::minplanttemp);
  if (m == "gddmin") cr(&CropPftParams::gddmin);
  if (m == "hybgdd") cr(&CropPftParams::hybgdd);
  if (m == "lfemerg") cr(&CropPftParams::lfemerg);
  if (m == "grnfill") cr(&CropPftParams::grnfill);
  if (m == "mxmat") cr(&CropPftParams::mxmat);
  if (m == "baset") cr(&CropPftParams::baset);
  if (m == "mxtmp") cr(&CropPftParams::mxtmp);
  if (m == "manunitro") cr(&CropPftParams::manunitro);
  if (m == "presharv") cr(&CropPftParams::presharv);
  if (m == "fyield") cr(&CropPftParams::fyield);
  if (m == "convfact") cr(&CropPftParams::convfact);
  if (m == "minplantjday_nh") cr(&CropPftParams::minplantjday_nh);
  if (m == "minplantjday_sh") cr(&CropPftParams::minplantjday_sh);
  if (m == "maxplantjday_nh") cr(&CropPftParams::maxplantjday_nh);
  if (m == "maxplantjday_sh") cr(&CropPftParams::maxplantjday_sh);
  if (m == "crop_wcereal") cr(&CropPftParams::wcereal);
  if (m == "crop_corn") cr(&CropPftParams::corn);
  if (m == "crop_scereal") cr(&CropPftParams::scereal);
  if (m == "crop_soybean") cr(&CropPftParams::soybean);
  if (m == "crop_nsoybean") cr(&CropPftParams::nsoybean);
  if (m == "senestemp") cr(&CropPftParams::senestemp);
  if (m == "min_days_senes") cr(&CropPftParams::min_days_senes);
  if (m == "crop_sugarcane") cr(&CropPftParams::sugarcane);
  if (m == "arooti") cr(&CropPftParams::arooti);
  if (m == "arootf") cr(&CropPftParams::arootf);
  if (m == "aleaff") cr(&CropPftParams::aleaff);
  if (m == "astemf") cr(&CropPftParams::astemf);
  if (m == "fleafi") cr(&CropPftParams::fleafi);
  if (m == "bfact") cr(&CropPftParams::bfact);
  if (m == "declfact") cr(&CropPftParams::declfact);
  if (m == "allconsl") cr(&CropPftParams::allconsl);
  if (m == "allconss") cr(&CropPftParams::allconss);
  if (m == "fleafcn") cr(&CropPftParams::fleafcn);
  if (m == "ffrootcn") cr(&CropPftParams::ffrootcn);
  if (m == "fstemcn") cr(&CropPftParams::fstemcn);
  if (m == "graincn") cr(&CropPftParams::graincn);
  if (m == "graincp") cr(&CropPftParams::graincp);
  // Unknown first: a PFT x level array no table holds (ELM's
  // KM_MINSURF_P_vr) is not a size error.
  if (hit == 0) return BGC_PARAM_UNKNOWN;
  if (n > static_cast<int>(p.pft.extent(0))) return BGC_PARAM_SIZE;
  return bad ? BGC_PARAM_SIZE : BGC_PARAM_OK;
}

} // namespace

BgcParamStatus SetBgcParam(BgcParams &p, const std::string &name, const double *v, int n) {
  if (n < 1 || v == nullptr) return BGC_PARAM_SIZE;
  for (const auto &s : Scalars(p))
    if (name == s.name) {
      if (n != 1) return BGC_PARAM_SIZE;
      for (const Slot &t : s.to) Put(t, v[0]);
      return BGC_PARAM_OK;
    }
  for (const auto &a : Arrays(p))
    if (name == a.name) {
      if (n > a.first + a.size) return BGC_PARAM_SIZE;
      for (int k = a.first; k < n; ++k) {
        if (a.d) a.d[k - a.first] = v[k];
        if (a.i) a.i[k - a.first] = static_cast<int>(std::lround(v[k]));
      }
      return BGC_PARAM_OK;
    }
  // pft%rootprof_beta is ELM's pftvarcon name for the view.
  const std::string vname = name == "pft%rootprof_beta" ? "rootprof_beta" : name;
  for (const auto &w : Views(p))
    if (vname == w.name) {
      // Levels: exactly the view's; PFTs: at most one per paramfile PFT.
      const bool pft = vname == "rootprof_beta";
      if (!pft && n != static_cast<int>(w.v.extent(0))) return BGC_PARAM_SIZE;
      if (pft && n > static_cast<int>(w.v.extent(0))) return BGC_PARAM_SIZE;
      auto h = Kokkos::create_mirror_view(w.v);
      Kokkos::deep_copy(h, w.v);
      for (int k = 0; k < n && k < static_cast<int>(w.v.extent(0)); ++k) h(k) = v[k];
      Kokkos::deep_copy(w.v, h);
      return BGC_PARAM_OK;
    }
  // Per-PFT: veg_vp (vp%) and pftvarcon (pft%) name the same array.
  for (const char *pre : {"vp%", "pft%"}) {
    const std::string sp(pre);
    if (name.compare(0, sp.size(), sp) == 0) return SetPft(p, name.substr(sp.size()), v, n);
  }
  return BGC_PARAM_UNKNOWN;
}

void FinishBgcParams(BgcParams &p) { SetDecompCascadeFlagsCN(p.con); }

std::vector<std::string> BgcParamNames() {
  BgcParams p;
  std::vector<std::string> out;
  for (const auto &s : Scalars(p)) out.push_back(s.name);
  for (const auto &a : Arrays(p)) out.push_back(a.name);
  out.push_back("zsoi");
  out.push_back("zisoi");
  out.push_back("dzsoi_decomp");
  out.push_back("pft%rootprof_beta");
  for (const char *m : kPftNames) out.push_back(std::string("vp%") + m);
  return out;
}

} // namespace KELM
