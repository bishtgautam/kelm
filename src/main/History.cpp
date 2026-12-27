/// @file History.cpp
/// Minimal monthly (h0-equivalent) history output: masterlist registration,
/// activation, per-step device accumulation, and month-end
/// normalize/read-back/reset.
///
/// See plans/active/2026_08_23_kelm_history_output_plan.md ("Design — C++
/// side") for the design this implements, including why the earlier
/// hardcoded-struct and always-fence drafts were wrong.

#include "kELM.h"
#include "main/ELMImpl.h"
#include "dyn_subgrid/dynSubgridDriver.h"
#include "main/UrbanSurface.h"
#include "utils/GetViewHelpers.h"
#include "main/HistData.h"
#include "utils/Validation.h"
#include "utils/Timers.h"

#include <Kokkos_Core.hpp>

#include <cstring>
#include <stdexcept>
#include <type_traits>
#include <vector>

// Complete the opaque handle type (same bridge as kELM.cpp / kELMSetters.cpp).
struct _p_kELM : public KELM::_p_kELM {
  using KELM::_p_kELM::_p_kELM;
};

namespace KELM {

namespace {

/// Register one masterlist entry. Internal-only (called from kELMCreate,
/// right after the source View already exists) — not part of the C API,
/// since *what* fields exist is a compile-time property (a new
/// RegisterHistoryField call plus a rebuild), unlike activation.
void RegisterHistoryField(_p_kELM &elm, const std::string &name,
                          HistLevel level, Array1DReal source,
                          const std::string &units,
                          const std::string &long_name, bool default_active,
                          AvgFlag avgflag = AvgFlag::AVG,
                          Array1DReal source2 = Array1DReal()) {
  if (elm.hist.by_name.count(name) != 0) {
    throw std::logic_error("RegisterHistoryField: duplicate name " + name);
  }
  if (source2.data() != nullptr && level != HistLevel::COL) {
    throw std::logic_error("RegisterHistoryField: product fields are COL-only, "
                           "got " + name);
  }
  HistFieldDef f;
  f.name = name;
  f.units = units;
  f.long_name = long_name;
  f.level = level;
  f.avgflag = avgflag;
  f.default_active = default_active;
  f.source = source;
  f.source2 = source2;
  elm.hist.by_name[name] = elm.hist.masterlist.size();
  elm.hist.masterlist.push_back(std::move(f));
}

/// Register one multi-level (column, level) field -- ELM's hist_addfld2d on
/// levgrnd. Always the natural column's value; see HistFieldDef::source2d.
void RegisterHistoryField2D(_p_kELM &elm, const std::string &name,
                            Array2DReal source2d, const std::string &units,
                            const std::string &long_name, bool default_active,
                            const std::string &levdim = "levgrnd") {
  if (elm.hist.by_name.count(name) != 0) {
    throw std::logic_error("RegisterHistoryField2D: duplicate name " + name);
  }
  HistFieldDef f;
  f.name = name;
  f.units = units;
  f.long_name = long_name;
  f.level = HistLevel::COL;
  f.avgflag = AvgFlag::AVG;
  f.default_active = default_active;
  f.source2d = source2d;
  f.levdim = levdim;
  elm.hist.by_name[name] = elm.hist.masterlist.size();
  elm.hist.masterlist.push_back(std::move(f));
}

/// A structurally known field (HistFieldDef::is_const): `value` on every
/// cell, single-level.
void RegisterConstField(_p_kELM &elm, const std::string &name, double value,
                        const std::string &units, const std::string &long_name) {
  RegisterHistoryField(elm, name, HistLevel::COL, Array1DReal(), units, long_name,
                       true);
  HistFieldDef &f = elm.hist.masterlist.back();
  f.is_const = true;
  f.const_val = value;
}

/// ELM's rural (_R) variant of a registered field: the same quantity
/// averaged over the soil landunits only (ELM set_spec=spval: missing over
/// lake and urban). It copies the base field's natural source and drops its
/// lake and urban values.
void RegisterRuralVariant(_p_kELM &elm, const std::string &base,
                          const std::string &name, const std::string &long_name) {
  if (elm.hist.by_name.count(name) != 0) {
    throw std::logic_error("RegisterRuralVariant: duplicate name " + name);
  }
  HistFieldDef f = elm.hist.masterlist[elm.hist.by_name.at(base)];
  f.name = name;
  f.long_name = long_name;
  f.default_active = true;
  f.urban_rule = UrbanRule::NATURAL_ONLY;
  f.lake_rule = LakeRule::NATURAL_ONLY;
  f.lake_name.clear();
  f.lake_name2.clear();
  elm.hist.by_name[name] = elm.hist.masterlist.size();
  elm.hist.masterlist.push_back(std::move(f));
}

/// PATCH_TO_COL's reduction assumes sum(wtcol) over a column's patch range
/// is 1.0 (see plan: "PATCH_TO_COL's missing-value handling, scoped down,
/// not skipped" — kELM's fixed-subgrid twins have no dynamic land use or
/// spval-masked patches, so this invariant should always hold; check it
/// rather than assume it, in the spirit of
/// kelm_kokkos_check_map_invariants). Host-side, topology-only — cheap at
/// v1 field/column counts.
bool CheckWtcolInvariant(const _p_kELM &elm) {
  const int numCols = elm.numNaturalColumns;
  auto npfts_h = Kokkos::create_mirror_view(elm.naturalCol.col_npfts);
  auto pfti_h = Kokkos::create_mirror_view(elm.naturalCol.col_pfti);
  auto wtcol_h = Kokkos::create_mirror_view(elm.naturalPatch.wtcol);
  Kokkos::deep_copy(npfts_h, elm.naturalCol.col_npfts);
  Kokkos::deep_copy(pfti_h, elm.naturalCol.col_pfti);
  Kokkos::deep_copy(wtcol_h, elm.naturalPatch.wtcol);

  constexpr double kTol = 1.0e-6;
  for (int c = 0; c < numCols; ++c) {
    double sum = 0.0;
    const int np = npfts_h(c);
    const int p0 = pfti_h(c);
    for (int pi = 0; pi < np; ++pi) sum += wtcol_h(p0 + pi);
    if (Kokkos::abs(sum - 1.0) > kTol) return false;
  }
  return true;
}

/// Shared by kELMHistoryActivate and kELMHistoryActivateDefaults.
kELMErrorCode ActivateIndex(_p_kELM &elm, size_t idx) {
  HistFieldDef &f = elm.hist.masterlist[idx];
  if (f.active) return KELM_ERR_INVALID_ARGUMENT; // duplicate activation

  if (f.level == HistLevel::PATCH_TO_COL && !CheckWtcolInvariant(elm)) {
    return KELM_ERR_INTERNAL;
  }

  if (f.lake2d > 0 || f.glc2d > 0 || f.source2d.data() != nullptr || f.bgc_nlev > 0) {
    // Multi-level: the source's level extent is only known once allocated;
    // a lake-only field is on levlak, a glacier-only one on levgrnd.
    if (f.lake2d > 0) {
      f.nlev = NLEVLAK;
    } else if (f.glc2d > 0) {
      f.nlev = NLEVGRND;
    } else if (f.bgc_nlev > 0) {
      f.nlev = f.bgc_nlev;
    } else {
      if (static_cast<int>(f.source2d.extent(0)) < elm.numNaturalColumns ||
          f.source2d.extent(1) == 0) {
        return KELM_ERR_INTERNAL;
      }
      f.nlev = static_cast<int>(f.source2d.extent(1));
    }
    f.hbuf2d = Array2DReal("hist_hbuf2d_" + f.name, elm.numNaturalColumns, f.nlev);
    Kokkos::deep_copy(f.hbuf2d, 0.0);
    f.active = true;
    elm.hist.active.push_back(idx);
    return KELM_SUCCESS;
  }

  f.hbuf = Array1DReal("hist_hbuf_" + f.name, elm.numNaturalColumns);
  Kokkos::deep_copy(f.hbuf, 0.0);
  f.active = true;
  elm.hist.active.push_back(idx);
  return KELM_SUCCESS;
}

/// Copy a std::string into a caller-owned char buffer, always
/// NUL-terminated (truncated if it doesn't fit).
void CopyToBuffer(const std::string &s, char *buf, int buflen) {
  if (buflen <= 0) return;
  const int n = std::min<int>(buflen - 1, static_cast<int>(s.size()));
  std::memcpy(buf, s.data(), n);
  buf[n] = '\0';
}

void SetLakeRule(_p_kELM &elm, const std::string &name, LakeRule rule,
                 const std::string &lake_name = "",
                 const std::string &lake_name2 = "", double lake_const = 0.0) {
  const auto it = elm.hist.by_name.find(name);
  if (it == elm.hist.by_name.end()) {
    throw std::logic_error("SetLakeRule: unknown field " + name);
  }
  HistFieldDef &f = elm.hist.masterlist[it->second];
  f.lake_rule = rule;
  f.lake_name = lake_name;
  f.lake_name2 = lake_name2;
  f.lake_const = lake_const;
}

/// lakeCol field by name. Resolved per accumulate call, never stored: the
/// lake surface is allocated after the fields are registered. A field ELM
/// keeps on the lake patch is lakeCol's too (one patch, weight 1, per column).
Array1DReal LakeView(_p_kELM &e, LakeRule rule, const std::string &n) {
  if (rule == LakeRule::COL || rule == LakeRule::LAKE_ONLY_COL) {
    auto &c = e.lakeCol;
    if (n == "t_grnd") return c.t_grnd;
    if (n == "h2osno") return c.h2osno;
    if (n == "snow_depth") return c.snow_depth;
    if (n == "frac_sno_eff") return c.frac_sno_eff;
    if (n == "snowdp") return e.lakeSnowdp;
    if (n == "vlc_trb1") return e.dustLake.vlc_trb1;
    if (n == "vlc_trb2") return e.dustLake.vlc_trb2;
    if (n == "vlc_trb3") return e.dustLake.vlc_trb3;
    if (n == "vlc_trb4") return e.dustLake.vlc_trb4;
    if (n == "qflx_surf") return c.qflx_surf;
    if (n == "errh2o") return c.errh2o;
    if (n == "dwb") return c.dwb;
    if (n == "errh2osno") return c.errh2osno;
    if (n == "snow_sources") return c.snow_sources;
    if (n == "snow_sinks") return c.snow_sinks;
    if (n == "qflx_qrgwl") return c.qflx_qrgwl;
    if (n == "endwb") return c.endwb;
    if (n == "begwb") return c.begwb;
    if (n == "qflx_sl_top_soil") return c.qflx_sl_top_soil;
    if (n == "forc_rain") return c.forc_rain;
    if (n == "forc_snow") return c.forc_snow;
    if (n == "lake_icethick") return c.lake_icethick;
    if (n == "savedtke1") return c.savedtke1;
    if (n == "qflx_runoff") return c.qflx_runoff;
    if (n == "qflx_snow_melt") return c.qflx_snow_melt;
    if (n == "qflx_snofrz") return c.qflx_snofrz;
    if (n == "snowice") return c.snowice;
    if (n == "snowliq") return c.snowliq;
    if (n == "h2osno_top") return c.h2osno_top;
    auto &h = e.hist;
    if (n == "dg_bc_col") return h.dg_lk_bc_col;
    if (n == "dg_bc_top") return h.dg_lk_bc_top;
    if (n == "dg_oc_col") return h.dg_lk_oc_col;
    if (n == "dg_oc_top") return h.dg_lk_oc_top;
    if (n == "dg_dst_col") return h.dg_lk_dst_col;
    if (n == "dg_dst_top") return h.dg_lk_dst_top;
    if (n == "t_veg") return c.t_veg;
    if (n == "t_ref2m") return c.t_ref2m;
    if (n == "q_ref2m") return c.q_ref2m;
    if (n == "fsa") return c.fsa;
    if (n == "fsr") return c.fsr;
    if (n == "sabg") return c.sabg;
    if (n == "eflx_lwrad_net") return c.eflx_lwrad_net;
    if (n == "eflx_lwrad_out") return c.eflx_lwrad_out;
    if (n == "eflx_sh_tot") return c.eflx_sh_tot;
    if (n == "eflx_lh_tot") return c.eflx_lh_tot;
    if (n == "taux") return c.taux;
    if (n == "tauy") return c.tauy;
    if (n == "qflx_evap_soi") return c.qflx_evap_soi;
    if (n == "qflx_evap_tot") return c.qflx_evap_tot;
    if (n == "errsol") return c.errsol;
    if (n == "errseb") return c.errseb;
    if (n == "eflx_grnd_lake") return c.eflx_grnd_lake;
    if (n == "eflx_soil_grnd") return c.eflx_soil_grnd;
    if (n == "rh_ref2m") return c.rh_ref2m;
    if (n == "qflx_prec_grnd") return c.qflx_prec_grnd;
    if (n == "fsr_nir_d") return c.fsr_nir_d;
    if (n == "fsr_nir_i") return c.fsr_nir_i;
    if (n == "fsr_vis_d") return c.fsr_vis_d;
    if (n == "fsr_vis_i") return c.fsr_vis_i;
  }
  throw std::logic_error("LakeView: no lake field " + n);
}

/// The glacier counterpart of SetLakeRule. Fields kELM does not register are
/// skipped: the rule table follows ELM's h0 list, which is longer.
void SetGlacierRule(_p_kELM &elm, const std::string &name, GlacierRule rule,
                    const std::string &glc_name = "",
                    const std::string &glc_name2 = "", double glc_const = 0.0) {
  const auto it = elm.hist.by_name.find(name);
  if (it == elm.hist.by_name.end()) return;
  HistFieldDef &f = elm.hist.masterlist[it->second];
  f.glc_rule = rule;
  f.glc_name = glc_name;
  f.glc_name2 = glc_name2;
  f.glc_const = glc_const;
}

/// glacier field by name (the patch is merged into the column).
Array1DReal GlacierView(_p_kELM &e, const std::string &n) {
  auto &g = e.glacier;
  if (n == "t_grnd") return g.t_grnd;
  if (n == "t_h2osfc") return g.t_h2osfc;
  if (n == "h2osno") return g.snowsoil.h2osno;
  if (n == "snow_depth") return g.snowsoil.snow_depth;
  if (n == "frac_sno") return g.snowsoil.frac_sno;
  if (n == "frac_sno_eff") return g.snowsoil.frac_sno_eff;
  if (n == "qflx_snow_melt") return g.snowsoil.qflx_snow_melt;
  if (n == "errh2o") return g.errh2o;
  if (n == "errh2osno") return g.errh2osno;
  if (n == "snow_sources") return g.snow_sources;
  if (n == "snow_sinks") return g.snow_sinks;
  if (n == "dwb") return g.dwb;
  if (n == "begwb") return g.begwb;
  if (n == "endwb") return g.endwb;
  if (n == "qflx_qrgwl") return g.qflx_qrgwl;
  if (n == "qflx_runoff") return g.qflx_runoff;
  if (n == "qflx_sl_top_soil") return g.snowsoil.qflx_sl_top_soil;
  if (n == "qflx_snwcp_ice") return g.qflx_snwcp_ice_col;
  if (n == "qflx_prec_grnd") return g.qflx_prec_grnd;
  if (n == "forc_rain") return g.forc_rain;
  if (n == "forc_snow") return g.forc_snow;
  if (n == "forc_t") return g.forc_t_col;
  if (n == "t_ref2m") return g.t_ref2m;
  if (n == "q_ref2m") return g.q_ref2m;
  if (n == "rh_ref2m") return g.rh_ref2m;
  if (n == "fsa") return g.fsa;
  if (n == "fsr") return g.fsr;
  if (n == "sabg") return g.sabg;
  if (n == "fsr_nir_d") return g.fsr_nir_d;
  if (n == "fsr_nir_i") return g.fsr_nir_i;
  if (n == "fsr_vis_d") return g.fsr_vis_d;
  if (n == "fsr_vis_i") return g.fsr_vis_i;
  if (n == "eflx_lwrad_net") return g.eflx_lwrad_net;
  if (n == "eflx_lwrad_out") return g.eflx_lwrad_out;
  if (n == "eflx_sh_tot") return g.eflx_sh_tot;
  if (n == "eflx_sh_grnd") return g.eflx_sh_grnd;
  if (n == "eflx_lh_tot") return g.eflx_lh_tot;
  if (n == "eflx_lh_grnd") return g.eflx_lh_grnd;
  if (n == "eflx_soil_grnd") return g.eflx_soil_grnd;
  if (n == "taux") return g.taux;
  if (n == "tauy") return g.tauy;
  if (n == "qflx_evap_soi") return g.qflx_evap_soi;
  if (n == "qflx_evap_tot") return g.qflx_evap_tot;
  if (n == "errseb") return g.errseb;
  if (n == "errsol") return g.errsol;
  if (n == "errsoi") return g.errsoi_col;
  if (n == "u10") return g.fvdiag.u10_elm;
  if (n == "vlc_trb1") return e.dustGlacier.vlc_trb1;
  if (n == "vlc_trb2") return e.dustGlacier.vlc_trb2;
  if (n == "vlc_trb3") return e.dustGlacier.vlc_trb3;
  if (n == "vlc_trb4") return e.dustGlacier.vlc_trb4;
  if (n == "qflx_glcice_diag") return g.qflx_glcice_diag;
  if (n == "qflx_glcice_frz_diag") return g.qflx_glcice_frz_diag;
  if (n == "qflx_glcice_melt_diag") return g.qflx_glcice_melt_diag;
  auto &h = e.hist;
  if (n == "dg_snowliq") return h.dg_glc_snowliq;
  if (n == "dg_snowice") return h.dg_glc_snowice;
  if (n == "dg_h2osno_top") return h.dg_glc_h2osno_top;
  if (n == "dg_qsnofrz") return h.dg_glc_qsnofrz;
  if (n == "dg_bc_col") return h.dg_glc_bc_col;
  if (n == "dg_bc_top") return h.dg_glc_bc_top;
  if (n == "dg_oc_col") return h.dg_glc_oc_col;
  if (n == "dg_oc_top") return h.dg_glc_oc_top;
  if (n == "dg_dst_col") return h.dg_glc_dst_col;
  if (n == "dg_dst_top") return h.dg_glc_dst_top;
  if (n == "dg_tsoi10") return h.dg_glc_tsoi10;
  if (n == "dg_tws") return h.dg_glc_tws;
  throw std::logic_error("GlacierView: no glacier field " + n);
}

void SetUrbanRule(_p_kELM &elm, const std::string &name, UrbanRule rule,
                  UrbanScale scale = UrbanScale::UNITY,
                  const std::string &urban_name = "", double urban_const = 0.0,
                  const std::string &urban_name2 = "") {
  const auto it = elm.hist.by_name.find(name);
  if (it == elm.hist.by_name.end()) {
    throw std::logic_error("SetUrbanRule: unknown field " + name);
  }
  HistFieldDef &f = elm.hist.masterlist[it->second];
  f.urban_rule = rule;
  f.urban_scale = scale;
  f.urban_name = urban_name;
  f.urban_const = urban_const;
  f.urban_name2 = urban_name2;
}

/// Urban surface s's field by name (s in ELM's column order: roof, sunlit
/// wall, shaded wall, impervious road, pervious road), indexed by urban
/// landunit; resolved per accumulate call (the urban surface is coupled
/// after the fields are registered). A wall's snow and water fields read its
/// stand-ins (zero, as ELM's wall columns hold); the aerosol deposition
/// totals, a cell flux ELM writes on every column, read the roof's.
Array1DReal UrbanView(_p_kELM &e, UrbanRule rule, const std::string &n, int s) {
  const bool wall = (s == 1 || s == 2);
  const bool dep = (n == "flx_bc_dep" || n == "flx_oc_dep" || n == "flx_dst_dep");
  const UrbanSurfaceRef r = MakeUrbanSurfaceRef(e, (wall && dep) ? 0 : s);
  if (rule == UrbanRule::COL || rule == UrbanRule::URBAN_ONLY_COL) {
    if (n == "t_grnd") return r.energy.t_grnd;
    if (n == "h2osno") return r.snowsoil.h2osno;
    if (n == "snow_depth") return r.snowsoil.snow_depth;
    if (n == "frac_sno") return r.snowsoil.frac_sno;
    if (n == "frac_sno_eff") return r.snowsoil.frac_sno_eff;
    if (n == "t_h2osfc") return r.energy.t_h2osfc;
    if (n == "qflx_surf") return r.water.qflx_surf;
    if (n == "errh2o") return r.water.errh2o;
    if (n == "dwb") return r.water.dwb;
    if (n == "errh2osno") return r.water.errh2osno;
    if (n == "qflx_drain") return r.water.qflx_drain;
    if (n == "qflx_drain_perched") return r.water.qflx_drain_perched;
    if (n == "qflx_evap_tot_col") return r.water.qflx_evap_tot_col;
    if (n == "qflx_h2osfc_surf") return r.water.qflx_h2osfc_surf;
    if (n == "qflx_qrgwl") return r.water.qflx_qrgwl;
    if (n == "endwb") return r.water.endwb;
    if (n == "begwb") return r.water.begwb;
    if (n == "snow_sources") return r.water.snow_sources;
    if (n == "snow_sinks") return r.water.snow_sinks;
    if (n == "h2osno_old") return r.water.h2osno_old;
    if (n == "qflx_sl_top_soil") return r.snowsoil.qflx_sl_top_soil;
    if (n == "qflx_h2osfc_to_ice") return r.energy.qflx_h2osfc_to_ice;
    if (n == "qflx_snwcp_ice_col") return r.water.qflx_snwcp_ice_col;
    if (n == "t_building") return r.energy.t_building;
    if (n == "eflx_urban_ac") return r.energy.eflx_urban_ac;
    if (n == "eflx_urban_heat") return r.energy.eflx_urban_heat;
    if (n == "flx_bc_dep") return r.snowsoil.flx_bc_dep;
    if (n == "flx_oc_dep") return r.snowsoil.flx_oc_dep;
    if (n == "flx_dst_dep") return r.snowsoil.flx_dst_dep;
    if (n == "errsoi_col") return r.energy.errsoi_col;
    if (n == "qflx_infl") return r.water.qflx_infl;
    if (n == "qflx_rsub_sat") return r.water.qflx_rsub_sat;
    if (n == "qflx_runoff") return r.water.qflx_runoff;
    if (n == "qflx_snow_melt") return r.snowsoil.qflx_snow_melt;
    auto &h = e.hist;
    if (n == "dg_snowice") return h.dg_u_snowice[s];
    if (n == "dg_snowliq") return h.dg_u_snowliq[s];
    if (n == "dg_h2osno_top") return h.dg_u_h2osno_top[s];
    if (n == "dg_qsnofrz") return h.dg_u_qsnofrz[s];
    if (n == "dg_bc_col") return h.dg_u_bc_col[s];
    if (n == "dg_bc_top") return h.dg_u_bc_top[s];
    if (n == "dg_oc_col") return h.dg_u_oc_col[s];
    if (n == "dg_oc_top") return h.dg_u_oc_top[s];
    if (n == "dg_dst_col") return h.dg_u_dst_col[s];
    if (n == "dg_dst_top") return h.dg_u_dst_top[s];
  } else {
    if (n == "t_veg") return r.energy.t_veg;
    if (n == "t_ref2m") return r.energy.t_ref2m;
    if (n == "q_ref2m") return r.energy.q_ref2m;
    if (n == "taux") return r.energy.taux;
    if (n == "tauy") return r.energy.tauy;
    if (n == "errseb") return r.energy.errseb;
    if (n == "fsa") return r.energy.fsa;
    if (n == "fsr") return r.energy.fsr;
    if (n == "sabg") return r.energy.sabg;
    if (n == "eflx_lwrad_net") return r.energy.eflx_lwrad_net;
    if (n == "eflx_lwrad_out") return r.energy.eflx_lwrad_out;
    if (n == "eflx_sh_tot") return r.energy.eflx_sh_tot;
    if (n == "eflx_lh_tot") return r.energy.eflx_lh_tot;
    if (n == "qflx_evap_soi") return r.water.qflx_evap_soi;
    if (n == "qflx_tran_veg") return r.water.qflx_tran_veg;
    if (n == "eflx_wasteheat") return r.energy.eflx_wasteheat;
    if (n == "eflx_heat_from_ac") return r.energy.eflx_heat_from_ac;
    if (n == "forc_rain") return r.forcRain;
    if (n == "forc_snow") return r.forcSnow;
    if (n == "eflx_lh_vegt") return r.energy.eflx_lh_vegt;
    if (n == "eflx_lh_grnd") return r.energy.eflx_lh_grnd;
    if (n == "eflx_sh_grnd") return r.energy.eflx_sh_grnd;
    if (n == "eflx_soil_grnd") return r.energy.eflx_soil_grnd;
    if (n == "fsr_nir_d") return r.energy.fsr_nir_d;
    if (n == "fsr_nir_i") return r.energy.fsr_nir_i;
    if (n == "fsr_vis_d") return r.energy.fsr_vis_d;
    if (n == "fsr_vis_i") return r.energy.fsr_vis_i;
    if (n == "rh_ref2m") return r.energy.rh_ref2m;
    if (n == "qflx_prec_grnd") return r.water.qflx_prec_grnd;
    // DustDryDep: one value per landunit (ELM's urban fv and ram1 are
    // landunit values), the same on every surface's patch.
    if (n == "vlc_trb1") return e.dustUrban.vlc_trb1;
    if (n == "vlc_trb2") return e.dustUrban.vlc_trb2;
    if (n == "vlc_trb3") return e.dustUrban.vlc_trb3;
    if (n == "vlc_trb4") return e.dustUrban.vlc_trb4;
  }
  throw std::logic_error("UrbanView: no urban field " + n);
}

/// Each field's value over urban, from ELM's own h0 over a 100% urban cell
/// (brazil_urban100, January): '_' (spval) -> NATURAL_ONLY; identically 0
/// -> ZERO; otherwise the urban surface's field, averaged over the
/// landunit's columns with the c2l_scale_type ELM's hist_addfld gives it.
void RegisterUrbanRules(_p_kELM &elm) {
  using R = UrbanRule;
  using S = UrbanScale;
  SetUrbanRule(elm, "TG", R::COL, S::URBANS, "t_grnd");
  for (auto nm : {std::make_pair("H2OSNO", "h2osno"), std::make_pair("SNOW_DEPTH", "snow_depth"),
                  std::make_pair("FSNO", "frac_sno"), std::make_pair("QOVER", "qflx_surf"),
                  std::make_pair("DWB", "dwb"), std::make_pair("ERRH2OSNO", "errh2osno"),
                  std::make_pair("ERRH2OSNO_MAX", "errh2osno"), std::make_pair("ERRH2OSNO_MIN", "errh2osno"),
                  std::make_pair("SNOW_SOURCES", "snow_sources"), std::make_pair("SNOW_SINKS", "snow_sinks"),
                  std::make_pair("QDRAI", "qflx_drain"), std::make_pair("QDRAI_PERCH", "qflx_drain_perched"),
                  std::make_pair("QFLX_EVAP_TOT", "qflx_evap_tot_col")})
    SetUrbanRule(elm, nm.first, R::COL, S::URBANF, nm.second);
  SetUrbanRule(elm, "SNOWDP", R::COL, S::URBANF, "snow_depth", 0.0, "frac_sno_eff");
  for (auto nm : {std::make_pair("TH2OSFC", "t_h2osfc"), std::make_pair("ERRH2O", "errh2o"),
                  std::make_pair("ERRH2O_MAX", "errh2o"), std::make_pair("ERRH2O_MIN", "errh2o"),
                  std::make_pair("ENDWB", "endwb"), std::make_pair("BEGWB", "begwb"),
                  std::make_pair("QFLX_QRGWL", "qflx_qrgwl"), std::make_pair("QFLX_H2OSFC_SURF", "qflx_h2osfc_surf"),
                  std::make_pair("H2OSNO_OLD", "h2osno_old"), std::make_pair("QFLX_SL_TOP_SOIL", "qflx_sl_top_soil"),
                  std::make_pair("QFLX_H2OSFC_TO_ICE", "qflx_h2osfc_to_ice"),
                  std::make_pair("QFLX_SNWCP_ICE_COL", "qflx_snwcp_ice_col")})
    SetUrbanRule(elm, nm.first, R::COL, S::UNITY, nm.second);
  for (auto nm : {std::make_pair("TV", "t_veg"), std::make_pair("TSA", "t_ref2m"),
                  std::make_pair("Q2M", "q_ref2m"), std::make_pair("TAUX", "taux"),
                  std::make_pair("TAUY", "tauy"), std::make_pair("ERRSEB", "errseb")})
    SetUrbanRule(elm, nm.first, R::PATCH, S::UNITY, nm.second);
  for (auto nm : {std::make_pair("FSA", "fsa"), std::make_pair("FSR", "fsr"),
                  std::make_pair("SABG", "sabg"), std::make_pair("FIRA", "eflx_lwrad_net"),
                  std::make_pair("FIRE", "eflx_lwrad_out"), std::make_pair("FSH", "eflx_sh_tot"),
                  std::make_pair("EFLX_LH_TOT", "eflx_lh_tot"), std::make_pair("QSOIL", "qflx_evap_soi"),
                  std::make_pair("QVEGT", "qflx_tran_veg")})
    SetUrbanRule(elm, nm.first, R::PATCH, S::URBANF, nm.second);
  for (const char *n : {"H2OCAN", "H2OCAN_COL", "ELAI", "ESAI", "LAISUN", "LAISHA",
                        "SABV", "QVEGE", "H2OSFC", "SABG_CHK"})
    SetUrbanRule(elm, n, R::ZERO);
  for (const char *n : {"INT_SNOW", "FSAT", "FCOV", "ZWT", "SoilAlpha", "ERRSOL",
                        "BTRAN", "SABG_PEN", "LAKEICETHICK", "TKE1", "EFLX_GRND_LAKE"})
    SetUrbanRule(elm, n, R::NATURAL_ONLY);
  // The cell's forcing, the same on every column (ELM writes it per topounit).
  SetUrbanRule(elm, "RAIN", R::PATCH, S::UNITY, "forc_rain");
  SetUrbanRule(elm, "SNOW", R::PATCH, S::UNITY, "forc_snow");
  SetUrbanRule(elm, "BCDEP", R::COL, S::UNITY, "flx_bc_dep");
  SetUrbanRule(elm, "OCDEP", R::COL, S::UNITY, "flx_oc_dep");
  SetUrbanRule(elm, "DSTDEP", R::COL, S::UNITY, "flx_dst_dep");
  // Urban-only fields (ELM set_nourb=spval).
  SetUrbanRule(elm, "TBUILD", R::URBAN_ONLY_COL, S::UNITY, "t_building");
  // ELM set_nourb=0: cell means with zero over natural and lake.
  SetUrbanRule(elm, "URBAN_AC", R::COL, S::URBANF, "eflx_urban_ac");
  SetUrbanRule(elm, "URBAN_HEAT", R::COL, S::URBANF, "eflx_urban_heat");
  SetUrbanRule(elm, "WASTEHEAT", R::PATCH, S::URBANF, "eflx_wasteheat");
  SetUrbanRule(elm, "HEAT_FROM_AC", R::PATCH, S::URBANF, "eflx_heat_from_ac");
  for (const char *n : {"URBAN_AC", "URBAN_HEAT", "WASTEHEAT", "HEAT_FROM_AC"}) {
    elm.hist.masterlist[elm.hist.by_name.at(n)].natural_zero = true;
    SetLakeRule(elm, n, LakeRule::ZERO);
    SetGlacierRule(elm, n, GlacierRule::ZERO);
  }
  SetUrbanRule(elm, "TG_U", R::URBAN_ONLY_COL, S::URBANS, "t_grnd");
  SetUrbanRule(elm, "TSA_U", R::URBAN_ONLY_PATCH, S::UNITY, "t_ref2m");
  SetUrbanRule(elm, "FSH_U", R::URBAN_ONLY_PATCH, S::URBANF, "eflx_sh_tot");
  SetUrbanRule(elm, "FIRA_U", R::URBAN_ONLY_PATCH, S::URBANF, "eflx_lwrad_net");
}

/// Each field's value over the lake, from ELM's own h0 over a 100% lake cell
/// (brazil_lake100, 2026-10-04): '_' (spval) -> NATURAL_ONLY, the default;
/// identically 0 -> ZERO; a cold-start constant -> CONST; otherwise the lake
/// surface's field. Lake patches are packed like lake columns (p == c).
void RegisterLakeRules(_p_kELM &elm) {
  using R = LakeRule;
  for (const char *n : {"TG"}) SetLakeRule(elm, n, R::COL, "t_grnd");
  SetLakeRule(elm, "H2OSNO", R::COL, "h2osno");
  SetLakeRule(elm, "SNOW_DEPTH", R::COL, "snow_depth");
  // ELM's mid-step snowdp, not end-of-step snow_depth*frac_sno_eff.
  SetLakeRule(elm, "SNOWDP", R::COL, "snowdp");
  SetLakeRule(elm, "QOVER", R::COL, "qflx_surf");
  SetLakeRule(elm, "ERRH2O", R::COL, "errh2o");
  SetLakeRule(elm, "ERRH2O_MAX", R::COL, "errh2o");
  SetLakeRule(elm, "ERRH2O_MIN", R::COL, "errh2o");
  SetLakeRule(elm, "DWB", R::COL, "dwb");
  SetLakeRule(elm, "QFLX_QRGWL", R::COL, "qflx_qrgwl");
  SetLakeRule(elm, "ENDWB", R::COL, "endwb");
  SetLakeRule(elm, "BEGWB", R::COL, "begwb");
  SetLakeRule(elm, "QFLX_SL_TOP_SOIL", R::COL, "qflx_sl_top_soil");
  SetLakeRule(elm, "RAIN", R::COL, "forc_rain");
  SetLakeRule(elm, "SNOW", R::COL, "forc_snow");
  SetLakeRule(elm, "TV", R::COL, "t_veg");
  SetLakeRule(elm, "TSA", R::COL, "t_ref2m");
  SetLakeRule(elm, "Q2M", R::COL, "q_ref2m");
  SetLakeRule(elm, "FSA", R::COL, "fsa");
  SetLakeRule(elm, "FSR", R::COL, "fsr");
  SetLakeRule(elm, "SABG", R::COL, "sabg");
  SetLakeRule(elm, "FIRA", R::COL, "eflx_lwrad_net");
  SetLakeRule(elm, "FIRE", R::COL, "eflx_lwrad_out");
  SetLakeRule(elm, "FSH", R::COL, "eflx_sh_tot");
  SetLakeRule(elm, "EFLX_LH_TOT", R::COL, "eflx_lh_tot");
  SetLakeRule(elm, "TAUX", R::COL, "taux");
  SetLakeRule(elm, "TAUY", R::COL, "tauy");
  SetLakeRule(elm, "QSOIL", R::COL, "qflx_evap_soi");
  SetLakeRule(elm, "QFLX_EVAP_TOT", R::COL, "qflx_evap_tot");
  SetLakeRule(elm, "ERRSEB", R::COL, "errseb");
  SetLakeRule(elm, "ERRSOL", R::COL, "errsol");
  for (const char *n : {"ERRH2OSNO", "ERRH2OSNO_MAX", "ERRH2OSNO_MIN"})
    SetLakeRule(elm, n, R::COL, "errh2osno");
  SetLakeRule(elm, "SNOW_SOURCES", R::COL, "snow_sources");
  SetLakeRule(elm, "SNOW_SINKS", R::COL, "snow_sinks");
  // ELM over lake: 0 (set_lake=0, no vegetation or no h2osfc).
  for (const char *n : {"H2OCAN", "H2OCAN_COL", "QVEGE", "QVEGT", "SABV",
                        "ELAI", "ESAI", "LAISUN", "LAISHA", "QDRAI",
                        "QDRAI_PERCH", "H2OSFC", "FSNO",
                        "QFLX_H2OSFC_SURF",
                        "QFLX_H2OSFC_TO_ICE", "QFLX_SNWCP_ICE_COL",
                        "H2OSNO_OLD", "SABG_CHK"}) {
    SetLakeRule(elm, n, R::ZERO);
  }
  // ELM ColumnDataType InitCold's t_h2osfc, never updated over lake.
  SetLakeRule(elm, "TH2OSFC", R::CONST, "", "", 274.0);
  SetLakeRule(elm, "LAKEICETHICK", R::LAKE_ONLY_COL, "lake_icethick");
  SetLakeRule(elm, "TKE1", R::LAKE_ONLY_COL, "savedtke1");
  SetLakeRule(elm, "EFLX_GRND_LAKE", R::LAKE_ONLY_COL, "eflx_grnd_lake");
  // NATURAL_ONLY (spval over lake): INT_SNOW, FSAT, FCOV, ZWT, SoilAlpha,
  // BTRAN, SABG_PEN; and the deposition forcing, identical on every column.
}

/// Lake rules for the fields RegisterLakeRules missed, from ELM's h0 over
/// the 100% lake cells of the global f09 lake case (2026-11-08), which has
/// lake snow and ice that the brazil_lake100 case lacked. Runs after
/// RegisterElmDefaultFields, which registers some of these fields.
void RegisterLakeRulesLate(_p_kELM &elm) {
  using R = LakeRule;
  // ELM over lake: 0 (no vegetation, h2osfc, infiltration or soil balance).
  for (const char *n : {"FCEV", "FCTR", "FSH_V", "QINTR", "QINFL", "FH2OSFC",
                        "QH2OSFC", "QSNWCPICE", "QSNWCPICE_NODYNLNDUSE", "DEFICIT",
                        "ERRSOI", "QDRAI_XS", "QFLOOD"})
    SetLakeRule(elm, n, R::ZERO);
  // The lake column's own value. ELM's lake FSH_G and FGEV equal FSH and
  // EFLX_LH_TOT, and its QRUNOFF is the lake's qflx_runoff (= qflx_qrgwl).
  SetLakeRule(elm, "FSNO_EFF", R::COL, "frac_sno_eff");
  SetLakeRule(elm, "QRUNOFF", R::COL, "qflx_runoff");
  SetLakeRule(elm, "QRUNOFF_NODYNLNDUSE", R::COL, "qflx_runoff");
  SetLakeRule(elm, "QRGWL", R::COL, "qflx_qrgwl");
  SetLakeRule(elm, "QSNOMELT", R::COL, "qflx_snow_melt");
  SetLakeRule(elm, "QSNOFRZ", R::COL, "qflx_snofrz");
  SetLakeRule(elm, "SNOWICE", R::COL, "snowice");
  SetLakeRule(elm, "SNOWLIQ", R::COL, "snowliq");
  SetLakeRule(elm, "H2OSNO_TOP", R::COL, "h2osno_top");
  SetLakeRule(elm, "SNOBCMCL", R::COL, "dg_bc_col");
  SetLakeRule(elm, "SNOBCMSL", R::COL, "dg_bc_top");
  SetLakeRule(elm, "SNOOCMCL", R::COL, "dg_oc_col");
  SetLakeRule(elm, "SNOOCMSL", R::COL, "dg_oc_top");
  SetLakeRule(elm, "SNODSTMCL", R::COL, "dg_dst_col");
  SetLakeRule(elm, "SNODSTMSL", R::COL, "dg_dst_top");
  SetLakeRule(elm, "FSH_G", R::COL, "eflx_sh_tot");
  SetLakeRule(elm, "FGEV", R::COL, "eflx_lh_tot");
  SetLakeRule(elm, "FGR", R::COL, "eflx_soil_grnd");
  SetLakeRule(elm, "RH2M", R::COL, "rh_ref2m");
  SetLakeRule(elm, "QDRIP", R::COL, "qflx_prec_grnd");
  SetLakeRule(elm, "FSRND", R::COL, "fsr_nir_d");
  SetLakeRule(elm, "FSRNI", R::COL, "fsr_nir_i");
  SetLakeRule(elm, "FSRVD", R::COL, "fsr_vis_d");
  SetLakeRule(elm, "FSRVI", R::COL, "fsr_vis_i");
  // The atmospheric forcing: the cell's value on every landunit.
  for (const char *n : {"FSDS", "FSDS_PP", "FSDSND", "FSDSNI", "FSDSVD", "FSDSVI", "FLDS", "PBOT",
                        "PCO2", "QBOT", "TBOT", "THBOT", "WIND", "ZBOT", "BCDEP", "OCDEP",
                        "DSTDEP"})
    elm.hist.masterlist[elm.hist.by_name.at(n)].cell_value = true;
  // ...except that ELM's urban patches report the incident shortwave by band
  // from the plane-parallel forcing (SurfaceRadiationMod, urban patches:
  // fsds_* = forc_sol?d_pp), so under fineTOP an urban landunit's share of
  // these four is the unadjusted value. FSDS stays the adjusted cell value
  // on every landunit, as ELM's FSDS is the gridcell forc_solar.
  {
    HistoryData &h = elm.hist;
    const std::pair<const char *, Array1DReal> urban_pp[] = {
        {"FSDSVD", h.dg_fsdsvd_pp}, {"FSDSVI", h.dg_fsdsvi_pp},
        {"FSDSND", h.dg_fsdsnd_pp}, {"FSDSNI", h.dg_fsdsni_pp}};
    for (const auto &m : urban_pp)
      elm.hist.masterlist[elm.hist.by_name.at(m.first)].cell_value_urban = m.second;
  }
  // Irrigation: QIRRIG_GRND/SURF are spval over lake (the default
  // NATURAL_ONLY lake rule; RegisterAllHistoryFields sets the others).
}

/// Glacier rules (glacier plan, G5), read off ELM's h0 over the 100% glacier
/// cell of the glc_gla100 twin (January capped, July melting), 2026-11-22.
/// Fields ELM reports as missing over glacier keep the default NATURAL_ONLY
/// (INT_SNOW, FSAT, FCOV, ZWT, ZWT_PERCH, WA, QCHARGE, FROST_TABLE,
/// SoilAlpha, SABG_PEN, BTRAN_DAILY_MIN, SOILWATER_10CM, HCSOI, QDRAI_XS);
/// those the table below does not name are not yet mapped and also stay
/// NATURAL_ONLY (the multi-level fields).
/// Runs after RegisterElmDefaultFields, which registers some of them.
void RegisterGlacierRules(_p_kELM &elm) {
  using R = GlacierRule;
  // The glacier column's (and its bare-ice patch's) own value.
  const std::pair<const char *, const char *> col[] = {
      {"TG", "t_grnd"}, {"TH2OSFC", "t_h2osfc"}, {"H2OSNO", "h2osno"},
      {"SNOW_DEPTH", "snow_depth"}, {"FSNO", "frac_sno"}, {"FSNO_EFF", "frac_sno_eff"},
      {"QSNOMELT", "qflx_snow_melt"}, {"ERRH2O", "errh2o"}, {"ERRH2O_MAX", "errh2o"},
      {"ERRH2O_MIN", "errh2o"}, {"ERRH2OSNO", "errh2osno"}, {"ERRH2OSNO_MAX", "errh2osno"},
      {"ERRH2OSNO_MIN", "errh2osno"}, {"SNOW_SOURCES", "snow_sources"},
      {"SNOW_SINKS", "snow_sinks"}, {"DWB", "dwb"}, {"BEGWB", "begwb"}, {"ENDWB", "endwb"},
      {"QFLX_QRGWL", "qflx_qrgwl"}, {"QRGWL", "qflx_qrgwl"}, {"QRUNOFF", "qflx_runoff"},
      {"QRUNOFF_NODYNLNDUSE", "qflx_runoff"}, {"QFLX_SL_TOP_SOIL", "qflx_sl_top_soil"},
      {"QSNWCPICE", "qflx_snwcp_ice"}, {"QSNWCPICE_NODYNLNDUSE", "qflx_snwcp_ice"},
      {"QFLX_SNWCP_ICE_COL", "qflx_snwcp_ice"}, {"QDRIP", "qflx_prec_grnd"},
      {"RAIN", "forc_rain"}, {"SNOW", "forc_snow"}, {"TV", "forc_t"}, {"TSA", "t_ref2m"},
      {"Q2M", "q_ref2m"}, {"RH2M", "rh_ref2m"}, {"FSA", "fsa"}, {"FSR", "fsr"},
      {"SABG", "sabg"}, {"FSRND", "fsr_nir_d"}, {"FSRNI", "fsr_nir_i"},
      {"FSRVD", "fsr_vis_d"}, {"FSRVI", "fsr_vis_i"}, {"FIRA", "eflx_lwrad_net"},
      {"FIRE", "eflx_lwrad_out"}, {"FSH", "eflx_sh_tot"}, {"FSH_NODYNLNDUSE", "eflx_sh_tot"},
      {"FSH_G", "eflx_sh_grnd"}, {"EFLX_LH_TOT", "eflx_lh_tot"}, {"FGEV", "eflx_lh_grnd"},
      {"FGR", "eflx_soil_grnd"}, {"TAUX", "taux"}, {"TAUY", "tauy"},
      {"QSOIL", "qflx_evap_soi"}, {"QFLX_EVAP_TOT", "qflx_evap_tot"},
      {"ERRSEB", "errseb"}, {"ERRSOL", "errsol"}, {"ERRSOI", "errsoi"}, {"U10", "u10"}};
  for (const auto &m : col) SetGlacierRule(elm, m.first, R::COL, m.second);
  SetGlacierRule(elm, "SNOWDP", R::COL, "snow_depth", "frac_sno_eff");
  // The snow diagnostics and TSOI_10CM, from the glacier's own
  // (HistoryDiagnosticsGlacier). Allocated on first diagnostics pass, so the
  // views exist before the first accumulate resolves them.
  for (const auto &m : std::initializer_list<std::pair<const char *, const char *>>{
           {"SNOWLIQ", "dg_snowliq"}, {"SNOWICE", "dg_snowice"},
           {"H2OSNO_TOP", "dg_h2osno_top"}, {"QSNOFRZ", "dg_qsnofrz"},
           {"SNOBCMCL", "dg_bc_col"}, {"SNOBCMSL", "dg_bc_top"},
           {"SNOOCMCL", "dg_oc_col"}, {"SNOOCMSL", "dg_oc_top"},
           {"SNODSTMCL", "dg_dst_col"}, {"SNODSTMSL", "dg_dst_top"},
           {"TSOI_10CM", "dg_tsoi10"}, {"TWS", "dg_tws"}})
    SetGlacierRule(elm, m.first, R::COL, m.second);
  // ELM over glacier: 0 (no canopy, standing water, infiltration, drainage,
  // irrigation or photosynthesis).
  for (const char *n : {"H2OCAN", "H2OCAN_COL", "QVEGE", "QVEGT", "SABV", "ELAI", "ESAI",
                        "TLAI", "TSAI", "LAISUN", "LAISHA", "BTRAN", "QDRAI", "QDRAI_PERCH",
                        "QOVER", "H2OSFC", "FH2OSFC", "QH2OSFC", "QFLX_H2OSFC_SURF",
                        "QFLX_H2OSFC_TO_ICE", "QINTR", "QINFL", "FCEV", "FCTR", "FSH_V",
                        "DEFICIT", "QFLOOD", "FPSN", "PARVEGLN", "H2OSNO_OLD", "SABG_CHK"})
    SetGlacierRule(elm, n, R::ZERO);
  // Glacier-only (ELM l2g_scale_type 'ice'): the glacier's value, spval
  // without glacier.
  SetGlacierRule(elm, "QICE", R::GLACIER_ONLY_COL, "qflx_glcice_diag");
  SetGlacierRule(elm, "QICE_FRZ", R::GLACIER_ONLY_COL, "qflx_glcice_frz_diag");
  SetGlacierRule(elm, "QICE_MELT", R::GLACIER_ONLY_COL, "qflx_glcice_melt_diag");
}

/// Urban rules for the fields RegisterUrbanRules missed, from ELM's h0 over
/// the 100% urban cells of the global f09 urban case (2026-11-08): 0 ->
/// ZERO; otherwise the urban surfaces' field, with ELM's c2l_scale_type
/// (urbanf for the fluxes, unity for states and the snow diagnostics).
void RegisterUrbanRulesLate(_p_kELM &elm) {
  using R = UrbanRule;
  using S = UrbanScale;
  for (const char *n : {"DEFICIT", "FCEV", "FH2OSFC", "FSH_V", "QFLOOD", "QH2OSFC",
                        "QINTR", "QIRRIG_REAL", "QRGWL"})
    SetUrbanRule(elm, n, R::ZERO);
  for (auto nm : {std::make_pair("FSNO_EFF", "frac_sno_eff"),
                  std::make_pair("QINFL", "qflx_infl"),
                  std::make_pair("QSNOMELT", "qflx_snow_melt"),
                  std::make_pair("QDRAI_XS", "qflx_rsub_sat"),
                  std::make_pair("QSNOFRZ", "dg_qsnofrz"),
                  std::make_pair("QRUNOFF", "qflx_runoff"),
                  std::make_pair("QRUNOFF_NODYNLNDUSE", "qflx_runoff"),
                  std::make_pair("QSNWCPICE", "qflx_snwcp_ice_col"),
                  std::make_pair("QSNWCPICE_NODYNLNDUSE", "qflx_snwcp_ice_col")})
    SetUrbanRule(elm, nm.first, R::COL, S::URBANF, nm.second);
  for (auto nm : {std::make_pair("ERRSOI", "errsoi_col"),
                  std::make_pair("H2OSNO_TOP", "dg_h2osno_top"),
                  std::make_pair("SNOWICE", "dg_snowice"),
                  std::make_pair("SNOWLIQ", "dg_snowliq"),
                  std::make_pair("SNOBCMCL", "dg_bc_col"), std::make_pair("SNOBCMSL", "dg_bc_top"),
                  std::make_pair("SNOOCMCL", "dg_oc_col"), std::make_pair("SNOOCMSL", "dg_oc_top"),
                  std::make_pair("SNODSTMCL", "dg_dst_col"),
                  std::make_pair("SNODSTMSL", "dg_dst_top")})
    SetUrbanRule(elm, nm.first, R::COL, S::UNITY, nm.second);
  for (auto nm : {std::make_pair("FCTR", "eflx_lh_vegt"), std::make_pair("FGEV", "eflx_lh_grnd"),
                  std::make_pair("FSH_G", "eflx_sh_grnd"), std::make_pair("FGR", "eflx_soil_grnd"),
                  std::make_pair("QDRIP", "qflx_prec_grnd"),
                  std::make_pair("FSRND", "fsr_nir_d"), std::make_pair("FSRNI", "fsr_nir_i"),
                  std::make_pair("FSRVD", "fsr_vis_d"), std::make_pair("FSRVI", "fsr_vis_i")})
    SetUrbanRule(elm, nm.first, R::PATCH, S::URBANF, nm.second);
  SetUrbanRule(elm, "RH2M", R::PATCH, S::UNITY, "rh_ref2m");
}

/// The urban surfaces' snow diagnostics, as HistoryDiagnostics forms the
/// natural column's (same snow-slot layout: slot 0 soil-adjacent, the top
/// layer slot -snl-1). Walls read their zero stand-ins. Only once the urban
/// step has run.
void HistoryDiagnosticsUrban(_p_kELM &elm) {
  HistoryData &h = elm.hist;
  if (!elm.urbanPhysicsOn || h.urb_lun_ptr.size() == 0) return;
  for (int s = 0; s < 5; ++s) {
    const UrbanSurfaceRef r = MakeUrbanSurfaceRef(elm, s);
    const int nu = r.nc;
    if (nu <= 0) return;
    if (static_cast<int>(h.dg_u_snowice[s].extent(0)) != nu) {
      for (Array1DReal *v : {&h.dg_u_snowice[s], &h.dg_u_snowliq[s], &h.dg_u_h2osno_top[s],
                             &h.dg_u_qsnofrz[s], &h.dg_u_bc_col[s], &h.dg_u_bc_top[s],
                             &h.dg_u_oc_col[s], &h.dg_u_oc_top[s], &h.dg_u_dst_col[s],
                             &h.dg_u_dst_top[s]})
        *v = Array1DReal("hist_dg_u", nu);
    }
    auto snl = r.snowsoil.snl;
    auto liq = r.snowsoil.h2osoi_liq_sno, ice = r.snowsoil.h2osoi_ice_sno;
    auto frz = r.energy.qflx_snofrz_lyr;
    const bool aer = r.snowsoil.mss_bcphi.size() > 0;
    const bool hasfrz = frz.size() > 0;
    auto bci = r.snowsoil.mss_bcphi, bco = r.snowsoil.mss_bcpho;
    auto oci = r.snowsoil.mss_ocphi, oco = r.snowsoil.mss_ocpho;
    auto d1 = r.snowsoil.mss_dst1, d2 = r.snowsoil.mss_dst2;
    auto d3 = r.snowsoil.mss_dst3, d4 = r.snowsoil.mss_dst4;
    auto o_si = h.dg_u_snowice[s], o_sl = h.dg_u_snowliq[s], o_top = h.dg_u_h2osno_top[s];
    auto o_frz = h.dg_u_qsnofrz[s];
    auto o_bcc = h.dg_u_bc_col[s], o_bct = h.dg_u_bc_top[s];
    auto o_occ = h.dg_u_oc_col[s], o_oct = h.dg_u_oc_top[s];
    auto o_dc = h.dg_u_dst_col[s], o_dt = h.dg_u_dst_top[s];
    Kokkos::parallel_for("HistDiagUrban", nu, KOKKOS_LAMBDA(const int k) {
      const int nsno = -snl(k);
      Real sl = 0.0, si = 0.0, bc = 0.0, oc = 0.0, ds = 0.0, fz = 0.0;
      if (hasfrz) for (int j = 0; j < NLEVSNO; ++j) fz += frz(k, j);
      for (int j = nsno - 1; j >= 0; --j) {  // top layer first, as ELM sums
        sl += liq(k, j);
        si += ice(k, j);
        if (aer) {
          bc += bci(k, j) + bco(k, j);
          oc += oci(k, j) + oco(k, j);
          ds += d1(k, j) + d2(k, j) + d3(k, j) + d4(k, j);
        }
      }
      o_sl(k) = sl; o_si(k) = si; o_frz(k) = fz;
      o_bcc(k) = bc; o_occ(k) = oc; o_dc(k) = ds;
      if (nsno > 0) {
        const int t = nsno - 1;
        o_top(k) = liq(k, t) + ice(k, t);
        o_bct(k) = aer ? bci(k, t) + bco(k, t) : 0.0;
        o_oct(k) = aer ? oci(k, t) + oco(k, t) : 0.0;
        o_dt(k) = aer ? d1(k, t) + d2(k, t) + d3(k, t) + d4(k, t) : 0.0;
      } else {
        o_top(k) = 0.0; o_bct(k) = 0.0; o_oct(k) = 0.0; o_dt(k) = 0.0;
      }
    });
  }
}

/// Recompute the history-only diagnostics (HistoryData::dg_*) from state
/// kELM already holds, each as ELM forms it for its h0 field. Runs at the
/// start of every HistoryAccumulate, so an aliased dg_* view always holds
/// this step's value. Snow slots: 0 is soil-adjacent, active slots are
/// 0..-snl-1 and the top layer is slot -snl-1.
/// The natural column's snow diagnostics and TSOI_10CM (HistoryDiagnostics)
/// on the glacier columns: snow layers in the same reversed slots, ice
/// layers on the ground grid to nlevgrnd.
void HistoryDiagnosticsGlacier(_p_kELM &elm) {
  HistoryData &h = elm.hist;
  const int ng = elm.glacierSurfaceAllocated ? elm.numGlacierColumns : 0;
  if (ng <= 0) return;
  if (static_cast<int>(h.dg_glc_snowliq.extent(0)) != ng) {
    for (Array1DReal *v : {&h.dg_glc_snowliq, &h.dg_glc_snowice, &h.dg_glc_h2osno_top,
                           &h.dg_glc_qsnofrz, &h.dg_glc_bc_col, &h.dg_glc_bc_top,
                           &h.dg_glc_oc_col, &h.dg_glc_oc_top, &h.dg_glc_dst_col,
                           &h.dg_glc_dst_top, &h.dg_glc_tsoi10, &h.dg_glc_tws})
      *v = Array1DReal("hist_dg_glc", ng);
  }
  const auto g = elm.glacier;
  auto o_sl = h.dg_glc_snowliq, o_si = h.dg_glc_snowice, o_top = h.dg_glc_h2osno_top;
  auto o_frz = h.dg_glc_qsnofrz, o_bcc = h.dg_glc_bc_col, o_bct = h.dg_glc_bc_top;
  auto o_occ = h.dg_glc_oc_col, o_oct = h.dg_glc_oc_top, o_dc = h.dg_glc_dst_col;
  auto o_dt = h.dg_glc_dst_top, o_t10 = h.dg_glc_tsoi10, o_tws = h.dg_glc_tws;
  Kokkos::parallel_for("HistDiagGlacier", ng, KOKKOS_LAMBDA(const int c) {
    const auto &ss = g.snowsoil;
    const int nsno = -ss.snl(c);
    Real sl = 0.0, si = 0.0, bc = 0.0, oc = 0.0, ds = 0.0, fz = 0.0;
    for (int j = 0; j < NLEVSNO; ++j) fz += g.qflx_snofrz_lyr(c, j);
    for (int j = nsno - 1; j >= 0; --j) {  // top layer first, as ELM sums
      sl += ss.h2osoi_liq_sno(c, j);
      si += ss.h2osoi_ice_sno(c, j);
      bc += ss.mss_bcphi(c, j) + ss.mss_bcpho(c, j);
      oc += ss.mss_ocphi(c, j) + ss.mss_ocpho(c, j);
      ds += ss.mss_dst1(c, j) + ss.mss_dst2(c, j) + ss.mss_dst3(c, j) + ss.mss_dst4(c, j);
    }
    o_sl(c) = sl; o_si(c) = si; o_frz(c) = fz;
    o_bcc(c) = bc; o_occ(c) = oc; o_dc(c) = ds;
    if (nsno > 0) {
      const int t = nsno - 1;
      o_top(c) = ss.h2osoi_liq_sno(c, t) + ss.h2osoi_ice_sno(c, t);
      o_bct(c) = ss.mss_bcphi(c, t) + ss.mss_bcpho(c, t);
      o_oct(c) = ss.mss_ocphi(c, t) + ss.mss_ocpho(c, t);
      o_dt(c) = ss.mss_dst1(c, t) + ss.mss_dst2(c, t) + ss.mss_dst3(c, t) + ss.mss_dst4(c, t);
    } else {
      o_top(c) = 0.0; o_bct(c) = 0.0; o_oct(c) = 0.0; o_dt(c) = 0.0;
    }
    const auto &th = g.thermal;
    Real t10 = 0.0;
    for (int j = 1; j <= NLEVGRND; ++j) {
      Real fracl = -1.0;
      if (th.zi_soi(c, j) <= 0.1) {
        fracl = 1.0;
      } else if (th.zi_soi(c, j - 1) < 0.1) {
        fracl = (0.1 - th.zi_soi(c, j - 1)) / th.dz_soi(c, j - 1);
      }
      if (fracl >= 0.0) t10 += th.t_soisno_soi(c, j - 1) * th.dz_soi(c, j - 1) * fracl;
    }
    o_t10(c) = t10 / 0.1;
    // ELM's TWS adds the column's aquifer water wa, which a glacier column
    // never changes from its cold start (no soil hydrology): 4000 mm. Read
    // off ELM's glc_gla100 h0 (TWS = snow + ice + 4000).
    o_tws(c) = g.endwb(c) + 4000.0;
  });
}

/// The natural-sized diagnostics, exchanged between the natural set and the
/// crop surface's (crop plan C5).
void SwapSoilDiag(HistoryData &a, HistoryData &b) {
  using std::swap;
  swap(a.dg_fsds, b.dg_fsds);
  swap(a.dg_fsds_pp, b.dg_fsds_pp);
  swap(a.dg_fsdsvd_pp, b.dg_fsdsvd_pp);
  swap(a.dg_fsdsvi_pp, b.dg_fsdsvi_pp);
  swap(a.dg_fsdsnd_pp, b.dg_fsdsnd_pp);
  swap(a.dg_fsdsni_pp, b.dg_fsdsni_pp);
  swap(a.dg_wind, b.dg_wind);
  swap(a.dg_snowliq, b.dg_snowliq);
  swap(a.dg_snowice, b.dg_snowice);
  swap(a.dg_h2osno_top, b.dg_h2osno_top);
  swap(a.dg_qsnofrz, b.dg_qsnofrz);
  swap(a.dg_bc_col, b.dg_bc_col);
  swap(a.dg_bc_top, b.dg_bc_top);
  swap(a.dg_oc_col, b.dg_oc_col);
  swap(a.dg_oc_top, b.dg_oc_top);
  swap(a.dg_dst_col, b.dg_dst_col);
  swap(a.dg_dst_top, b.dg_dst_top);
  swap(a.dg_tsoi10, b.dg_tsoi10);
  swap(a.dg_sw10, b.dg_sw10);
  swap(a.dg_tg_r, b.dg_tg_r);
}

void HistoryDiagnosticsSoil(_p_kELM &elm);
void HistoryDiagnosticsLake(_p_kELM &elm);

void HistoryDiagnostics(_p_kELM &elm) {
  HistoryData &h = elm.hist;
  if (h.dg_wind.data() == nullptr) return;
  HistoryDiagnosticsSoil(elm);
  // The crop surface's, once its history sources exist (crop plan C5).
  if (h.crop_diag && elm.cropStepActive && h.crop_col_ptr.size() > 0) {
    elm.SwapSoilSurface();
    SwapSoilDiag(h, *h.crop_diag);
    try {
      HistoryDiagnosticsSoil(elm);
    } catch (...) {
      SwapSoilDiag(h, *h.crop_diag);
      elm.SwapSoilSurface();
      throw;
    }
    SwapSoilDiag(h, *h.crop_diag);
    elm.SwapSoilSurface();
  }
  HistoryDiagnosticsUrban(elm);
  HistoryDiagnosticsGlacier(elm);
  HistoryDiagnosticsLake(elm);
}

/// The natural (or, swapped in, crop) columns' and patches' diagnostics.
void HistoryDiagnosticsSoil(_p_kELM &elm) {
  HistoryData &h = elm.hist;
  const int np = static_cast<int>(h.dg_fsds.extent(0));
  {
    auto out = h.dg_fsds;
    auto vd = elm.naturalPatch.fsds_vis_d, vi = elm.naturalPatch.fsds_vis_i;
    auto nd = elm.naturalPatch.fsds_nir_d, ni = elm.naturalPatch.fsds_nir_i;
    // ELM: forc_solad(1)+forc_solad(2)+forc_solai(1)+forc_solai(2).
    Kokkos::parallel_for("HistDiagFSDS", np, KOKKOS_LAMBDA(const int p) {
      out(p) = vd(p) + nd(p) + vi(p) + ni(p);
    });
  }
  {
    // The forcing as the atmosphere delivered it, before fineTOP's terrain
    // adjustment (kELM-only; ELM keeps it in forc_sol?d_pp_grc, unwritten).
    // With fineTOP off the forcing is never adjusted and the _pp copies are
    // never filled, so it is the forcing itself.
    auto out = h.dg_fsds_pp;
    auto cgc = elm.naturalCol.col_gridcell;
    const auto cell = elm.cell;
    const bool pp = elm.useFinetopRad;
    Kokkos::parallel_for("HistDiagFSDSPP", elm.numNaturalColumns, KOKKOS_LAMBDA(const int c) {
      const int g = cgc(c);
      Real s = 0.0;
      for (int b = 0; b < NUMRAD; ++b)
        s += pp ? cell.forc_solad_pp(g, b) + cell.forc_solai_pp(g, b)
                : cell.forc_solad(g, b) + cell.forc_solai(g, b);
      out(c) = s;
    });
  }
  if (elm.useFinetopRad) {
    // By band, for the urban landunits' share of FSDSVD/VI/ND/NI (ELM's
    // urban patches take fsds_* from forc_sol?d_pp; every other landunit
    // the terrain-adjusted forcing). Unused with fineTOP off.
    auto vd = h.dg_fsdsvd_pp, vi = h.dg_fsdsvi_pp;
    auto nd = h.dg_fsdsnd_pp, ni = h.dg_fsdsni_pp;
    auto cgc = elm.naturalCol.col_gridcell;
    const auto cell = elm.cell;
    Kokkos::parallel_for("HistDiagFSDSBandPP", elm.numNaturalColumns,
                         KOKKOS_LAMBDA(const int c) {
      const int g = cgc(c);
      vd(c) = cell.forc_solad_pp(g, 0);
      vi(c) = cell.forc_solai_pp(g, 0);
      nd(c) = cell.forc_solad_pp(g, 1);
      ni(c) = cell.forc_solai_pp(g, 1);
    });
  }
  auto wind = h.dg_wind;
  auto fu = elm.naturalCol.forc_u_col, fv = elm.naturalCol.forc_v_col;
  auto snl = elm.naturalCol.snowsoil.snl;
  auto liq = elm.naturalCol.snowsoil.h2osoi_liq_sno;
  auto ice = elm.naturalCol.snowsoil.h2osoi_ice_sno;
  auto frz = elm.naturalCol.qflx_snofrz_lyr;
  auto bci = elm.naturalCol.snowsoil.mss_bcphi, bco = elm.naturalCol.snowsoil.mss_bcpho;
  auto oci = elm.naturalCol.snowsoil.mss_ocphi, oco = elm.naturalCol.snowsoil.mss_ocpho;
  auto d1 = elm.naturalCol.snowsoil.mss_dst1, d2 = elm.naturalCol.snowsoil.mss_dst2;
  auto d3 = elm.naturalCol.snowsoil.mss_dst3, d4 = elm.naturalCol.snowsoil.mss_dst4;
  auto tsoi = elm.naturalCol.thermal.t_soisno_soi;
  auto o_sl = h.dg_snowliq, o_si = h.dg_snowice, o_top = h.dg_h2osno_top, o_frz = h.dg_qsnofrz;
  auto o_bcc = h.dg_bc_col, o_bct = h.dg_bc_top, o_occ = h.dg_oc_col, o_oct = h.dg_oc_top;
  auto o_dc = h.dg_dst_col, o_dt = h.dg_dst_top;
  auto tsno = elm.naturalCol.snowsoil.t_soisno_sno;
  auto o_tgr = h.dg_tg_r;
  Kokkos::parallel_for("HistDiagCol", elm.numNaturalColumns, KOKKOS_LAMBDA(const int c) {
    wind(c) = Kokkos::sqrt(fu(c) * fu(c) + fv(c) * fv(c));
    const int nsno = -snl(c);
    Real sl = 0.0, si = 0.0, bc = 0.0, oc = 0.0, ds = 0.0, fz = 0.0;
    for (int j = 0; j < NLEVSNO; ++j) fz += frz(c, j);
    for (int j = nsno - 1; j >= 0; --j) {  // top layer first, as ELM sums
      sl += liq(c, j);
      si += ice(c, j);
      bc += bci(c, j) + bco(c, j);
      oc += oci(c, j) + oco(c, j);
      ds += d1(c, j) + d2(c, j) + d3(c, j) + d4(c, j);
    }
    o_sl(c) = sl; o_si(c) = si; o_frz(c) = fz;
    o_bcc(c) = bc; o_occ(c) = oc; o_dc(c) = ds;
    if (nsno > 0) {
      const int t = nsno - 1;
      o_top(c) = liq(c, t) + ice(c, t);
      o_bct(c) = bci(c, t) + bco(c, t);
      o_oct(c) = oci(c, t) + oco(c, t);
      o_dt(c) = d1(c, t) + d2(c, t) + d3(c, t) + d4(c, t);
    } else {
      o_top(c) = 0.0; o_bct(c) = 0.0; o_oct(c) = 0.0; o_dt(c) = 0.0;
    }
    o_tgr(c) = (nsno > 0) ? tsno(c, nsno - 1) : tsoi(c, 0);
  });

}

/// TSOI_10CM and SOILWATER_10CM on the natural (or, swapped in, crop)
/// columns: the top 10 cm, the straddling layer by its fraction above
/// 0.1 m. zi_soi(c,j) is ELM's zi(j), j = 0 the surface.
// ELM: HydrologyNoDrainageMod :: HydrologyNoDrainage (t_soi_10cm, h2osoi_liqice_10cm)
void HistoryTopSoilSurface(_p_kELM &elm) {
  HistoryData &h = elm.hist;
  auto zi = elm.naturalCol.thermal.zi_soi;
  auto dz = elm.naturalCol.thermal.dz_soi;
  auto tsoi = elm.naturalCol.thermal.t_soisno_soi;
  auto sliq = elm.naturalCol.snowsoil.h2osoi_liq_soi;
  auto sice = elm.naturalCol.snowsoil.h2osoi_ice_soi;
  auto nlevbed = elm.naturalCol.nlevbed;
  auto o_t10 = h.dg_tsoi10, o_w10 = h.dg_sw10;
  Kokkos::parallel_for("HistTopSoil", elm.numNaturalColumns, KOKKOS_LAMBDA(const int c) {
    Real t10 = 0.0, w10 = 0.0;
    for (int j = 1; j <= nlevbed(c); ++j) {
      Real fracl = -1.0;
      if (zi(c, j) <= 0.1) {
        fracl = 1.0;
      } else if (zi(c, j - 1) < 0.1) {
        fracl = (0.1 - zi(c, j - 1)) / dz(c, j - 1);
      }
      if (fracl >= 0.0) {
        t10 += tsoi(c, j - 1) * dz(c, j - 1) * fracl;
        w10 += (sliq(c, j - 1) + sice(c, j - 1)) * fracl;
      }
    }
    o_t10(c) = t10 / 0.1;
    o_w10(c) = w10;
  });
}

} // namespace

void HistoryTopSoil(_p_kELM &elm) {
  HistoryData &h = elm.hist;
  if (h.dg_sw10.data() == nullptr) return;
  HistoryTopSoilSurface(elm);
  if (h.crop_diag && elm.cropStepActive && h.crop_col_ptr.size() > 0) {
    elm.SwapSoilSurface();
    SwapSoilDiag(h, *h.crop_diag);
    try {
      HistoryTopSoilSurface(elm);
    } catch (...) {
      SwapSoilDiag(h, *h.crop_diag);
      elm.SwapSoilSurface();
      throw;
    }
    SwapSoilDiag(h, *h.crop_diag);
    elm.SwapSoilSurface();
  }
}

namespace {

/// Lake columns. Snow slot j holds ELM layer j - NLEVSNO + 1, so the pack
/// is slots snl + NLEVSNO .. NLEVSNO - 1 and its top is slot snl + NLEVSNO.
void HistoryDiagnosticsLake(_p_kELM &elm) {
  HistoryData &h = elm.hist;
  const int nl = elm.lakeSurfaceAllocated ? elm.numLakeColumns : 0;
  if (nl <= 0) return;
  if (static_cast<int>(h.dg_lk_bc_col.extent(0)) != nl) {
    for (Array1DReal *v : {&h.dg_lk_bc_col,
                           &h.dg_lk_bc_top, &h.dg_lk_oc_col, &h.dg_lk_oc_top,
                           &h.dg_lk_dst_col, &h.dg_lk_dst_top})
      *v = Array1DReal("hist_dg_lk", nl);
  }
  auto &lc = elm.lakeCol;
  auto lsnl = lc.snl;
  const bool aer = lc.mss_bcphi.size() > 0;
  auto lbci = lc.mss_bcphi, lbco = lc.mss_bcpho, loci = lc.mss_ocphi, loco = lc.mss_ocpho;
  auto ld1 = lc.mss_dst1, ld2 = lc.mss_dst2, ld3 = lc.mss_dst3, ld4 = lc.mss_dst4;
  auto k_bcc = h.dg_lk_bc_col, k_bct = h.dg_lk_bc_top, k_occ = h.dg_lk_oc_col;
  auto k_oct = h.dg_lk_oc_top, k_dc = h.dg_lk_dst_col, k_dt = h.dg_lk_dst_top;
  Kokkos::parallel_for("HistDiagLake", nl, KOKKOS_LAMBDA(const int c) {
    Real bc = 0.0, oc = 0.0, ds = 0.0, bt = 0.0, ot = 0.0, dt = 0.0;
    const int snl_c = lsnl(c);
    if (aer && snl_c < 0) {
      const int jtop = snl_c + NLEVSNO;
      for (int j = jtop; j < NLEVSNO; ++j) {
        bc += lbci(c, j) + lbco(c, j);
        oc += loci(c, j) + loco(c, j);
        ds += ld1(c, j) + ld2(c, j) + ld3(c, j) + ld4(c, j);
      }
      bt = lbci(c, jtop) + lbco(c, jtop);
      ot = loci(c, jtop) + loco(c, jtop);
      dt = ld1(c, jtop) + ld2(c, jtop) + ld3(c, jtop) + ld4(c, jtop);
    }
    k_bcc(c) = bc; k_occ(c) = oc; k_dc(c) = ds;
    k_bct(c) = bt; k_oct(c) = ot; k_dt(c) = dt;
  });
}

/// ELM's remaining default h0 fields (added 2026-11-08). Names, units and
/// long_names verbatim from ELM's h0. Runs after the lake and urban rules,
/// since the _R variants copy a base field's rules.
void RegisterElmDefaultFields(_p_kELM &elm) {
  using L = LakeRule;
  using U = UrbanRule;
  using S = UrbanScale;
  auto &nc = elm.naturalCol;
  auto &npch = elm.naturalPatch;
  HistoryData &h = elm.hist;
  auto field = [&](const char *n) -> HistFieldDef & { return h.masterlist[h.by_name.at(n)]; };

  // Registered earlier but off: ELM writes them by default.
  for (const char *n : {"BCDEP", "OCDEP", "DSTDEP", "RAIN", "SNOW", "SNOW_SOURCES",
                        "SNOW_SINKS", "LAKEICETHICK", "TKE1", "EFLX_GRND_LAKE", "TBUILD",
                        "URBAN_AC", "URBAN_HEAT", "WASTEHEAT", "HEAT_FROM_AC", "TSA_U",
                        "TG_U", "FSH_U", "FIRA_U"})
    field(n).default_active = true;
  field("BCDEP").long_name = "total BC deposition (dry+wet) from atmosphere";
  field("OCDEP").long_name = "total OC deposition (dry+wet) from atmosphere";
  field("DSTDEP").long_name = "total dust deposition (dry+wet) from atmosphere";
  field("SNOW_SOURCES").long_name = "snow sources (liquid water)";
  field("SNOW_SINKS").long_name = "snow sinks (liquid water)";

  // Aliases of state kELM already carries.
  // TWS = endwb (+ volr, which is zero without an active river model).
  RegisterHistoryField(elm, "TWS", HistLevel::COL, nc.endwb, "mm", "total water storage", true);
  SetLakeRule(elm, "TWS", L::COL, "endwb");
  // ELM lnd2atm: c2g(endwb) with c2l_scale_type urbanf.
  SetUrbanRule(elm, "TWS", U::COL, S::URBANF, "endwb");
  // Without dynamic land use the *_NODYNLNDUSE fields are their base fields.
  RegisterHistoryField(elm, "FSH_NODYNLNDUSE", HistLevel::PATCH_TO_COL, npch.eflx_sh_tot,
                       "W/m^2", "sensible heat not including correction for land use change",
                       true);
  SetLakeRule(elm, "FSH_NODYNLNDUSE", L::COL, "eflx_sh_tot");
  SetUrbanRule(elm, "FSH_NODYNLNDUSE", U::PATCH, S::URBANF, "eflx_sh_tot");
  RegisterHistoryField(elm, "QRUNOFF_NODYNLNDUSE", HistLevel::COL, nc.qflx_runoff, "mm/s",
                       "total liquid runoff (does not include QSNWCPICE) not including "
                       "correction for land use change",
                       true);
  RegisterHistoryField(elm, "QSNWCPICE_NODYNLNDUSE", HistLevel::COL, nc.qflx_snwcp_ice_col,
                       "mm H2O/s",
                       "excess snowfall due to snow capping not including correction for "
                       "land use change",
                       true);
  RegisterHistoryField(elm, "QFLOOD", HistLevel::COL, nc.qflx_floodc, "mm/s",
                       "runoff from river flooding", true);
  RegisterHistoryField(elm, "DEFICIT", HistLevel::COL, nc.qflx_deficit, "mm/s",
                       "runoff supply deficit", true);
  // Irrigation (crop plan C6): ELM's patch fields, zero on natural patches
  // (n_irrig_steps_left is 0 there); the crop landunit's from the crop swap.
  RegisterHistoryField(elm, "QIRRIG_REAL", HistLevel::PATCH_TO_COL, npch.qflx_real_irrig_patch,
                       "mm/s", "actual water added through irrigation (surface + ground)", true);
  RegisterHistoryField(elm, "ZBOT", HistLevel::PATCH_TO_COL, npch.forc_hgt_patch, "m",
                       "atmospheric reference height", true);
  RegisterHistoryField(elm, "PCO2", HistLevel::PATCH_TO_COL, npch.cair, "Pa",
                       "atmospheric partial pressure of CO2", true);
  RegisterHistoryField(elm, "TLAI", HistLevel::PATCH_TO_COL, npch.tlai, "1",
                       "total projected leaf area index", true);
  RegisterHistoryField(elm, "TSAI", HistLevel::PATCH_TO_COL, npch.tsai, "1",
                       "total projected stem area index", true);
  for (const char *n : {"TLAI", "TSAI"}) {
    SetLakeRule(elm, n, L::ZERO);
    SetUrbanRule(elm, n, U::ZERO);
  }

  // Structural: zero for processes kELM does not model and ELM reports as
  // zero without them (dynamic land use, irrigation).
  RegisterConstField(elm, "EFLX_DYNBAL", 0.0, "W/m^2",
                     "dynamic land cover change conversion energy flux");
  RegisterConstField(elm, "QFLX_ICE_DYNBAL", 0.0, "mm/s",
                     "ice dynamic land cover change conversion runoff flux");
  RegisterConstField(elm, "QFLX_LIQ_DYNBAL", 0.0, "mm/s",
                     "liq dynamic land cover change conversion runoff flux");
  RegisterHistoryField(elm, "QIRRIG_GRND", HistLevel::PATCH_TO_COL, npch.qflx_grnd_irrig_patch,
                       "mm/s", "Groundwater irrigation", true);
  RegisterHistoryField(elm, "QIRRIG_SURF", HistLevel::PATCH_TO_COL, npch.qflx_surf_irrig_patch,
                       "mm/s", "Surface water irrigation", true);
  RegisterHistoryField(elm, "QIRRIG_ORIG", HistLevel::PATCH_TO_COL, npch.qflx_irrig_patch,
                       "mm/s", "Original total irrigation water demand (surface + ground)", true);
  RegisterHistoryField(elm, "QIRRIG_WM", HistLevel::COL, nc.qflx_irr_demand, "mm/s",
                       "Surface water irrigation demand sent to MOSART/WM", true);
  // Over the other surfaces, what these were as constants: ELM's 0 over
  // urban and glacier; over lake missing for SURF/GRND, 0 for ORIG/WM.
  for (const char *n : {"QIRRIG_GRND", "QIRRIG_SURF", "QIRRIG_ORIG", "QIRRIG_WM"}) {
    SetUrbanRule(elm, n, U::ZERO);
    SetGlacierRule(elm, n, GlacierRule::ZERO);
  }
  for (const char *n : {"QIRRIG_ORIG", "QIRRIG_WM"}) SetLakeRule(elm, n, L::ZERO);
  RegisterConstField(elm, "SUPPLY", 0.0, "mm/s", "runoff supply for land use");
  // Glacier-only (ELM l2g_scale_type 'ice'): no natural source; the glacier
  // rule takes the glacier's value, spval where a cell has no glacier
  // (RegisterGlacierRules). Constant spval until kELM had glacier.
  RegisterHistoryField(elm, "QICE", HistLevel::COL, Array1DReal(), "mm/s",
                       "diagnostic ice growth/melt (no active GLC/MECs)", true);
  RegisterHistoryField(elm, "QICE_FRZ", HistLevel::COL, Array1DReal(), "mm/s",
                       "diagnostic ice growth (no active GLC/MECs)", true);
  RegisterHistoryField(elm, "QICE_MELT", HistLevel::COL, Array1DReal(), "mm/s",
                       "diagnostic ice melt (no active GLC/MECs)", true);
  // Glacier-only profiles (ELM set_nonice=spval): the cell's glacier
  // column, spval where the cell has no glacier (glc2d).
  RegisterHistoryField2D(elm, "TSOI_ICE", Array2DReal(), "K",
                         "soil temperature (ice landunits only)", true, "levgrnd");
  field("TSOI_ICE").glc2d = 1;
  RegisterHistoryField2D(elm, "SOILLIQ_ICE", Array2DReal(), "kg/m2",
                         "soil liquid water (ice landunits only)", true, "levgrnd");
  field("SOILLIQ_ICE").glc2d = 2;
  RegisterHistoryField2D(elm, "SOILICE_ICE", Array2DReal(), "kg/m2",
                         "soil ice (ice landunits only)", true, "levgrnd");
  field("SOILICE_ICE").glc2d = 3;

  // History-only diagnostics (HistoryDiagnostics).
  RegisterHistoryField(elm, "FSDS", HistLevel::PATCH_TO_COL, h.dg_fsds, "W/m^2",
                       "atmospheric incident solar radiation", true);
  RegisterHistoryField(elm, "FSDS_PP", HistLevel::COL, h.dg_fsds_pp, "W/m^2",
                       "atmospheric incident solar radiation before the fineTOP "
                       "terrain adjustment (plane-parallel)", false);
  RegisterHistoryField(elm, "WIND", HistLevel::COL, h.dg_wind, "m/s",
                       "atmospheric wind velocity magnitude", true);
  RegisterHistoryField(elm, "SNOWLIQ", HistLevel::COL, h.dg_snowliq, "kg/m2",
                       "snow liquid water", true);
  RegisterHistoryField(elm, "SNOWICE", HistLevel::COL, h.dg_snowice, "kg/m2", "snow ice",
                       true);
  RegisterHistoryField(elm, "H2OSNO_TOP", HistLevel::COL, h.dg_h2osno_top, "kg/m2",
                       "mass of snow in top snow layer", true);
  RegisterHistoryField(elm, "QSNOFRZ", HistLevel::COL, h.dg_qsnofrz, "kg/m2/s",
                       "column-integrated snow freezing rate", true);
  RegisterHistoryField(elm, "SNOBCMCL", HistLevel::COL, h.dg_bc_col, "kg/m2",
                       "mass of BC in snow column", true);
  RegisterHistoryField(elm, "SNOBCMSL", HistLevel::COL, h.dg_bc_top, "kg/m2",
                       "mass of BC in top snow layer", true);
  RegisterHistoryField(elm, "SNOOCMCL", HistLevel::COL, h.dg_oc_col, "kg/m2",
                       "mass of OC in snow column", true);
  RegisterHistoryField(elm, "SNOOCMSL", HistLevel::COL, h.dg_oc_top, "kg/m2",
                       "mass of OC in top snow layer", true);
  RegisterHistoryField(elm, "SNODSTMCL", HistLevel::COL, h.dg_dst_col, "kg/m2",
                       "mass of dust in snow column", true);
  RegisterHistoryField(elm, "SNODSTMSL", HistLevel::COL, h.dg_dst_top, "kg/m2",
                       "mass of dust in top snow layer", true);
  RegisterHistoryField(elm, "TSOI_10CM", HistLevel::COL, h.dg_tsoi10, "K",
                       "soil temperature in top 10cm of soil", true);
  RegisterHistoryField(elm, "SOILWATER_10CM", HistLevel::COL, h.dg_sw10, "kg/m2",
                       "soil liquid water + ice in top 10cm of soil (veg landunits only)",
                       true);

  // Lake profiles on levlak (ELM set_nolake=spval).
  RegisterHistoryField2D(elm, "TLAKE", Array2DReal(), "K", "lake temperature", true, "levlak");
  field("TLAKE").lake2d = 1;
  RegisterHistoryField2D(elm, "LAKEICEFRAC", Array2DReal(), "unitless",
                         "lake layer ice mass fraction", true, "levlak");
  field("LAKEICEFRAC").lake2d = 2;

  // Urban-only (_U) fields, as FIRA_U.
  for (auto nm : {std::make_pair("FSA_U", "fsa"), std::make_pair("FIRE_U", "eflx_lwrad_out"),
                  std::make_pair("EFLX_LH_TOT_U", "eflx_lh_tot")}) {
    const std::string n = nm.first;
    const std::string ln = (n == "FSA_U") ? "Urban absorbed solar radiation"
                         : (n == "FIRE_U") ? "Urban emitted infrared (longwave) radiation"
                                           : "Urban total evaporation";
    RegisterHistoryField(elm, n, HistLevel::COL, Array1DReal(), "W/m^2", ln, true);
    SetUrbanRule(elm, n, U::URBAN_ONLY_PATCH, S::URBANF, nm.second);
  }

  // Rural (_R) variants: the base field over the non-urban landunits.
  RegisterRuralVariant(elm, "EFLX_LH_TOT", "EFLX_LH_TOT_R", "Rural total evaporation");
  RegisterRuralVariant(elm, "FIRA", "FIRA_R", "Rural net infrared (longwave) radiation");
  RegisterRuralVariant(elm, "FIRE", "FIRE_R", "Rural emitted infrared (longwave) radiation");
  RegisterRuralVariant(elm, "FSA", "FSA_R", "Rural absorbed solar radiation");
  RegisterRuralVariant(elm, "FSH", "FSH_R", "Rural sensible heat");
  // ELM's TG_R is t_grnd_r = t_soisno(snl+1), the top snow or soil layer
  // (HydrologyNoDrainageMod), not TG; spval off soil columns (set_spec).
  RegisterHistoryField(elm, "TG_R", HistLevel::COL, h.dg_tg_r, "K",
                       "Rural ground temperature", true);
  field("TG_R").urban_rule = U::NATURAL_ONLY;
  RegisterRuralVariant(elm, "TSA", "TSA_R", "Rural 2m air temperature");
  RegisterRuralVariant(elm, "FGR", "FGR_R",
                       "Rural heat flux into soil/snow including snow melt and snow light "
                       "transmission");
  RegisterRuralVariant(elm, "RH2M", "RH2M_R", "Rural 2m specific humidity");
  RegisterRuralVariant(elm, "QRUNOFF", "QRUNOFF_R", "Rural total runoff");
}

} // namespace

/// Called once from kELMCreate, right after naturalCol/naturalPatch are
/// allocated. Unconditional, like ELM's hist_addfld1d calls — every
/// candidate field is registered regardless of which kernels are active
/// yet; only kELMHistoryActivate(Defaults) decides what actually
/// accumulates.
///
/// Tier 1 (30 fields) plus the Tier 2 entries whose coupled-path source was
/// confirmed. `units`/`long_name` are copied verbatim from an ELM h0 file's
/// own attributes so the two tapes are directly comparable.
///
/// DUSTMod's history fields (ELM: dust_type :: InitHistory), each surface's
/// value as ELM's h0 holds it:
///   DSTFLXT           set_lake=0, set_urb=0; the glacier patch's emission
///                     is DustEmission's 0 (not soil or crop) -> ZERO.
///   DPVLTRB1..4       DustDryDep runs on every active patch: each surface's
///                     own value (urban: the landunit's, on every column).
///   LND_FRC_DUST_MBL  set on the nolake filter only: spval over lake
///                     (NATURAL_ONLY), 0 over urban and glacier.
void RegisterDustFields(_p_kELM &elm) {
  auto &d = elm.dustNat;
  RegisterHistoryField(elm, "DSTFLXT", HistLevel::PATCH_TO_COL, d.flx_mss_vrt_dst_tot,
                       "kg/m2/s", "total surface dust emission", true);
  SetLakeRule(elm, "DSTFLXT", LakeRule::ZERO);
  SetUrbanRule(elm, "DSTFLXT", UrbanRule::ZERO);
  SetGlacierRule(elm, "DSTFLXT", GlacierRule::ZERO);

  const Array1DReal vlc[4] = {d.vlc_trb1, d.vlc_trb2, d.vlc_trb3, d.vlc_trb4};
  for (int n = 0; n < 4; ++n) {
    const std::string nm = "DPVLTRB" + std::to_string(n + 1);
    const std::string src = "vlc_trb" + std::to_string(n + 1);
    RegisterHistoryField(elm, nm, HistLevel::PATCH_TO_COL, vlc[n], "m/s",
                         "turbulent deposition velocity " + std::to_string(n + 1), false);
    SetLakeRule(elm, nm, LakeRule::COL, src);
    SetUrbanRule(elm, nm, UrbanRule::PATCH, UrbanScale::UNITY, src);
    SetGlacierRule(elm, nm, GlacierRule::COL, src);
  }

  RegisterHistoryField(elm, "LND_FRC_DUST_MBL", HistLevel::PATCH_TO_COL, d.lnd_frc_mbl, "-",
                       "bare soil fraction for land fraction for dust mobilization", false);
  SetUrbanRule(elm, "LND_FRC_DUST_MBL", UrbanRule::ZERO);
  SetGlacierRule(elm, "LND_FRC_DUST_MBL", GlacierRule::ZERO);
}

/// Every `source` below was checked by reading the coupled `Build*NaturalView`
/// that aliases it, or the kernel that writes it — never by pattern-matching
/// the getter name. That check is what catches fields which are allocated on
/// naturalCol/naturalPatch but that nothing on the coupled path ever writes;
/// see QDRAI/QDRAI_PERCH below for the two that failed it.
/// Plant hydraulics' field, registered once it is on, so a run without it has
/// the same masterlist as before. ELM sets vegwp on every patch at the cold
/// start and changes it only under a canopy: lake, glacier and urban hold the
/// cold-start value, and it counts in the cell mean.
// ELM: CanopyStateType :: InitHistory (VEGWP)
void RegisterHydrStressHistory(_p_kELM &elm) {
  const Array2DReal wp = elm.naturalPatch.phs.vegwp;
  HistFieldDef f;
  f.name = "VEGWP";
  f.units = "mm";
  f.long_name = "vegetation water matric potential for sun/sha canopy,xyl,root segments";
  f.level = HistLevel::PATCH_TO_COL;
  f.default_active = true;
  f.bgc_src = wp.data();
  f.bgc_s0 = static_cast<long>(wp.stride(0));
  f.bgc_s1 = static_cast<long>(wp.stride(1));
  f.bgc_nlev = NVEGWCS;
  f.levdim = "nvegwcs";
  f.lake_rule = LakeRule::CONST;
  f.glc_rule = GlacierRule::CONST;
  f.urban_rule = UrbanRule::CONST;
  f.lake_const = f.glc_const = f.urban_const = PhsCon::VEGWP_COLD;
  elm.hist.by_name[f.name] = elm.hist.masterlist.size();
  elm.hist.masterlist.push_back(std::move(f));
}

void RegisterAllHistoryFields(_p_kELM &elm) {
  {
    HistoryData &h = elm.hist;
    const int nc = static_cast<int>(elm.naturalCol.t_grnd.extent(0));
    const int np = static_cast<int>(elm.naturalPatch.elai.extent(0));
    h.dg_fsds = Array1DReal("hist_dg_fsds", np);
    h.dg_fsds_pp = Array1DReal("hist_dg_fsds_pp", nc);
    h.dg_fsdsvd_pp = Array1DReal("hist_dg_fsdsvd_pp", nc);
    h.dg_fsdsvi_pp = Array1DReal("hist_dg_fsdsvi_pp", nc);
    h.dg_fsdsnd_pp = Array1DReal("hist_dg_fsdsnd_pp", nc);
    h.dg_fsdsni_pp = Array1DReal("hist_dg_fsdsni_pp", nc);
    for (Array1DReal *v : {&h.dg_wind, &h.dg_snowliq, &h.dg_snowice, &h.dg_h2osno_top,
                           &h.dg_qsnofrz, &h.dg_bc_col, &h.dg_bc_top, &h.dg_oc_col,
                           &h.dg_oc_top, &h.dg_dst_col, &h.dg_dst_top, &h.dg_tsoi10,
                           &h.dg_sw10, &h.dg_tg_r})
      *v = Array1DReal("hist_dg", nc);
  }
  // ── Column-level state ────────────────────────────────────────────────
  RegisterHistoryField(elm, "TG", HistLevel::COL, elm.naturalCol.t_grnd, "K",
                       "ground temperature", true);
  RegisterHistoryField(elm, "H2OSNO", HistLevel::COL, elm.naturalCol.snowsoil.h2osno,
                       "mm", "snow water equivalent", true);
  RegisterHistoryField(elm, "SNOW_DEPTH", HistLevel::COL,
                       elm.naturalCol.snowsoil.snow_depth, "m",
                       "snow height of snow covered area", true);
  // SNOWDP is a genuinely different quantity from SNOW_DEPTH: ELM's
  // snowdp = snow_depth * frac_sno_eff (HydrologyNoDrainageMod.F90). It has
  // to be accumulated as a per-step product -- see HistData.h's source2.
  RegisterHistoryField(elm, "SNOWDP", HistLevel::COL, elm.naturalCol.snowsoil.snow_depth,
                       "m", "gridcell mean snow height", true, AvgFlag::AVG,
                       elm.naturalCol.snowsoil.frac_sno_eff);
  RegisterHistoryField(elm, "FSNO", HistLevel::COL, elm.naturalCol.snowsoil.frac_sno,
                       "1", "fraction of ground covered by snow", true);
  RegisterHistoryField(elm, "INT_SNOW", HistLevel::COL, elm.naturalCol.snowsoil.int_snow,
                       "mm", "accumulated swe (vegetated landunits only)", true);
  RegisterHistoryField(elm, "H2OSFC", HistLevel::COL, elm.naturalCol.h2osfc,
                       "mm", "surface water depth", true);
  RegisterHistoryField(elm, "TH2OSFC", HistLevel::COL, elm.naturalCol.t_h2osfc,
                       "K", "surface water temperature", true);
  RegisterHistoryField(elm, "FSAT", HistLevel::COL, elm.naturalCol.fsat,
                       "unitless", "fractional area with water table at surface",
                       true);
  RegisterHistoryField(elm, "FCOV", HistLevel::COL, elm.naturalCol.fcov,
                       "unitless", "fractional impermeable area", true);
  RegisterHistoryField(elm, "ZWT", HistLevel::COL, elm.naturalCol.zwt, "m",
                       "water table depth (vegetated landunits only)", true);
  RegisterHistoryField(elm, "SoilAlpha", HistLevel::COL,
                       elm.naturalCol.soilalpha, "1",
                       "factor limiting ground evap", true);
  RegisterHistoryField(elm, "QOVER", HistLevel::COL, elm.naturalCol.qflx_surf,
                       "mm/s", "surface runoff", true);

  // ── Balance-check errors (real ELM h0 names, so directly comparable) ──
  // ELM's own tape carries these at ~1e-15, i.e. machine precision, which
  // makes them an unusually sharp acceptance test: a conserving kELM should
  // land in the same place, and any real non-conservation shows up as a
  // number that is simply not small.
  RegisterHistoryField(elm, "ERRH2O", HistLevel::COL, elm.naturalCol.errh2o,
                       "mm", "total water conservation error", true);
  RegisterHistoryField(elm, "DWB", HistLevel::COL, elm.naturalCol.dwb, "mm/s",
                       "net change in total water mass", true);
  RegisterHistoryField(elm, "ERRSEB", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.errseb, "W/m^2",
                       "surface energy conservation error", true);
  RegisterHistoryField(elm, "ERRSOL", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.errsol, "W/m^2",
                       "solar radiation conservation error", true);
  // ELM's own long_name, which is misleading -- it is a mass imbalance in mm,
  // not a depth -- but kept verbatim so the two tapes compare field for field.
  RegisterHistoryField(elm, "ERRH2OSNO", HistLevel::COL,
                       elm.naturalCol.errh2osno, "mm",
                       "imbalance in snow depth (liquid water)", true);

  // ── errh2o budget decomposition, default OFF ─────────────────────────
  // errh2o is linear in every one of its terms, so the monthly mean of the
  // error equals the same combination of these monthly means. Registering
  // them makes the budget checkable straight off the tape, without any
  // per-step machinery. RAIN/SNOW are also ELM h0 names, so they double as a
  // check on the shared-precipitation push added 2026-09-02.
  RegisterHistoryField(elm, "RAIN", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.forc_rain, "mm/s",
                       "atmospheric rain", false);
  RegisterHistoryField(elm, "SNOW", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.forc_snow, "mm/s",
                       "atmospheric snow", false);
  RegisterHistoryField(elm, "QFLX_EVAP_TOT", HistLevel::COL,
                       elm.naturalCol.qflx_evap_tot_col, "mm/s",
                       "column total evaporation", false);
  RegisterHistoryField(elm, "QFLX_H2OSFC_SURF", HistLevel::COL,
                       elm.naturalCol.qflx_h2osfc_surf, "mm/s",
                       "surface water runoff", false);
  RegisterHistoryField(elm, "QFLX_QRGWL", HistLevel::COL,
                       elm.naturalCol.qflx_qrgwl, "mm/s",
                       "glacier/wetland/lake runoff", false);
  RegisterHistoryField(elm, "ENDWB", HistLevel::COL, elm.naturalCol.endwb,
                       "mm", "column water inventory at end of step", false);

  // ── errh2osno decomposition, default OFF ─────────────────────────────
  // Same argument as the errh2o block above: the check is linear in these,
  // so monthly means of the parts reconstruct the monthly mean of the error.
  // Not ELM h0 names -- ELM keeps sources and sinks as locals -- but without
  // them a nonzero ERRH2OSNO says only that the pack leaks, not which side.
  RegisterHistoryField(elm, "SNOW_SOURCES", HistLevel::COL,
                       elm.naturalCol.snow_sources, "mm/s",
                       "snow mass sources", false);
  RegisterHistoryField(elm, "SNOW_SINKS", HistLevel::COL,
                       elm.naturalCol.snow_sinks, "mm/s",
                       "snow mass sinks", false);
  RegisterHistoryField(elm, "H2OSNO_OLD", HistLevel::COL,
                       elm.naturalCol.h2osno_old, "mm",
                       "snow water at the start of the step", false);
  RegisterHistoryField(elm, "QFLX_SL_TOP_SOIL", HistLevel::COL,
                       elm.naturalCol.snowsoil.qflx_sl_top_soil, "mm/s",
                       "top snow layer eliminated into the soil", false);
  RegisterHistoryField(elm, "QFLX_H2OSFC_TO_ICE", HistLevel::COL,
                       elm.naturalCol.qflx_h2osfc_to_ice, "mm/s",
                       "standing water frozen into the snow column", false);
  RegisterHistoryField(elm, "ERRH2OSNO_MAX", HistLevel::COL,
                       elm.naturalCol.errh2osno, "mm",
                       "largest positive snow error in the interval", false,
                       AvgFlag::MAX);
  RegisterHistoryField(elm, "ERRH2OSNO_MIN", HistLevel::COL,
                       elm.naturalCol.errh2osno, "mm",
                       "largest negative snow error in the interval", false,
                       AvgFlag::MIN);

  // Whether the monthly-mean error is a uniform bias or a few large steps is
  // the first thing to know and the mean cannot tell you. MAX/MIN over the
  // month answer it directly.
  RegisterHistoryField(elm, "ERRH2O_MAX", HistLevel::COL,
                       elm.naturalCol.errh2o, "mm",
                       "largest positive water error in the interval", false,
                       AvgFlag::MAX);
  RegisterHistoryField(elm, "ERRH2O_MIN", HistLevel::COL,
                       elm.naturalCol.errh2o, "mm",
                       "largest negative water error in the interval", false,
                       AvgFlag::MIN);

  // ── Snow aerosol deposition, default OFF ─────────────────────────────
  // ELM h0 names. Registered because the failure mode this path was added to
  // fix is silent: with no deposition the snow is simply clean and bright,
  // and nothing anywhere reports a zero. A tape with BCDEP identically zero
  // says the coupler field is not arriving.
  RegisterHistoryField(elm, "BCDEP", HistLevel::COL,
                       elm.naturalCol.snowsoil.flx_bc_dep, "kg/m^2/s",
                       "total black carbon deposition", false);
  RegisterHistoryField(elm, "OCDEP", HistLevel::COL,
                       elm.naturalCol.snowsoil.flx_oc_dep, "kg/m^2/s",
                       "total organic carbon deposition", false);
  RegisterHistoryField(elm, "DSTDEP", HistLevel::COL,
                       elm.naturalCol.snowsoil.flx_dst_dep, "kg/m^2/s",
                       "total dust deposition", false);

  // ── Diagnostic-only fields, default OFF ──────────────────────────────
  // Not ELM h0 names; registered so the BalanceCheck prerequisites can be
  // observed in a real run via kelm_hist_fincl without a Fortran getter.
  // BEGWB/H2OCAN_COL come from BeginColWaterBalance, SABG_CHK from
  // GroundHeatFlux, QFLX_SNWCP_ICE_COL from SoilFluxes' p2c.
  RegisterHistoryField(elm, "BEGWB", HistLevel::COL, elm.naturalCol.begwb,
                       "mm", "column water inventory at start of step", false);
  RegisterHistoryField(elm, "H2OCAN_COL", HistLevel::COL,
                       elm.naturalCol.h2ocan_col, "mm",
                       "column canopy water (p2c of patch h2ocan)", false);
  RegisterHistoryField(elm, "SABG_CHK", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.sabg_chk, "W/m^2",
                       "sabg recomposed for the energy balance check", false);
  RegisterHistoryField(elm, "QFLX_SNWCP_ICE_COL", HistLevel::COL,
                       elm.naturalCol.qflx_snwcp_ice_col, "mm/s",
                       "snow capping ice, p2c to column", false);

  // Default-active again as of 2026-09-01. These were registered but OFF
  // while ELM's Drainage() was unported and both quantities were structurally
  // zero on the coupled path; SoilHydrologyImpl.h now produces them.
  RegisterHistoryField(elm, "QDRAI", HistLevel::COL, elm.naturalCol.qflx_drain,
                       "mm/s", "sub-surface drainage", true);
  RegisterHistoryField(elm, "QDRAI_PERCH", HistLevel::COL,
                       elm.naturalCol.qflx_drain_perched, "mm/s",
                       "perched wt drainage", true);

  // ── Patch-level state, wtcol-weighted onto its column ─────────────────
  RegisterHistoryField(elm, "TV", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.t_veg, "K", "vegetation temperature",
                       true);
  RegisterHistoryField(elm, "TSA", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.t_ref2m, "K", "2m air temperature",
                       true);
  RegisterHistoryField(elm, "Q2M", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.q_ref2m, "kg/kg",
                       "2m specific humidity", true);
  RegisterHistoryField(elm, "H2OCAN", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.h2ocan, "mm", "intercepted water", true);
  RegisterHistoryField(elm, "BTRAN", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.btran, "1",
                       "transpiration beta factor", true);
  RegisterHistoryField(elm, "ELAI", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.elai, "m^2/m^2",
                       "exposed one-sided leaf area index", true);
  RegisterHistoryField(elm, "ESAI", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.esai, "m^2/m^2",
                       "exposed one-sided stem area index", true);
  RegisterHistoryField(elm, "LAISUN", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.laisun, "1",
                       "sunlit projected leaf area index", true);
  RegisterHistoryField(elm, "LAISHA", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.laisha, "1",
                       "shaded projected leaf area index", true);

  // Radiation
  RegisterHistoryField(elm, "FSA", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.fsa, "W/m^2",
                       "absorbed solar radiation", true);
  RegisterHistoryField(elm, "FSR", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.fsr, "W/m^2",
                       "reflected solar radiation", true);
  RegisterHistoryField(elm, "SABV", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.sabv, "W/m^2",
                       "solar rad absorbed by veg", true);
  RegisterHistoryField(elm, "SABG", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.sabg, "W/m^2",
                       "solar rad absorbed by ground", true);
  RegisterHistoryField(elm, "SABG_PEN", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.sabg_pen, "watt/m^2",
                       "Rural solar rad penetrating top soil or snow layer",
                       true);
  RegisterHistoryField(elm, "FIRA", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.eflx_lwrad_net, "W/m^2",
                       "net infrared (longwave) radiation", true);
  RegisterHistoryField(elm, "FIRE", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.eflx_lwrad_out, "W/m^2",
                       "emitted infrared (longwave) radiation", true);

  // Turbulent fluxes and stresses.
  // FSH takes the plain naturalPatch view, not the SF_-prefixed getter's
  // elm->soilFluxes.eflx_sh_tot -- that object exists only for the isolated
  // SoilFluxes replay harness and is never populated by the coupled path.
  RegisterHistoryField(elm, "FSH", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.eflx_sh_tot, "W/m^2",
                       "total sensible heat flux", true);
  RegisterHistoryField(elm, "EFLX_LH_TOT", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.eflx_lh_tot, "W/m^2",
                       "total latent heat flux", true);
  RegisterHistoryField(elm, "TAUX", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.taux, "kg/m/s^2",
                       "zonal surface stress", true);
  RegisterHistoryField(elm, "TAUY", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.tauy, "kg/m/s^2",
                       "meridional surface stress", true);

  // Water fluxes (same plain-view rule as FSH).
  RegisterHistoryField(elm, "QSOIL", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.qflx_evap_soi, "mm/s",
                       "Ground evaporation (soil/snow evaporation + soil/snow "
                       "sublimation - dew)",
                       true);
  // QVEGE is `qflx_evap_can`, NOT `qflx_evap_veg`. ELM registers
  // `this%qflx_evap_can` for this name (VegetationDataType.F90:5511) and
  // computes it as qflx_evap_veg - qflx_tran_veg (SoilFluxesMod.F90:369) --
  // i.e. total vegetation evaporation minus transpiration. kELM already
  // forms the same difference in SoilFluxes' "History variables" block, so
  // the field to alias exists; using `qflx_evap_veg` here instead reports a
  // quantity that is ~10x ELM's in the dry season and looks exactly like a
  // physics bug. It was mistaken for one, briefly.
  RegisterHistoryField(elm, "QVEGE", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.qflx_evap_can, "mm/s",
                       "canopy evaporation", true);
  RegisterHistoryField(elm, "QVEGT", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.qflx_tran_veg, "mm/s",
                       "canopy transpiration", true);
  // ── ELM default-h0 fields added 2026-11-07, default ON ────────────────
  // Names, units and long_names verbatim from ELM's h0 (so compare_h0 lines
  // them up), each aliasing the view that ELM's own hist_addfld pointer maps
  // to. No lake or urban rule is set for these yet: over lake they take the
  // natural value only, and over urban (UrbanRule::UNSET) the urban
  // landunits drop out of the cell mean, as ELM's spval urban columns do.
  //
  // Water fluxes and stores (column).
  // ELM's QRUNOFF is the gridcell qflx_rofliq_grc; over a natural-only cell
  // that is this column's qflx_runoff (surf + h2osfc + drain + perched +
  // qrgwl), which is what kELM carries.
  RegisterHistoryField(elm, "QRUNOFF", HistLevel::COL, elm.naturalCol.qflx_runoff,
                       "mm/s", "total liquid runoff (does not include QSNWCPICE)", true);
  RegisterHistoryField(elm, "QINFL", HistLevel::COL, elm.naturalCol.qflx_infl,
                       "mm/s", "infiltration", true);
  RegisterHistoryField(elm, "QCHARGE", HistLevel::COL, elm.naturalCol.qcharge,
                       "mm/s", "aquifer recharge rate (vegetated landunits only)", true);
  RegisterHistoryField(elm, "QH2OSFC", HistLevel::COL, elm.naturalCol.qflx_h2osfc_surf,
                       "mm/s", "surface water runoff", true);
  // ELM's QSNOMELT is qflx_snow_melt (the column total), not qflx_snomelt.
  RegisterHistoryField(elm, "QSNOMELT", HistLevel::COL,
                       elm.naturalCol.snowsoil.qflx_snow_melt, "mm/s", "snow melt", true);
  RegisterHistoryField(elm, "QRGWL", HistLevel::COL, elm.naturalCol.qflx_qrgwl, "mm/s",
                       "surface runoff at glaciers (liquid only), wetlands, lakes", true);
  RegisterHistoryField(elm, "QDRAI_XS", HistLevel::COL, elm.naturalCol.qflx_rsub_sat,
                       "mm/s", "saturation excess drainage", true);
  // ELM's QSNWCPICE is the gridcell qflx_rofice_grc, the c2g of this column
  // field over a natural-only cell.
  RegisterHistoryField(elm, "QSNWCPICE", HistLevel::COL,
                       elm.naturalCol.qflx_snwcp_ice_col, "mm/s",
                       "excess snowfall due to snow capping", true);
  RegisterHistoryField(elm, "WA", HistLevel::COL, elm.naturalCol.wa, "mm",
                       "water in the unconfined aquifer (vegetated landunits only)", true);
  RegisterHistoryField(elm, "ZWT_PERCH", HistLevel::COL, elm.naturalCol.zwt_perched,
                       "m", "perched water table depth (vegetated landunits only)", true);
  RegisterHistoryField(elm, "FROST_TABLE", HistLevel::COL, elm.naturalCol.frost_table,
                       "m", "frost table depth (vegetated landunits only)", true);
  RegisterHistoryField(elm, "FH2OSFC", HistLevel::COL, elm.naturalCol.frac_h2osfc,
                       "1", "fraction of ground covered by surface water", true);
  RegisterHistoryField(elm, "FSNO_EFF", HistLevel::COL,
                       elm.naturalCol.snowsoil.frac_sno_eff, "1",
                       "effective fraction of ground covered by snow", true);
  RegisterHistoryField(elm, "ERRSOI", HistLevel::COL, elm.naturalCol.errsoi_col,
                       "W/m^2", "soil/lake energy conservation error", true);

  // Atmospheric forcing as the land saw it (ELM writes these per topounit;
  // every natural column of a cell holds the same copy).
  RegisterHistoryField(elm, "TBOT", HistLevel::COL, elm.naturalCol.snowsoil.forc_t_col,
                       "K", "atmospheric air temperature", true);
  RegisterHistoryField(elm, "THBOT", HistLevel::COL, elm.naturalCol.forc_th_col, "K",
                       "atmospheric air potential temperature", true);
  RegisterHistoryField(elm, "QBOT", HistLevel::COL, elm.naturalCol.forc_q_col,
                       "kg/kg", "atmospheric specific humidity", true);
  RegisterHistoryField(elm, "PBOT", HistLevel::COL, elm.naturalCol.forc_pbot_col,
                       "Pa", "atmospheric pressure", true);
  RegisterHistoryField(elm, "FLDS", HistLevel::COL, elm.naturalCol.forc_lwrad_col,
                       "W/m^2", "atmospheric longwave radiation", true);

  // Canopy water (patch).
  RegisterHistoryField(elm, "QINTR", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.qflx_prec_intr, "mm/s", "interception", true);
  RegisterHistoryField(elm, "QDRIP", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.qflx_prec_grnd, "mm/s", "throughfall", true);

  // Energy split (patch).
  RegisterHistoryField(elm, "FGR", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.eflx_soil_grnd, "W/m^2",
                       "heat flux into soil/snow including snow melt and lake / snow "
                       "light transmission",
                       true);
  RegisterHistoryField(elm, "FCEV", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.eflx_lh_vege, "W/m^2", "canopy evaporation", true);
  RegisterHistoryField(elm, "FCTR", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.eflx_lh_vegt, "W/m^2", "canopy transpiration", true);
  RegisterHistoryField(elm, "FGEV", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.eflx_lh_grnd, "W/m^2", "ground evaporation", true);
  RegisterHistoryField(elm, "FSH_G", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.eflx_sh_grnd, "W/m^2", "sensible heat from ground",
                       true);
  RegisterHistoryField(elm, "FSH_V", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.eflx_sh_veg, "W/m^2", "sensible heat from veg", true);
  RegisterHistoryField(elm, "RH2M", HistLevel::PATCH_TO_COL, elm.naturalPatch.rh_ref2m,
                       "%", "2m relative humidity", true);

  // Shortwave by band (patch).
  RegisterHistoryField(elm, "FSDSVD", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.fsds_vis_d, "W/m^2",
                       "direct vis incident solar radiation", true);
  RegisterHistoryField(elm, "FSDSVI", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.fsds_vis_i, "W/m^2",
                       "diffuse vis incident solar radiation", true);
  RegisterHistoryField(elm, "FSDSND", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.fsds_nir_d, "W/m^2",
                       "direct nir incident solar radiation", true);
  RegisterHistoryField(elm, "FSDSNI", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.fsds_nir_i, "W/m^2",
                       "diffuse nir incident solar radiation", true);
  RegisterHistoryField(elm, "FSRVD", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.fsr_vis_d, "W/m^2",
                       "direct vis reflected solar radiation", true);
  RegisterHistoryField(elm, "FSRVI", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.fsr_vis_i, "W/m^2",
                       "diffuse vis reflected solar radiation", true);
  RegisterHistoryField(elm, "FSRND", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.fsr_nir_d, "W/m^2",
                       "direct nir reflected solar radiation", true);
  RegisterHistoryField(elm, "FSRNI", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.fsr_nir_i, "W/m^2",
                       "diffuse nir reflected solar radiation", true);

  // ── Soil profiles on levgrnd, default ON ──────────────────────────────
  // The split soil-layer views are kELM's canonical layer state (the
  // combined t_soisno/h2osoi_* arrays are only gathered for getters).
  RegisterHistoryField2D(elm, "TSOI", elm.naturalCol.thermal.t_soisno_soi, "K",
                         "soil temperature (vegetated landunits only)", true);
  RegisterHistoryField2D(elm, "H2OSOI", elm.naturalCol.h2osoi_vol, "mm3/mm3",
                         "volumetric soil water (vegetated landunits only)", true);
  RegisterHistoryField2D(elm, "SOILLIQ", elm.naturalCol.snowsoil.h2osoi_liq_soi, "kg/m2",
                         "soil liquid water (vegetated landunits only)", true);
  RegisterHistoryField2D(elm, "SOILICE", elm.naturalCol.snowsoil.h2osoi_ice_soi, "kg/m2",
                         "soil ice (vegetated landunits only)", true);

  // Lake-only fields (ELM set_nolake=spval). Their natural source is a
  // placeholder never read: the LAKE_ONLY rules take the lake surface's value,
  // or spval where a cell has no lake. Off by default; the lake twins list
  // them in kelm_hist_fincl.
  RegisterHistoryField(elm, "LAKEICETHICK", HistLevel::COL,
                       elm.naturalCol.t_grnd, "m",
                       "thickness of lake ice (including physical expansion on freezing)",
                       false);
  RegisterHistoryField(elm, "TKE1", HistLevel::COL, elm.naturalCol.t_grnd,
                       "W/(mK)", "top lake level eddy thermal conductivity",
                       false);
  RegisterHistoryField(elm, "EFLX_GRND_LAKE", HistLevel::COL,
                       elm.naturalCol.t_grnd, "W/m^2",
                       "net heat flux into lake/snow surface, excluding light transmission",
                       false);
  RegisterLakeRules(elm);
  // Urban-only fields (ELM set_nourb=spval): no natural source (Array1DReal()
  // registers none); the urban rules take the urban surface's value, or
  // spval where a cell has no urban. Off by default.
  RegisterHistoryField(elm, "TBUILD", HistLevel::COL, Array1DReal(), "K",
                       "internal urban building temperature", false);
  RegisterHistoryField(elm, "URBAN_AC", HistLevel::COL, Array1DReal(), "W/m^2",
                       "urban air conditioning flux", false);
  RegisterHistoryField(elm, "URBAN_HEAT", HistLevel::COL, Array1DReal(), "W/m^2",
                       "urban heating flux", false);
  RegisterHistoryField(elm, "WASTEHEAT", HistLevel::COL, Array1DReal(), "W/m^2",
                       "sensible heat flux from heating/cooling sources of urban waste heat", false);
  RegisterHistoryField(elm, "HEAT_FROM_AC", HistLevel::COL, Array1DReal(), "W/m^2",
                       "sensible heat flux put into canyon due to heat removed from air conditioning", false);
  RegisterHistoryField(elm, "TSA_U", HistLevel::COL, Array1DReal(), "K",
                       "Urban 2m air temperature", false);
  RegisterHistoryField(elm, "TG_U", HistLevel::COL, Array1DReal(), "K",
                       "Urban ground temperature", false);
  RegisterHistoryField(elm, "FSH_U", HistLevel::COL, Array1DReal(), "W/m^2",
                       "Urban sensible heat", false);
  RegisterHistoryField(elm, "FIRA_U", HistLevel::COL, Array1DReal(), "W/m^2",
                       "Urban net infrared (longwave) radiation", false);
  RegisterUrbanRules(elm);
  RegisterElmDefaultFields(elm);
  RegisterLakeRulesLate(elm);
  RegisterUrbanRulesLate(elm);
  RegisterGlacierRules(elm);
  RegisterDustFields(elm);
  // The crop surface's second registration comes after this is on.
  if (elm.useHydrStress) RegisterHydrStressHistory(elm);
}

void RegisterBgcHistoryFields(_p_kELM &elm);  // BgcHistory.cpp

/// The crop surface's twin of every field's source (crop plan C5). The
/// masterlist is built a second time, into a scratch HistoryData, with the
/// crop containers swapped into the natural members and the crop surface's
/// own diagnostics in place, so each field's crop source is whatever its
/// natural registration reads, by construction. A source the swap does not
/// change (a cell view, a shared constant) is not a crop value: it is left
/// null and the crop landunit drops out of that field's mean.
void RegisterCropHistorySources(_p_kELM &elm) {
  HistoryData &h = elm.hist;
  if (h.crop_diag) return;
  // Register into a scratch list: swap the crop surface in, and the history
  // state out so the registration's diagnostics allocation lands in `tmp`.
  HistoryData tmp;
  std::swap(h, tmp);   // h is now empty; tmp holds the live history
  elm.SwapSoilSurface();
  try {
    RegisterAllHistoryFields(elm);
    if (elm.bgcAllocated) RegisterBgcHistoryFields(elm);
  } catch (...) {
    elm.SwapSoilSurface();
    std::swap(h, tmp);
    throw;
  }
  elm.SwapSoilSurface();
  std::swap(h, tmp);   // h is the live history again; tmp the crop list

  // The scratch registration allocated crop-sized diagnostics (dg_) and
  // pointed the dg-sourced fields at them: they become the crop surface's.
  // A source is crop's only if it differs from the natural one: what the
  // swap left alone is not the crop surface's.
  for (auto &f : h.masterlist) {
    const auto it = tmp.by_name.find(f.name);
    if (it == tmp.by_name.end()) continue;
    const HistFieldDef &g = tmp.masterlist[it->second];
    const Array1DReal cs = g.source, cs2 = g.source2;
    if (cs.data() != nullptr && cs.data() != f.source.data()) f.crop_source = cs;
    if (cs2.data() != nullptr && cs2.data() != f.source2.data()) f.crop_source2 = cs2;
    if (f.source2.data() != nullptr && f.crop_source2.data() == nullptr &&
        f.crop_source.data() != nullptr)
      f.crop_source2 = f.source2;   // a shared factor (a cell or constant view)
    if (g.source2d.data() != nullptr && g.source2d.data() != f.source2d.data())
      f.crop_source2d = g.source2d;
    if (g.bgc_src != nullptr && g.bgc_src != f.bgc_src) {
      f.crop_bgc_src = g.bgc_src;
      f.crop_bgc_s0 = g.bgc_s0;
      f.crop_bgc_s1 = g.bgc_s1;
    }
  }
  h.crop_diag = std::make_shared<HistoryData>(std::move(tmp));
}

int HistFieldNlev(const HistFieldDef &f) {
  // The level extent is only known once the source is allocated; a lake-only
  // field is on levlak, a glacier-only one on levgrnd.
  if (f.lake2d > 0) return NLEVLAK;
  if (f.glc2d > 0) return NLEVGRND;
  if (f.bgc_nlev > 0) return f.bgc_nlev;
  return (f.source2d.data() != nullptr) ? static_cast<int>(f.source2d.extent(1)) : 0;
}

/// A multi-level field as the kernels see it: its views on every surface and
/// its rules. hbuf is the h0 accumulator, or null for a field only the
/// subgrid tape carries. Host only.
HistKernel2D BuildHistKernel2D(_p_kELM &elm, HistFieldDef &f) {
  const bool weights = elm.hist.wt_nat.size() > 0;
  const bool blend = elm.lakeSurfaceAllocated && weights;
  const bool gblend = weights && elm.glacierSurfaceAllocated && elm.hist.wt_glc.size() > 0;
  const bool urb = weights && elm.hist.urb_lun_ptr.size() > 0;
  const bool crop = weights && elm.hist.crop_col_ptr.size() > 0;
  // Multi-level: the natural column's profile, spval where the cell
  // has no natural landunit (ELM: vegetated landunits only).
  HistKernel2D k;
  std::memset(&k, 0, sizeof(k));
  k.hbuf = f.hbuf2d.data();
  if (f.hbuf2d.data() != nullptr) {
    k.hs0 = static_cast<long>(f.hbuf2d.stride_0());
    k.hs1 = static_cast<long>(f.hbuf2d.stride_1());
  }
  k.src = f.source2d.data();
  if (f.source2d.data() != nullptr) {
    k.ss0 = static_cast<long>(f.source2d.stride_0());
    k.ss1 = static_cast<long>(f.source2d.stride_1());
  } else if (f.bgc_src != nullptr) {
    k.src = f.bgc_src;
    k.ss0 = f.bgc_s0;
    k.ss1 = f.bgc_s1;
  }
  k.flag = static_cast<int>(f.avgflag);
  k.nlev = f.nlev;
  k.cst = f.is_const;
  k.cval = f.const_val;
  if (f.bgc_src != nullptr) {
    k.patch_level = (f.level == HistLevel::PATCH_TO_COL);
    k.cell_value = f.cell_value;
    k.lake_zero = blend && (f.lake_rule == LakeRule::ZERO || f.lake_rule == LakeRule::CONST);
    k.glc_zero = gblend && (f.glc_rule == GlacierRule::ZERO || f.glc_rule == GlacierRule::CONST);
    k.urb_zero = urb && (f.urban_rule == UrbanRule::ZERO || f.urban_rule == UrbanRule::CONST);
    // One constant for all of them: only VEGWP has one.
    if (f.lake_rule == LakeRule::CONST) k.off_val = f.lake_const;
  }
  // The crop surface's profile (crop plan C5).
  if (crop && !f.is_const) {
    if (f.crop_bgc_src != nullptr) {
      k.csrc = f.crop_bgc_src; k.cs0 = f.crop_bgc_s0; k.cs1 = f.crop_bgc_s1;
    } else if (f.crop_source2d.data() != nullptr) {
      k.csrc = f.crop_source2d.data();
      k.cs0 = static_cast<long>(f.crop_source2d.stride_0());
      k.cs1 = static_cast<long>(f.crop_source2d.stride_1());
    }
  }
  // Lake-only profile: the cell's lake column, spval without one.
  k.lk2 = (f.lake2d > 0);
  k.have_lake = k.lk2 && blend;
  if (k.have_lake) {
    Array2DReal l = (f.lake2d == 1) ? elm.lakeCol.t_lake : elm.lakeCol.lake_icefrac;
    k.lsrc = l.data();
    k.ls0 = static_cast<long>(l.stride_0());
    k.ls1 = static_cast<long>(l.stride_1());
  }
  // Glacier-only profile: the cell's glacier column, spval without one.
  k.gk2 = (f.glc2d > 0);
  k.have_glc = k.gk2 && gblend;
  if (k.have_glc) {
    Array2DReal g = (f.glc2d == 1) ? elm.glacier.thermal.t_soisno_soi
                  : (f.glc2d == 2) ? elm.glacier.snowsoil.h2osoi_liq_soi
                                   : elm.glacier.snowsoil.h2osoi_ice_soi;
    k.gsrc = g.data();
    k.gs0 = static_cast<long>(g.stride_0());
    k.gs1 = static_cast<long>(g.stride_1());
  }
  return k;
}

/// A single-level field as the kernels see it (as BuildHistKernel2D).
HistKernel1D BuildHistKernel1D(_p_kELM &elm, HistFieldDef &f) {
  const bool weights = elm.hist.wt_nat.size() > 0;
  const bool blend = elm.lakeSurfaceAllocated && weights;
  const bool gblend = weights && elm.glacierSurfaceAllocated && elm.hist.wt_glc.size() > 0;
  const bool urb = weights && elm.hist.urb_lun_ptr.size() > 0;
  const bool crop = weights && elm.hist.crop_col_ptr.size() > 0;
  HistKernel1D k;
  std::memset(&k, 0, sizeof(k));
  k.hbuf = f.hbuf.data();
  k.src = (f.bgc_src != nullptr) ? f.bgc_src : f.source.data();
  k.sst = (f.bgc_src != nullptr) ? f.bgc_s0 : 1;
  // No natural source: an urban-only field (its natural value is unused).
  k.no_natural = (k.src == nullptr);
  k.off_crop = f.off_crop;
  k.src2 = f.source2.data();
  k.is_product = (k.src2 != nullptr);
  k.flag = static_cast<int>(f.avgflag);
  k.patch_level = (f.level == HistLevel::PATCH_TO_COL);
  k.natural_zero = f.natural_zero;
  k.cell_value = f.cell_value;
  k.cvu = (f.cell_value && elm.useFinetopRad && f.cell_value_urban.size() > 0)
              ? f.cell_value_urban.data() : nullptr;
  // The crop surface's twin (crop plan C5); none for a cell value.
  if (crop && !f.cell_value) {
    if (f.crop_bgc_src != nullptr) {
      k.csrc = f.crop_bgc_src;
      k.csst = f.crop_bgc_s0;
    } else if (f.crop_source.data() != nullptr &&
               (f.source2.data() == nullptr || f.crop_source2.data() != nullptr)) {
      k.csrc = f.crop_source.data();
      k.csrc2 = f.crop_source2.data();
      k.csst = 1;
    }
  }

  k.lake_only = (f.lake_rule == LakeRule::LAKE_ONLY_COL);
  const LakeRule rule = (blend || k.lake_only) ? f.lake_rule : LakeRule::NATURAL_ONLY;
  k.rule = static_cast<int>(rule);
  if (blend && rule != LakeRule::NATURAL_ONLY && rule != LakeRule::ZERO &&
      rule != LakeRule::CONST) {
    if (f.lake_cache_rule != static_cast<int>(rule)) {
      f.lake_cache = LakeView(elm, rule, f.lake_name);
      f.lake_cache2 = f.lake_name2.empty() ? Array1DReal()
                                           : LakeView(elm, rule, f.lake_name2);
      f.lake_cache_rule = static_cast<int>(rule);
    }
    k.lsrc = f.lake_cache.data();
    k.lsrc2 = f.lake_cache2.data();
  }
  k.lconst = f.lake_const;

  k.glc_only = (f.glc_rule == GlacierRule::GLACIER_ONLY_COL);
  const GlacierRule grule = (gblend || k.glc_only) ? f.glc_rule : GlacierRule::NATURAL_ONLY;
  k.grule = static_cast<int>(grule);
  if (gblend && (grule == GlacierRule::COL || grule == GlacierRule::GLACIER_ONLY_COL)) {
    if (f.glc_cache_rule != static_cast<int>(grule)) {
      f.glc_cache = GlacierView(elm, f.glc_name);
      f.glc_cache2 = f.glc_name2.empty() ? Array1DReal() : GlacierView(elm, f.glc_name2);
      f.glc_cache_rule = static_cast<int>(grule);
    }
    k.gsrc = f.glc_cache.data();
    k.gsrc2 = f.glc_cache2.data();
  }
  k.gconst = f.glc_const;

  // Until the urban step runs, an urban landunit holds only its cold start:
  // every rule that would read it is UNSET (spval), never a stale value.
  const UrbanRule urule = (elm.urbanPhysicsOn || f.urban_rule == UrbanRule::NATURAL_ONLY)
                              ? f.urban_rule : UrbanRule::UNSET;
  k.urule = static_cast<int>(urule);
  // From the field's own rule, not urule: an urban-only field is spval
  // without an urban value (no urban landunit, or urban physics off), never
  // its natural placeholder. The urban views load only once urule is live.
  // A field with no urban rule is spval on every urban column in ELM (the
  // global f09 urban100 run matches ELM's missing cells exactly), and ELM's
  // c2g skips spval columns: the urban landunits drop out of the cell mean.
  // Only before the urban step runs is the whole cell's value unknown.
  k.urban_none = (f.urban_rule == UrbanRule::UNSET);
  k.urban_only = (f.urban_rule == UrbanRule::URBAN_ONLY_COL ||
                  f.urban_rule == UrbanRule::URBAN_ONLY_PATCH);
  const bool urban_live = (urule == UrbanRule::URBAN_ONLY_COL ||
                           urule == UrbanRule::URBAN_ONLY_PATCH);
  k.urban_product = !f.urban_name2.empty();
  if (urb && (urule == UrbanRule::COL || urule == UrbanRule::PATCH ||
              urban_live)) {
    if (f.urban_cache_rule != static_cast<int>(urule)) {
      for (int s = 0; s < 5; ++s) {
        f.urban_cache[s] = UrbanView(elm, urule, f.urban_name, s);
        f.urban_cache2[s] = k.urban_product ? UrbanView(elm, urule, f.urban_name2, s)
                                            : Array1DReal();
      }
      f.urban_cache_rule = static_cast<int>(urule);
    }
    for (int s = 0; s < 5; ++s) {
      k.usrc[s] = f.urban_cache[s].data();
      k.usrc2[s] = f.urban_cache2[s].data();
    }
  }
  k.uscale = (f.urban_scale == UrbanScale::URBANF) ? elm.hist.urb_col_sf.data()
           : (f.urban_scale == UrbanScale::URBANS) ? elm.hist.urb_col_ss.data()
           : nullptr;
  k.scaled = (k.uscale != nullptr);
  k.uconst = f.urban_const;
  return k;
}

/// One call per step: three device kernels (multi-level, constant and all
/// other fields), each over every active field of its kind. Never crosses
/// to Fortran regardless of field count (Stage 3's crossing-minimization
/// rule). No fence here -- nothing downstream in the
/// same step reads hbuf; kELMHistoryNormalize fences before it does.
/// Transient land use: QFLX_LIQ_DYNBAL becomes a field (0 off the natural
/// landunit) and QRUNOFF takes it off the runoff. QRUNOFF_NODYNLNDUSE and
/// QRUNOFF_R keep the runoff itself, as in ELM.
/// With transient crop areas the three *_DYNBAL fields are the cell's own, and
/// HistoryAccumulate takes them off QRUNOFF, QSNWCPICE and FSH.
void HistoryEnableDynPft(_p_kELM &elm) {
  if (elm.dynCropWork.on) {
    const DynCropWork &w = elm.dynCropWork;
    auto cell = [&](const char *name, const Array1DReal &v) {
      HistFieldDef &g = elm.hist.masterlist[elm.hist.by_name.at(name)];
      g.is_const = false;
      g.source = v;
      g.cell_value = true;
    };
    cell("QFLX_LIQ_DYNBAL", w.qflx_liq_dynbal);
    cell("QFLX_ICE_DYNBAL", w.qflx_ice_dynbal);
    cell("EFLX_DYNBAL", w.eflx_dynbal);
    return;
  }
  HistFieldDef &f = elm.hist.masterlist[elm.hist.by_name.at("QFLX_LIQ_DYNBAL")];
  f.is_const = false;
  f.source = elm.dynPft.qflx_liq_dynbal;
  SetLakeRule(elm, f.name, LakeRule::ZERO);
  SetGlacierRule(elm, f.name, GlacierRule::ZERO);
  SetUrbanRule(elm, f.name, UrbanRule::ZERO);
  elm.hist.masterlist[elm.hist.by_name.at("QRUNOFF")].source = elm.dynPft.qflx_rofliq;
}

void HistoryAccumulate(_p_kELM &elm) {
  {
    KELM_TIMER("kELM::History::Diagnostics", 1);
    HistoryDiagnostics(elm);
  }
  KELM_TIMER("kELM::History::Fields", 1);
  const int nacs = elm.hist.nacs;
  Array1DI4 col_npfts = elm.naturalCol.col_npfts;
  Array1DI4 col_pfti = elm.naturalCol.col_pfti;
  Array1DReal wtcol = elm.naturalPatch.wtcol;
  // Lake blending is on once the driver has set the landunit weights and
  // the lake surface exists (plan Stage 6.5, L5).
  const bool weights = elm.hist.wt_nat.size() > 0;
  const bool blend = elm.lakeSurfaceAllocated && weights;
  Array1DI4 lake_of = elm.hist.lake_of_natcol;
  Array1DReal wn = elm.hist.wt_nat;
  Array1DReal wl = elm.hist.wt_lake;
  // Urban blending is on once the driver has set the urban landunit lists
  // (plan Stage 6.7, U6).
  const bool urb = weights && elm.hist.urb_lun_ptr.size() > 0;
  Array1DI4 uptr = elm.hist.urb_lun_ptr;
  Array1DI4 uidx = elm.hist.urb_lun_idx;
  Array1DReal wu = elm.hist.wt_urb_lun;
  Array1DReal ucw = elm.hist.urb_col_wt;
  const bool gblend = weights && elm.glacierSurfaceAllocated && elm.hist.wt_glc.size() > 0;
  Array1DReal wg = elm.hist.wt_glc;
  Array1DI4 glc_of2 = elm.hist.glc_of_natcol;
  const bool crop = weights && elm.hist.crop_col_ptr.size() > 0;
  Array1DI4 ccp = elm.hist.crop_col_ptr, cci = elm.hist.crop_col_idx;
  Array1DI4 cpp = elm.hist.crop_pch_ptr, cpi = elm.hist.crop_pch_idx;
  Array1DReal ccw = elm.hist.crop_col_wt, cpw = elm.hist.crop_pch_wt;

  // Level 2: the host work that builds the field tables (views resolved by
  // name, cached per field), apart from the kernels they feed.
  TimerStart("kELM::History::FieldSetup", 2);
  std::vector<HistKernel1D> t1;
  std::vector<HistKernel2D> t2;
  std::vector<HistKernelConst> tc;
  t1.reserve(elm.hist.active.size());
  int maxlev = 0;
  for (size_t idx : elm.hist.active) {
    HistFieldDef &f = elm.hist.masterlist[idx];
    if (f.nlev > 0) {
      t2.push_back(BuildHistKernel2D(elm, f));
      if (f.nlev > maxlev) maxlev = f.nlev;
      continue;
    }
    if (f.is_const) {
      HistKernelConst k;
      std::memset(&k, 0, sizeof(k));
      k.hbuf = f.hbuf.data();
      k.flag = static_cast<int>(f.avgflag);
      k.cval = f.const_val;
      // const_natural_only: spval in a cell holding neither natural nor
      // crop weight (ELM: missing over lake, urban and glacier).
      k.nat_only = f.const_natural_only && weights;
      tc.push_back(k);
      continue;
    }
    t1.push_back(BuildHistKernel1D(elm, f));
  }
  // Send a table to the device only when it changed: its views and rules
  // hold still from step to step (the first step, and urban physics turning
  // on, are the changes).
  auto deploy = [](auto &host_prev, auto &dev, auto &table, const char *label) {
    using T = typename std::decay_t<decltype(table)>::value_type;
    const bool same = host_prev.size() == table.size() &&
        (table.empty() ||
         std::memcmp(host_prev.data(), table.data(), table.size() * sizeof(T)) == 0);
    if (same) return;
    if (dev.extent(0) != table.size())
      dev = Kokkos::View<T *>(Kokkos::view_alloc(Kokkos::WithoutInitializing, std::string(label)),
                              table.size());
    Kokkos::View<T *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>
        h(table.data(), table.size());
    Kokkos::deep_copy(dev, h);
    host_prev = table;
  };
  deploy(elm.hist.k1d_host, elm.hist.k1d, t1, "hist_k1d");
  deploy(elm.hist.k2d_host, elm.hist.k2d, t2, "hist_k2d");
  deploy(elm.hist.kc_host, elm.hist.kc, tc, "hist_kc");
  TimerStop("kELM::History::FieldSetup", 2);

  KELM_TIMER("kELM::History::FieldKernel", 2);
  const int nc = elm.numNaturalColumns;

  // Multi-level fields: one thread per (field, column, level).
  const int n2 = static_cast<int>(t2.size());
  if (n2 > 0 && nc > 0 && maxlev > 0) {
    const auto k2 = elm.hist.k2d;
    const int nlevmax = maxlev;
    Kokkos::parallel_for(
        "HistoryAccumulate2D", static_cast<long>(n2) * nc * nlevmax,
        KOKKOS_LAMBDA(const long i) {
          const int l = static_cast<int>(i % nlevmax);
          const int c = static_cast<int>((i / nlevmax) % nc);
          const HistKernel2D &k = k2(static_cast<int>(i / (static_cast<long>(nlevmax) * nc)));
          if (l >= k.nlev) return;
          Real v;
          if (k.cst) {
            v = k.cval;
          } else if (k.lk2) {
            const int lk = k.have_lake ? lake_of(c) : -1;
            v = (lk >= 0) ? k.lsrc[lk * k.ls0 + l * k.ls1] : SPVAL;
          } else if (k.gk2) {
            const int gk = k.have_glc ? glc_of2(c) : -1;
            v = (gk >= 0) ? k.gsrc[gk * k.gs0 + l * k.gs1] : SPVAL;
          } else if (crop && !k.cell_value && ccp(c + 1) > ccp(c)) {
            // A cell holding crop (crop plan C5): natural and crop profiles
            // by weight, a missing natural value left out, then the
            // landunits ELM writes 0 on.
            Real num = 0.0, den = 0.0;
            if (!weights || wn(c) > 0.0) {
              Real nv;
              if (k.patch_level) {
                nv = 0.0;
                const int p0 = col_pfti(c), np = col_npfts(c);
                for (int p = p0; p < p0 + np; ++p)
                  if (wtcol(p) > 0.0) nv += k.src[p * k.ss0 + l * k.ss1] * wtcol(p);
              } else {
                nv = k.src[c * k.ss0 + l * k.ss1];
              }
              if (nv != SPVAL) { num = wn(c) * nv; den = wn(c); }
            }
            if (k.csrc != nullptr) {
              if (k.patch_level) {
                for (int j = cpp(c); j < cpp(c + 1); ++j) {
                  const Real cv = k.csrc[cpi(j) * k.cs0 + l * k.cs1];
                  if (cv != SPVAL) { num += cpw(j) * cv; den += cpw(j); }
                }
              } else {
                for (int j = ccp(c); j < ccp(c + 1); ++j) {
                  const Real cv = k.csrc[cci(j) * k.cs0 + l * k.cs1];
                  if (cv != SPVAL) { num += ccw(j) * cv; den += ccw(j); }
                }
              }
            }
            const Real held = den;
            if (k.lake_zero && lake_of(c) >= 0) den += wl(c);
            if (k.glc_zero && glc_of2(c) >= 0) den += wg(c);
            if (k.urb_zero)
              for (int j = uptr(c); j < uptr(c + 1); ++j) den += wu(uidx(j));
            if (k.off_val != 0.0) num += k.off_val * (den - held);
            v = (den > 0.0) ? num / den : SPVAL;
          } else {
            const bool no_nat = weights && !(wn(c) > 0.0);
            if (no_nat && !k.cell_value) {
              v = SPVAL;
            } else if (k.patch_level) {
              v = 0.0;
              const int p0 = col_pfti(c), np = col_npfts(c);
              for (int p = p0; p < p0 + np; ++p)
                if (wtcol(p) > 0.0) v += k.src[p * k.ss0 + l * k.ss1] * wtcol(p);
            } else {
              v = k.src[c * k.ss0 + l * k.ss1];
            }
            // The landunits ELM writes 0 on, by weight (spval natural: left out).
            Real zero = 0.0;
            if (k.lake_zero && lake_of(c) >= 0) zero += wl(c);
            if (k.glc_zero && glc_of2(c) >= 0) zero += wg(c);
            if (k.urb_zero)
              for (int j = uptr(c); j < uptr(c + 1); ++j) zero += wu(uidx(j));
            if (zero > 0.0)
              v = (v == SPVAL)         ? k.off_val
                  : (k.off_val == 0.0) ? wn(c) * v / (wn(c) + zero)
                                       : (wn(c) * v + zero * k.off_val) / (wn(c) + zero);
          }
          Combine(k.hbuf[c * k.hs0 + l * k.hs1], v, static_cast<AvgFlag>(k.flag), nacs);
        });
  }

  // Constant fields: one thread per (field, column).
  const int ncf = static_cast<int>(tc.size());
  if (ncf > 0 && nc > 0) {
    const auto kcv = elm.hist.kc;
    Kokkos::parallel_for(
        "HistoryAccumulateConst", static_cast<long>(ncf) * nc, KOKKOS_LAMBDA(const long i) {
          const int c = static_cast<int>(i % nc);
          const HistKernelConst &k = kcv(static_cast<int>(i / nc));
          const bool held = !k.nat_only || wn(c) > 0.0 || (crop && ccp(c + 1) > ccp(c));
          Combine(k.hbuf[c], held ? k.cval : SPVAL, static_cast<AvgFlag>(k.flag), nacs);
        });
  }

  // Every other field: one thread per (field, column).
  RunHistKernel1D(elm, elm.hist.k1d, static_cast<int>(t1.size()), nacs, col_npfts, col_pfti,
                  wtcol);
  if (elm.dynCropWork.weightsSet) {
    // ELM: lnd2atmMod :: lnd2atm. The averaged sum takes the step's flux off;
    // the *_NODYNLNDUSE fields keep the uncorrected values.
    auto less = [&](const char *name, const Array1DReal &flux) {
      const HistFieldDef &f = elm.hist.masterlist[elm.hist.by_name.at(name)];
      if (!f.active) return;
      const Array1DReal sum = f.hbuf;
      Kokkos::parallel_for("HistoryDynbal", nc, KOKKOS_LAMBDA(const int c) {
        if (sum(c) < SPVAL) sum(c) -= flux(c);
      });
    };
    less("QRUNOFF", elm.dynCropWork.qflx_liq_dynbal);
    less("QSNWCPICE", elm.dynCropWork.qflx_ice_dynbal);
    less("FSH", elm.dynCropWork.eflx_dynbal);
  }
  HistorySubgridAccumulate(elm);
  if (elm.dynPftOn) {
    if (elm.dynCropWork.weightsSet) DynCropHistWeights(elm);
    const Array1DReal sum = elm.dynPft.wtcol_hist;
    Kokkos::parallel_for("HistoryAccumulateWtcol", elm.numNaturalPatches,
                         KOKKOS_LAMBDA(const int p) { sum(p) += wtcol(p); });
  }
  elm.hist.nacs += 1;
}

void RunHistKernel1D(_p_kELM &elm, const Kokkos::View<HistKernel1D *> &k1, int n1,
                     int nacs, const Array1DI4 &col_npfts, const Array1DI4 &col_pfti,
                     const Array1DReal &wtcol) {
  const bool weights = elm.hist.wt_nat.size() > 0;
  const bool blend = elm.lakeSurfaceAllocated && weights;
  Array1DI4 lake_of = elm.hist.lake_of_natcol;
  Array1DReal wn = elm.hist.wt_nat;
  Array1DReal wl = elm.hist.wt_lake;
  const bool urb = weights && elm.hist.urb_lun_ptr.size() > 0;
  Array1DI4 uptr = elm.hist.urb_lun_ptr;
  Array1DI4 uidx = elm.hist.urb_lun_idx;
  Array1DReal wu = elm.hist.wt_urb_lun;
  Array1DReal ucw = elm.hist.urb_col_wt;
  const bool gblend = weights && elm.glacierSurfaceAllocated && elm.hist.wt_glc.size() > 0;
  Array1DI4 glc_of = elm.hist.glc_of_natcol;
  Array1DReal wg = elm.hist.wt_glc;
  // The crop landunit (crop plan C5): the cell's active crop columns and
  // patches, by their weight on the cell.
  const bool crop = weights && elm.hist.crop_col_ptr.size() > 0;
  Array1DI4 ccp = elm.hist.crop_col_ptr, cci = elm.hist.crop_col_idx;
  Array1DI4 cpp = elm.hist.crop_pch_ptr, cpi = elm.hist.crop_pch_idx;
  Array1DReal ccw = elm.hist.crop_col_wt, cpw = elm.hist.crop_pch_wt;
  const int nc = elm.numNaturalColumns;
  // Every other field: one thread per (field, column).
  if (n1 > 0 && nc > 0) {
    Kokkos::parallel_for(
        "HistoryAccumulate", static_cast<long>(n1) * nc, KOKKOS_LAMBDA(const long i) {
          const int c = static_cast<int>(i % nc);
          const HistKernel1D &k = k1(static_cast<int>(i / nc));
          const AvgFlag flag = static_cast<AvgFlag>(k.flag);
          const LakeRule rule = static_cast<LakeRule>(k.rule);
          const UrbanRule urule = static_cast<UrbanRule>(k.urule);
          const long sst = (k.sst > 0) ? k.sst : 1;
          Real val;
          if (k.no_natural) {
            val = (k.off_crop == 2) ? SPVAL : 0.0;
          } else if (k.patch_level) {
            Real acc = 0.0;
            const int np = col_npfts(c);
            const int p0 = col_pfti(c);
            for (int pi = 0; pi < np; ++pi) {
              const int p = p0 + pi;
              if (wtcol(p) > 0.0) acc += k.src[p * sst] * wtcol(p);
            }
            val = acc;
          } else {
            val = k.is_product ? k.src[c * sst] * k.src2[c] : k.src[c * sst];
          }
          if (k.natural_zero) val = 0.0;
          // The crop landunit's share: its columns' (or patches') values by
          // their weight on the cell, a missing value left out as ELM's
          // c2g/p2g do. A natural_zero field counts crop as 0.
          Real cnum = 0.0, cden = 0.0, ctot = 0.0;
          if (crop) {
            for (int j = ccp(c); j < ccp(c + 1); ++j) ctot += ccw(j);
            if (k.natural_zero) {
              cden = ctot;
            } else if (k.csrc != nullptr && !k.lake_only && !k.glc_only && !k.urban_only) {
              const long cst = (k.csst > 0) ? k.csst : 1;
              if (k.patch_level) {
                for (int j = cpp(c); j < cpp(c + 1); ++j) {
                  const Real v = k.csrc[cpi(j) * cst];
                  if (v != SPVAL) { cnum += cpw(j) * v; cden += cpw(j); }
                }
              } else {
                for (int j = ccp(c); j < ccp(c + 1); ++j) {
                  const int kc = cci(j);
                  const Real v = (k.csrc2 != nullptr) ? k.csrc[kc * cst] * k.csrc2[kc]
                                                      : k.csrc[kc * cst];
                  if (v != SPVAL) { cnum += ccw(j) * v; cden += ccw(j); }
                }
              }
            }
          }
          if (k.cell_value) {
            if (k.cvu != nullptr && urb) {
              // ELM's p2g: every non-urban landunit holds the cell value,
              // each active urban landunit the urban one, by weight.
              Real uden = 0.0;
              for (int j = uptr(c); j < uptr(c + 1); ++j) {
                const Real w = wu(uidx(j));
                if (w > 0.0) uden += w;
              }
              if (uden > 0.0) {
                Real oden = wn(c) + ctot;
                if (blend) oden += wl(c);
                if (gblend) oden += wg(c);
                val = (oden * val + uden * k.cvu[c]) / (oden + uden);
              }
            }
            Combine(k.hbuf[c], val, flag, nacs);
            return;
          }

          // The urban landunits' contribution: ELM's c2l over each landunit's
          // five columns (spval columns skipped), then l2g by wtgcell.
          // Inactive (0-weight) landunits contribute nothing, as in ELM.
          Real unum = 0.0, uden = 0.0;
          bool unset = false;
          if (urb) {
            for (int j = uptr(c); j < uptr(c + 1); ++j) {
              const int ku = uidx(j);
              if (!(wu(ku) > 0.0)) continue;
              if (urule == UrbanRule::UNSET) {
                if (!k.urban_none) unset = true;
                continue;
              }
              if (urule == UrbanRule::NATURAL_ONLY) continue;
              Real lv = 0.0, sw = 0.0;
              if (urule == UrbanRule::ZERO || urule == UrbanRule::CONST) {
                lv = (urule == UrbanRule::CONST) ? k.uconst : 0.0;
                sw = 1.0;
              } else {
                for (int s = 0; s < 5; ++s) {
                  const int uc = 5 * ku + s;
                  const Real v = k.urban_product ? k.usrc[s][ku] * k.usrc2[s][ku]
                                                 : k.usrc[s][ku];
                  if (!(ucw(uc) != 0.0) || v == SPVAL) continue;
                  lv += v * (k.scaled ? k.uscale[uc] : 1.0) * ucw(uc);
                  sw += ucw(uc);
                }
                if (sw > 0.0) lv /= sw;
              }
              if (sw > 0.0) {
                unum += wu(ku) * lv;
                uden += wu(ku);
              }
            }
          }

          const GlacierRule grule = static_cast<GlacierRule>(k.grule);
          if (k.lake_only) {
            // The cell value is the lake's, or missing without a lake.
            const int lk = blend ? lake_of(c) : -1;
            val = (lk >= 0) ? k.lsrc[lk] : SPVAL;
          } else if (k.glc_only) {
            // The cell value is the glacier's, or missing without one.
            const int gk = gblend ? glc_of(c) : -1;
            val = (gk >= 0 && wg(c) > 0.0) ? k.gsrc[gk] : SPVAL;
          } else if (k.urban_only) {
            val = (uden > 0.0) ? unum / uden : SPVAL;
          } else if (unset) {
            // Urban physics has not run: never a mislabelled mean.
            val = SPVAL;
          } else {
            // ELM's c2g/p2g mean over the landunits holding a value. Applied
            // only when another landunit contributes, so a natural-only cell
            // keeps its natural value bit for bit.
            const int lk = (rule != LakeRule::NATURAL_ONLY) ? lake_of(c) : -1;
            const int gk = (gblend && grule != GlacierRule::NATURAL_ONLY && wg(c) > 0.0)
                               ? glc_of(c) : -1;
            if (weights && lk < 0 && gk < 0 && !(uden > 0.0) && !(wn(c) > 0.0) &&
                !(cden > 0.0)) {
              // No landunit of the cell holds a value (ELM: spval), e.g. a
              // natural-only field over a cell with no natural landunit.
              val = SPVAL;
            } else if (lk >= 0 || gk >= 0 || uden > 0.0 || cden > 0.0) {
              Real num = 0.0, den = 0.0;
              // A missing natural value is left out, as ELM's p2g/c2g do.
              if (wn(c) > 0.0 && val != SPVAL) { num = wn(c) * val; den = wn(c); }
              num += cnum;
              den += cden;
              if (gk >= 0) {
                Real gval = 0.0;
                if (grule == GlacierRule::CONST) {
                  gval = k.gconst;
                } else if (grule != GlacierRule::ZERO) {
                  gval = (k.gsrc2 != nullptr) ? k.gsrc[gk] * k.gsrc2[gk] : k.gsrc[gk];
                }
                num += wg(c) * gval;
                den += wg(c);
              }
              if (lk >= 0) {
                Real lval = 0.0;
                if (rule == LakeRule::CONST) {
                  lval = k.lconst;
                } else if (rule != LakeRule::ZERO) {
                  lval = (k.lsrc2 != nullptr) ? k.lsrc[lk] * k.lsrc2[lk] : k.lsrc[lk];
                }
                num += wl(c) * lval;
                den += wl(c);
              }
              num += unum;
              den += uden;
              val = (den > 0.0) ? num / den : val;
            }
          }
          Combine(k.hbuf[c], val, flag, nacs);
        });
  }
}

} // namespace KELM

extern "C" {

void kELMHistoryActivateDefaults(kELMType elm, kELMErrorCode *status) {
  if (!KELM::ValidateInputs(elm, status)) return;
  try {
    for (size_t idx = 0; idx < elm->hist.masterlist.size(); ++idx) {
      if (!elm->hist.masterlist[idx].default_active) continue;
      const kELMErrorCode rc = KELM::ActivateIndex(*elm, idx);
      if (rc != KELM_SUCCESS) {
        *status = rc;
        return;
      }
    }
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

void kELMHistoryActivate(kELMType elm, const char *name,
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, name, status)) return;
  try {
    const auto it = elm->hist.by_name.find(name);
    if (it == elm->hist.by_name.end()) {
      *status = KELM_ERR_INVALID_ARGUMENT; // unknown field name
      return;
    }
    *status = KELM::ActivateIndex(*elm, it->second);
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

void kELMHistorySetLandunitWeights(kELMType elm, const int *lake_of_natcol,
                                    const double *wt_nat, const double *wt_lake,
                                    int length, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, lake_of_natcol, status)) return;
  if (wt_nat == nullptr || wt_lake == nullptr ||
      length != elm->numNaturalColumns) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    auto &h = elm->hist;
    h.lake_of_natcol = KELM::Array1DI4("hist_lake_of_natcol", length);
    h.wt_nat = KELM::Array1DReal("hist_wt_nat", length);
    h.wt_lake = KELM::Array1DReal("hist_wt_lake", length);
    auto lo = Kokkos::create_mirror_view(h.lake_of_natcol);
    auto wn = Kokkos::create_mirror_view(h.wt_nat);
    auto wl = Kokkos::create_mirror_view(h.wt_lake);
    for (int c = 0; c < length; ++c) {
      lo(c) = lake_of_natcol[c];
      wn(c) = wt_nat[c];
      wl(c) = wt_lake[c];
    }
    Kokkos::deep_copy(h.lake_of_natcol, lo);
    Kokkos::deep_copy(h.wt_nat, wn);
    Kokkos::deep_copy(h.wt_lake, wl);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMHistorySetGlacierWeights(kELMType elm, const int *glc_of_natcol,
                                   const double *wt_glc, int length,
                                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, glc_of_natcol, status)) return;
  if (wt_glc == nullptr || length != elm->numNaturalColumns) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    auto &h = elm->hist;
    h.glc_of_natcol = KELM::Array1DI4("hist_glc_of_natcol", length);
    h.wt_glc = KELM::Array1DReal("hist_wt_glc", length);
    auto go = Kokkos::create_mirror_view(h.glc_of_natcol);
    auto wg = Kokkos::create_mirror_view(h.wt_glc);
    for (int c = 0; c < length; ++c) {
      go(c) = glc_of_natcol[c];
      wg(c) = wt_glc[c];
    }
    Kokkos::deep_copy(h.glc_of_natcol, go);
    Kokkos::deep_copy(h.wt_glc, wg);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMHistorySetCropWeights(kELMType elm, const int *col_ptr, const int *col_idx,
                               const double *col_wt, int ncidx, const int *pch_ptr,
                               const int *pch_idx, const double *pch_wt, int npidx,
                               int length, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, col_ptr, status)) return;
  if (!elm->cropAllocated || elm->hist.wt_nat.size() == 0 ||
      length != elm->numNaturalColumns || pch_ptr == nullptr || ncidx < 0 || npidx < 0 ||
      (ncidx > 0 && (col_idx == nullptr || col_wt == nullptr)) ||
      (npidx > 0 && (pch_idx == nullptr || pch_wt == nullptr)) ||
      col_ptr[0] != 0 || col_ptr[length] != ncidx || pch_ptr[0] != 0 ||
      pch_ptr[length] != npidx) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  for (int i = 0; i < ncidx; ++i)
    if (col_idx[i] < 0 || col_idx[i] >= elm->numCropColumns) {
      *status = KELM_ERR_INVALID_ARGUMENT;
      return;
    }
  for (int i = 0; i < npidx; ++i)
    if (pch_idx[i] < 0 || pch_idx[i] >= elm->numCropPatches) {
      *status = KELM_ERR_INVALID_ARGUMENT;
      return;
    }
  try {
    auto &h = elm->hist;
    auto copy_i = [](KELM::Array1DI4 &v, const char *nm, const int *a, int n) {
      v = KELM::Array1DI4(std::string(nm), n > 0 ? n : 1);
      auto m = Kokkos::create_mirror_view(v);
      for (int i = 0; i < n; ++i) m(i) = a[i];
      Kokkos::deep_copy(v, m);
    };
    auto copy_r = [](KELM::Array1DReal &v, const char *nm, const double *a, int n) {
      v = KELM::Array1DReal(std::string(nm), n > 0 ? n : 1);
      auto m = Kokkos::create_mirror_view(v);
      for (int i = 0; i < n; ++i) m(i) = a[i];
      Kokkos::deep_copy(v, m);
    };
    KELM::RegisterCropHistorySources(*elm);
    copy_i(h.crop_col_ptr, "hist_crop_col_ptr", col_ptr, length + 1);
    copy_i(h.crop_col_idx, "hist_crop_col_idx", col_idx, ncidx);
    copy_r(h.crop_col_wt, "hist_crop_col_wt", col_wt, ncidx);
    copy_i(h.crop_pch_ptr, "hist_crop_pch_ptr", pch_ptr, length + 1);
    copy_i(h.crop_pch_idx, "hist_crop_pch_idx", pch_idx, npidx);
    copy_r(h.crop_pch_wt, "hist_crop_pch_wt", pch_wt, npidx);
    elm->lnd2atm.built = false;   // the export's table gains the crop landunit
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMHistoryRegisterCropFields(kELMType elm, kELMErrorCode *status) {
  if (!KELM::ValidateInputs(elm, status)) return;
  // Once, in BGC mode (crop needs it), before the subgrid tape names fields.
  if (!elm->bgcAllocated || elm->hist.by_name.count("DMYIELD") != 0) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    KELM::RegisterCropOnlyFields(*elm);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMHistorySetUrbanWeights(kELMType elm, const int *lun_ptr,
                                 const int *lun_idx, int nidx,
                                 const double *wt_urb_lun, const double *col_wt,
                                 const double *col_sf, const double *col_ss,
                                 int nurb, int length, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, lun_ptr, status)) return;
  if (length != elm->numNaturalColumns || nurb < 0 || nidx < 0 ||
      (nidx > 0 && lun_idx == nullptr) ||
      (nurb > 0 && (wt_urb_lun == nullptr || col_wt == nullptr ||
                    col_sf == nullptr || col_ss == nullptr)) ||
      lun_ptr[0] != 0 || lun_ptr[length] != nidx) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  for (int i = 0; i < nidx; ++i) {
    if (lun_idx[i] < 0 || lun_idx[i] >= nurb) {
      *status = KELM_ERR_INVALID_ARGUMENT;
      return;
    }
  }
  try {
    auto &h = elm->hist;
    auto copy_i = [](KELM::Array1DI4 &v, const char *nm, const int *a, int n) {
      v = KELM::Array1DI4(std::string(nm), n > 0 ? n : 1);
      auto m = Kokkos::create_mirror_view(v);
      for (int i = 0; i < n; ++i) m(i) = a[i];
      Kokkos::deep_copy(v, m);
    };
    auto copy_r = [](KELM::Array1DReal &v, const char *nm, const double *a, int n) {
      v = KELM::Array1DReal(std::string(nm), n > 0 ? n : 1);
      auto m = Kokkos::create_mirror_view(v);
      for (int i = 0; i < n; ++i) m(i) = a[i];
      Kokkos::deep_copy(v, m);
    };
    copy_i(h.urb_lun_ptr, "hist_urb_lun_ptr", lun_ptr, length + 1);
    copy_i(h.urb_lun_idx, "hist_urb_lun_idx", lun_idx, nidx);
    copy_r(h.wt_urb_lun, "hist_wt_urb_lun", wt_urb_lun, nurb);
    copy_r(h.urb_col_wt, "hist_urb_col_wt", col_wt, 5 * nurb);
    copy_r(h.urb_col_sf, "hist_urb_col_sf", col_sf, 5 * nurb);
    copy_r(h.urb_col_ss, "hist_urb_col_ss", col_ss, 5 * nurb);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

int kELMHistoryActiveCount(kELMType elm, kELMErrorCode *status) {
  if (!KELM::ValidateInputs(elm, status)) return 0;
  *status = KELM_SUCCESS;
  return static_cast<int>(elm->hist.active.size());
}

void kELMHistoryActiveName(kELMType elm, int i, char *buf, int buflen,
                            kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, buf, status)) return;
  if (i < 0 || i >= static_cast<int>(elm->hist.active.size())) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  KELM::CopyToBuffer(elm->hist.masterlist[elm->hist.active[i]].name, buf,
                      buflen);
  *status = KELM_SUCCESS;
}

void kELMHistoryActiveUnits(kELMType elm, int i, char *buf, int buflen,
                             kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, buf, status)) return;
  if (i < 0 || i >= static_cast<int>(elm->hist.active.size())) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  KELM::CopyToBuffer(elm->hist.masterlist[elm->hist.active[i]].units, buf,
                      buflen);
  *status = KELM_SUCCESS;
}

void kELMHistoryActiveLongName(kELMType elm, int i, char *buf, int buflen,
                                kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, buf, status)) return;
  if (i < 0 || i >= static_cast<int>(elm->hist.active.size())) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  KELM::CopyToBuffer(elm->hist.masterlist[elm->hist.active[i]].long_name, buf,
                      buflen);
  *status = KELM_SUCCESS;
}

int kELMHistoryActiveIsAvg(kELMType elm, int i, kELMErrorCode *status) {
  if (!KELM::ValidateInputs(elm, status)) return 0;
  if (i < 0 || i >= static_cast<int>(elm->hist.active.size())) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return 0;
  }
  *status = KELM_SUCCESS;
  return elm->hist.masterlist[elm->hist.active[i]].avgflag == KELM::AvgFlag::AVG
             ? 1
             : 0;
}

void kELMHistoryAccumulate(kELMType elm, kELMErrorCode *status) {
  if (!KELM::ValidateInputs(elm, status)) return;
  try {
    KELM::HistoryAccumulate(*elm);
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

void kELMHistoryNormalize(kELMType elm, kELMErrorCode *status) {
  if (!KELM::ValidateInputs(elm, status)) return;
  try {
    Kokkos::fence(); // last HistoryAccumulate step's kernels must be done
    const int nacs = elm->hist.nacs;
    if (nacs > 0) {
      for (size_t idx : elm->hist.active) {
        KELM::HistFieldDef &f = elm->hist.masterlist[idx];
        if (f.avgflag != KELM::AvgFlag::AVG) continue; // already the answer
        const KELM::Real inv_nacs = 1.0 / static_cast<KELM::Real>(nacs);
        if (f.nlev > 0) {
          KELM::Array2DReal hbuf2d = f.hbuf2d;
          Kokkos::parallel_for(
              "HistoryNormalize2D",
              Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0, 0},
                                                     {elm->numNaturalColumns, f.nlev}),
              KOKKOS_LAMBDA(const int c, const int l) { hbuf2d(c, l) *= inv_nacs; });
          continue;
        }
        KELM::Array1DReal hbuf = f.hbuf;
        Kokkos::parallel_for(
            "HistoryNormalize", elm->numNaturalColumns,
            KOKKOS_LAMBDA(const int c) { hbuf(c) *= inv_nacs; });
      }
      Kokkos::fence();
    }
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

void kELMHistoryGetField(kELMType elm, const char *name, double *values,
                          int length, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, name, status)) return;
  const auto it = elm->hist.by_name.find(name);
  if (it == elm->hist.by_name.end() || !elm->hist.masterlist[it->second].active) {
    *status = KELM_ERR_INVALID_ARGUMENT; // unknown or not-active field name
    return;
  }
  const KELM::HistFieldDef &f = elm->hist.masterlist[it->second];
  if (f.nlev > 0) {
    // Level-major, so a Fortran (ncol, nlev) array receives it in place:
    // values[l*ncol + c].
    const int ncol = elm->numNaturalColumns;
    if (values == nullptr || length != ncol * f.nlev) {
      *status = KELM_ERR_INVALID_ARGUMENT;
      return;
    }
    try {
      auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), f.hbuf2d);
      for (int l = 0; l < f.nlev; ++l)
        for (int c = 0; c < ncol; ++c) values[l * ncol + c] = h(c, l);
      *status = KELM_SUCCESS;
    } catch (...) {
      *status = KELM_ERR_INTERNAL;
    }
    return;
  }
  KELM::GetView1D(f.hbuf, values, length, status);
}

int kELMHistoryActiveNlev(kELMType elm, int i, kELMErrorCode *status) {
  if (!KELM::ValidateInputs(elm, status)) return 0;
  if (i < 0 || i >= static_cast<int>(elm->hist.active.size())) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return 0;
  }
  *status = KELM_SUCCESS;
  return elm->hist.masterlist[elm->hist.active[i]].nlev;
}

void kELMHistoryActiveLevDim(kELMType elm, int i, char *buf, int buflen,
                              kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, buf, status)) return;
  if (i < 0 || i >= static_cast<int>(elm->hist.active.size())) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  KELM::CopyToBuffer(elm->hist.masterlist[elm->hist.active[i]].levdim, buf, buflen);
  *status = KELM_SUCCESS;
}

void kELMHistoryReset(kELMType elm, kELMErrorCode *status) {
  if (!KELM::ValidateInputs(elm, status)) return;
  try {
    for (size_t idx : elm->hist.active) {
      KELM::HistFieldDef &f = elm->hist.masterlist[idx];
      if (f.nlev > 0) {
        Kokkos::deep_copy(f.hbuf2d, 0.0);
      } else {
        Kokkos::deep_copy(f.hbuf, 0.0);
      }
    }
    KELM::HistorySubgridReset(*elm);
    if (elm->dynPftOn) Kokkos::deep_copy(elm->dynPft.wtcol_hist, 0.0);
    if (elm->dynCropWork.on)
      for (const auto &v : {elm->dynCrop.wt_nat_hist, elm->dynCrop.wt_crop_hist, elm->dynCrop.wtlunit_hist})
        Kokkos::deep_copy(v, 0.0);
    elm->hist.nacs = 0;
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

} // extern "C"
