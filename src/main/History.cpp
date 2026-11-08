/// @file History.cpp
/// Minimal monthly (h0-equivalent) history output: masterlist registration,
/// activation, per-step device accumulation, and month-end
/// normalize/read-back/reset.
///
/// See plans/active/2026_08_23_elmxx_history_output_plan.md ("Design — C++
/// side") for the design this implements, including why the earlier
/// hardcoded-struct and always-fence drafts were wrong.

#include "ELMxx.h"
#include "main/ELMImpl.h"
#include "main/UrbanSurface.h"
#include "utils/GetViewHelpers.h"
#include "main/HistData.h"
#include "utils/Validation.h"

#include <Kokkos_Core.hpp>

#include <cstring>
#include <stdexcept>

// Complete the opaque handle type (same bridge as ELMxx.cpp / ELMxxSetters.cpp).
struct _p_ELMxx : public ELMXX::_p_ELMxx {
  using ELMXX::_p_ELMxx::_p_ELMxx;
};

namespace ELMXX {

namespace {

/// Register one masterlist entry. Internal-only (called from ELMxxCreate,
/// right after the source View already exists) — not part of the C API,
/// since *what* fields exist is a compile-time property (a new
/// RegisterHistoryField call plus a rebuild), unlike activation.
void RegisterHistoryField(_p_ELMxx &elm, const std::string &name,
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
void RegisterHistoryField2D(_p_ELMxx &elm, const std::string &name,
                            Array2DReal source2d, const std::string &units,
                            const std::string &long_name, bool default_active) {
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
  elm.hist.by_name[name] = elm.hist.masterlist.size();
  elm.hist.masterlist.push_back(std::move(f));
}

/// PATCH_TO_COL's reduction assumes sum(wtcol) over a column's patch range
/// is 1.0 (see plan: "PATCH_TO_COL's missing-value handling, scoped down,
/// not skipped" — ELMxx's fixed-subgrid twins have no dynamic land use or
/// spval-masked patches, so this invariant should always hold; check it
/// rather than assume it, in the spirit of
/// elmxx_kokkos_check_map_invariants). Host-side, topology-only — cheap at
/// v1 field/column counts.
bool CheckWtcolInvariant(const _p_ELMxx &elm) {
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

/// Shared by ELMxxHistoryActivate and ELMxxHistoryActivateDefaults.
ELMxxErrorCode ActivateIndex(_p_ELMxx &elm, size_t idx) {
  HistFieldDef &f = elm.hist.masterlist[idx];
  if (f.active) return ELMXX_ERR_INVALID_ARGUMENT; // duplicate activation

  if (f.level == HistLevel::PATCH_TO_COL && !CheckWtcolInvariant(elm)) {
    return ELMXX_ERR_INTERNAL;
  }

  if (f.source2d.data() != nullptr) {
    // Multi-level: the source's level extent is only known once allocated.
    if (static_cast<int>(f.source2d.extent(0)) < elm.numNaturalColumns ||
        f.source2d.extent(1) == 0) {
      return ELMXX_ERR_INTERNAL;
    }
    f.nlev = static_cast<int>(f.source2d.extent(1));
    f.hbuf2d = Array2DReal("hist_hbuf2d_" + f.name, elm.numNaturalColumns, f.nlev);
    Kokkos::deep_copy(f.hbuf2d, 0.0);
    f.active = true;
    elm.hist.active.push_back(idx);
    return ELMXX_SUCCESS;
  }

  f.hbuf = Array1DReal("hist_hbuf_" + f.name, elm.numNaturalColumns);
  Kokkos::deep_copy(f.hbuf, 0.0);
  f.active = true;
  elm.hist.active.push_back(idx);
  return ELMXX_SUCCESS;
}

/// Copy a std::string into a caller-owned char buffer, always
/// NUL-terminated (truncated if it doesn't fit).
void CopyToBuffer(const std::string &s, char *buf, int buflen) {
  if (buflen <= 0) return;
  const int n = std::min<int>(buflen - 1, static_cast<int>(s.size()));
  std::memcpy(buf, s.data(), n);
  buf[n] = '\0';
}

void SetLakeRule(_p_ELMxx &elm, const std::string &name, LakeRule rule,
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

/// lakeCol / lakePatch field by name. Resolved per accumulate call, never
/// stored: the lake surface is allocated after the fields are registered.
Array1DReal LakeView(_p_ELMxx &e, LakeRule rule, const std::string &n) {
  if (rule == LakeRule::COL || rule == LakeRule::LAKE_ONLY_COL) {
    auto &c = e.lakeCol;
    if (n == "t_grnd") return c.t_grnd;
    if (n == "h2osno") return c.h2osno;
    if (n == "snow_depth") return c.snow_depth;
    if (n == "frac_sno_eff") return c.frac_sno_eff;
    if (n == "qflx_surf") return c.qflx_surf;
    if (n == "errh2o") return c.errh2o;
    if (n == "dwb") return c.dwb;
    if (n == "qflx_qrgwl") return c.qflx_qrgwl;
    if (n == "endwb") return c.endwb;
    if (n == "begwb") return c.begwb;
    if (n == "qflx_sl_top_soil") return c.qflx_sl_top_soil;
    if (n == "forc_rain") return c.forc_rain;
    if (n == "forc_snow") return c.forc_snow;
    if (n == "lake_icethick") return c.lake_icethick;
    if (n == "savedtke1") return c.savedtke1;
  } else {
    auto &p = e.lakePatch;
    if (n == "t_veg") return p.t_veg;
    if (n == "t_ref2m") return p.t_ref2m;
    if (n == "q_ref2m") return p.q_ref2m;
    if (n == "fsa") return p.fsa;
    if (n == "fsr") return p.fsr;
    if (n == "sabg") return p.sabg;
    if (n == "eflx_lwrad_net") return p.eflx_lwrad_net;
    if (n == "eflx_lwrad_out") return p.eflx_lwrad_out;
    if (n == "eflx_sh_tot") return p.eflx_sh_tot;
    if (n == "eflx_lh_tot") return p.eflx_lh_tot;
    if (n == "taux") return p.taux;
    if (n == "tauy") return p.tauy;
    if (n == "qflx_evap_soi") return p.qflx_evap_soi;
    if (n == "qflx_evap_tot") return p.qflx_evap_tot;
    if (n == "errsol") return p.errsol;
    if (n == "errseb") return p.errseb;
    if (n == "eflx_grnd_lake") return p.eflx_grnd_lake;
  }
  throw std::logic_error("LakeView: no lake field " + n);
}

void SetUrbanRule(_p_ELMxx &elm, const std::string &name, UrbanRule rule,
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
Array1DReal UrbanView(_p_ELMxx &e, UrbanRule rule, const std::string &n, int s) {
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
  }
  throw std::logic_error("UrbanView: no urban field " + n);
}

/// Each field's value over urban, from ELM's own h0 over a 100% urban cell
/// (brazil_urban100, January): '_' (spval) -> NATURAL_ONLY; identically 0
/// -> ZERO; otherwise the urban surface's field, averaged over the
/// landunit's columns with the c2l_scale_type ELM's hist_addfld gives it.
void RegisterUrbanRules(_p_ELMxx &elm) {
  using R = UrbanRule;
  using S = UrbanScale;
  SetUrbanRule(elm, "TG", R::COL, S::URBANS, "t_grnd");
  for (auto nm : {std::make_pair("H2OSNO", "h2osno"), std::make_pair("SNOW_DEPTH", "snow_depth"),
                  std::make_pair("FSNO", "frac_sno"), std::make_pair("QOVER", "qflx_surf"),
                  std::make_pair("DWB", "dwb"), std::make_pair("ERRH2OSNO", "errh2osno"),
                  std::make_pair("ERRH2OSNO_MAX", "errh2osno"), std::make_pair("ERRH2OSNO_MIN", "errh2osno"),
                  std::make_pair("QDRAI", "qflx_drain"), std::make_pair("QDRAI_PERCH", "qflx_drain_perched"),
                  std::make_pair("QFLX_EVAP_TOT", "qflx_evap_tot_col")})
    SetUrbanRule(elm, nm.first, R::COL, S::URBANF, nm.second);
  SetUrbanRule(elm, "SNOWDP", R::COL, S::URBANF, "snow_depth", 0.0, "frac_sno_eff");
  for (auto nm : {std::make_pair("TH2OSFC", "t_h2osfc"), std::make_pair("ERRH2O", "errh2o"),
                  std::make_pair("ERRH2O_MAX", "errh2o"), std::make_pair("ERRH2O_MIN", "errh2o"),
                  std::make_pair("ENDWB", "endwb"), std::make_pair("BEGWB", "begwb"),
                  std::make_pair("QFLX_QRGWL", "qflx_qrgwl"), std::make_pair("QFLX_H2OSFC_SURF", "qflx_h2osfc_surf"),
                  std::make_pair("SNOW_SOURCES", "snow_sources"), std::make_pair("SNOW_SINKS", "snow_sinks"),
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
void RegisterLakeRules(_p_ELMxx &elm) {
  using R = LakeRule;
  for (const char *n : {"TG"}) SetLakeRule(elm, n, R::COL, "t_grnd");
  SetLakeRule(elm, "H2OSNO", R::COL, "h2osno");
  SetLakeRule(elm, "SNOW_DEPTH", R::COL, "snow_depth");
  SetLakeRule(elm, "SNOWDP", R::COL, "snow_depth", "frac_sno_eff");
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
  SetLakeRule(elm, "TV", R::PATCH, "t_veg");
  SetLakeRule(elm, "TSA", R::PATCH, "t_ref2m");
  SetLakeRule(elm, "Q2M", R::PATCH, "q_ref2m");
  SetLakeRule(elm, "FSA", R::PATCH, "fsa");
  SetLakeRule(elm, "FSR", R::PATCH, "fsr");
  SetLakeRule(elm, "SABG", R::PATCH, "sabg");
  SetLakeRule(elm, "FIRA", R::PATCH, "eflx_lwrad_net");
  SetLakeRule(elm, "FIRE", R::PATCH, "eflx_lwrad_out");
  SetLakeRule(elm, "FSH", R::PATCH, "eflx_sh_tot");
  SetLakeRule(elm, "EFLX_LH_TOT", R::PATCH, "eflx_lh_tot");
  SetLakeRule(elm, "TAUX", R::PATCH, "taux");
  SetLakeRule(elm, "TAUY", R::PATCH, "tauy");
  SetLakeRule(elm, "QSOIL", R::PATCH, "qflx_evap_soi");
  SetLakeRule(elm, "QFLX_EVAP_TOT", R::PATCH, "qflx_evap_tot");
  SetLakeRule(elm, "ERRSEB", R::PATCH, "errseb");
  SetLakeRule(elm, "ERRSOL", R::PATCH, "errsol");
  // ELM over lake: 0 (set_lake=0, no vegetation, no h2osfc, or no snow
  // balance terms).
  for (const char *n : {"H2OCAN", "H2OCAN_COL", "QVEGE", "QVEGT", "SABV",
                        "ELAI", "ESAI", "LAISUN", "LAISHA", "QDRAI",
                        "QDRAI_PERCH", "H2OSFC", "FSNO",
                        "ERRH2OSNO", "ERRH2OSNO_MAX", "ERRH2OSNO_MIN",
                        "SNOW_SOURCES", "SNOW_SINKS", "QFLX_H2OSFC_SURF",
                        "QFLX_H2OSFC_TO_ICE", "QFLX_SNWCP_ICE_COL",
                        "H2OSNO_OLD", "SABG_CHK"}) {
    SetLakeRule(elm, n, R::ZERO);
  }
  // ELM ColumnDataType InitCold's t_h2osfc, never updated over lake.
  SetLakeRule(elm, "TH2OSFC", R::CONST, "", "", 274.0);
  SetLakeRule(elm, "LAKEICETHICK", R::LAKE_ONLY_COL, "lake_icethick");
  SetLakeRule(elm, "TKE1", R::LAKE_ONLY_COL, "savedtke1");
  SetLakeRule(elm, "EFLX_GRND_LAKE", R::LAKE_ONLY_PATCH, "eflx_grnd_lake");
  // NATURAL_ONLY (spval over lake): INT_SNOW, FSAT, FCOV, ZWT, SoilAlpha,
  // BTRAN, SABG_PEN; and the deposition forcing, identical on every column.
}

} // namespace

/// Called once from ELMxxCreate, right after naturalCol/naturalPatch are
/// allocated. Unconditional, like ELM's hist_addfld1d calls — every
/// candidate field is registered regardless of which kernels are active
/// yet; only ELMxxHistoryActivate(Defaults) decides what actually
/// accumulates.
///
/// Tier 1 (30 fields) plus the Tier 2 entries whose coupled-path source was
/// confirmed. `units`/`long_name` are copied verbatim from an ELM h0 file's
/// own attributes so the two tapes are directly comparable.
///
/// Every `source` below was checked by reading the coupled `Build*NaturalView`
/// that aliases it, or the kernel that writes it — never by pattern-matching
/// the getter name. That check is what catches fields which are allocated on
/// naturalCol/naturalPatch but that nothing on the coupled path ever writes;
/// see QDRAI/QDRAI_PERCH below for the two that failed it.
void RegisterAllHistoryFields(_p_ELMxx &elm) {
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
  // makes them an unusually sharp acceptance test: a conserving ELMxx should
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
  // observed in a real run via elmxx_hist_fincl without a Fortran getter.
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
  // i.e. total vegetation evaporation minus transpiration. ELMxx already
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
  // natural value only, and over urban they are spval (UrbanRule::UNSET),
  // never a mislabelled mean.
  //
  // Water fluxes and stores (column).
  // ELM's QRUNOFF is the gridcell qflx_rofliq_grc; over a natural-only cell
  // that is this column's qflx_runoff (surf + h2osfc + drain + perched +
  // qrgwl), which is what ELMxx carries.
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
  // The split soil-layer views are ELMxx's canonical layer state (the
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
  // them in elmxx_hist_fincl.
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
}

/// One call per step: N tiny device kernels, one per active field. Never
/// crosses to Fortran regardless of field count (Stage 3's
/// crossing-minimization rule). No fence here -- nothing downstream in the
/// same step reads hbuf; ELMxxHistoryNormalize fences before it does.
void HistoryAccumulate(_p_ELMxx &elm) {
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

  for (size_t idx : elm.hist.active) {
    HistFieldDef &f = elm.hist.masterlist[idx];
    if (f.nlev > 0) {
      // Multi-level: the natural column's profile, spval where the cell
      // has no natural landunit (ELM: vegetated landunits only).
      Array2DReal hbuf2d = f.hbuf2d;
      Array2DReal src2d = f.source2d;
      const AvgFlag flag2 = f.avgflag;
      const int nlev = f.nlev;
      Kokkos::parallel_for(
          "HistoryAccumulate2D",
          Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0, 0}, {elm.numNaturalColumns, nlev}),
          KOKKOS_LAMBDA(const int c, const int l) {
            const bool no_nat = weights && !(wn(c) > 0.0);
            Combine(hbuf2d(c, l), no_nat ? SPVAL : src2d(c, l), flag2, nacs);
          });
      continue;
    }
    Array1DReal hbuf = f.hbuf;
    Array1DReal src = f.source;
    // No natural source: an urban-only field (its natural value is unused).
    const bool no_natural = (src.data() == nullptr);
    Array1DReal src2 = f.source2;
    const bool is_product = (f.source2.data() != nullptr);
    const AvgFlag flag = f.avgflag;
    const bool patch_level = (f.level == HistLevel::PATCH_TO_COL);
    const bool natural_zero = f.natural_zero;

    const bool lake_only = (f.lake_rule == LakeRule::LAKE_ONLY_COL ||
                            f.lake_rule == LakeRule::LAKE_ONLY_PATCH);
    const LakeRule rule = (blend || lake_only) ? f.lake_rule : LakeRule::NATURAL_ONLY;
    Array1DReal lsrc, lsrc2;
    if (blend && rule != LakeRule::NATURAL_ONLY && rule != LakeRule::ZERO &&
        rule != LakeRule::CONST) {
      lsrc = LakeView(elm, rule, f.lake_name);
      if (!f.lake_name2.empty()) lsrc2 = LakeView(elm, rule, f.lake_name2);
    }
    const bool lake_product = (lsrc2.data() != nullptr);
    const double lconst = f.lake_const;

    // Until the urban step runs, an urban landunit holds only its cold start:
    // every rule that would read it is UNSET (spval), never a stale value.
    const UrbanRule urule = (elm.urbanPhysicsOn || f.urban_rule == UrbanRule::NATURAL_ONLY)
                                ? f.urban_rule : UrbanRule::UNSET;
    const bool urban_only = (urule == UrbanRule::URBAN_ONLY_COL ||
                             urule == UrbanRule::URBAN_ONLY_PATCH);
    Array1DReal usrc[5], usrc2[5];
    const bool urban_product = !f.urban_name2.empty();
    if (urb && (urule == UrbanRule::COL || urule == UrbanRule::PATCH ||
                urban_only)) {
      for (int s = 0; s < 5; ++s) {
        usrc[s] = UrbanView(elm, urule, f.urban_name, s);
        if (urban_product) usrc2[s] = UrbanView(elm, urule, f.urban_name2, s);
      }
    }
    Array1DReal uscale = (f.urban_scale == UrbanScale::URBANF) ? elm.hist.urb_col_sf
                       : (f.urban_scale == UrbanScale::URBANS) ? elm.hist.urb_col_ss
                       : Array1DReal();
    const bool scaled = (uscale.data() != nullptr);
    const double uconst = f.urban_const;

    Kokkos::parallel_for(
        "HistoryAccumulate", elm.numNaturalColumns,
        KOKKOS_LAMBDA(const int c) {
          Real val;
          if (no_natural) {
            val = 0.0;
          } else if (patch_level) {
            Real acc = 0.0;
            const int np = col_npfts(c);
            const int p0 = col_pfti(c);
            for (int pi = 0; pi < np; ++pi) {
              const int p = p0 + pi;
              if (wtcol(p) > 0.0) acc += src(p) * wtcol(p);
            }
            val = acc;
          } else {
            val = is_product ? src(c) * src2(c) : src(c);
          }
          if (natural_zero) val = 0.0;

          // The urban landunits' contribution: ELM's c2l over each landunit's
          // five columns (spval columns skipped), then l2g by wtgcell.
          // Inactive (0-weight) landunits contribute nothing, as in ELM.
          Real unum = 0.0, uden = 0.0;
          bool unset = false;
          bool ucell = false;   // the cell carries urban weight
          if (urb) {
            for (int i = uptr(c); i < uptr(c + 1); ++i) {
              const int k = uidx(i);
              if (!(wu(k) > 0.0)) continue;
              ucell = true;
              if (urule == UrbanRule::UNSET) { unset = true; continue; }
              if (urule == UrbanRule::NATURAL_ONLY) continue;
              Real lv = 0.0, sw = 0.0;
              if (urule == UrbanRule::ZERO || urule == UrbanRule::CONST) {
                lv = (urule == UrbanRule::CONST) ? uconst : 0.0;
                sw = 1.0;
              } else {
                for (int s = 0; s < 5; ++s) {
                  const int uc = 5 * k + s;
                  const Real v = urban_product ? usrc[s](k) * usrc2[s](k) : usrc[s](k);
                  if (!(ucw(uc) != 0.0) || v == SPVAL) continue;
                  lv += v * (scaled ? uscale(uc) : 1.0) * ucw(uc);
                  sw += ucw(uc);
                }
                if (sw > 0.0) lv /= sw;
              }
              if (sw > 0.0) {
                unum += wu(k) * lv;
                uden += wu(k);
              }
            }
          }

          if (lake_only) {
            // The cell value is the lake's, or missing without a lake.
            const int lk = blend ? lake_of(c) : -1;
            val = (lk >= 0) ? lsrc(lk) : SPVAL;
          } else if (urban_only) {
            val = (uden > 0.0) ? unum / uden : SPVAL;
          } else if (unset) {
            // No urban value for this field yet: never a mislabelled mean.
            val = SPVAL;
          } else {
            // ELM's c2g/p2g mean over the landunits holding a value. Applied
            // only when another landunit contributes, so a natural-only cell
            // keeps its natural value bit for bit.
            const int lk = (rule != LakeRule::NATURAL_ONLY) ? lake_of(c) : -1;
            if (ucell && lk < 0 && !(uden > 0.0) && !(wn(c) > 0.0)) {
              // No landunit of an urban cell holds a value (ELM: spval).
              val = SPVAL;
            } else if (lk >= 0 || uden > 0.0) {
              Real num = 0.0, den = 0.0;
              if (wn(c) > 0.0) { num = wn(c) * val; den = wn(c); }
              if (lk >= 0) {
                Real lval = 0.0;
                if (rule == LakeRule::CONST) {
                  lval = lconst;
                } else if (rule != LakeRule::ZERO) {
                  lval = lake_product ? lsrc(lk) * lsrc2(lk) : lsrc(lk);
                }
                num += wl(c) * lval;
                den += wl(c);
              }
              num += unum;
              den += uden;
              val = (den > 0.0) ? num / den : val;
            }
          }
          Combine(hbuf(c), val, flag, nacs);
        });
  }
  elm.hist.nacs += 1;
}

} // namespace ELMXX

extern "C" {

void ELMxxHistoryActivateDefaults(ELMxxType elm, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputs(elm, status)) return;
  try {
    for (size_t idx = 0; idx < elm->hist.masterlist.size(); ++idx) {
      if (!elm->hist.masterlist[idx].default_active) continue;
      const ELMxxErrorCode rc = ELMXX::ActivateIndex(*elm, idx);
      if (rc != ELMXX_SUCCESS) {
        *status = rc;
        return;
      }
    }
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

void ELMxxHistoryActivate(ELMxxType elm, const char *name,
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, name, status)) return;
  try {
    const auto it = elm->hist.by_name.find(name);
    if (it == elm->hist.by_name.end()) {
      *status = ELMXX_ERR_INVALID_ARGUMENT; // unknown field name
      return;
    }
    *status = ELMXX::ActivateIndex(*elm, it->second);
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

void ELMxxHistorySetLandunitWeights(ELMxxType elm, const int *lake_of_natcol,
                                    const double *wt_nat, const double *wt_lake,
                                    int length, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, lake_of_natcol, status)) return;
  if (wt_nat == nullptr || wt_lake == nullptr ||
      length != elm->numNaturalColumns) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    auto &h = elm->hist;
    h.lake_of_natcol = ELMXX::Array1DI4("hist_lake_of_natcol", length);
    h.wt_nat = ELMXX::Array1DReal("hist_wt_nat", length);
    h.wt_lake = ELMXX::Array1DReal("hist_wt_lake", length);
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
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxHistorySetUrbanWeights(ELMxxType elm, const int *lun_ptr,
                                 const int *lun_idx, int nidx,
                                 const double *wt_urb_lun, const double *col_wt,
                                 const double *col_sf, const double *col_ss,
                                 int nurb, int length, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, lun_ptr, status)) return;
  if (length != elm->numNaturalColumns || nurb < 0 || nidx < 0 ||
      (nidx > 0 && lun_idx == nullptr) ||
      (nurb > 0 && (wt_urb_lun == nullptr || col_wt == nullptr ||
                    col_sf == nullptr || col_ss == nullptr)) ||
      lun_ptr[0] != 0 || lun_ptr[length] != nidx) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  for (int i = 0; i < nidx; ++i) {
    if (lun_idx[i] < 0 || lun_idx[i] >= nurb) {
      *status = ELMXX_ERR_INVALID_ARGUMENT;
      return;
    }
  }
  try {
    auto &h = elm->hist;
    auto copy_i = [](ELMXX::Array1DI4 &v, const char *nm, const int *a, int n) {
      v = ELMXX::Array1DI4(std::string(nm), n > 0 ? n : 1);
      auto m = Kokkos::create_mirror_view(v);
      for (int i = 0; i < n; ++i) m(i) = a[i];
      Kokkos::deep_copy(v, m);
    };
    auto copy_r = [](ELMXX::Array1DReal &v, const char *nm, const double *a, int n) {
      v = ELMXX::Array1DReal(std::string(nm), n > 0 ? n : 1);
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
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

int ELMxxHistoryActiveCount(ELMxxType elm, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputs(elm, status)) return 0;
  *status = ELMXX_SUCCESS;
  return static_cast<int>(elm->hist.active.size());
}

void ELMxxHistoryActiveName(ELMxxType elm, int i, char *buf, int buflen,
                            ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, buf, status)) return;
  if (i < 0 || i >= static_cast<int>(elm->hist.active.size())) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  ELMXX::CopyToBuffer(elm->hist.masterlist[elm->hist.active[i]].name, buf,
                      buflen);
  *status = ELMXX_SUCCESS;
}

void ELMxxHistoryActiveUnits(ELMxxType elm, int i, char *buf, int buflen,
                             ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, buf, status)) return;
  if (i < 0 || i >= static_cast<int>(elm->hist.active.size())) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  ELMXX::CopyToBuffer(elm->hist.masterlist[elm->hist.active[i]].units, buf,
                      buflen);
  *status = ELMXX_SUCCESS;
}

void ELMxxHistoryActiveLongName(ELMxxType elm, int i, char *buf, int buflen,
                                ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, buf, status)) return;
  if (i < 0 || i >= static_cast<int>(elm->hist.active.size())) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  ELMXX::CopyToBuffer(elm->hist.masterlist[elm->hist.active[i]].long_name, buf,
                      buflen);
  *status = ELMXX_SUCCESS;
}

int ELMxxHistoryActiveIsAvg(ELMxxType elm, int i, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputs(elm, status)) return 0;
  if (i < 0 || i >= static_cast<int>(elm->hist.active.size())) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return 0;
  }
  *status = ELMXX_SUCCESS;
  return elm->hist.masterlist[elm->hist.active[i]].avgflag == ELMXX::AvgFlag::AVG
             ? 1
             : 0;
}

void ELMxxHistoryAccumulate(ELMxxType elm, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputs(elm, status)) return;
  try {
    ELMXX::HistoryAccumulate(*elm);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

void ELMxxHistoryNormalize(ELMxxType elm, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputs(elm, status)) return;
  try {
    Kokkos::fence(); // last HistoryAccumulate step's kernels must be done
    const int nacs = elm->hist.nacs;
    if (nacs > 0) {
      for (size_t idx : elm->hist.active) {
        ELMXX::HistFieldDef &f = elm->hist.masterlist[idx];
        if (f.avgflag != ELMXX::AvgFlag::AVG) continue; // already the answer
        const ELMXX::Real inv_nacs = 1.0 / static_cast<ELMXX::Real>(nacs);
        if (f.nlev > 0) {
          ELMXX::Array2DReal hbuf2d = f.hbuf2d;
          Kokkos::parallel_for(
              "HistoryNormalize2D",
              Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0, 0},
                                                     {elm->numNaturalColumns, f.nlev}),
              KOKKOS_LAMBDA(const int c, const int l) { hbuf2d(c, l) *= inv_nacs; });
          continue;
        }
        ELMXX::Array1DReal hbuf = f.hbuf;
        Kokkos::parallel_for(
            "HistoryNormalize", elm->numNaturalColumns,
            KOKKOS_LAMBDA(const int c) { hbuf(c) *= inv_nacs; });
      }
      Kokkos::fence();
    }
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

void ELMxxHistoryGetField(ELMxxType elm, const char *name, double *values,
                          int length, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, name, status)) return;
  const auto it = elm->hist.by_name.find(name);
  if (it == elm->hist.by_name.end() || !elm->hist.masterlist[it->second].active) {
    *status = ELMXX_ERR_INVALID_ARGUMENT; // unknown or not-active field name
    return;
  }
  const ELMXX::HistFieldDef &f = elm->hist.masterlist[it->second];
  if (f.nlev > 0) {
    // Level-major, so a Fortran (ncol, nlev) array receives it in place:
    // values[l*ncol + c].
    const int ncol = elm->numNaturalColumns;
    if (values == nullptr || length != ncol * f.nlev) {
      *status = ELMXX_ERR_INVALID_ARGUMENT;
      return;
    }
    try {
      auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), f.hbuf2d);
      for (int l = 0; l < f.nlev; ++l)
        for (int c = 0; c < ncol; ++c) values[l * ncol + c] = h(c, l);
      *status = ELMXX_SUCCESS;
    } catch (...) {
      *status = ELMXX_ERR_INTERNAL;
    }
    return;
  }
  ELMXX::GetView1D(f.hbuf, values, length, status);
}

int ELMxxHistoryActiveNlev(ELMxxType elm, int i, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputs(elm, status)) return 0;
  if (i < 0 || i >= static_cast<int>(elm->hist.active.size())) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return 0;
  }
  *status = ELMXX_SUCCESS;
  return elm->hist.masterlist[elm->hist.active[i]].nlev;
}

void ELMxxHistoryReset(ELMxxType elm, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputs(elm, status)) return;
  try {
    for (size_t idx : elm->hist.active) {
      ELMXX::HistFieldDef &f = elm->hist.masterlist[idx];
      if (f.nlev > 0) {
        Kokkos::deep_copy(f.hbuf2d, 0.0);
      } else {
        Kokkos::deep_copy(f.hbuf, 0.0);
      }
    }
    elm->hist.nacs = 0;
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

} // extern "C"
