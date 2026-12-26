/// @file BalanceStop.cpp
/// ELM's warnings and stops on the balance errors (the endrun calls of
/// ColWaterBalanceCheck). The errors themselves come from
/// ColWaterBalanceCheckColumn and its lake and urban counterparts.

#include "main/BalanceStop.h"

#include <kELM.h>

#include "biogeophys/BalanceCheckData.h"
#include "main/ColumnSurface.h"
#include "main/Constants.h"
#include "main/ELMImpl.h"
#include "main/UrbanSurface.h"
#include "utils/Validation.h"

#include <Kokkos_Core.hpp>

#include <cmath>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

struct _p_kELM : public KELM::_p_kELM {
  using KELM::_p_kELM::_p_kELM;
};

KELM::BalanceCheckData BuildBalanceCheckGlacierView(::_p_kELM *e);

namespace KELM {

BalanceCheckData BuildBalanceCheckViewUrban(kELMType elm, const UrbanSurfaceRef &s);

namespace {

// ELM: BalanceCheckMod :: ColWaterBalanceCheck, in the order it tests them
enum { WATER, SNOW, SOLAR, LONGWAVE, SURFACE, SOIL };
struct Limit {
  const char *name, *units;
  double warn, stop;
};
constexpr Limit LIMIT[KELM_NBALANCE] = {
    {"errh2o", "mm", 1.0e-7, 1.0e-4},      {"errh2osno", "mm", 1.0e-7, 1.0e-4},
    {"errsol", "W/m2", 1.0e-7, 1.0e-5},    {"errlon", "W/m2", 1.0e-7, 1.0e-5},
    {"errseb", "W/m2", 1.0e-7, 1.0e-5},    {"errsoi_col", "W/m2", 1.0e-5, 1.0e-4}};

using Terms = std::vector<std::pair<const char *, Array1DReal>>;

/// One surface's errors and, for the message, the terms ELM writes.
struct Surface {
  std::string name;
  int n[KELM_NBALANCE] = {0};        // columns or patches; 0: not checked here
  Array1DReal err[KELM_NBALANCE];
  Array1DI4 active[KELM_NBALANCE];   // no data: all active
  bool byPatch = false;              // the energy errors are per patch of a column
  Array1DI4 col_gridcell, patch_column, itype, patch_itype;
  Terms water, snow, energy;
  Array2DReal solad, solai;
};

template <typename V> double At(const V &v, int i) {
  if (v.data() == nullptr || i >= static_cast<int>(v.extent(0))) return 0.0;
  auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), v);
  return static_cast<double>(h(i));
}

/// Largest |err| and the number over the warning limit.
void Largest(const Array1DReal &err, const Array1DI4 &active, int n, double warn, double &top,
             int &count) {
  const bool all = active.data() == nullptr;
  Kokkos::parallel_reduce(
      "BalanceStop", n,
      KOKKOS_LAMBDA(const int i, double &m, int &k) {
        if (!all && active(i) == 0) return;
        if (err(i) == SPVAL) return;
        const double a = Kokkos::fabs(err(i));
        if (a > m) m = a;
        if (a > warn) ++k;
      },
      Kokkos::Max<double>(top), Kokkos::Sum<int>(count));
}

void ColumnTerms(Surface &s, const BalanceCheckData &d) {
  s.water = {{"endwb", d.endwb}, {"begwb", d.begwb}, {"qflx_evap_tot", d.qflx_evap_tot},
             {"qflx_surf_irrig_col", d.qflx_surf_irrig}, {"qflx_surf", d.qflx_surf},
             {"qflx_h2osfc_surf", d.qflx_h2osfc_surf}, {"qflx_qrgwl", d.qflx_qrgwl},
             {"qflx_drain", d.qflx_drain}, {"qflx_drain_perched", d.qflx_drain_perched},
             {"qflx_snwcp_ice", d.qflx_snwcp_ice}, {"qflx_lnd2ocn", d.qflx_lnd2ocn},
             {"total_plant_stored_h2o_col", d.total_plant_stored_h2o}};
  s.snow = {{"h2osno", d.h2osno}, {"h2osno_old", d.h2osno_old},
            {"snow_sources", d.snow_sources}, {"snow_sinks", d.snow_sinks},
            {"qflx_prec_grnd", d.qflx_prec_grnd}, {"qflx_sub_snow", d.qflx_sub_snow},
            {"qflx_evap_grnd", d.qflx_evap_grnd}, {"qflx_dew_snow", d.qflx_dew_snow},
            {"qflx_dew_grnd", d.qflx_dew_grnd}, {"qflx_snwcp_ice", d.qflx_snwcp_ice},
            {"qflx_snwcp_liq", d.qflx_snwcp_liq}, {"qflx_sl_top_soil", d.qflx_sl_top_soil},
            {"qflx_snow_melt", d.qflx_snow_melt}, {"frac_sno_eff", d.frac_sno_eff},
            {"qflx_rain_grnd_col", d.qflx_rain_grnd}, {"qflx_snow_grnd_col", d.qflx_snow_grnd},
            {"qflx_h2osfc_to_ice", d.qflx_h2osfc_to_ice}, {"qflx_snow_h2osfc", d.qflx_snow_h2osfc}};
}

void PatchTerms(Surface &s, const BalanceCheckData &d) {
  s.energy = {{"sabv", d.sabv}, {"sabg_chk", d.sabg_chk}, {"eflx_lwrad_out", d.eflx_lwrad_out},
              {"eflx_lwrad_net", d.eflx_lwrad_net}, {"eflx_sh_tot", d.eflx_sh_tot},
              {"eflx_lh_tot", d.eflx_lh_tot}, {"eflx_soil_grnd", d.eflx_soil_grnd},
              {"fsa", d.fsa}, {"fsr", d.fsr}};
  s.solad = d.forc_solad;
  s.solai = d.forc_solai;
}

/// A soil surface (natural, crop), whose members the natural ones hold now.
Surface SoilSurface(_p_kELM &e, bool crop) {
  auto h = static_cast<kELMType>(&e);
  const ColumnSurfaceRef r = NaturalSurfaceRef(h);
  const BalanceCheckData d = BuildBalanceCheckView(h, r);
  Surface s;
  s.name = crop ? "crop" : "natural vegetation";
  const int nc = r.nc, np = r.np;

  // kELM steps every column and patch; ELM checks its active ones: a soil
  // column unless its cell is all glacier, a crop column with weight on its
  // cell, and a patch with weight on an active column.
  Array1DI4 ca("balance_col_active", nc), pa("balance_patch_active", np);
  const auto col_active = d.col_active, patch_active = d.patch_active, pcol = d.patch_column;
  const auto wtcol = d.wtcol;
  const auto wg = e.hist.wt_glc;
  const auto list = e.hist.crop_col_idx;
  // With transient crop areas col_active follows the weights itself.
  const bool listed = crop && list.data() != nullptr && !e.dynCropWork.weightsSet;
  const bool glc = !crop && static_cast<int>(wg.extent(0)) == nc;
  Kokkos::parallel_for("BalanceStop:col", nc, KOKKOS_LAMBDA(const int c) {
    ca(c) = (listed || col_active(c) == 0 || (glc && wg(c) >= 1.0)) ? 0 : 1;
  });
  if (listed)
    Kokkos::parallel_for("BalanceStop:crop", static_cast<int>(list.extent(0)),
                         KOKKOS_LAMBDA(const int i) { ca(list(i)) = 1; });
  Kokkos::parallel_for("BalanceStop:patch", np, KOKKOS_LAMBDA(const int p) {
    pa(p) = (patch_active(p) != 0 && wtcol(p) > 0.0 && ca(pcol(p)) != 0) ? 1 : 0;
  });

  const Array1DReal err[KELM_NBALANCE] = {d.errh2o, d.errh2osno, d.errsol,
                                          d.errlon, d.errseb,    r.col.errsoi_col};
  for (int k = 0; k < KELM_NBALANCE; ++k) {
    const bool patch = k == SOLAR || k == LONGWAVE || k == SURFACE;
    s.err[k] = err[k];
    s.n[k] = patch ? np : nc;
    s.active[k] = patch ? pa : ca;
  }
  s.byPatch = true;
  s.col_gridcell = d.col_gridcell;
  s.patch_column = d.patch_column;
  s.itype = d.ctype;
  s.patch_itype = r.patch.patch_itype;
  ColumnTerms(s, d);
  PatchTerms(s, d);
  return s;
}

Surface GlacierSurface(_p_kELM &e) {
  const auto &g = e.glacier;
  const BalanceCheckData d = BuildBalanceCheckGlacierView(static_cast<::_p_kELM *>(&e));
  Surface s;
  s.name = "glacier";
  const Array1DReal err[KELM_NBALANCE] = {g.errh2o, g.errh2osno, g.errsol,
                                          g.errlon, g.errseb,    g.errsoi_col};
  for (int k = 0; k < KELM_NBALANCE; ++k) {
    s.err[k] = err[k];
    s.n[k] = e.numGlacierColumns;
    s.active[k] = g.col_active;
  }
  s.col_gridcell = g.col_gridcell;
  s.itype = g.col_itype;
  ColumnTerms(s, d);
  PatchTerms(s, d);
  return s;
}

Surface LakeSurface(_p_kELM &e) {
  const auto &l = e.lakeCol;
  Surface s;
  s.name = "lake";
  const Array1DReal err[KELM_NBALANCE] = {l.errh2o, l.errh2osno, l.errsol,
                                          l.errlon, l.errseb,    l.errsoi};
  for (int k = 0; k < KELM_NBALANCE; ++k) {
    s.err[k] = err[k];
    s.n[k] = e.numLakeColumns;
  }
  s.col_gridcell = l.col_gridcell;
  s.water = {{"endwb", l.endwb}, {"begwb", l.begwb}, {"qflx_surf", l.qflx_surf},
             {"qflx_qrgwl", l.qflx_qrgwl}, {"qflx_drain", l.qflx_drain},
             {"qflx_snwcp_ice", l.qflx_snwcp_ice}};
  s.snow = {{"h2osno", l.h2osno}, {"h2osno_old", l.h2osno_old},
            {"snow_sources", l.snow_sources}, {"snow_sinks", l.snow_sinks},
            {"qflx_prec_grnd", l.qflx_prec_grnd}, {"qflx_sub_snow", l.qflx_sub_snow},
            {"qflx_evap_grnd", l.qflx_evap_grnd}, {"qflx_dew_snow", l.qflx_dew_snow},
            {"qflx_dew_grnd", l.qflx_dew_grnd}, {"qflx_snwcp_ice", l.qflx_snwcp_ice},
            {"qflx_snwcp_liq", l.qflx_snwcp_liq}, {"qflx_sl_top_soil", l.qflx_sl_top_soil},
            {"qflx_snow_melt", l.qflx_snow_melt}, {"frac_sno_eff", l.frac_sno_eff},
            {"qflx_rain_grnd_col", l.qflx_rain_grnd}};
  s.energy = {{"sabg_chk", l.sabg_chk}, {"eflx_lwrad_out", l.eflx_lwrad_out},
              {"eflx_lwrad_net", l.eflx_lwrad_net}, {"eflx_sh_tot", l.eflx_sh_tot},
              {"eflx_lh_tot", l.eflx_lh_tot}, {"eflx_soil_grnd", l.eflx_soil_grnd},
              {"fsa", l.fsa}, {"fsr", l.fsr}};
  s.solad = l.forc_solad;
  s.solai = l.forc_solai;
  return s;
}

/// Urban surface u: water and snow on the roof and the roads only, no solar
/// or longwave check, as ELM.
Surface UrbanSurface(_p_kELM &e, int u) {
  static const char *const NAME[5] = {"urban roof", "urban sunlit wall", "urban shaded wall",
                                      "urban impervious road", "urban pervious road"};
  const UrbanSurfaceRef r = MakeUrbanSurfaceRef(e, u);
  const BalanceCheckData d = BuildBalanceCheckViewUrban(static_cast<kELMType>(&e), r);
  Surface s;
  s.name = NAME[u];
  const bool wall = u == 1 || u == 2;
  for (int k = 0; k < KELM_NBALANCE; ++k) s.active[k] = r.active;
  s.err[SURFACE] = r.energy.errseb;
  s.err[SOIL] = r.energy.errsoi_col;
  s.n[SURFACE] = s.n[SOIL] = r.nc;
  if (!wall) {
    s.err[WATER] = r.water.errh2o;
    s.err[SNOW] = r.water.errh2osno;
    s.n[WATER] = s.n[SNOW] = r.nc;
  }
  s.col_gridcell = r.gridcell;
  s.itype = r.itype;
  ColumnTerms(s, d);
  s.energy = {{"sabv", r.energy.sabv}, {"sabg", r.energy.sabg},
              {"eflx_lwrad_net", r.energy.eflx_lwrad_net}, {"eflx_sh_tot", r.energy.eflx_sh_tot},
              {"eflx_lh_tot", r.energy.eflx_lh_tot}, {"eflx_soil_grnd", r.energy.eflx_soil_grnd},
              {"eflx_wasteheat", r.energy.eflx_wasteheat},
              {"eflx_heat_from_ac", r.energy.eflx_heat_from_ac},
              {"eflx_traffic", r.energy.eflx_traffic}, {"fsa", r.energy.fsa}};
  return s;
}

/// Index of the entry whose |err| is `top`.
int Where(const Surface &s, int k, double top) {
  auto err = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), s.err[k]);
  const bool all = s.active[k].data() == nullptr;
  auto on = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), s.active[k]);
  for (int i = 0; i < s.n[k]; ++i)
    if ((all || on(i) != 0) && std::fabs(static_cast<double>(err(i))) == top) return i;
  return -1;
}

void Line(std::string &t, const char *name, double v) {
  char b[96];
  std::snprintf(b, sizeof(b), "%-27s= %.15e\n", name, v);
  t += b;
}

/// What ELM writes before it stops: the error, where, and its terms.
std::string Message(_p_kELM &e, const Surface &s, int k, int i, int nstep) {
  const bool patch = k == SOLAR || k == LONGWAVE || k == SURFACE;
  const int c = (patch && s.byPatch) ? static_cast<int>(At(s.patch_column, i)) : i;
  const int g = static_cast<int>(At(s.col_gridcell, c));
  const auto err = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), s.err[k]);
  char b[256];
  std::string t;
  e.balance.cell[k] = g;
  std::snprintf(b, sizeof(b), "%s = %.15e %s, stop limit %.1e, nstep = %d\n", LIMIT[k].name,
                static_cast<double>(err(i)), LIMIT[k].units, LIMIT[k].stop, nstep);
  t += b;
  std::snprintf(b, sizeof(b), "surface: %s, local cell %d, column %d (itype %d)", s.name.c_str(),
                g + 1, c + 1, static_cast<int>(At(s.itype, c)));
  t += b;
  if (patch && s.byPatch) {
    std::snprintf(b, sizeof(b), ", patch %d (itype %d)", i + 1,
                  static_cast<int>(At(s.patch_itype, i)));
    t += b;
  }
  t += "\n";
  if (k == WATER) {
    Line(t, "forc_rain", At(e.cell.forc_rain, g));
    Line(t, "forc_snow", At(e.cell.forc_snow, g));
    for (const auto &x : s.water) Line(t, x.first, At(x.second, c));
  } else if (k == SNOW) {
    for (const auto &x : s.snow) Line(t, x.first, At(x.second, c));
  } else if (k != SOIL) {
    for (const auto &x : s.energy) Line(t, x.first, At(x.second, i));
    if (s.solad.data() != nullptr) {
      auto sd = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), s.solad);
      auto si = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), s.solai);
      Line(t, "forc_solad(1)", sd(i, 0));
      Line(t, "forc_solad(2)", sd(i, 1));
      Line(t, "forc_solai(1)", si(i, 0));
      Line(t, "forc_solai(2)", si(i, 1));
    }
  }
  return t;
}

} // namespace

// ELM: BalanceCheckMod :: ColWaterBalanceCheck (the endrun tests). kELM-only:
// ELM tests the last column over the warning limit; kELM tests every one.
bool BalanceStop(_p_kELM &e, const kELMStepInputs &in) {
  auto on = [&](int k) { return e.activeKernels[k - 1] != 0; };
  auto &B = e.balance;
  B = BalanceStatus();
  bool stop = false;
  auto scan = [&](const Surface &s) {
    for (int k = 0; k < KELM_NBALANCE; ++k) {
      if (s.n[k] == 0) continue;
      double top = 0.0;
      int count = 0;
      Largest(s.err[k], s.active[k], s.n[k], LIMIT[k].warn, top, count);
      B.count[k] += count;
      if (!(top > B.largest[k])) continue;   // also Max's start value, with none active
      B.largest[k] = top;
      if (count == 0) continue;
      B.over[k] = in.nstep > 2 && top > LIMIT[k].stop;
      stop = stop || B.over[k];
      B.text[k] = Message(e, s, k, Where(s, k, top), in.nstep);
    }
  };
  if (on(KELM_K_BALANCECHK)) {
    if (e.numNaturalColumns > 0) scan(SoilSurface(e, false));
    if (e.cropStepActive && e.cropAllocated && e.numCropColumns > 0) {
      e.SwapSoilSurface();
      scan(SoilSurface(e, true));
      e.SwapSoilSurface();
    }
    if (e.glacierSurfaceAllocated && e.numGlacierColumns > 0) scan(GlacierSurface(e));
  }
  if (in.urban_built && on(KELM_K_URBANRAD) && on(KELM_K_URBANFLUX) && e.urbanSurfaceAllocated &&
      e.urbanAux.built && e.numUrbanLandunits > 0)
    for (int u = 0; u < 5; ++u) scan(UrbanSurface(e, u));
  if (in.lake_built && on(KELM_K_LAKEHYDRO) && e.numLakeColumns > 0) scan(LakeSurface(e));
  return stop;
}

} // namespace KELM

extern "C" {

void kELMGetBalanceError(kELMType elm, int check, double *largest, int *count, int *stop,
                         int *cell, char *text, int length, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, largest, status)) return;
  if (check < 0 || check >= KELM_NBALANCE || count == nullptr || stop == nullptr ||
      cell == nullptr || text == nullptr || length < 1) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  const auto &b = elm->balance;
  *largest = b.largest[check];
  *count = b.count[check];
  *stop = b.over[check] ? 1 : 0;
  *cell = b.cell[check];
  std::snprintf(text, static_cast<size_t>(length), "%s", b.text[check].c_str());
  *status = KELM_SUCCESS;
}

} // extern "C"
