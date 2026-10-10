/// @file ELMxxUrban.cpp
/// The urban landunit on the coupled path (plan Stage 6.7, U2/U4/U5).
///
/// The urban surface is three containers (U-D1): `urban`, one record per
/// packed urban landunit with the five surfaces as members, which the
/// landunit kernels (UrbanAlbedo, UrbanRadiation, UrbanFluxes) consume; and
/// `urbanCol`/`urbanPatch`, five columns per landunit (5k+s, ELM's column
/// order: roof, sunlit wall, shaded wall, impervious road, pervious road) and
/// one patch per column, in the natural column layout, which the column
/// kernels (SoilTemperature, snow, soil hydrology) consume.
///
/// This file is the glue ELM's driver provides: each step it gathers the
/// cell's forcing, runs the urban branch of every module in ELM's order, and
/// moves values between the landunit and column views at the points ELM's
/// kernels exchange them. Where ELMxx has a validated kernel it runs it on
/// the urban containers unchanged (U-D2 a); the urban branches ELMxx did not
/// have -- CanopyHydrology, CanopyTemperature, the ground heat flux, the
/// building temperature and anthropogenic heat in UrbanFluxes, urban thermal
/// properties -- are ported here from ELM (`// ELM:` on each).
///
/// Inactive landunits (0%-weight density types) take no physics: every loop
/// runs over the active filters, as ELM's do.
#include "ELMxx.h"
#include "main/ELMImpl.h"
#include "main/ColumnSurface.h"
#include "main/SnowIndexing.h"
#include "utils/Validation.h"
#include "biogeophys/QSat.h"
#include "biogeophys/CanopyHydrologyImpl.h"
#include "biogeophys/SoilTemperatureImpl.h"
#include "biogeophys/SoilFluxesImpl.h"
#include "biogeophys/SoilHydrologyImpl.h"
#include "biogeophys/SoilWaterMovementImpl.h"
#include "biogeophys/RootWaterUpdateImpl.h"
#include "biogeophys/HydrologyDrainageImpl.h"
#include "biogeophys/BalanceCheckImpl.h"
#include "biogeophys/SnowHydrologyImpl.h"

#include <Kokkos_Core.hpp>
#include <vector>

struct _p_ELMxx : public ELMXX::_p_ELMxx {
  using ELMXX::_p_ELMxx::_p_ELMxx;
};

namespace ELMXX {

/// The C handle of a model object (every _p_ELMxx is created as one).
inline ELMxxType Handle(_p_ELMxx &e) { return static_cast<::_p_ELMxx *>(&e); }

void ComputeUrbanRadiation(_p_ELMxx &elm);
void ComputeUrbanFluxes(_p_ELMxx &elm);
void ComputeUrbanAlbedo(_p_ELMxx &elm);

namespace {

constexpr int S_ROOF = 0, S_SUNW = 1, S_SHDW = 2, S_IMPR = 3, S_PERR = 4;

KOKKOS_INLINE_FUNCTION bool IsRoofOrWall(int ct) {
  return ct == ICOL_ROOF || ct == ICOL_SUNWALL || ct == ICOL_SHADEWALL;
}
KOKKOS_INLINE_FUNCTION bool IsWall(int ct) {
  return ct == ICOL_SUNWALL || ct == ICOL_SHADEWALL;
}

/// The urban surface as the column kernels' builders see it.
ColumnSurfaceRef UrbanSurfaceRef(_p_ELMxx &e) {
  auto &a = e.urbanAux;
  ColumnSurfaceRef s;
  s.col = e.urbanCol;
  s.patch = e.urbanPatch;
  s.nc = e.numUrbanColumns;
  s.np = e.numUrbanPatches;
  s.numLandunits = e.numUrbanLandunits;
  s.numFilterNoLakeC = a.numNoLakeC;
  s.numFilterNoLakeP = a.numNoLakeP;
  s.numFilterHydrologyC = a.numHydrologyC;
  s.numFilterUrbanC = a.numNoLakeC;          // every urban column is in urbanc
  s.filter_nolakec = a.filter_nolakec;
  s.filter_nolakep = a.filter_nolakep;
  s.filter_hydrologyc = a.filter_hydrologyc;
  s.filter_urbanc = a.filter_nolakec;
  s.urbpoi = e.urban.urbpoi;
  s.t_grnd0 = a.t_grnd0;
  s.tinc = a.tinc;
  s.egsmax = a.egsmax;
  s.topsoil_evap_tot = a.topsoil_evap_tot;
  s.egirat = a.egirat;
  s.fact_out = a.fact_out;
  s.fn_out = a.fn_out;
  return s;
}

/// The UrbanSurfaceRadData member for surface s of a landunit.
UrbanSurfaceRadData &Surf(UrbanData &u, int s) {
  switch (s) {
  case S_ROOF: return u.roof;
  case S_SUNW: return u.sunlitWall;
  case S_SHDW: return u.shadedWall;
  case S_IMPR: return u.imperviousRoad;
  default:     return u.perviousRoad;
  }
}

} // namespace

// ═══════════════════════════════════════════════════════════════════════
// Init: filters and scratch
// ═══════════════════════════════════════════════════════════════════════

/// Active-only filters over the urban surface (ELM's filter_urbanc,
/// filter_urbanp, and the urban members of filter_hydrologyc: the pervious
/// road), built from col_active/col_itype as the driver seeded them.
// ELM: filterMod :: setFilters (urban members)
void UrbanBuildFilters(_p_ELMxx &e) {
  auto &a = e.urbanAux;
  const int nc = e.numUrbanColumns;
  auto act = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), e.urbanCol.col_active);
  auto ct  = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), e.urbanCol.col_itype);
  std::vector<int> all, perv;
  for (int c = 0; c < nc; ++c) {
    if (act(c) == 0) continue;
    all.push_back(c);
    if (ct(c) == ICOL_ROAD_PERV) perv.push_back(c);
  }
  auto mk = [](const std::vector<int> &v, const char *nm) {
    Array1DI4 f(std::string(nm), v.empty() ? 1 : v.size());
    auto h = Kokkos::create_mirror_view(f);
    for (size_t i = 0; i < v.size(); ++i) h(i) = v[i];
    Kokkos::deep_copy(f, h);
    return f;
  };
  a.numNoLakeC = static_cast<int>(all.size());
  a.numNoLakeP = a.numNoLakeC;               // one patch per column, p = c
  a.numHydrologyC = static_cast<int>(perv.size());
  a.filter_nolakec = mk(all, "urb_filter_nolakec");
  a.filter_nolakep = mk(all, "urb_filter_nolakep");
  a.filter_hydrologyc = mk(perv, "urb_filter_hydrologyc");

  const int n = nc > 0 ? nc : 1;
  a.t_grnd0 = Array1DR8("urb_t_grnd0", n);
  a.tinc = Array1DR8("urb_tinc", n);
  a.egsmax = Array1DR8("urb_egsmax", n);
  a.topsoil_evap_tot = Array1DR8("urb_topsoil_evap_tot", n);
  a.egirat = Array1DR8("urb_egirat", n);
  a.fact_out = Array2DR8("urb_fact_out", n, NLEVTOT_P1);
  a.fn_out = Array2DR8("urb_fn_out", n, NLEVTOT_P1);
  a.built = true;
}

// ═══════════════════════════════════════════════════════════════════════
// Top of step: forcing and the water inventory
// ═══════════════════════════════════════════════════════════════════════

/// Cell-level statics the natural column of the same cell holds
/// (surfdata- and slope-derived; ELM sets them per column, identically for
/// every column of a cell). Copied at the first urban step, because the
/// natural ones are seeded only then (elmxx_soil_kernel_init), after urban
/// init.
void UrbanCopyCellStatics(_p_ELMxx &e) {
  const int nc = e.numUrbanColumns;
  // Cell-level statics the natural column of the same cell already holds
  // (surfdata- and slope-derived): ELM sets them per column, identically for
  // every column of a cell.
  {
    const auto col = e.urbanCol;
    const auto nat = e.naturalCol;
    const auto u = e.urban;
    Kokkos::parallel_for("UrbanCellStatics", nc, KOKKOS_LAMBDA(const int c) {
      const int n = u.natcol(col.col_landunit(c));
      col.micro_sigma(c) = nat.micro_sigma(n);
      col.snowsoil.n_melt(c)      = nat.snowsoil.n_melt(n);
      col.topo_slope(c)  = nat.topo_slope(n);
      col.wtfact(c)      = nat.wtfact(n);
      col.hkdepth(c)     = nat.hkdepth(n);
      col.smpmin(c)      = nat.smpmin(n);
      col.eflx_bot(c)    = 0.0;
      col.qflx_irrig(c)  = 0.0;
      col.total_plant_stored_h2o(c) = 0.0;
    });
    Kokkos::fence();
  }

}

/// The urban surface's forcing, taken on the device from the natural column
/// of the same cell, which every cell has (ELM allocates the natural
/// landunit whatever its weight). Forcing heights are ELM's urban ones,
/// forc_hgt + z_0_town + z_d_town (CanopyTemperature, urbpoi branch).
// ELM: CanopyTemperatureMod :: CanopyTemperature (forc_hgt_*_patch, urbpoi)
void UrbanGatherForcing(_p_ELMxx &e) {
  if (!e.urbanPhysicsOn) UrbanCopyCellStatics(e);
  e.urbanPhysicsOn = true;
  const auto u = e.urban;
  const auto nat = e.naturalCol;
  const auto natp = e.naturalPatch;
  const auto col = e.urbanCol;
  const auto pch = e.urbanPatch;
  Kokkos::parallel_for("UrbanGatherForcing", e.numUrbanLandunits,
      KOKKOS_LAMBDA(const int k) {
        const int nc = u.natcol(k);
        const int np = nat.col_pfti(nc);
        const double hgt = natp.forc_hgt_patch(np);
        u.forcT(k)      = nat.snowsoil.forc_t_col(nc);
        u.forcTh(k)     = nat.forc_th_col(nc);
        u.forcQ(k)      = nat.forc_q_col(nc);
        u.forcPbot(k)   = nat.forc_pbot_col(nc);
        u.forcRho(k)    = nat.forc_rho_col(nc);
        u.forcU(k)      = nat.forc_u_col(nc);
        u.forcV(k)      = nat.forc_v_col(nc);
        u.forcLwDown(k) = nat.forc_lwrad_col(nc);
        u.forcHgtU(k)   = hgt + u.z0Town(k) + u.zDTown(k);
        u.forcHgtT(k)   = hgt + u.z0Town(k) + u.zDTown(k);
        for (int b = 0; b < NUMRAD; ++b) {
          u.forcSolad(k, b) = natp.forc_solad(np, b);
          u.forcSolai(k, b) = natp.forc_solai(np, b);
        }
        const int cols[5] = {u.colRoof(k), u.colSunwall(k), u.colShadewall(k),
                             u.colImproad(k), u.colPerroad(k)};
        for (int s = 0; s < 5; ++s) {
          const int c = cols[s];
          const int p = col.col_pfti(c);
          // ELM elm_drv_init: the snow layers' ice fraction at the start of
          // the step, which compaction's non-soil melt branch reads.
          for (int sl = 0; sl < -col.snowsoil.snl(c); ++sl)
            col.snowsoil.frac_iceold(c, ElmSnowSlot(sl)) = col.snowsoil.h2osoi_ice_sno(c, sl) /
                (col.snowsoil.h2osoi_liq_sno(c, sl) + col.snowsoil.h2osoi_ice_sno(c, sl));
          col.snowsoil.forc_t_col(c)     = nat.snowsoil.forc_t_col(nc);
          col.forc_th_col(c)    = nat.forc_th_col(nc);
          col.forc_q_col(c)     = nat.forc_q_col(nc);
          col.forc_pbot_col(c)  = nat.forc_pbot_col(nc);
          col.forc_rho_col(c)   = nat.forc_rho_col(nc);
          col.forc_u_col(c)     = nat.forc_u_col(nc);
          col.forc_v_col(c)     = nat.forc_v_col(nc);
          col.forc_lwrad_col(c) = nat.forc_lwrad_col(nc);
          for (int a = 0; a < NFORCAER; ++a) col.snowsoil.forc_aer(c, a) = nat.snowsoil.forc_aer(nc, a);
          pch.forc_rain(p) = natp.forc_rain(np);
          pch.forc_snow(p) = natp.forc_snow(np);
          pch.forc_t(p)    = natp.forc_t(np);
          pch.forc_hgt_patch(p)   = hgt;
          pch.forc_hgt_u_patch(p) = u.forcHgtU(k);
          pch.forc_hgt_t_patch(p) = u.forcHgtT(k);
          pch.forc_hgt_q_patch(p) = u.forcHgtT(k);
          for (int b = 0; b < NUMRAD; ++b) {
            pch.forc_solad(p, b) = natp.forc_solad(np, b);
            pch.forc_solai(p, b) = natp.forc_solai(np, b);
          }
        }
      });
  Kokkos::fence();
}

/// Column water inventory at the top of the step, through the same
/// inventory the natural columns use (BalanceCheckImpl), whose urban
/// branches -- roof, walls and impervious road hold snow and their layers
/// only, roof and walls over nlevurb -- were already ELM's.
// ELM: BalanceCheckMod :: BeginColWaterBalance (urban branches)
void UrbanBeginWaterBalance(_p_ELMxx &e) {
  auto d = BuildBalanceCheckView(Handle(e), UrbanSurfaceRef(e));
  BeginColWaterBalanceColumn(d);
}

// ═══════════════════════════════════════════════════════════════════════
// CanopyHydrology (urban columns)
// ═══════════════════════════════════════════════════════════════════════

/// No canopy: precipitation reaches the ground directly, except on the walls,
/// which receive none. The column part is the natural kernel's, run with
/// ELM's urban differences (uniform new-snow depth, frac_sno_eff = 1);
/// surface water is never held on urban columns (FracH2OSfc's non-soil
/// branch).
// ELM: CanopyHydrologyMod :: CanopyHydrology (urbpoi, walls), FracH2OSfc (non-soil)
void UrbanCanopyHydrology(_p_ELMxx &e, double dtime) {
  const auto a = e.urbanAux;
  const auto col = e.urbanCol;
  const auto pch = e.urbanPatch;
  Kokkos::parallel_for("UrbanCanopyHydrology", a.numNoLakeC,
      KOKKOS_LAMBDA(const int f) {
        const int c = a.filter_nolakec(f);
        const int p = col.col_pfti(c);
        const bool wall = IsWall(col.col_itype(c));
        const double rain = wall ? 0.0 : pch.forc_rain(p);
        const double snow = wall ? 0.0 : pch.forc_snow(p);
        const bool cap = col.snowsoil.do_capsnow(c) != 0;
        pch.h2ocan(p) = 0.0;
        pch.qflx_prec_intr(p) = 0.0;
        pch.qflx_prec_grnd(p) = rain + snow;
        pch.qflx_snow_grnd_patch(p) = cap ? 0.0 : snow;
        pch.qflx_rain_grnd_patch(p) = cap ? 0.0 : rain;
        pch.fwet(p) = 0.0;
        pch.fdry(p) = 0.0;
        // p2c, one patch of weight 1 per column
        col.snowsoil.qflx_snow_grnd(c) = pch.qflx_snow_grnd_patch(p);
        col.snowsoil.qflx_rain_grnd(c) = pch.qflx_rain_grnd_patch(p);
        col.qflx_prec_grnd_col(c) = pch.qflx_prec_grnd(p);
        col.qflx_floodc(c) = 0.0;     // no flood coupling (walls: 0 in ELM too)
        CanopyHydrologyColumn(c, col.snowsoil, dtime, /*urbpoi=*/true);
        col.frac_h2osfc(c) = 0.0;
        col.frac_h2osfc_act(c) = 0.0;
      });
  Kokkos::fence();
}

// ═══════════════════════════════════════════════════════════════════════
// UrbanRadiation (coupled)
// ═══════════════════════════════════════════════════════════════════════

/// Surface temperatures (t_grnd as the previous step left it -- ELM runs
/// UrbanRadiation before CanopyTemperature) and snow fractions into the
/// landunit views; the kernel; then per patch the outputs ELM's
/// UrbanRadiation writes, and the reflected solar SurfaceRadiation computes
/// for urban patches from UrbanAlbedo's patch albedos.
// ELM: UrbanRadiationMod :: UrbanRadiation; SurfaceRadiationMod :: SurfaceRadiation (urban fsr)
void UrbanRadiationCoupled(_p_ELMxx &e) {
  auto u = e.urban;
  const auto col = e.urbanCol;
  const auto pch = e.urbanPatch;
  const int nl = e.numUrbanLandunits;
  Kokkos::parallel_for("UrbanRadiationPrep", nl, KOKKOS_LAMBDA(const int k) {
    if (u.active(k) == 0) return;
    u.roof.temperature(k)           = col.t_grnd(u.colRoof(k));
    u.sunlitWall.temperature(k)     = col.t_grnd(u.colSunwall(k));
    u.shadedWall.temperature(k)     = col.t_grnd(u.colShadewall(k));
    u.imperviousRoad.temperature(k) = col.t_grnd(u.colImproad(k));
    u.perviousRoad.temperature(k)   = col.t_grnd(u.colPerroad(k));
    u.fracSnoRoof(k)    = col.snowsoil.frac_sno(u.colRoof(k));
    u.fracSnoImproad(k) = col.snowsoil.frac_sno(u.colImproad(k));
    u.fracSnoPerroad(k) = col.snowsoil.frac_sno(u.colPerroad(k));
  });
  Kokkos::fence();

  ComputeUrbanRadiation(e);

  const UrbanSurfaceRadData sd[5] = {u.roof, u.sunlitWall, u.shadedWall,
                                     u.imperviousRoad, u.perviousRoad};
  for (int s = 0; s < 5; ++s) {
    const UrbanSurfaceRadData S = sd[s];
    const Array1DI4 cmap = (s == S_ROOF) ? u.colRoof : (s == S_SUNW) ? u.colSunwall
                         : (s == S_SHDW) ? u.colShadewall : (s == S_IMPR) ? u.colImproad
                         : u.colPerroad;
    Kokkos::parallel_for("UrbanRadiationScatter", nl, KOKKOS_LAMBDA(const int k) {
      if (u.active(k) == 0) return;
      const int c = cmap(k);
      const int p = col.col_pfti(c);
      pch.eflx_lwrad_out(p)   = S.upwardLongwave(k);
      pch.eflx_lwrad_net(p)   = S.netLongwave(k);
      pch.eflx_lwrad_net_u(p) = S.netLongwave(k);
      pch.sabg(p)  = S.sabg(k);
      pch.sabv(p)  = 0.0;
      pch.fsa(p)   = pch.sabv(p) + pch.sabg(p);
      pch.fsa_u(p) = pch.fsa(p);
      pch.fsr_vis_d(p) = pch.albd(p, 0) * pch.forc_solad(p, 0);
      pch.fsr_nir_d(p) = pch.albd(p, 1) * pch.forc_solad(p, 1);
      pch.fsr_vis_i(p) = pch.albi(p, 0) * pch.forc_solai(p, 0);
      pch.fsr_nir_i(p) = pch.albi(p, 1) * pch.forc_solai(p, 1);
      pch.fsr(p) = pch.fsr_vis_d(p) + pch.fsr_nir_d(p) + pch.fsr_vis_i(p) + pch.fsr_nir_i(p);
    });
  }
  Kokkos::fence();
}

// ═══════════════════════════════════════════════════════════════════════
// CanopyTemperature (urban branch)
// ═══════════════════════════════════════════════════════════════════════

// ELM: CanopyTemperatureMod :: CanopyTemperature (urban columns and patches)
void UrbanCanopyTemperature(_p_ELMxx &e) {
  const auto a = e.urbanAux;
  const auto col = e.urbanCol;
  const auto pch = e.urbanPatch;
  const auto u = e.urban;
  RefreshCombinedFromSplitCol(col, e.numUrbanColumns);
  Kokkos::parallel_for("UrbanCanopyTemperature", a.numNoLakeC,
      KOKKOS_LAMBDA(const int f) {
        const int c = a.filter_nolakec(f);
        const int ct = col.col_itype(c);
        const int snl = col.snowsoil.snl(c);

        // Saved temperatures; roof and wall layers below nlevurb do not exist.
        for (int j = 0; j < NLEVTOT; ++j) {
          const bool absent = IsRoofOrWall(ct) && j >= NLEVSNO + NLEVURB;
          col.t_ssbef(c, j) = absent ? SPVAL : col.t_soisno(c, j);
        }
        col.t_h2osfc_bef(c) = col.t_h2osfc(c);

        // Ground temperature: the snow/soil blend (frac_h2osfc is 0 here).
        const double fse = col.snowsoil.frac_sno_eff(c);
        const double fh2o = col.frac_h2osfc(c);
        const int jtop = NLEVSNO + snl;                 // ELM-ordered top layer
        const double t1 = col.t_soisno(c, NLEVSNO);
        double tg;
        if (snl < 0) {
          tg = fse * col.t_soisno(c, jtop) + (1.0 - fse - fh2o) * t1 + fh2o * col.t_h2osfc(c);
        } else {
          tg = (1.0 - fh2o) * t1 + fh2o * col.t_h2osfc(c);
        }
        col.t_grnd(c) = tg;

        // Humidity reduction per surface.
        const double fsno = col.snowsoil.frac_sno(c);
        double qred = 1.0;
        if (ct == ICOL_ROAD_PERV) {
          double hr = 0.0;
          const int nlb = col.nlevbed(c);
          for (int j = 0; j < nlb; ++j) {
            const double dzj = col.thermal.dz_soi(c, j);
            double fac = 0.0;
            if (col.thermal.t_soisno_soi(c, j) >= TFRZ) {
              const double vol_ice = Kokkos::fmin(col.watsat(c, j),
                                                  col.snowsoil.h2osoi_ice_soi(c, j) / (dzj * DENICE));
              const double effp = col.watsat(c, j) - vol_ice;
              const double vol_liq = Kokkos::fmin(effp, col.snowsoil.h2osoi_liq_soi(c, j) / (dzj * DENH2O));
              fac = Kokkos::fmin(Kokkos::fmax(vol_liq - col.watdry(c, j), 0.0) /
                                 (col.watopt(c, j) - col.watdry(c, j)), 1.0);
            }
            col.rootr_road_perv(c, j) = col.rootfr_road_perv(c, j) * fac;
            hr += col.rootr_road_perv(c, j);
          }
          qred = (1.0 - fsno) * hr + fsno;
          if (hr > 0.0) {
            for (int j = 0; j < NLEVSOI; ++j) col.rootr_road_perv(c, j) /= hr;
          }
          col.soilalpha_u(c) = qred;
        } else if (IsWall(ct)) {
          qred = 0.0;
          col.soilalpha_u(c) = SPVAL;
        } else {                                        // roof, impervious road
          qred = 1.0;
          col.soilalpha_u(c) = SPVAL;
        }

        const double pbot = col.forc_pbot_col(c);
        const double qbot = col.forc_q_col(c);
        double es, esdT, qsatg, qsatgdT;
        QSat(tg, pbot, es, esdT, qsatg, qsatgdT);
        double qg = qred * qsatg;
        double dqgdT = qred * qsatgdT;
        if (qsatg > qbot && qbot > qred * qsatg) {
          qg = qbot;
          dqgdT = 0.0;
        }
        col.qg(c) = qg;
        col.dqgdT(c) = dqgdT;
        col.qg_snow(c) = qg;
        col.qg_soil(c) = qg;
        col.qg_h2osfc(c) = qg;

        // emg: urban columns keep their cold-start surface emissivity.
        // htvp from the top layer's phase.
        const double liq_top = (snl < 0) ? col.snowsoil.h2osoi_liq_sno(c, -snl - 1) : col.snowsoil.h2osoi_liq_soi(c, 0);
        const double ice_top = (snl < 0) ? col.snowsoil.h2osoi_ice_sno(c, -snl - 1) : col.snowsoil.h2osoi_ice_soi(c, 0);
        col.htvp(c) = (liq_top <= 0.0 && ice_top > 0.0) ? HSUB : HVAP;
        col.z0mg(c) = (fsno > 0.0) ? ZSNO : ZLND;
        col.z0hg(c) = col.z0mg(c);
        col.z0qg(c) = col.z0mg(c);
        col.zii(c) = 1000.0;
        col.thv(c) = col.forc_th_col(c) * (1.0 + 0.61 * qbot);

        // Patch: flux accumulators zeroed, as for every no-lake patch.
        const int p = col.col_pfti(c);
        pch.eflx_sh_tot(p) = 0.0;
        pch.eflx_sh_tot_u(p) = 0.0;
        pch.eflx_lh_tot(p) = 0.0;
        pch.eflx_lh_tot_u(p) = 0.0;
        pch.eflx_sh_veg(p) = 0.0;
        pch.qflx_evap_tot(p) = 0.0;
        pch.qflx_evap_veg(p) = 0.0;
        pch.qflx_tran_veg(p) = 0.0;
        pch.cgrnd(p) = 0.0;
        pch.cgrnds(p) = 0.0;
        pch.cgrndl(p) = 0.0;
        pch.thm(p) = col.snowsoil.forc_t_col(c) + 0.0098 * pch.forc_hgt_t_patch(p);
        (void)u;
      });
  Kokkos::fence();
}

// ═══════════════════════════════════════════════════════════════════════
// UrbanFluxes (coupled)
// ═══════════════════════════════════════════════════════════════════════

/// Inputs the kernel takes from the columns (t_grnd, qg, dqgdT as
/// CanopyTemperature left them; ELM's roof/impervious-road wet fractions;
/// the pervious road's frac_sno and soilalpha_u), the kernel, then what
/// ELM's UrbanFluxes writes beyond it: the per-patch fluxes and derivatives,
/// stress, 2 m values, the pervious road's root fractions, the building
/// temperature, and the landunit anthropogenic heat (urban_hac = 'ON':
/// air-conditioning heat, no waste heat; urban_traffic off).
// ELM: UrbanFluxesMod :: UrbanFluxes
void UrbanFluxesCoupled(_p_ELMxx &e) {
  auto u = e.urban;
  const auto col = e.urbanCol;
  const auto pch = e.urbanPatch;
  const int nl = e.numUrbanLandunits;
  const double pondmx_urban = e.pondmx_urban;

  Kokkos::parallel_for("UrbanFluxesPrep", nl, KOKKOS_LAMBDA(const int k) {
    if (u.active(k) == 0) return;
    const int cols[5] = {u.colRoof(k), u.colSunwall(k), u.colShadewall(k),
                         u.colImproad(k), u.colPerroad(k)};
    u.roof.temperature(k)           = col.t_grnd(cols[0]);
    u.sunlitWall.temperature(k)     = col.t_grnd(cols[1]);
    u.shadedWall.temperature(k)     = col.t_grnd(cols[2]);
    u.imperviousRoad.temperature(k) = col.t_grnd(cols[3]);
    u.perviousRoad.temperature(k)   = col.t_grnd(cols[4]);
    u.roof.qg(k)  = col.qg(cols[0]);  u.roof.dqgdT(k)  = col.dqgdT(cols[0]);
    u.imperviousRoad.qg(k) = col.qg(cols[3]); u.imperviousRoad.dqgdT(k) = col.dqgdT(cols[3]);
    u.perviousRoad.qg(k)   = col.qg(cols[4]); u.perviousRoad.dqgdT(k)   = col.dqgdT(cols[4]);
    u.sunlitWall.qg(k) = col.qg(cols[1]); u.sunlitWall.dqgdT(k) = col.dqgdT(cols[1]);
    u.shadedWall.qg(k) = col.qg(cols[2]); u.shadedWall.dqgdT(k) = col.dqgdT(cols[2]);
    // ELM's fwet from snow depth, else from the top layer's water against
    // pondmx_urban (ELM's literal 0.666666666666 exponent).
    for (int s = 0; s < 2; ++s) {
      const int c = (s == 0) ? cols[0] : cols[3];
      double fwet;
      if (col.snowsoil.snow_depth(c) > 0.0) {
        fwet = Kokkos::fmin(col.snowsoil.snow_depth(c) / 0.05, 1.0);
      } else {
        fwet = Kokkos::pow(Kokkos::fmax(0.0, col.snowsoil.h2osoi_liq_soi(c, 0) + col.snowsoil.h2osoi_ice_soi(c, 0))
                           / pondmx_urban, 0.666666666666);
        fwet = Kokkos::fmin(fwet, 1.0);
      }
      if (s == 0) u.fwetRoof(k) = fwet; else u.fwetImproad(k) = fwet;
    }
    u.fracSnoPerroad(k) = col.snowsoil.frac_sno(cols[4]);
    u.soilalphaUPerroad(k) = col.soilalpha_u(cols[4]);
  });
  Kokkos::fence();

  ComputeUrbanFluxes(e);

  Kokkos::parallel_for("UrbanFluxesPost", nl, KOKKOS_LAMBDA(const int k) {
    if (u.active(k) == 0) return;
    const int cols[5] = {u.colRoof(k), u.colSunwall(k), u.colShadewall(k),
                         u.colImproad(k), u.colPerroad(k)};
    const UrbanSurfaceRadData sd[5] = {u.roof, u.sunlitWall, u.shadedWall,
                                       u.imperviousRoad, u.perviousRoad};
    const double rho = u.forcRho(k);
    for (int s = 0; s < 5; ++s) {
      const int c = cols[s];
      const int p = col.col_pfti(c);
      const UrbanSurfaceRadData &S = sd[s];
      pch.ram1(p)  = u.ramu(k);
      pch.ulrad(p) = 0.0;
      pch.dlrad(p) = 0.0;
      pch.cgrnds(p) = S.cgrnds(k);
      pch.cgrndl(p) = S.cgrndl(k);
      pch.cgrnd(p)  = pch.cgrnds(p) + pch.cgrndl(p) * col.htvp(c);
      pch.taux(p) = -rho * u.forcU(k) / u.ramu(k);
      pch.tauy(p) = -rho * u.forcV(k) / u.ramu(k);
      pch.eflx_sh_grnd(p)   = S.eflxShGrnd(k);
      pch.eflx_sh_snow(p)   = 0.0;
      pch.eflx_sh_soil(p)   = 0.0;
      pch.eflx_sh_h2osfc(p) = 0.0;
      pch.eflx_sh_tot(p)    = pch.eflx_sh_grnd(p);
      pch.eflx_sh_tot_u(p)  = pch.eflx_sh_tot(p);
      pch.qflx_evap_soi(p)  = S.qflxEvapSoil(k);
      if (s == S_PERR) {
        pch.qflx_tran_veg(p) = S.qflxTranEvap(k);
        pch.qflx_evap_veg(p) = pch.qflx_tran_veg(p);
      }
      for (int j = 0; j < NLEVGRND; ++j)
        pch.rootr_patch(p, j) = (s == S_PERR) ? col.rootr_road_perv(c, j) : 0.0;
      // 2 m values are the canyon air's.
      pch.t_ref2m(p)   = u.taf(k);
      pch.q_ref2m(p)   = u.qaf(k);
      pch.t_ref2m_u(p) = u.taf(k);
      double es, esdT, qs, qsdT;
      QSat(pch.t_ref2m(p), u.forcPbot(k), es, esdT, qs, qsdT);
      pch.rh_ref2m(p)   = Kokkos::fmin(100.0, pch.q_ref2m(p) / qs * 100.0);
      pch.rh_ref2m_u(p) = pch.rh_ref2m(p);
      pch.t_veg(p) = u.forcT(k);
    }

    // Building temperature from the inner roof and wall layers.
    const double wr = u.wtRoof(k);
    const double hwr = u.canyonHWR(k);
    const double ht = u.htRoof(k);
    const double t_roof_in = col.thermal.t_soisno_soi(cols[0], NLEVURB - 1);
    const double t_sun_in  = col.thermal.t_soisno_soi(cols[1], NLEVURB - 1);
    const double t_shd_in  = col.thermal.t_soisno_soi(cols[2], NLEVURB - 1);
    const double lngth_roof = (ht / hwr) * wr / (1.0 - wr);
    u.tBuilding(k) = (ht * (t_shd_in + t_sun_in) + lngth_roof * t_roof_in)
                   / (2.0 * ht + lngth_roof);

    // Anthropogenic heat, urban_hac = 'ON': air-conditioning heat from last
    // step's SoilTemperature, no waste heat; traffic off (factor 0).
    const double ac_roof = Kokkos::fabs(col.eflx_urban_ac(cols[0]));
    const double ac_sun  = Kokkos::fabs(col.eflx_urban_ac(cols[1]));
    const double ac_shd  = Kokkos::fabs(col.eflx_urban_ac(cols[2]));
    u.eflxWasteheat(k) = 0.0;
    u.eflxHeatFromAc(k) = wr * ac_roof + (1.0 - wr) * (hwr * (ac_sun + ac_shd));
    u.eflxTraffic(k) = (1.0 - wr) * (1.0 - u.wtRoadPerv(k)) * u.eflxTrafficFactor(k);
  });
  Kokkos::fence();
}

// ═══════════════════════════════════════════════════════════════════════
// SoilTemperature (urban columns)
// ═══════════════════════════════════════════════════════════════════════

/// ELM's SoilTemperature urban path, in its order: the building temperature
/// held to its set points (which turns air conditioning or heating on); the
/// urban ground heat flux and its derivative; the urban layer thermal
/// properties; the solve (SoilTemperatureUrban, validated by replay); then
/// the air-conditioning and heating fluxes from the building heat flux.
// ELM: SoilTemperatureMod :: SoilTemperature (urban), ComputeGroundHeatFluxAndDeriv (urbpoi), SoilThermProp (urban)
void UrbanSoilTemperature(_p_ELMxx &e) {
  auto u = e.urban;
  const auto a = e.urbanAux;
  const auto col = e.urbanCol;
  const auto pch = e.urbanPatch;
  const int nl = e.numUrbanLandunits;
  const double sb = SB;

  // Building temperature set points.
  Kokkos::parallel_for("UrbanBuildingSetPoints", nl, KOKKOS_LAMBDA(const int k) {
    if (u.active(k) == 0) return;
    u.coolOn(k) = 0;
    u.heatOn(k) = 0;
    if (u.tBuilding(k) > u.tBuildingMax(k)) {
      u.tBuilding(k) = u.tBuildingMax(k);
      u.coolOn(k) = 1;
    } else if (u.tBuilding(k) < u.tBuildingMin(k)) {
      u.tBuilding(k) = u.tBuildingMin(k);
      u.heatOn(k) = 1;
    }
  });
  Kokkos::fence();

  RefreshCombinedFromSplitCol(col, e.numUrbanColumns);

  Kokkos::parallel_for("UrbanGroundHeatAndThermProp", a.numNoLakeC,
      KOKKOS_LAMBDA(const int f) {
        const int c = a.filter_nolakec(f);
        const int k = col.col_landunit(c);
        const int p = col.col_pfti(c);
        const int ct = col.col_itype(c);
        const int snl = col.snowsoil.snl(c);
        const double wr = u.wtRoof(k);

        // ── Ground heat flux: urban columns use the net longwave (urban
        //    columns exchange it with each other) and add anthropogenic heat
        //    on the roads.
        const bool road = (ct == ICOL_ROAD_PERV || ct == ICOL_ROAD_IMPERV);
        pch.eflx_wasteheat(p)    = road ? u.eflxWasteheat(k) / (1.0 - wr) : 0.0;
        pch.eflx_heat_from_ac(p) = road ? u.eflxHeatFromAc(k) / (1.0 - wr) : 0.0;
        pch.eflx_traffic(p)      = road ? u.eflxTraffic(k) / (1.0 - wr) : 0.0;
        const double htvp = col.htvp(c);
        const double gnet = pch.sabg(p) + pch.dlrad(p) - pch.eflx_lwrad_net(p)
            - (pch.eflx_sh_grnd(p) + pch.qflx_evap_soi(p) * htvp + pch.qflx_tran_veg(p) * HVAP)
            + pch.eflx_wasteheat(p) + pch.eflx_heat_from_ac(p) + pch.eflx_traffic(p);
        pch.eflx_gnet(p) = gnet;
        pch.eflx_anthro(p) = pch.eflx_wasteheat(p) + pch.eflx_traffic(p);
        const double tg = col.t_grnd(c);
        const double dlwrad_emit = 4.0 * col.emg(c) * sb * tg * tg * tg;
        pch.dgnetdT(p) = -pch.cgrnd(p) - dlwrad_emit;
        col.hs_soil(c) = gnet;
        col.hs_top_snow(c) = gnet;
        col.hs_h2osfc(c) = gnet;
        col.dhsdT(c) = pch.dgnetdT(p);
        // Absorbed solar goes to the top active layer (_p1 slots: snow
        // ELM-ordered, soil layer 1 past the standing-water node).
        for (int j = 0; j < NLEVTOT; ++j) col.sabg_lyr_col(c, j) = 0.0;
        col.sabg_lyr_col(c, (snl < 0) ? (NLEVSNO + snl) : (NLEVSNO + 1)) = pch.sabg(p);
        pch.sabg_chk(p) = pch.sabg(p);

        // ── Urban layer thermal properties for the first nlevurb layers:
        //    roof and walls prescribed; impervious road prescribed over its
        //    top nlev_improad layers; soil (Johansen, de Vries) otherwise.
        col.t_building(c) = u.tBuilding(k);
        const UrbanSurfaceRadData S = (ct == ICOL_ROOF) ? u.roof
                                    : (ct == ICOL_SUNWALL) ? u.sunlitWall
                                    : (ct == ICOL_SHADEWALL) ? u.shadedWall
                                    : (ct == ICOL_ROAD_IMPERV) ? u.imperviousRoad
                                    : u.perviousRoad;
        for (int js = 0; js < NLEVURB; ++js) {
          const double dzj = col.thermal.dz_soi(c, js);
          const bool prescribed = IsRoofOrWall(ct) ||
              (ct == ICOL_ROAD_IMPERV && js < u.nlevImproad(k));
          double thk, cv;
          const double liq = col.snowsoil.h2osoi_liq_soi(c, js);
          const double ice = col.snowsoil.h2osoi_ice_soi(c, js);
          if (prescribed) {
            thk = S.tkLayer(k, js);
            cv  = S.cvLayer(k, js) * dzj;
          } else {
            const double ws = col.watsat(c, js);
            if (js + 1 > col.nlevbed(c)) {
              thk = 3.0;                                     // ELM thk_bedrock
            } else {
              const double satw = Kokkos::fmin(1.0, (liq / DENH2O + ice / DENICE) / (dzj * ws));
              if (satw > 0.1e-6) {
                const double dke = (col.thermal.t_soisno_soi(c, js) >= TFRZ)
                                 ? Kokkos::fmax(0.0, Kokkos::log10(satw) + 1.0) : satw;
                const double fl = (liq / (DENH2O * dzj)) /
                                  (liq / (DENH2O * dzj) + ice / (DENICE * dzj));
                const double dksat = col.tkmg(c, js) * Kokkos::pow(TKWAT, fl * ws)
                                   * Kokkos::pow(TKICE, (1.0 - fl) * ws);
                thk = dke * dksat + (1.0 - dke) * col.tkdry(c, js);
              } else {
                thk = col.tkdry(c, js);
              }
            }
            cv = col.csol(c, js) * (1.0 - ws) * dzj + (ice * CPICE + liq * CPLIQ);
          }
          // Thin snow on a layerless column adds to layer 1's capacity.
          if (js == 0 && snl == 0 && col.snowsoil.h2osno(c) > 0.0) cv += CPICE * col.snowsoil.h2osno(c);
          col.thk_urban(c, js) = thk;
          col.cv_urban(c, js) = cv;
        }
        col.xmf_h2osfc(c) = 0.0;
        col.eflx_h2osfc_to_snow(c) = 0.0;
        col.qflx_h2osfc_to_ice(c) = 0.0;
        col.snowsoil.qflx_snomelt(c) = 0.0;
        col.snowsoil.qflx_snow_melt(c) = 0.0;
      });
  Kokkos::fence();

  const ColumnSurfaceRef s = UrbanSurfaceRef(e);
  ExpandSoilTemperatureState(s);
  auto d = BuildSoilTemperatureView(Handle(e), s);
  Kokkos::parallel_for("SoilTemperatureUrban", a.numNoLakeC, KOKKOS_LAMBDA(const int f) {
    SoilTemperatureUrban(a.filter_nolakec(f), d);
  });
  Kokkos::fence();
  CollapseSoilTemperatureState(s);

  // Air conditioning / heating from the building heat flux.
  Kokkos::parallel_for("UrbanAcHeat", a.numNoLakeC, KOKKOS_LAMBDA(const int f) {
    const int c = a.filter_nolakec(f);
    const int k = col.col_landunit(c);
    const double bh = col.eflx_building_heat(c);
    col.eflx_urban_ac(c)   = (u.coolOn(k) != 0) ? Kokkos::fabs(bh) : 0.0;
    col.eflx_urban_heat(c) = (u.coolOn(k) == 0 && u.heatOn(k) != 0) ? Kokkos::fabs(bh) : 0.0;
  });
  Kokkos::fence();
}

// ═══════════════════════════════════════════════════════════════════════
// SoilFluxes (urban landunits)
// ═══════════════════════════════════════════════════════════════════════

// ELM: SoilFluxesMod :: SoilFluxes (urbpoi branches)
void UrbanSoilFluxes(_p_ELMxx &e) {
  RefreshCombinedFromSplitCol(e.urbanCol, e.numUrbanColumns);
  auto d = BuildSoilFluxesView(Handle(e), UrbanSurfaceRef(e));
  SoilFluxesUrban(d);
  // Column transpiration, RootWaterUpdate's driver (one patch per column).
  const auto a = e.urbanAux;
  const auto col = e.urbanCol;
  const auto pch = e.urbanPatch;
  Kokkos::parallel_for("UrbanTranVegCol", a.numNoLakeC, KOKKOS_LAMBDA(const int f) {
    const int c = a.filter_nolakec(f);
    col.qflx_tran_veg_col(c) = pch.qflx_tran_veg(col.col_pfti(c));
  });
  Kokkos::fence();
}

// ═══════════════════════════════════════════════════════════════════════
// HydrologyNoDrainage (urban columns)
// ═══════════════════════════════════════════════════════════════════════

/// Snow water and the water reaching the surface (qflx_top_soil) on every
/// urban column; the walls never hold snow, so their pass is a no-op.
// ELM: SnowHydrologyMod :: SnowWater (urban columns), AerosolMod :: AerosolFluxes
void UrbanSnowWater(_p_ELMxx &e, double dtime) {
  const auto a = e.urbanAux;
  const auto col = e.urbanCol;
  const auto pch = e.urbanPatch;
  Kokkos::parallel_for("UrbanSnowWater", a.numNoLakeC, KOKKOS_LAMBDA(const int f) {
    const int c = a.filter_nolakec(f);
    const int p = col.col_pfti(c);
    col.snowsoil.qflx_sub_snow(c)      = pch.qflx_sub_snow(p);
    col.snowsoil.qflx_dew_snow(c)      = pch.qflx_dew_snow(p);
    col.snowsoil.qflx_dew_grnd(c)      = pch.qflx_dew_grnd(p);
    col.snowsoil.qflx_evap_grnd_col(c) = pch.qflx_evap_grnd(p);
    SnowWaterColumn(c, col.snowsoil, dtime);
    AerosolFluxesColumn(c, col.snowsoil, dtime);
  });
  Kokkos::fence();
}

/// Surface runoff: saturation excess on the pervious road (hydrologyc),
/// ponding to pondmx_urban and shedding on roof and impervious road, none on
/// the walls (urbanc); infiltration on the pervious road only.
// ELM: SoilHydrologyMod :: SurfaceRunoff, Infiltration (urban columns)
void UrbanSurfaceRunoffInfiltration(_p_ELMxx &e) {
  auto d = BuildSurfaceRunoffInfiltrationView(Handle(e), UrbanSurfaceRef(e));
  ZeroSurfaceRunoffInfiltrationOutputs(d);
  SurfaceRunoff(d);
  SurfaceRunoffUrban(d);
  Infiltration<InfilMode::RoadPerv>(d);
  InfiltrationUrbanNonPervious(d);
}

/// Root extraction and the Richards solve, pervious road only.
// ELM: SoilWaterMovementMod :: SoilWater (filter_hydrologyc, urban member)
void UrbanSoilWater(_p_ELMxx &e, double dtime) {
  const ColumnSurfaceRef s = UrbanSurfaceRef(e);
  if (s.numFilterHydrologyC == 0) return;
  auto r = BuildRootWaterUpdateView(Handle(e), s);
  RootWaterUpdate(r);
  auto d = BuildSoilWaterView(Handle(e), s);
  d.numFilter = s.numFilterHydrologyC;
  d.filter = s.filter_hydrologyc;
  ComputeHydraulicProperties(d);
  SetupHydrologyTridiagonal(d, dtime);
  SolveHydrologyTridiagonal(d);
  UpdateSoilWater(d, dtime);
}

/// The water table on the pervious road, then ELM's condensation renewal of
/// the top layer: pervious road (hydrologyc) and, separately, roof and
/// impervious road (urbanc), snow-free columns only.
// ELM: SoilHydrologyMod :: WaterTable (urban members, condensation blocks)
void UrbanWaterTable(_p_ELMxx &e) {
  const ColumnSurfaceRef s = UrbanSurfaceRef(e);
  if (s.numFilterHydrologyC > 0) {
    auto d = BuildSoilHydrologyView(Handle(e), s);
    WaterTableColumn(d);
  }
  const auto a = e.urbanAux;
  const auto col = e.urbanCol;
  const double dt = e.dtime;
  Kokkos::parallel_for("UrbanCondensation", a.numNoLakeC, KOKKOS_LAMBDA(const int f) {
    const int c = a.filter_nolakec(f);
    const int ct = col.col_itype(c);
    if (col.snowsoil.snl(c) + 1 < 1) return;
    if (ct == ICOL_ROAD_PERV) {
      const double fh2o = col.frac_h2osfc(c);
      col.snowsoil.h2osoi_liq_soi(c, 0) += (1.0 - fh2o) * col.snowsoil.qflx_dew_grnd(c) * dt;
      col.snowsoil.h2osoi_ice_soi(c, 0) += (1.0 - fh2o) * col.snowsoil.qflx_dew_snow(c) * dt;
      if (col.snowsoil.qflx_sub_snow(c) * dt > col.snowsoil.h2osoi_ice_soi(c, 0)) {
        col.snowsoil.qflx_sub_snow(c) = col.snowsoil.h2osoi_ice_soi(c, 0) / dt;
        col.snowsoil.h2osoi_ice_soi(c, 0) = 0.0;
      } else {
        col.snowsoil.h2osoi_ice_soi(c, 0) -= (1.0 - fh2o) * col.snowsoil.qflx_sub_snow(c) * dt;
      }
    } else if (ct == ICOL_ROOF || ct == ICOL_ROAD_IMPERV) {
      col.snowsoil.h2osoi_liq_soi(c, 0) += col.snowsoil.qflx_dew_grnd(c) * dt;
      col.snowsoil.h2osoi_ice_soi(c, 0) += col.snowsoil.qflx_dew_snow(c) * dt;
      if (col.snowsoil.qflx_sub_snow(c) * dt > col.snowsoil.h2osoi_ice_soi(c, 0)) {
        col.snowsoil.qflx_sub_snow(c) = col.snowsoil.h2osoi_ice_soi(c, 0) / dt;
        col.snowsoil.h2osoi_ice_soi(c, 0) = 0.0;
      } else {
        col.snowsoil.h2osoi_ice_soi(c, 0) -= col.snowsoil.qflx_sub_snow(c) * dt;
      }
    }
  });
  Kokkos::fence();
}

/// Compaction, combine, divide on the urban snow, then the tail of
/// HydrologyNoDrainage: t_grnd re-weighted from the settled layers and the
/// volumetric water updated (roof and walls over nlevurb); then ELM's
/// driver-level Bonan snow fraction for urban columns.
// ELM: SnowHydrologyMod :: SnowCompaction, CombineSnowLayers, DivideSnowLayers; HydrologyNoDrainage (t_grnd, h2osoi_vol); elm_driver (urban frac_sno)
void UrbanSnowLayers(_p_ELMxx &e, double dtime) {
  const auto a = e.urbanAux;
  const auto col = e.urbanCol;
  Kokkos::parallel_for("UrbanSnowLayers", a.numNoLakeC, KOKKOS_LAMBDA(const int f) {
    const int c = a.filter_nolakec(f);
    SnowCompactionColumn(c, col.snowsoil, dtime, /*soil=*/false);
    CombineSnowLayersColumn(c, col.snowsoil, dtime);
    DivideSnowLayersColumn(c, col.snowsoil);

    const int snl = col.snowsoil.snl(c);
    const double fse = col.snowsoil.frac_sno_eff(c);
    const double fh2o = col.frac_h2osfc(c);
    const double t1 = col.thermal.t_soisno_soi(c, 0);
    if (snl < 0) {
      col.t_grnd(c) = fse * col.snowsoil.t_soisno_sno(c, -snl - 1) + (1.0 - fse - fh2o) * t1
                    + fh2o * col.t_h2osfc(c);
    } else {
      col.t_grnd(c) = (1.0 - fh2o) * t1 + fh2o * col.t_h2osfc(c);
    }
    const int nl = IsRoofOrWall(col.col_itype(c)) ? NLEVURB : NLEVGRND;
    for (int j = 0; j < nl; ++j) {
      const double dzj = col.thermal.dz_soi(c, j);
      col.h2osoi_vol(c, j) = col.snowsoil.h2osoi_liq_soi(c, j) / (dzj * DENH2O)
                           + col.snowsoil.h2osoi_ice_soi(c, j) / (dzj * DENICE);
    }

    // ELM's driver, right after LakeHydrology (elm_driver.F90, "Fraction of
    // soil covered by snow"): urban columns take Bonan (1996),
    // frac_sno = min(snow_depth/0.05, 1). Nothing urban runs between the end
    // of HydrologyNoDrainage and that point, and the t_grnd above uses
    // frac_sno_eff (1 on urban), so it lands here unchanged.
    col.snowsoil.frac_sno(c) = Kokkos::fmin(col.snowsoil.snow_depth(c) / 0.05, 1.0);
  });
  Kokkos::fence();
}

// ═══════════════════════════════════════════════════════════════════════
// HydrologyDrainage (urban columns)
// ═══════════════════════════════════════════════════════════════════════

/// Drainage on the pervious road; none from roof, walls and impervious road,
/// whose capped snow liquid becomes qflx_qrgwl; then the common pass (endwb,
/// runoff, the urban runoff split).
// ELM: SoilHydrologyMod :: Drainage (urban members); HydrologyDrainageMod :: HydrologyDrainage
void UrbanHydrologyDrainage(_p_ELMxx &e) {
  const ColumnSurfaceRef s = UrbanSurfaceRef(e);
  if (s.numFilterHydrologyC > 0) {
    auto sh = BuildSoilHydrologyView(Handle(e), s);
    DrainageColumn(sh);
  }
  const auto a = e.urbanAux;
  const auto col = e.urbanCol;
  Kokkos::parallel_for("UrbanNoDrainage", a.numNoLakeC, KOKKOS_LAMBDA(const int f) {
    const int c = a.filter_nolakec(f);
    if (col.col_itype(c) == ICOL_ROAD_PERV) return;
    col.qflx_drain(c) = 0.0;
    col.qflx_lnd2ocn(c) = 0.0;
    col.qflx_qrgwl(c) = col.qflx_snwcp_liq_col(c);
  });
  Kokkos::fence();
  auto d = BuildHydrologyDrainageView(Handle(e), s);
  HydrologyDrainageUrban(d);
}

// ═══════════════════════════════════════════════════════════════════════
// BalanceCheck (urban columns and patches)
// ═══════════════════════════════════════════════════════════════════════

/// Water: ELM's errh2o with no incident precipitation on the walls. Snow:
/// the natural snow-mass check's terms (ELM's is_soil-or-urban branch).
/// Energy: ELM's urban surface balance (net longwave, anthropogenic heat);
/// the solar and longwave checks are spval over urban, as in ELM.
// ELM: BalanceCheckMod :: ColWaterBalanceCheck, BalanceCheck (urbpoi branches)
void UrbanBalanceCheck(_p_ELMxx &e) {
  auto d = BuildBalanceCheckView(Handle(e), UrbanSurfaceRef(e));
  ColWaterBalanceCheckColumn(d);          // snow-mass check, and errh2o below is redone
  const auto a = e.urbanAux;
  const auto col = e.urbanCol;
  const auto pch = e.urbanPatch;
  const auto fr = e.shared.forc_rain;
  const auto fs = e.shared.forc_snow;
  const auto fg = e.shared.qflx_floodg;
  const double dt = e.dtime;
  Kokkos::parallel_for("UrbanBalanceCheck", a.numNoLakeC, KOKKOS_LAMBDA(const int f) {
    const int c = a.filter_nolakec(f);
    const int t = col.col_topounit(c);
    const int g = col.col_gridcell(c);
    const bool wall = IsWall(col.col_itype(c));
    const double rain = wall ? 0.0 : fr(t);
    const double snow = wall ? 0.0 : fs(t);
    col.errh2o(c) = (col.endwb(c) - col.begwb(c)) -
        (rain + snow + fg(g) - col.qflx_evap_tot_col(c) - col.qflx_surf(c) -
         col.qflx_h2osfc_surf(c) - col.qflx_qrgwl(c) - col.qflx_drain(c) -
         col.qflx_drain_perched(c) - col.qflx_snwcp_ice_col(c) - col.qflx_lnd2ocn(c)) * dt;
    col.dwb(c) = (col.endwb(c) - col.begwb(c)) / dt;

    const int p = col.col_pfti(c);
    pch.errsol(p) = SPVAL;
    pch.errlon(p) = SPVAL;
    pch.errseb(p) = pch.sabv(p) + pch.sabg(p) - pch.eflx_lwrad_net(p)
                  - pch.eflx_sh_tot(p) - pch.eflx_lh_tot(p) - pch.eflx_soil_grnd(p)
                  + pch.eflx_wasteheat(p) + pch.eflx_heat_from_ac(p) + pch.eflx_traffic(p);
    pch.netrad(p) = pch.fsa(p) - pch.eflx_lwrad_net(p);
  });
  Kokkos::fence();
}

// ═══════════════════════════════════════════════════════════════════════
// UrbanAlbedo (end of step, coupled)
// ═══════════════════════════════════════════════════════════════════════

/// Next-step albedo: coszen from the cell's natural column (the albedo
/// pass's own, L-G2), snow mass and fraction per surface; the kernel; then
/// the patch and column albedos ELM's UrbanAlbedo writes, which next step's
/// radiation reads for the reflected solar.
// ELM: UrbanAlbedoMod :: UrbanAlbedo
void UrbanSurfaceAlbedo(_p_ELMxx &e) {
  auto u = e.urban;
  const auto nat = e.naturalCol;
  const auto col = e.urbanCol;
  const auto pch = e.urbanPatch;
  const int nl = e.numUrbanLandunits;
  Kokkos::parallel_for("UrbanAlbedoPrep", nl, KOKKOS_LAMBDA(const int k) {
    if (u.active(k) == 0) return;
    u.coszen(k) = nat.coszen(u.natcol(k));
    u.h2osnoRoof(k)    = col.snowsoil.h2osno(u.colRoof(k));
    u.h2osnoImproad(k) = col.snowsoil.h2osno(u.colImproad(k));
    u.h2osnoPerroad(k) = col.snowsoil.h2osno(u.colPerroad(k));
    u.fracSnoRoof(k)    = col.snowsoil.frac_sno(u.colRoof(k));
    u.fracSnoImproad(k) = col.snowsoil.frac_sno(u.colImproad(k));
    u.fracSnoPerroad(k) = col.snowsoil.frac_sno(u.colPerroad(k));
  });
  Kokkos::fence();

  ComputeUrbanAlbedo(e);

  const UrbanSurfaceRadData sd[5] = {u.roof, u.sunlitWall, u.shadedWall,
                                     u.imperviousRoad, u.perviousRoad};
  for (int s = 0; s < 5; ++s) {
    const UrbanSurfaceRadData S = sd[s];
    const Array1DI4 cmap = (s == S_ROOF) ? u.colRoof : (s == S_SUNW) ? u.colSunwall
                         : (s == S_SHDW) ? u.colShadewall : (s == S_IMPR) ? u.colImproad
                         : u.colPerroad;
    Kokkos::parallel_for("UrbanAlbedoScatter", nl, KOKKOS_LAMBDA(const int k) {
      if (u.active(k) == 0) return;
      const int c = cmap(k);
      const int p = col.col_pfti(c);
      for (int b = 0; b < NUMRAD; ++b) {
        pch.albd(p, b) = S.surfAlbedoDir(k, b);
        pch.albi(p, b) = S.surfAlbedoDif(k, b);
        col.albgrd(c, b) = S.grndAlbedoDir(k, b);
        col.albgri(c, b) = S.grndAlbedoDif(k, b);
      }
    });
  }
  Kokkos::fence();
}

} // namespace ELMXX

// ═══════════════════════════════════════════════════════════════════════
// C API
// ═══════════════════════════════════════════════════════════════════════

namespace {
template <class F>
void UrbanCall(ELMxxType elm, ELMxxErrorCode *status, F &&f) {
  if (!ELMXX::ValidateInputs(elm, status)) return;
  try {
    if (elm->urbanSurfaceAllocated && elm->urbanAux.built &&
        elm->numUrbanColumns > 0) {
      f(*elm);
    }
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}
} // namespace

extern "C" {

void ELMxxAllocateUrbanSurface(ELMxxType elm, int numCols, int numPatches,
                               ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputs(elm, status)) return;
  if (numCols != 5 * elm->numUrbanLandunits || numPatches != numCols) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;   // five columns per landunit, p = c
    return;
  }
  try {
    elm->AllocateUrbanSurface(numCols, numPatches);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxUrbanBuildFilters(ELMxxType elm, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputs(elm, status)) return;
  if (!elm->urbanSurfaceAllocated) { *status = ELMXX_ERR_INVALID_ARGUMENT; return; }
  try {
    ELMXX::UrbanBuildFilters(*elm);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxUrbanGatherForcing(ELMxxType elm, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [](ELMXX::_p_ELMxx &e) { ELMXX::UrbanGatherForcing(e); });
}
void ELMxxComputeBeginWaterBalanceUrban(ELMxxType elm, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [](ELMXX::_p_ELMxx &e) { ELMXX::UrbanBeginWaterBalance(e); });
}
void ELMxxComputeCanopyHydrologyUrban(ELMxxType elm, double dtime, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [dtime](ELMXX::_p_ELMxx &e) { ELMXX::UrbanCanopyHydrology(e, dtime); });
}
void ELMxxComputeUrbanRadiationUrban(ELMxxType elm, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [](ELMXX::_p_ELMxx &e) { ELMXX::UrbanRadiationCoupled(e); });
}
void ELMxxComputeCanopyTemperatureUrban(ELMxxType elm, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [](ELMXX::_p_ELMxx &e) { ELMXX::UrbanCanopyTemperature(e); });
}
void ELMxxComputeUrbanFluxesUrban(ELMxxType elm, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [](ELMXX::_p_ELMxx &e) { ELMXX::UrbanFluxesCoupled(e); });
}
void ELMxxComputeSoilTemperatureUrban(ELMxxType elm, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [](ELMXX::_p_ELMxx &e) { ELMXX::UrbanSoilTemperature(e); });
}
void ELMxxComputeSoilFluxesUrban(ELMxxType elm, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [](ELMXX::_p_ELMxx &e) { ELMXX::UrbanSoilFluxes(e); });
}
void ELMxxComputeSnowWaterUrban(ELMxxType elm, double dtime, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [dtime](ELMXX::_p_ELMxx &e) { ELMXX::UrbanSnowWater(e, dtime); });
}
void ELMxxComputeSurfaceRunoffInfiltrationUrban(ELMxxType elm, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [](ELMXX::_p_ELMxx &e) { ELMXX::UrbanSurfaceRunoffInfiltration(e); });
}
void ELMxxComputeSoilWaterUrban(ELMxxType elm, double dtime, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [dtime](ELMXX::_p_ELMxx &e) { ELMXX::UrbanSoilWater(e, dtime); });
}
void ELMxxComputeWaterTableUrban(ELMxxType elm, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [](ELMXX::_p_ELMxx &e) { ELMXX::UrbanWaterTable(e); });
}
void ELMxxComputeSnowLayersUrban(ELMxxType elm, double dtime, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [dtime](ELMXX::_p_ELMxx &e) { ELMXX::UrbanSnowLayers(e, dtime); });
}
void ELMxxComputeHydrologyDrainageUrban(ELMxxType elm, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [](ELMXX::_p_ELMxx &e) { ELMXX::UrbanHydrologyDrainage(e); });
}
void ELMxxComputeWaterBalanceCheckUrban(ELMxxType elm, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [](ELMXX::_p_ELMxx &e) { ELMXX::UrbanBalanceCheck(e); });
}
void ELMxxComputeSurfaceAlbedoUrban(ELMxxType elm, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [](ELMXX::_p_ELMxx &e) { ELMXX::UrbanSurfaceAlbedo(e); });
}

} // extern "C"
