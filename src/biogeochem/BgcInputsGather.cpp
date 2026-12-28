/// @file BgcInputsGather.cpp
/// GatherBgcInputs: the natural containers, the cell forcing and the BGC
/// biophysics state, copied into BgcInputs (BgcInputsGather.h).
#include "biogeochem/BgcInputsGather.h"
#include "main/SnowIndexing.h"

#include <Kokkos_Core.hpp>

namespace KELM {

namespace {

constexpr double O2_MOLAR_CONST = 0.209;  // ELM: elm_varcon o2_molar_const [mol/mol]

// Same-shape views: the extents must agree, which deep_copy checks.
void Copy(const Array1DReal &dst, const Array1DReal &src) { Kokkos::deep_copy(dst, src); }
void Copy(const Array1DI4 &dst, const Array1DI4 &src) { Kokkos::deep_copy(dst, src); }
void Copy(const Array2DReal &dst, const Array2DReal &src) { Kokkos::deep_copy(dst, src); }

} // namespace

// kELM-only: ELM's BGC reads the biophysics instances in place
void GatherBgcInputs(const BgcInputs &in, const NaturalColumnData &col,
                     const NaturalPatchData &pat, const CellData &cell,
                     const BgcColumnData &bgcCol, double co2_ppmv) {
  const int nc = static_cast<int>(in.forc_t.extent(0));
  const int np = static_cast<int>(in.wtcol.extent(0));

  // --- Topology (B-13: natural indices, 0-based) ---
  Copy(in.col_pfirst, col.col_pfti);
  Copy(in.col_npatches, col.col_npfts);
  Copy(in.patch_column, pat.patch_column);
  Copy(in.itype, pat.patch_itype);
  Copy(in.wtcol, pat.wtcol);

  // --- Column state, same index and shape ---
  Copy(in.nlevbed, col.nlevbed);
  Copy(in.fsat, col.fsat);
  Copy(in.qflx_drain, col.qflx_drain);
  Copy(in.qflx_surf, col.qflx_surf);
  Copy(in.snow_depth, col.snowsoil.snow_depth);
  Copy(in.t_grnd, col.t_grnd);
  Copy(in.t_h2osfc, col.t_h2osfc);
  Copy(in.frac_h2osfc, col.frac_h2osfc);
  Copy(in.h2osfc, col.h2osfc);
  Copy(in.zwt, col.zwt);
  Copy(in.zwt_perched, col.zwt_perched);
  Copy(in.snl, col.snowsoil.snl);
  // Soil layers: thermal and snowsoil hold the master copies (the combined
  // NLEVTOT views are mirrors refreshed only on demand).
  Copy(in.t_soisno, col.thermal.t_soisno_soi);
  Copy(in.h2osoi_liq, col.snowsoil.h2osoi_liq_soi);
  Copy(in.h2osoi_ice, col.snowsoil.h2osoi_ice_soi);
  Copy(in.h2osoi_vol, col.h2osoi_vol);
  Copy(in.watsat, col.watsat);
  Copy(in.watfc, col.watfc);
  Copy(in.bsw, col.bsw);
  Copy(in.sucsat, col.sucsat);
  Copy(in.smp_l, col.smp);

  // --- The BGC biophysics state and statics (bgcColumn.biophys) ---
  const BgcBiophysColumn &bp = bgcCol.biophys;
  Copy(in.altmax, bp.altmax);
  Copy(in.altmax_lastyear, bp.altmax_lastyear);
  Copy(in.altmax_lastyear_indx, bp.altmax_lastyear_indx);
  Copy(in.prec60, bp.prec60d);
  Copy(in.bd, bp.bd);
  Copy(in.cellorg, bp.cellorg);
  Copy(in.isoilorder, bp.isoilorder);
  Copy(in.labp, bp.labp);
  Copy(in.secp, bp.secp);
  Copy(in.occp, bp.occp);
  Copy(in.prip, bp.prip);
  Copy(in.wttopounit, bp.wttopounit);

  // --- The methane model's state, read by decomposition and nitrification ---
  Copy(in.finundated, bgcCol.ch4.finundated);
  Copy(in.o2stress_unsat, bgcCol.ch4.unsat.o2stress);
  Copy(in.o2stress_sat, bgcCol.ch4.sat.o2stress);
  Copy(in.o2_decomp_depth_unsat, bgcCol.ch4.unsat.o2_decomp_depth);
  Copy(in.o2_decomp_depth_sat, bgcCol.ch4.sat.o2_decomp_depth);
  Copy(in.conc_o2_unsat, bgcCol.ch4.unsat.conc_o2);
  Copy(in.conc_o2_sat, bgcCol.ch4.sat.conc_o2);

  // --- Patch state, same index and shape ---
  Copy(in.frac_veg_nosno, pat.frac_veg_nosno);
  Copy(in.laisun, pat.laisun);
  Copy(in.laisha, pat.laisha);
  Copy(in.t_ref2m, pat.t_ref2m);
  Copy(in.t10, pat.t10);
  Copy(in.fsa, pat.fsa);
  Copy(in.eflx_lwrad_net, pat.eflx_lwrad_net);
  Copy(in.eflx_soil_grnd, pat.eflx_soil_grnd);
  Copy(in.rootfr, pat.rootfr);
  Copy(in.rootr, pat.rootr_patch);
  Copy(in.qflx_tran_veg, pat.qflx_tran_veg);
  Copy(in.forc_hgt_u_patch, pat.forc_hgt_u_patch);
  Copy(in.psnsun, pat.photoCN.psnsun);
  Copy(in.psnsha, pat.photoCN.psnsha);
  Copy(in.lmrsun, pat.photoCN.lmrsun);
  Copy(in.lmrsha, pat.photoCN.lmrsha);
  Copy(in.grnd_ch4_cond_patch, pat.ch4cond.grnd_ch4_cond);

  // --- Snow layers: kELM's slot s is ELM layer -s; BgcInputs slot k is ELM
  //     layer k-4 (ELM order), so slot k reads kELM slot ElmSnowSlot(k). ---
  {
    const auto t_src = col.snowsoil.t_soisno_sno, liq_src = col.snowsoil.h2osoi_liq_sno,
               ice_src = col.snowsoil.h2osoi_ice_sno, dz_src = col.snowsoil.dz_sno;
    const auto t_dst = in.t_soisno_sno_elm, liq_dst = in.h2osoi_liq_sno_elm, ice_dst = in.h2osoi_ice_sno_elm,
               dz_dst = in.dz_sno_elm;
    Kokkos::parallel_for("GatherBgcInputs:snow", nc, KOKKOS_LAMBDA(const int c) {
      for (int k = 0; k < NLEVSNO; ++k) {
        const int s = ElmSnowSlot(k);
        t_dst(c, k) = t_src(c, s);
        liq_dst(c, k) = liq_src(c, s);
        ice_dst(c, k) = ice_src(c, s);
        dz_dst(c, k) = dz_src(c, s);
      }
    });
  }

  // --- Cell forcing, by the column's gridcell, with ELM's import derivations ---
  {
    const auto gcell = col.col_gridcell;
    const auto tbot = cell.forc_t, qbot = cell.forc_q, pbot = cell.forc_pbot,
               ubot = cell.forc_u, vbot = cell.forc_v, lat = cell.lat_rad;
    const auto rain = cell.forc_rain, snow = cell.forc_snow;
    const auto o_t = in.forc_t, o_rh = in.forc_rh, o_wind = in.forc_wind,
               o_rain = in.forc_rain, o_snow = in.forc_snow, o_pbot = in.forc_pbot,
               o_po2 = in.forc_po2, o_pco2 = in.forc_pco2, o_lat = in.lat,
               o_latdeg = in.latdeg;
    Kokkos::parallel_for("GatherBgcInputs:forcing", nc, KOKKOS_LAMBDA(const int c) {
      const int g = gcell(c);
      const double t = tbot(g), p = pbot(g);
      o_t(c) = t;
      o_rh(c) = ForcingRelativeHumidity(t, qbot(g), p);
      // ELM adds ugust only with atm_gustiness, which kELM does not support.
      o_wind(c) = Kokkos::sqrt(ubot(g) * ubot(g) + vbot(g) * vbot(g));
      o_rain(c) = rain(g);
      o_snow(c) = snow(g);
      o_pbot(c) = p;
      o_po2(c) = O2_MOLAR_CONST * p;
      o_pco2(c) = co2_ppmv * 1.e-6 * p;
      o_lat(c) = lat(g);
      o_latdeg(c) = lat(g) * 180.0 / RPI;
    });
  }

  // --- Patch values ELM keeps per gridcell or topounit, by the patch's column ---
  {
    const auto pcol = pat.patch_column;
    const auto dayl = bp.dayl, prev_dayl = bp.prev_dayl, prec10d = bp.prec10d;
    const auto o_dayl = in.dayl, o_prev = in.prev_dayl, o_prec10 = in.prec10;
    Kokkos::parallel_for("GatherBgcInputs:patch", np, KOKKOS_LAMBDA(const int p) {
      const int c = pcol(p);
      o_dayl(p) = dayl(c);
      o_prev(p) = prev_dayl(c);
      o_prec10(p) = prec10d(c);
    });
  }
  Kokkos::fence();
}

} // namespace KELM
