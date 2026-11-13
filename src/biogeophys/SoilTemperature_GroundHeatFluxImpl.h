/// @file SoilTemperature_GroundHeatFluxImpl.h
/// Ground surface energy balance: ELM SoilTemperatureMod
/// ComputeGroundHeatFluxAndDeriv, non-urban branch.
///
/// Ported from kelmGroundHeatFluxKernelMod.F90, which this replaces. That
/// Fortran kernel replays against ELM at 5.7e-14 W/m² on brazil and 1.4e-13
/// with snow (tools/validate_ground_heat_flux.py), so it is the reference.
///
/// Per patch, weighted onto its column:
///   dle       = 4*emg*sb*t_grnd^3
///   le_soil   = emg*sb*t_soisno(soil 1)^4
///   le_snow   = emg*sb*t_soisno(top active)^4
///   le_h2osfc = emg*sb*t_h2osfc^4
///   lw_in     = (1-frac_veg_nosno)*emg*forc_lwrad
///   gnet_x    = sabg_x + dlrad + lw_in - le_x - (eflx_sh_x + qflx_ev_x*htvp)
///   dhsdT    += (-cgrnd - dle)*wtcol
///
/// The loop is over COLUMNS, walking each column's patches via pfti/npfts, so
/// the patch-to-column reduction needs no atomics.
#ifndef KELM_SOIL_TEMPERATURE_GROUND_HEAT_FLUX_IMPL_H
#define KELM_SOIL_TEMPERATURE_GROUND_HEAT_FLUX_IMPL_H

#include "main/Constants.h"
#include "main/SnowIndexing.h"
#include "biogeophys/SoilTemperature_GroundHeatFluxData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

// ELM: SoilTemperatureMod :: ComputeGroundHeatFluxAndDeriv
inline void ComputeGroundHeatFluxAndDeriv(const GroundHeatFluxData &d) {
  const double sb = d.sb;

  Kokkos::parallel_for(
      "GroundHeatFlux", d.numCols, KOKKOS_LAMBDA(const int c) {
        d.hs_soil(c) = 0.0;
        d.hs_top_snow(c) = 0.0;
        d.hs_h2osfc(c) = 0.0;
        d.dhsdT(c) = 0.0;
        for (int j = 0; j < NLEVTOT; ++j) d.sabg_lyr_col(c, j) = 0.0;

        // sabg_lyr_col is ELM-ordered over NLEVTOT: ELM layer j lives in slot
        // NLEVSNO + j, so soil layer 1 is NLEVSNO and the top ACTIVE snow
        // layer, ELM's snl+1, is NLEVSNO + snl.
        const int j_soil1 = NLEVSNO;
        const int lyr_top = NLEVSNO + d.snl(c);

        // The SAME physical layer, indexed for the PATCH array. naturalPatch
        // .sabg_lyr is H7 (slot 0 soil-adjacent, slot |snl|-1 the top, slot
        // NLEVSNO the soil surface); lyr_top above is the ELM-ordered index and
        // is correct only for the NLEVTOT views in this kernel, such as
        // t_soisno. ELM's sabg_lyr(p, snl+1) is H7 slot -snl-1. With no snow
        // ELM's lyr_top is 1, the soil surface, which is H7 slot NLEVSNO.
        const int p_lyr_top = (d.snl(c) < 0) ? (-d.snl(c) - 1) : NLEVSNO;

        const double emg = d.emg(c);
        double dle = 4.0 * emg * sb * d.t_grnd(c) * d.t_grnd(c) * d.t_grnd(c);
        const double ts = d.t_soisno(c, j_soil1);
        const double tn = d.t_soisno(c, lyr_top);
        const double th = d.t_h2osfc(c);
        double le_soil   = emg * sb * ts * ts * ts * ts;
        double le_snow   = emg * sb * tn * tn * tn * tn;
        double le_h2osfc = emg * sb * th * th * th * th;
        if (d.use_finetop) {
          // ELM: SoilTemperatureMod :: ComputeGroundHeatFluxAndDeriv
          //      (use_finetop_rad, non-urban)
          const double cs = d.cos_slope(c);
          dle       = dle / cs;
          le_snow   = le_snow / cs;
          le_soil   = le_soil / cs;
          le_h2osfc = le_h2osfc / cs;
        }

        const int np = d.npfts(c);
        const int p0 = d.pfti(c);
        for (int pi = 0; pi < np; ++pi) {
          const int p = p0 + pi;
          if (!d.patch_active(p)) continue;
          const double w = d.wtcol(p);
          const double fvn = static_cast<double>(d.frac_veg_nosno(p));
          const double lw_in = (1.0 - fvn) * emg * d.forc_lwrad(c);
          const double htvp = d.htvp(c);

          // Save sabg for the balance check, recomposed with the
          // frac_sno_eff in force *now* -- ELM computes this here, in
          // ComputeGroundHeatFluxAndDeriv (SoilTemperatureMod.F90:1847),
          // precisely because frac_sno may be set to zero later in the step.
          d.sabg_chk(p) = d.frac_sno_eff(c) * d.sabg_snow(p) +
                          (1.0 - d.frac_sno_eff(c)) * d.sabg_soil(p);

          const double gnet_soil = d.sabg_soil(p) + d.dlrad(p) + lw_in - le_soil
                                 - (d.eflx_sh_soil(p) + d.qflx_ev_soil(p) * htvp);
          const double gnet_h2osfc = d.sabg_soil(p) + d.dlrad(p) + lw_in - le_h2osfc
                                   - (d.eflx_sh_h2osfc(p) + d.qflx_ev_h2osfc(p) * htvp);
          const double gnet_snow = d.sabg_lyr(p, p_lyr_top) + d.dlrad(p) + lw_in - le_snow
                                 - (d.eflx_sh_snow(p) + d.qflx_ev_snow(p) * htvp);

          d.hs_soil(c)     += gnet_soil   * w;
          d.hs_h2osfc(c)   += gnet_h2osfc * w;
          d.hs_top_snow(c) += gnet_snow   * w;
          d.dhsdT(c)       += (-d.cgrnd(p) - dle) * w;

          // sabg_lyr crosses the H7 -> _p1 boundary here, and until 2026-09-03
          // it did not reflect. SurfaceRadiation writes naturalPatch.sabg_lyr
          // in H7 order -- slot 0 the SOIL-ADJACENT snow layer, slot |snl|-1
          // the top, slot NLEVSNO the soil surface -- while SoilTemperature
          // reads sabg_lyr_col in the _p1 layout, where the top snow layer is
          // NLEVSNO+snl and soil layer 1 is NLEVSNO+1. Copying j to j put the
          // 75% share that belongs in the top snow layer three slots down,
          // skipped the bottom H7 slot entirely, and picked up an inactive one.
          //
          // The symptom was a snowpack heated from the inside: on 1x1_glc the
          // interior snow layers reached 273.15 K in late January and melted
          // while the top layer, which should have absorbed most of the solar,
          // tracked ELM to a few tenths of a kelvin. ELM's own pack carries
          // zero liquid until April (G25).
          //
          // 1x1_brazil never sees it: snl == 0 there in every step, so the
          // snow loop is empty and SoilTemperature reads sabg_lyr only on the
          // snow-bearing branches.
          const int nsnow = -d.snl(c);
          for (int s = 0; s < nsnow; ++s)
            d.sabg_lyr_col(c, ElmSnowSlot(s)) += d.sabg_lyr(p, s) * w;
          // ...and the soil-surface share goes to FIRST_SOIL, past the SSW
          // node. Note this kernel's OTHER arrays (t_soisno above) are
          // ELM-ordered over NLEVTOT, where soil layer 1 is NLEVSNO;
          // sabg_lyr_col is the one output written for a _p1 consumer, and
          // writing it at NLEVSNO put the soil share in ELM's soil layer 2.
          d.sabg_lyr_col(c, NLEVSNO + 1) += d.sabg_lyr(p, NLEVSNO) * w;
        }
      });
  Kokkos::fence();
}

/// The rest of what the host used to push before SoilTemperature:
///   t_ssbef        — the pre-solve temperature SoilFluxes differences against
///   qflx_top_soil  — water arriving at the soil surface
///   qflx_tran_veg_col — patch-to-column transpiration, RootWaterUpdate's driver
///
/// All three are pure device work; they crossed only because the surrounding
/// ground-heat-flux calculation lived on the host.
// kELM-only: device-side terms needed before SoilTemperature (t_ssbef, qflx_top_soil, qflx_tran_veg_col)
inline void ComputePreSoilTemperature(const GroundHeatFluxData &d) {
  Kokkos::parallel_for(
      "PreSoilTemperature", d.numCols, KOKKOS_LAMBDA(const int c) {
        for (int j = 0; j < NLEVTOT; ++j)
          d.t_ssbef(c, j) = d.t_soisno(c, j);

        // ELM: qflx_top_soil = qflx_rain_grnd + qflx_snomelt. There is no
        // SnowHydrology melt term here yet, matching the Fortran this replaces.
        d.qflx_top_soil(c) = d.qflx_rain_grnd(c);

        double tran = 0.0;
        const int np = d.npfts(c);
        const int p0 = d.pfti(c);
        for (int pi = 0; pi < np; ++pi) {
          const int p = p0 + pi;
          if (!d.patch_active(p)) continue;
          tran += d.qflx_tran_veg(p) * d.wtcol(p);
        }
        d.qflx_tran_veg_col(c) = tran;
      });
  Kokkos::fence();
}

} // namespace KELM

#endif // KELM_SOIL_TEMPERATURE_GROUND_HEAT_FLUX_IMPL_H
