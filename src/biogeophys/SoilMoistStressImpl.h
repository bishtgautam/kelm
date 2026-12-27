/// @file SoilMoistStressImpl.h
/// Root water stress: ELM SoilMoistStressMod calc_root_moist_stress_clm45default.
///
/// Ported from kelmRootKernelMod.F90, which this replaces. That Fortran
/// kernel is bit-identical to ELM over 30 timesteps (tools/root_stress_replay),
/// so it is the reference this was written against.
///
/// Per layer, where there is liquid water and the soil is not too cold:
///   eff_porosity = max(0.01, watsat - h2osoi_ice/(dz*denice))
///   liqvol       = h2osoi_liq/(dz*denh2o)          -- NOT capped, per ELM
///   s_node       = max(liqvol/eff_porosity, 0.01)
///   smp_node     = max(smpsc, -sucsat*s_node^(-bsw))
///   rresis       = min((eff_porosity/watsat)*(smp_node-smpsc)/(smpso-smpsc), 1)
///   rootr        = rootfr*rresis,  btran = sum(max(rootr,0))
/// then rootr is normalised by btran so the layers partition the uptake.
///
/// BGC mode (btran2 allocated, B7a): ELM's second stress index from the
/// total water content, over the same layers (FireArea reads it):
///   smp_node_lf = max(smpsc, -sucsat*(h2osoi_vol/watsat)^(-bsw))
///   btran2      = sum(rootfr*min((smp_node_lf-smpsc)/(smpso-smpsc), 1))
/// CanopyFluxes resets it to btran0 (0) on the patches it runs; a patch
/// outside that filter (bare, or no exposed leaves) keeps its old value, as
/// in ELM.
///
/// Under plant hydraulics btran is the canopy solve's output: here ELM leaves
/// it at 0, which also zeroes rootr, and still computes btran2.
#ifndef KELM_SOIL_MOIST_STRESS_IMPL_H
#define KELM_SOIL_MOIST_STRESS_IMPL_H

#include "main/Constants.h"
#include "biogeophys/SoilMoistStressData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

// ELM: SoilMoistStressMod :: calc_root_moist_stress (clm45default branch)
inline void CalcRootMoistStress(const RootStressData &d) {
  const double tcold = TFRZ + d.tc_stress;
  const double btran0 = d.btran0;
  const bool cn = d.btran2.data() != nullptr;  // BGC mode
  const bool phs = d.hydrstress;

  Kokkos::parallel_for(
      "RootStress", d.numPatches, KOKKOS_LAMBDA(const int p) {
        d.btran(p) = 0.0;
        for (int j = 0; j < NLEVGRND; ++j) d.rootr(p, j) = 0.0;

        // Bare ground transpires nothing.
        if (d.patch_itype(p) == 0) return;

        // Nor does a patch with no exposed leaf area. ELM calls
        // calc_root_moist_stress only for its vegetated filter, so leafless
        // patches keep the btran = 0 that CanopyFluxes set; kELM ran the
        // kernel for every patch and produced btran = 0.886 where ELM had 0
        // (G7).
        if (d.frac_veg_nosno(p) == 0) return;

        const int c = d.patch_column(p);
        const int nlb = (d.nlevbed(c) < NLEVGRND) ? d.nlevbed(c) : NLEVGRND;
        const double smpsc = d.smpsc(p);
        const double smpso = d.smpso(p);

        double btran = 0.0, btran2 = btran0;
        for (int j = 0; j < nlb; ++j) {
          // ELM floors eff_porosity at 0.01 (HydrologyNoDrainageMod, where the
          // array the stress calc reads is set) rather than skipping the layer.
          const double eff_por = Kokkos::fmax(
              0.01, d.watsat(c, j) - d.h2osoi_ice(c, j) / (d.dz(c, j) * DENICE));

          // ELM does NOT cap the liquid volume at the effective porosity.
          const double liqvol = d.h2osoi_liq(c, j) / (d.dz(c, j) * DENH2O);

          // t_soisno is the NLEVTOT array: soil layer j sits at j + NLEVSNO.
          if (liqvol <= 0.0 || d.t_soisno(c, j + NLEVSNO) <= tcold) continue;

          const double s_node = Kokkos::fmax(liqvol / eff_por, 0.01);
          const double smp_node = Kokkos::fmax(
              smpsc, -d.sucsat(c, j) * Kokkos::pow(s_node, -d.bsw(c, j)));

          const double rresis = Kokkos::fmin(
              (eff_por / d.watsat(c, j)) * (smp_node - smpsc) / (smpso - smpsc),
              1.0);

          d.rootr(p, j) = d.rootfr(p, j) * rresis;
          if (!phs) btran += Kokkos::fmax(d.rootr(p, j), 0.0);

          if (cn) {
            // ELM: SoilMoistStressMod :: calc_root_moist_stress_clm45default (btran2)
            const double s_lf = d.h2osoi_vol(c, j) / d.watsat(c, j);
            const double smp_lf = Kokkos::fmax(
                smpsc, -d.sucsat(c, j) * Kokkos::pow(s_lf, -d.bsw(c, j)));
            btran2 += d.rootfr(p, j) * Kokkos::fmin((smp_lf - smpsc) / (smpso - smpsc), 1.0);
          }
        }
        d.btran(p) = btran;
        if (cn) d.btran2(p) = btran2;

        // Normalise so the layers partition the uptake rather than scale it.
        if (btran > btran0) {
          for (int j = 0; j < NLEVGRND; ++j) d.rootr(p, j) /= btran;
        } else {
          for (int j = 0; j < NLEVGRND; ++j) d.rootr(p, j) = 0.0;
        }
      });
  Kokkos::fence();
}

} // namespace KELM

#endif // KELM_SOIL_MOIST_STRESS_IMPL_H
