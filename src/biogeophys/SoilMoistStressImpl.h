/// @file SoilMoistStressImpl.h
/// Root water stress: ELM SoilMoistStressMod calc_root_moist_stress_clm45default.
///
/// Ported from elmxxRootKernelMod.F90, which this replaces. That Fortran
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
#ifndef ELMXX_SOIL_MOIST_STRESS_IMPL_H
#define ELMXX_SOIL_MOIST_STRESS_IMPL_H

#include "main/Constants.h"
#include "biogeophys/SoilMoistStressData.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

// ELM: SoilMoistStressMod :: calc_root_moist_stress (clm45default branch)
inline void CalcRootMoistStress(const RootStressData &d) {
  const double tcold = TFRZ + d.tc_stress;
  const double btran0 = d.btran0;

  Kokkos::parallel_for(
      "RootStress", d.numPatches, KOKKOS_LAMBDA(const int p) {
        d.btran(p) = 0.0;
        for (int j = 0; j < NLEVGRND; ++j) d.rootr(p, j) = 0.0;

        // Bare ground transpires nothing.
        if (d.patch_itype(p) == 0) return;

        // Nor does a patch with no exposed leaf area. ELM calls
        // calc_root_moist_stress only for its vegetated filter, so leafless
        // patches keep the btran = 0 that CanopyFluxes set; ELMxx ran the
        // kernel for every patch and produced btran = 0.886 where ELM had 0
        // (G7).
        if (d.frac_veg_nosno(p) == 0) return;

        const int c = d.patch_column(p);
        const int nlb = (d.nlevbed(c) < NLEVGRND) ? d.nlevbed(c) : NLEVGRND;
        const double smpsc = d.smpsc(p);
        const double smpso = d.smpso(p);

        double btran = 0.0;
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
          btran += Kokkos::fmax(d.rootr(p, j), 0.0);
        }
        d.btran(p) = btran;

        // Normalise so the layers partition the uptake rather than scale it.
        if (btran > btran0) {
          for (int j = 0; j < NLEVGRND; ++j) d.rootr(p, j) /= btran;
        } else {
          for (int j = 0; j < NLEVGRND; ++j) d.rootr(p, j) = 0.0;
        }
      });
  Kokkos::fence();
}

} // namespace ELMXX

#endif // ELMXX_SOIL_MOIST_STRESS_IMPL_H
