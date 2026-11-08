/// @file SatellitePhenologyImpl.h
/// Satellite phenology: interpolate the monthly LAI/SAI/height fields in time.
///
/// Ported from elmxx_update_phenology. The monthly fields come from the surface
/// dataset and are pushed ONCE; only the calendar scalars cross per step, so
/// this replaces a per-step push of interpolated leaf area with a per-step
/// kernel launch over resident data.
///
/// ELM zeroes exposed area below 0.05 rather than carrying a sliver of canopy,
/// and frac_veg_nosno is decided on the zeroed values -- both are done here so
/// the host no longer derives them.
///
/// Snow burial is applied before that cutoff, as ELM does.
#ifndef ELMXX_SATELLITE_PHENOLOGY_IMPL_H
#define ELMXX_SATELLITE_PHENOLOGY_IMPL_H

#include "main/Constants.h"
#include "biogeochem/SatellitePhenologyData.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

// ELM: SatellitePhenologyMod :: SatellitePhenology
inline void SatellitePhenology(const PhenologyData &d) {
  const int m1 = d.first_month;      // 0-based
  const int m2 = d.second_month;
  const double w1 = d.wt_first;
  const double w2 = d.wt_second;
  const bool store_total = (d.tlai.data() != nullptr && d.tsai.data() != nullptr);

  Kokkos::parallel_for(
      "Phenology", d.numPatches, KOKKOS_LAMBDA(const int p) {
        if (!d.phen_active(p)) {
          d.elai(p) = 0.0; d.esai(p) = 0.0;
          if (store_total) { d.tlai(p) = 0.0; d.tsai(p) = 0.0; }
          d.htop(p) = 0.0;
          d.frac_veg_nosno(p) = 0;
          return;
        }
        // Interpolated TLAI/TSAI -- "no burying by snow", in ELM's words.
        const double tlai = w1 * d.monthly_lai(p, m1) + w2 * d.monthly_lai(p, m2);
        const double tsai = w1 * d.monthly_sai(p, m1) + w2 * d.monthly_sai(p, m2);
        const double ht = w1 * d.monthly_htop(p, m1) + w2 * d.monthly_htop(p, m2);
        const double hb = w1 * d.monthly_hbot(p, m1) + w2 * d.monthly_hbot(p, m2);
        if (store_total) { d.tlai(p) = tlai; d.tsai(p) = tsai; }

        // ── Snow burial (SatellitePhenologyMod.F90:374-390) ──────────────
        //
        // This was missing entirely: the kernel wrote the raw interpolated
        // TLAI as ELAI. On 1x1_brazil fb is identically 1 and the term is the
        // identity, so nothing saw it. On 1x1_glc it is the whole story for
        // short vegetation -- 0.2 m of snow buries grasses completely, and
        // March carries 0.34 m, so ELM zeroes PFTs 12/13/15 while ELMxx
        // carried a full canopy on 12% of the gridcell.
        //
        // Two branches, on the woody lifeform flag: the geometric one for
        // trees and shrubs (woody >= 1), and Wang & Zeng (2007)'s fixed 0.2 m
        // for everything else.
        const int c = d.patch_column(p);
        const double snow_depth = d.snow_depth(c);
        const double frac_sno = d.frac_sno(c);
        double fb;
        if (d.woody(p) >= 1.0) {
          const double ol = Kokkos::fmin(Kokkos::fmax(snow_depth - hb, 0.0), ht - hb);
          fb = 1.0 - ol / Kokkos::fmax(1.0e-6, ht - hb);
        } else {
          fb = 1.0 - Kokkos::fmax(Kokkos::fmin(snow_depth, 0.2), 0.0) / 0.2;
        }

        // Area-weight by snow-covered fraction, then zero the slivers. The
        // ORDER matters: ELM applies the 0.05 cutoff to the BURIED value, so a
        // canopy burial drives below 0.05 goes to zero outright.
        double lai = Kokkos::fmax(tlai * (1.0 - frac_sno) + tlai * fb * frac_sno, 0.0);
        double sai = Kokkos::fmax(tsai * (1.0 - frac_sno) + tsai * fb * frac_sno, 0.0);
        if (lai < 0.05) lai = 0.0;
        if (sai < 0.05) sai = 0.0;

        d.elai(p) = lai;
        d.esai(p) = sai;
        d.htop(p) = ht;
        d.frac_veg_nosno(p) = (lai + sai >= 0.05) ? 1 : 0;
      });
  Kokkos::fence();
}

} // namespace ELMXX

#endif // ELMXX_SATELLITE_PHENOLOGY_IMPL_H
