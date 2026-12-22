#ifndef KELM_NITROGEN_DYNAMICS_IMPL_H
#define KELM_NITROGEN_DYNAMICS_IMPL_H

/// @file NitrogenDynamicsImpl.h
/// Nitrogen deposition and free-living fixation (ELM NitrogenDynamicsMod) (kELM BGC plan, B4 group (a)). Scalar
/// KOKKOS_INLINE_FUNCTIONs on ELM's own inputs, graded by test_bgc_val
/// (boundaries bgc_s0 -> bgc_s1); and NitrogenLeaching, which
/// EcosystemDynLeaching calls (group (h), bgc_s10 -> bgc_s11).

#include "data_types/BgcColumnData.h"
#include "main/Constants.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Nitrogen deposition onto one column (every column, not only soil).
// ELM: NitrogenDynamicsMod :: NitrogenDeposition
KOKKOS_INLINE_FUNCTION
double NitrogenDepositionColumn(double forc_ndep) { return forc_ndep; }

/// Free-living N fixation of one soil column, from annual NPP (Cleveland et
/// al. 1999). nfix_timeconst in (0, 500) selects the lagged-NPP form, which
/// is 0 until lag_npp is first set (spval); otherwise annsum_npp is used.
/// ELM's evapotranspiration form (do_et_bnf) is hard-wired off.
// ELM: NitrogenDynamicsMod :: NitrogenFixation
KOKKOS_INLINE_FUNCTION
double NitrogenFixationColumn(double nfix_timeconst, double dayspyr, double lag_npp,
                              double annsum_npp) {
  constexpr double test_mult = 1.0;
  double t;
  if (nfix_timeconst > 0.0 && nfix_timeconst < 500.0) {
    if (lag_npp != SPVAL) {
      t = test_mult * (1.8 * (1.0 - Kokkos::exp(-0.003 * lag_npp * (SECSPDAY * dayspyr)))) /
          (SECSPDAY * dayspyr);
      return Kokkos::fmax(0.0, t);
    }
    return 0.0;
  }
  t = test_mult * (1.8 * (1.0 - Kokkos::exp(-0.003 * annsum_npp))) / (SECSPDAY * dayspyr);
  return Kokkos::fmax(0.0, t);
}

/// N fixed by one live soybean patch (EPICPHASE), 0 for any other. ELM calls
/// it before TotalNPDemand and Allocation2, so plant_ndemand and fpg are the
/// previous step's. The itype test is nsoybean alone: ELM's irrigated
/// soybean fixes nothing.
// ELM: NitrogenDynamicsMod :: CNSoyfix (one patch)
KOKKOS_INLINE_FUNCTION
double CNSoyfixPatch(bool live_soybean, double fpg, double plant_ndemand, double wf, double sminn, double hui,
                     double gddmaturity) {
  if (!live_soybean || !(fpg < 1.0)) return 0.0;
  const double soy_ndemand = plant_ndemand - plant_ndemand * fpg;
  const double fxw = wf / 0.85;
  double fxn;
  if (sminn > 30.0)
    fxn = 0.0;
  else if (sminn > 10.0)
    fxn = 1.5 - .005 * (sminn * 10.0);
  else
    fxn = 1.0;
  const double GDDfrac = hui / gddmaturity;
  double fxg;
  if (GDDfrac <= 0.15)
    fxg = 0.0;
  else if (GDDfrac <= 0.30)
    fxg = 6.67 * GDDfrac - 1.0;
  else if (GDDfrac <= 0.55)
    fxg = 1.0;
  else if (GDDfrac <= 0.75)
    fxg = 3.75 - 5.0 * GDDfrac;
  else
    fxg = 0.0;
  double fxr = Kokkos::fmin(Kokkos::fmin(1.0, fxw), fxn) * fxg;
  fxr = Kokkos::fmax(0.0, fxr);
  return Kokkos::fmin(fxr * soy_ndemand, soy_ndemand);
}

/// use_vertsoilc: NO3 leaches from each layer in proportion to its share
/// of the column's liquid water, and runs off from the layers above
/// depth_runoff_Nloss. zisoi(j) is ELM's zisoi(j) (index 0 is the surface);
/// layer j (0-based) spans zisoi(j)..zisoi(j+1). col_pp%dz on a soil column
/// is dzsoi, which is dzsoi_decomp.
// ELM: NitrogenDynamicsMod :: NitrogenLeaching (one column)
KOKKOS_INLINE_FUNCTION
void NitrogenLeachingColumn(int c, int nlevdecomp, int nlevbed, double sf_no3, const Array1DReal &zisoi,
                            const Array1DReal &dz, const Array2DReal &h2osoi_liq, double qflx_drain,
                            double qflx_surf, double dt, const ColNitrogenState &ns, const ColNitrogenFlux &nf) {
  // ELM: depth_runoff_Nloss = 0.05, a default-real literal
  const double depth_runoff_Nloss = static_cast<double>(0.05f);
  double surface_water = 0.0;
  for (int j = 0; j < nlevbed; ++j) {
    if (zisoi(j + 1) <= depth_runoff_Nloss)
      surface_water = surface_water + h2osoi_liq(c, j);
    else if (zisoi(j) < depth_runoff_Nloss)
      surface_water = surface_water + h2osoi_liq(c, j) * ((depth_runoff_Nloss - zisoi(j)) / dz(j));
  }
  double tot_water = 0.0;
  for (int j = 0; j < nlevbed; ++j) tot_water = tot_water + h2osoi_liq(c, j);
  for (int j = 0; j < nlevdecomp; ++j) {
    const double no3 = ns.smin_no3_vr(c, j);
    double disn_conc = 0.0;
    if (h2osoi_liq(c, j) > 0.0) disn_conc = (sf_no3 * no3 * dz(j)) / h2osoi_liq(c, j);
    double leached = disn_conc * qflx_drain * h2osoi_liq(c, j) / (tot_water * dz(j));
    leached = Kokkos::fmin(leached, no3 / dt);
    leached = Kokkos::fmax(leached, 0.0);
    double runoff = 0.0;
    if (zisoi(j + 1) <= depth_runoff_Nloss)
      runoff = disn_conc * qflx_surf * h2osoi_liq(c, j) / (surface_water * dz(j));
    else if (zisoi(j) < depth_runoff_Nloss)
      runoff = disn_conc * qflx_surf * h2osoi_liq(c, j) * ((depth_runoff_Nloss - zisoi(j)) / dz(j)) /
               (surface_water * (depth_runoff_Nloss - zisoi(j)));
    runoff = Kokkos::fmin(runoff, no3 / dt - leached);
    nf.smin_no3_runoff_vr(c, j) = Kokkos::fmax(runoff, 0.0);
    leached = Kokkos::fmin(leached, (sf_no3 * no3) / dt);
    nf.smin_no3_leached_vr(c, j) = Kokkos::fmax(leached, 0.0);
  }
}

}  // namespace KELM

#endif
