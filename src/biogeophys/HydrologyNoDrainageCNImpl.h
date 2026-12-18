#ifndef KELM_HYDROLOGY_NO_DRAINAGE_CN_IMPL_H
#define KELM_HYDROLOGY_NO_DRAINAGE_CN_IMPL_H

/// @file HydrologyNoDrainageCNImpl.h
/// The soil diagnostics ELM's HydrologyNoDrainage computes at its end for
/// the BGC model (B7a): the 0-17 cm mean soil temperature (FireArea), the
/// soil water potential (decomposition, phenology) and the near-surface
/// wetness factors wf (0-5 cm) and wf2 (0-17 cm; FireArea).
///
/// ELM: HydrologyNoDrainageMod :: HydrologyNoDrainage, the tsoi17 sums and
///      the `use_cn .or. use_fates` blocks after the h2osoi_vol update
/// kELM-only: one column function for those blocks; SP never calls it.
///
/// Level j-1 is ELM soil level j; zi(c, j) is ELM's zi(c, j), so zi(c, 0)
/// is the surface. Soil properties are on all NLEVGRND levels, as ELM's
/// soilstate_vars hold them (kELM's natural containers keep NLEVSOI).

#include "main/Constants.h"
#include "utils/DataTypes.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// One column's inputs and outputs (views indexed by column).
struct HydrologyNoDrainageCNData {
  Array2DReal t_soisno;    // ELM: col_es%t_soisno, soil levels [K] (nc, NLEVGRND)
  Array2DReal dz;          // ELM: col_pp%dz, soil levels [m] (nc, NLEVGRND)
  Array2DReal zi;          // ELM: col_pp%zi(0:nlevgrnd) [m] (nc, NLEVGRND+1)
  Array2DReal zc;          // ELM: col_pp%z, soil levels [m] (nc, NLEVGRND)
  Array2DReal h2osoi_liq;  // ELM: col_ws%h2osoi_liq, soil levels [kg/m2] (nc, NLEVGRND)
  Array2DReal h2osoi_vol;  // ELM: col_ws%h2osoi_vol [m3/m3] (nc, NLEVGRND)
  Array2DReal watsat;      // ELM: soilstate_vars%watsat_col (nc, NLEVGRND)
  Array2DReal sucsat;      // ELM: soilstate_vars%sucsat_col [mm] (nc, NLEVGRND)
  Array2DReal bsw;         // ELM: soilstate_vars%bsw_col (nc, NLEVGRND)
  Array1DI4 nlevbed;         // ELM: col_pp%nlevbed
  Array1DReal t_soi17cm;          // ELM: col_es%t_soi17cm [K]
  Array2DReal soilpsi;           // ELM: soilstate_vars%soilpsi_col [MPa] (nc, NLEVGRND)
  Array1DReal wf;                 // ELM: col_ws%wf
  Array1DReal wf2;                // ELM: col_ws%wf2
};

// ELM: HydrologyNoDrainageMod :: HydrologyNoDrainage (tsoi17, soilpsi, wf, wf2)
KOKKOS_INLINE_FUNCTION
void HydrologyNoDrainageCNColumn(const int c, const HydrologyNoDrainageCNData &d) {
  constexpr double DENH2O = 1000.0;  // ELM: elm_varcon denh2o [kg/m3]

  // tsoi17: the layer-thickness-weighted mean over 0-0.17 m, nlevbed levels.
  double tsoi17 = 0.0;
  for (int j = 1; j <= d.nlevbed(c); ++j) {
    const double zij = d.zi(c, j), zim1 = d.zi(c, j - 1), dzj = d.dz(c, j - 1);
    if (zij <= 0.17) {
      tsoi17 += d.t_soisno(c, j - 1) * dzj;
    } else if (zij > 0.17 && zim1 < 0.17) {
      const double fracl = (0.17 - zim1) / dzj;
      tsoi17 += d.t_soisno(c, j - 1) * dzj * fracl;
    }
  }
  d.t_soi17cm(c) = tsoi17 / 0.17;

  // Soil water potential [MPa], clamped to [-15, 0].
  for (int j = 0; j < NLEVGRND; ++j) {
    if (d.h2osoi_liq(c, j) > 0.0) {
      const double vwc = d.h2osoi_liq(c, j) / (d.dz(c, j) * DENH2O);
      const double fsattmp = Kokkos::fmax(vwc / d.watsat(c, j), 0.001);
      const double psi = d.sucsat(c, j) * (-9.8e-6) * Kokkos::pow(fsattmp, -d.bsw(c, j));
      d.soilpsi(c, j) = Kokkos::fmin(Kokkos::fmax(psi, -15.0), 0.0);
    } else {
      d.soilpsi(c, j) = -15.0;
    }
  }

  // Wetness over 0-0.05 m (wf), then 0-0.17 m (wf2). ELM does not reset its
  // sums between the two, so wf2's include wf's layers twice; kept as ELM.
  auto watdry = [&](int j) {
    return d.watsat(c, j) * Kokkos::pow(316230.0 / d.sucsat(c, j), -1.0 / d.bsw(c, j));
  };
  double rwat = 0.0, swat = 0.0, rz = 0.0;
  auto accumulate = [&](double depth) {
    for (int j = 0; j < NLEVGRND; ++j) {
      if (d.zc(c, j) + 0.5 * d.dz(c, j) <= depth) {
        const double wd = watdry(j);
        rwat += (d.h2osoi_vol(c, j) - wd) * d.dz(c, j);
        swat += (d.watsat(c, j) - wd) * d.dz(c, j);
        rz += d.dz(c, j);
      }
    }
    double tsw, stsw;
    if (rz != 0.0) {
      tsw = rwat / rz;
      stsw = swat / rz;
    } else {
      const double wd = watdry(0);
      tsw = d.h2osoi_vol(c, 0) - wd;
      stsw = d.watsat(c, 0) - wd;
    }
    return tsw / stsw;
  };
  d.wf(c) = accumulate(0.05);
  d.wf2(c) = accumulate(0.17);
}

} // namespace KELM

#endif // KELM_HYDROLOGY_NO_DRAINAGE_CN_IMPL_H
