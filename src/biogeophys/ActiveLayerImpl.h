/// @file ActiveLayerImpl.h
/// Active layer thickness: ELM ActiveLayerMod :: alt_calc (B7a).
///
/// Per soil column, at the top of the step (elm_driver, before the
/// biophysics), on the soil temperature the previous step left:
///   - at the first step of 1 January (north, lat > 0) or 1 July (south,
///     lat <= 0) the year's maximum rolls into altmax_lastyear and resets;
///   - alt is the depth of the deepest thawed node: zsoi(nlevgrnd) when the
///     bottom layer is thawed, else interpolated to TFRZ between the
///     deepest thawed layer k_frz above nlevgrnd (ELM scans
///     upward from nlevgrnd-1 and keeps the first thawed layer it meets)
///     and the one below; 0 when nothing above is thawed;
///   - altmax tracks alt; altmax_ever does too in normal mode, and is held
///     at 0 during spinup (spinup_state != 0), as ELM does.
/// Indices are ELM's 1-based layer numbers (0 = none): the BGC kernels read
/// altmax_lastyear_indx as a layer count.
///
/// Not ported: the polygonal tundra branch (use_polygonal_tundra, off by
/// default) and altmax_1989, which only it reads.
#ifndef KELM_ACTIVE_LAYER_IMPL_H
#define KELM_ACTIVE_LAYER_IMPL_H

#include "main/Constants.h"
#include "utils/DataTypes.h"

#include <Kokkos_Core.hpp>

namespace KELM {

struct AltCalcData {
  int spinup_state = 0;       ///< ELM: spinup_state (0 normal, else AD)
  bool reset_north = false;   ///< first step of 1 January: roll altmax where lat > 0
  bool reset_south = false;   ///< first step of 1 July: roll altmax where lat <= 0

  Array2DReal t_soisno;       ///< ELM: col_es%t_soisno, soil layers only (C, NLEVGRND) [K]
  Array1DReal zsoi;           ///< ELM: elm_varcon zsoi (NLEVGRND) [m]
  Array1DReal lat;            ///< ELM: grc_pp%lat of the column's gridcell [rad]

  Array1DReal alt;                    ///< ELM: canopystate_vars%alt_col [m]
  Array1DReal altmax;                 ///< ELM: canopystate_vars%altmax_col [m]
  Array1DReal altmax_lastyear;        ///< ELM: canopystate_vars%altmax_lastyear_col [m]
  Array1DReal altmax_ever;            ///< ELM: canopystate_vars%altmax_ever_col [m]
  Array1DI4 alt_indx;                 ///< ELM: canopystate_vars%alt_indx_col
  Array1DI4 altmax_indx;              ///< ELM: canopystate_vars%altmax_indx_col
  Array1DI4 altmax_lastyear_indx;     ///< ELM: canopystate_vars%altmax_lastyear_indx_col
  Array1DI4 altmax_ever_indx;         ///< ELM: canopystate_vars%altmax_ever_indx_col
};

// ELM: ActiveLayerMod :: alt_calc
KOKKOS_INLINE_FUNCTION void AltCalcColumn(const int c, const AltCalcData &d) {
  const double lat = d.lat(c);
  if ((d.reset_north && lat > 0.0) || (d.reset_south && lat <= 0.0)) {
    d.altmax_lastyear(c) = d.altmax(c);
    d.altmax_lastyear_indx(c) = d.altmax_indx(c);
    d.altmax(c) = 0.0;
    d.altmax_indx(c) = 0;
  }

  const int ng = NLEVGRND;
  double alt;
  int indx;
  if (d.t_soisno(c, ng - 1) > TFRZ) {
    alt = d.zsoi(ng - 1);
    indx = ng;
  } else {
    // ELM scans j = nlevgrnd-1 .. 1 and keeps the first thawed layer.
    int k_frz = 0;  // 1-based
    for (int j = ng - 1; j >= 1; --j)
      if (d.t_soisno(c, j - 1) > TFRZ) { k_frz = j; break; }
    if (k_frz > 0) {
      const double z1 = d.zsoi(k_frz - 1), z2 = d.zsoi(k_frz);
      const double t1 = d.t_soisno(c, k_frz - 1), t2 = d.t_soisno(c, k_frz);
      alt = z1 + (t1 - TFRZ) * (z2 - z1) / (t1 - t2);
      indx = k_frz;
    } else {
      alt = 0.0;
      indx = 0;
    }
  }
  d.alt(c) = alt;
  d.alt_indx(c) = indx;

  if (alt > d.altmax(c)) {
    d.altmax(c) = alt;
    d.altmax_indx(c) = indx;
  }
  if (alt > d.altmax_ever(c)) {
    if (d.spinup_state == 0) {
      d.altmax_ever(c) = alt;
      d.altmax_ever_indx(c) = indx;
    } else {  // ELM overwrites during spinup
      d.altmax_ever(c) = 0.0;
      d.altmax_ever_indx(c) = 0;
    }
  }
}

} // namespace KELM

#endif // KELM_ACTIVE_LAYER_IMPL_H
