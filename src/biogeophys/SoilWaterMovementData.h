#ifndef KELM_SOIL_WATER_MOVEMENT_DATA_H
#define KELM_SOIL_WATER_MOVEMENT_DATA_H

/// @file SoilWaterMovementData.h
/// View bundle for the Richards solve, following SoilTemperatureData's
/// pattern: the struct holds references to naturalCol views, assembled by
/// BuildSoilWaterNaturalView, so the kernel never sees the kELM object.
///
/// SOIL-ONLY INDEXING, (ncol, NLEVGRND). These are deliberately NOT the _p1
/// views: those carry a standing-water slot between the snow and the soil, so
/// soil layer j sits one slot further down there. Using them here would shift
/// the entire column with no error.

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

#include <Kokkos_Core.hpp>

namespace KELM {

struct SoilWaterData {
  int numCols;   ///< number of natural columns
  /// Optional column filter (ELM: filter_hydrologyc). numFilter < 0 runs
  /// every column 0..numCols-1, the natural path; the urban surface passes
  /// its pervious-road columns, the only urban columns ELM solves Richards on.
  int numFilter = -1;
  DECLARE_DEVICE_VIEW(1DI4, filter);

  // -- Soil hydraulic properties, (ncol, NLEVGRND) --
  DECLARE_DEVICE_VIEW(2DR8, watsat);
  DECLARE_DEVICE_VIEW(2DR8, hksat);
  DECLARE_DEVICE_VIEW(2DR8, bsw);
  DECLARE_DEVICE_VIEW(2DR8, sucsat);

  // -- Layer geometry --
  DECLARE_DEVICE_VIEW(2DR8, dz);   // thickness [m], (ncol, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DR8, zc);   // node depth [m], (ncol, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DR8, zi);   // interfaces [m], (ncol, NLEVGRND+1)

  // -- State, (ncol, NLEVGRND) --
  DECLARE_DEVICE_VIEW(2DR8, h2osoi_liq);
  DECLARE_DEVICE_VIEW(2DR8, h2osoi_ice);
  DECLARE_DEVICE_VIEW(2DR8, h2osoi_vol);
  DECLARE_DEVICE_VIEW(2DR8, eff_porosity);
  DECLARE_DEVICE_VIEW(2DR8, t_soisno);   // ELM: col_es%t_soisno — soil temperature [K], soil layers only

  // -- Derived inside the solve --
  DECLARE_DEVICE_VIEW(2DR8, hk);    // hydraulic conductivity [mm/s]
  DECLARE_DEVICE_VIEW(2DR8, smp);   // matric potential [mm]
  DECLARE_DEVICE_VIEW(1DI4, jwt);   // layer holding the water table
  DECLARE_DEVICE_VIEW(1DR8, zwt);   // water table depth [m]

  // -- Inputs produced by earlier kernels --
  DECLARE_DEVICE_VIEW(1DR8, qflx_infl);     // SurfaceRunoffInfiltration [mm/s]
  DECLARE_DEVICE_VIEW(2DR8, qflx_rootsoi);  // RootWaterUpdate [mm/s]

  // -- Outputs --
  DECLARE_DEVICE_VIEW(1DR8, qcharge);       // aquifer recharge [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, qflx_deficit);  // deficit to zero the column [mm]

  // -- Tridiagonal scratch, (ncol, NLEVGRND) --
  DECLARE_DEVICE_VIEW(2DR8, amx);
  DECLARE_DEVICE_VIEW(2DR8, bmx);
  DECLARE_DEVICE_VIEW(2DR8, cmx);
  DECLARE_DEVICE_VIEW(2DR8, rmx);
  DECLARE_DEVICE_VIEW(2DR8, dwat);
};

} // namespace KELM

#endif // KELM_SOIL_WATER_MOVEMENT_DATA_H
