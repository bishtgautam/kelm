#ifndef ELMXX_THERMAL_LAYER_DATA_H
#define ELMXX_THERMAL_LAYER_DATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

namespace ELMXX {

/// The ground or building-material layer stack of one surface: layer
/// temperatures and layer geometry (docs/data_structures.md §7.2).
///
/// Every surface has one: the natural column, the roof, both walls and both
/// roads. Embedded as member `thermal` where it is needed (C-like
/// composition, no inheritance). Indexed (n, nlev): n is the surface's entity
/// count (natural columns for naturalCol, urban landunits for an urban
/// surface record); nlev is the surface's layer count, a constructor
/// argument rather than NLEVGRND/NLEVURB, so a surface with a different
/// layer count (walls with more than five layers) needs no other surface to
/// change. Natural columns and roads carry NLEVGRND layers.
///
/// Soil layer j is at slot j-1. These are the master copy; the combined and
/// SoilTemperature (_p1) layouts on the surface are rebuilt from them.
// ELMxx-only: ELM keeps these in col_es / col_pp for every column type
struct ThermalLayerData {

  int nlev = 0;                                // ELMxx-only: layer count of this surface

  DECLARE_DEVICE_VIEW(2DReal, t_soisno_soi)    // ELM: col_es%t_soisno — layer temperature [K] (n, nlev)
  DECLARE_DEVICE_VIEW(2DReal, dz_soi)          // ELM: col_pp%dz — layer thickness [m] (n, nlev)
  DECLARE_DEVICE_VIEW(2DReal, zc_soi)          // ELM: col_pp%z — node depth [m] (n, nlev)
  DECLARE_DEVICE_VIEW(2DReal, zi_soi)          // ELM: col_pp%zi — interface depth [m] (n, nlev+1)

  ThermalLayerData() = default;

  ThermalLayerData(int n, int numLayers) : nlev(numLayers) {
    ALLOCATE_DEVICE_VIEW(t_soisno_soi, Array2DReal, n, numLayers)
    ALLOCATE_DEVICE_VIEW(dz_soi,       Array2DReal, n, numLayers)
    ALLOCATE_DEVICE_VIEW(zc_soi,       Array2DReal, n, numLayers)
    ALLOCATE_DEVICE_VIEW(zi_soi,       Array2DReal, n, numLayers + 1)
  }
};

} // namespace ELMXX

#endif // ELMXX_THERMAL_LAYER_DATA_H
