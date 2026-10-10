/// @file UrbanSurface.h
/// One urban surface record as the urban column kernels' view builders see
/// it (docs/data_structures.md §4.2, §7.4).
///
/// The urban counterpart of ColumnSurfaceRef (natural columns only): the
/// views of one surface record of `urban` (roof, sunlit wall, shaded wall,
/// impervious road, pervious road) and, for members a surface does not
/// carry, its stand-ins in urbanAux; the surface's constant topology (inside
/// a record column = patch = landunit); the landunit forcing; the filters
/// over the active landunits; per-call scratch. Built of urban types only.
// ELMxx-only: ELM's urban column kernels see urban columns through filters
#ifndef ELMXX_URBAN_SURFACE_H
#define ELMXX_URBAN_SURFACE_H

#include "main/ELMImpl.h"
#include "biogeophys/BalanceCheckData.h"
#include "biogeophys/SoilWaterMovementData.h"

namespace ELMXX {

struct UrbanSurfaceRef {
  int surface = 0;         // 0 roof, 1 sunlit wall, 2 shaded wall, 3 impervious road, 4 pervious road

  // ── The record (stand-ins in urbanAux where the surface has no member) ──
  ThermalLayerData       thermal;
  SnowSoilColumnData     snowsoil;  // wall: zero stand-in
  UrbanSurfaceEnergyData energy;
  UrbanSurfaceWaterData  water;     // wall: zero stand-in
  UrbanRoadSoilData      soil;      // roof, walls: spval stand-in

  // ── Constant topology, per landunit ─────────────────────────────────
  Array1DI4 itype;         // ELM col_pp%itype: this surface's column type (71..75)
  Array1DI4 active;        // ELM col_pp%active / veg_pp%active = lun_pp%active
  Array1DI4 gridcell;      // ELM col_pp%gridcell (= topounit: one per cell)
  Array1DI4 ident;         // k -> k: column, patch and landunit index
  Array1DI4 oneI, zeroI;   // constant 1 (npfts) / 0 (is_soil, is_crop, frac_veg_nosno)
  Array1DReal oneR;        // constant 1.0 (wtcol)
  Array1DI4 lunItype;      // ELM lun_pp%itype (density class)
  Array1DI4 nlevbed;       // ELM col_pp%nlevbed

  // ── Landunit forcing (urban.forc*) ──────────────────────────────────
  Array1DReal forcLwDown, forcPbot, forcQ, forcRho, forcTh, forcU, forcV;
  Array1DReal forcRain, forcSnow, forcHgtT;
  Array2DReal forcSolad, forcSolai;

  // ── Counts, filters, scratch (the names the builders read) ──────────
  int nc = 0;              // columns = patches = urban landunits
  int np = 0;
  int numLandunits = 0;
  int numFilterNoLakeC = 0;
  int numFilterNoLakeP = 0;
  int numFilterHydrologyC = 0;
  int numFilterUrbanC = 0;
  Array1DI4 filter_nolakec, filter_nolakep, filter_hydrologyc, filter_urbanc;
  Array1DI4 urbpoi;        // ELM lun_pp%urbpoi (1), indexed by landunit
  Array1DR8 t_grnd0, tinc, egsmax, topsoil_evap_tot, egirat;
  Array2DR8 fact_out, fn_out;
};

/// Urban surface s's reference (ELMxxUrban.cpp).
UrbanSurfaceRef MakeUrbanSurfaceRef(_p_ELMxx &e, int s);

} // namespace ELMXX

#endif // ELMXX_URBAN_SURFACE_H
