#ifndef KELM_TOTAL_WATER_AND_HEAT_IMPL_H
#define KELM_TOTAL_WATER_AND_HEAT_IMPL_H

/// @file TotalWaterAndHeatImpl.h
/// Water, ice and heat held by one soil or crop column (ELM
/// TotalWaterAndHeatMod, its non-lake routines on istsoil and istcrop). Used
/// only to conserve them when column areas change.
///
/// ELM quirks kept: standing surface water (h2osfc) is in the heat but not in
/// the water; canopy water is in the water but carries no heat; and so is the
/// aquifer. ELM's code means to add the aquifer's latent heat where
/// col_pp%hydrologically_active, but nothing in ELM sets that flag, which stays
/// .false. from ColumnType's allocation. So eflx_dynbal lacks the latent heat of
/// the aquifer water that qflx_liq_dynbal moves.

#include "main/Constants.h"
#include "utils/DataTypes.h"

#include <Kokkos_Core.hpp>

namespace KELM {

constexpr double HEAT_BASE_TEMP = TFRZ;            // ELM: TotalWaterAndHeatMod heat_base_temp [K]

/// A soil surface's views the two routines read.
struct TotalWaterAndHeatData {
  Array1DI4 snl;               // ELM: col_pp%snl
  Array2DReal h2osoi_liq_sno;  // ELM: col_ws%h2osoi_liq, snow layers (slot 0 lies on the ground)
  Array2DReal h2osoi_ice_sno;  // ELM: col_ws%h2osoi_ice, snow layers
  Array2DReal t_soisno_sno;    // ELM: col_es%t_soisno, snow layers
  Array1DReal h2osno;          // ELM: col_ws%h2osno
  Array2DReal h2osoi_liq;      // ELM: col_ws%h2osoi_liq, soil layers
  Array2DReal h2osoi_ice;      // ELM: col_ws%h2osoi_ice, soil layers
  Array2DReal t_soisno;        // ELM: col_es%t_soisno, soil layers
  Array2DReal dz;              // ELM: col_pp%dz, soil layers
  Array2DReal csol;            // ELM: soilstate_vars%csol_col
  Array2DReal watsat;          // ELM: soilstate_vars%watsat_col
  Array1DReal wa;              // ELM: soilhydrology_vars%wa_col
  Array1DReal h2osfc;          // ELM: col_ws%h2osfc
  Array1DReal t_h2osfc;        // ELM: col_es%t_h2osfc
  Array1DI4 pfti, npfts;       // ELM: col_pp%pfti, col_pp%npfts
  Array1DReal h2ocan;          // ELM: veg_ws%h2ocan
  Array1DReal wtcol;           // ELM: veg_pp%wtcol
};

// ELM: TotalWaterAndHeatMod :: TempToHeat
KOKKOS_INLINE_FUNCTION
double TempToHeat(double temp, double cv) { return cv * (temp - HEAT_BASE_TEMP); }

// ELM: TotalWaterAndHeatMod :: ComputeLiqIceMassNonLake
KOKKOS_INLINE_FUNCTION
void ComputeLiqIceMassNonLakeColumn(int c, const TotalWaterAndHeatData &d, double &liquid_mass, double &ice_mass) {
  double liq = 0.0, ice = 0.0;
  const int nsno = -d.snl(c);
  if (nsno > 0) {
    for (int s = nsno - 1; s >= 0; --s) {
      liq = liq + d.h2osoi_liq_sno(c, s);
      ice = ice + d.h2osoi_ice_sno(c, s);
    }
  } else if (d.h2osno(c) != 0.0) {
    ice = ice + d.h2osno(c);
  }
  for (int j = 0; j < NLEVGRND; ++j) {
    liq = liq + d.h2osoi_liq(c, j);
    ice = ice + d.h2osoi_ice(c, j);
  }
  liq = liq + d.wa(c);
  for (int p = d.pfti(c); p < d.pfti(c) + d.npfts(c); ++p)
    if (d.wtcol(p) > 0.0) liq = liq + d.h2ocan(p) * d.wtcol(p);
  liquid_mass = liq;
  ice_mass = ice;
}

/// Sensible (relative to HEAT_BASE_TEMP) and latent heat [J/m2].
// ELM: TotalWaterAndHeatMod :: ComputeHeatNonLake
KOKKOS_INLINE_FUNCTION
double ComputeHeatNonLakeColumn(int c, const TotalWaterAndHeatData &d) {
  double heat_liquid = 0.0, heat_ice = 0.0, heat_dry_mass = 0.0, latent_heat_liquid = 0.0;
  // ELM: TotalWaterAndHeatMod :: AccumulateLiquidWaterHeat
  auto liquid = [&](double temp, double h2o) {
    heat_liquid = heat_liquid + TempToHeat(temp, h2o * CPLIQ);
    latent_heat_liquid = latent_heat_liquid + h2o * HFUS;
  };
  const int nsno = -d.snl(c);
  if (nsno > 0) {
    for (int s = nsno - 1; s >= 0; --s) {
      liquid(d.t_soisno_sno(c, s), d.h2osoi_liq_sno(c, s));
      heat_ice = heat_ice + TempToHeat(d.t_soisno_sno(c, s), d.h2osoi_ice_sno(c, s) * CPICE);
    }
  } else if (d.h2osno(c) != 0.0) {
    heat_ice = heat_ice + TempToHeat(d.t_soisno(c, 0), d.h2osno(c) * CPICE);
  }
  liquid(d.t_h2osfc(c), d.h2osfc(c));
  for (int j = 0; j < NLEVGRND; ++j) {
    const double t = d.t_soisno(c, j);
    heat_dry_mass = heat_dry_mass + TempToHeat(t, d.csol(c, j) * (1.0 - d.watsat(c, j)) * d.dz(c, j));
    liquid(t, d.h2osoi_liq(c, j));
    heat_ice = heat_ice + TempToHeat(t, d.h2osoi_ice(c, j) * CPICE);
  }
  return heat_dry_mass + heat_ice + heat_liquid + latent_heat_liquid;
}

} // namespace KELM

#endif // KELM_TOTAL_WATER_AND_HEAT_IMPL_H
