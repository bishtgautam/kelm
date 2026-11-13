/// @file SoilTemperature_GroundHeatFluxData.h
/// View-aliasing struct for the ground surface energy balance.
#ifndef KELM_SOIL_TEMPERATURE_GROUND_HEAT_FLUX_DATA_H
#define KELM_SOIL_TEMPERATURE_GROUND_HEAT_FLUX_DATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Inputs and outputs of ELM's ComputeGroundHeatFluxAndDeriv, non-urban branch.
///
/// Everything is aliased from the natural column/patch; the struct owns nothing.
struct GroundHeatFluxData {
  int numCols = 0;
  double sb = 0.0;   ///< Stefan-Boltzmann, from shr_const_mod
  /// fineTOP (ELM: use_finetop_rad): emission per unit horizontal area of
  /// the slope. Natural (non-urban) columns; cos_slope (C) read only then.
  bool use_finetop = false;
  DECLARE_DEVICE_VIEW(1DReal, cos_slope);

  // -- column topology and state --
  DECLARE_DEVICE_VIEW(1DI4,   npfts);
  DECLARE_DEVICE_VIEW(1DI4,   pfti);          // 0-based first patch of column
  DECLARE_DEVICE_VIEW(1DI4,   snl);
  DECLARE_DEVICE_VIEW(1DReal, emg);
  DECLARE_DEVICE_VIEW(1DReal, htvp);
  DECLARE_DEVICE_VIEW(1DReal, t_grnd);
  DECLARE_DEVICE_VIEW(1DReal, t_h2osfc);
  DECLARE_DEVICE_VIEW(1DReal, forc_lwrad);
  DECLARE_DEVICE_VIEW(2DReal, t_soisno);      // (C, NLEVTOT)

  // -- patch fluxes --
  DECLARE_DEVICE_VIEW(1DReal, wtcol);
  DECLARE_DEVICE_VIEW(1DI4,   frac_veg_nosno);
  DECLARE_DEVICE_VIEW(1DI4,   patch_active);
  DECLARE_DEVICE_VIEW(1DReal, sabg_soil);
  DECLARE_DEVICE_VIEW(1DReal, sabg_snow);
  DECLARE_DEVICE_VIEW(1DReal, frac_sno_eff);
  DECLARE_DEVICE_VIEW(1DReal, sabg_chk);   // output, for the energy balance
  DECLARE_DEVICE_VIEW(1DReal, dlrad);
  DECLARE_DEVICE_VIEW(1DReal, cgrnd);
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_soil);
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_snow);
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_h2osfc);
  DECLARE_DEVICE_VIEW(1DReal, qflx_ev_soil);
  DECLARE_DEVICE_VIEW(1DReal, qflx_ev_snow);
  DECLARE_DEVICE_VIEW(1DReal, qflx_ev_h2osfc);
  DECLARE_DEVICE_VIEW(2DReal, sabg_lyr);      // (P, NLEVSNO+1)

  // -- outputs --
  DECLARE_DEVICE_VIEW(1DReal, hs_soil);
  DECLARE_DEVICE_VIEW(1DReal, hs_top_snow);
  DECLARE_DEVICE_VIEW(1DReal, hs_h2osfc);
  DECLARE_DEVICE_VIEW(1DReal, dhsdT);
  DECLARE_DEVICE_VIEW(2DReal, sabg_lyr_col);  // (C, NLEVTOT)

  // -- what the host used to push alongside the fluxes --
  DECLARE_DEVICE_VIEW(2DReal, t_ssbef);          // (C, NLEVTOT)
  DECLARE_DEVICE_VIEW(1DReal, qflx_top_soil);
  DECLARE_DEVICE_VIEW(1DReal, qflx_rain_grnd);
  DECLARE_DEVICE_VIEW(1DReal, qflx_tran_veg);    // per PATCH
  DECLARE_DEVICE_VIEW(1DReal, qflx_tran_veg_col);
};

} // namespace KELM

#endif // KELM_SOIL_TEMPERATURE_GROUND_HEAT_FLUX_DATA_H
