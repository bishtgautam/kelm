#ifndef ELMXX_SOIL_TEMPERATURE_DATA_H
#define ELMXX_SOIL_TEMPERATURE_DATA_H

/// @file SoilTemperatureData.h
/// Kokkos view struct for SoilTemperature kernel I/O.
///
/// Uses the 21-layer absolute indexing:
///   snow[0..4]  |  SSW[5]  |  soil[6..20]
///
/// Dimensions:
///   NLEVSNO=5, NLEVGRND=15, NLEVTOT_P1 = NLEVSNO + 1 + NLEVGRND = 21
///   (the +1 is the standing surface water slot)

#include "private/Constants.h"
#include "private/DataTypes.h"
#include "private/KokkosViewMacros.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

// NLEVTOT_P1 is defined in Constants.h


/// Column-level data for the SoilTemperature kernel (both natural and urban).
struct SoilTemperatureData {
  int numCols;  ///< number of active columns
  double dtime; ///< time step [s]

  // ── Geometry: (ncol, NLEVTOT_P1)  ────────────────────────────────
  DECLARE_DEVICE_VIEW(2DR8, dz);   // layer thickness [m]
  DECLARE_DEVICE_VIEW(2DR8, z);    // layer midpoint depth [m]
  DECLARE_DEVICE_VIEW(2DR8, zi);   // interface depth [m], (ncol, NLEVTOT_P1+1)

  // ── Snow metadata ────────────────────────────────────────────────
  DECLARE_DEVICE_VIEW(1DI4, snl);      // snow layer count (≤0)
  // Phase-change flag published for SnowCompaction: 1 melting, 2 freezing,
  // 0 neither. NLEVTOT-shaped in ELM's ordering, not the _p1 layout the rest
  // of this struct uses -- SnowCompaction reads it as a column array.
  DECLARE_DEVICE_VIEW(2DI4, imelt);

  // ── State: (ncol, NLEVTOT_P1) ───────────────────────────────────
  DECLARE_DEVICE_VIEW(2DR8, t_soisno);     // temperature [K]
  DECLARE_DEVICE_VIEW(2DR8, h2osoi_liq);   // liquid water [kg/m²]
  DECLARE_DEVICE_VIEW(2DR8, h2osoi_ice);   // ice [kg/m²]
  DECLARE_DEVICE_VIEW(1DR8, t_h2osfc);      // SSW temperature [K]
  DECLARE_DEVICE_VIEW(1DR8, h2osno);        // snow water equiv [mm]
  DECLARE_DEVICE_VIEW(1DR8, snow_depth);    // snow depth [m], written only by the
                                             // thin-snow (snl==0) melt diversion below

  // ── Fractions ────────────────────────────────────────────────────
  DECLARE_DEVICE_VIEW(1DR8, frac_sno_eff);  // effective snow fraction
  DECLARE_DEVICE_VIEW(1DR8, frac_h2osfc);   // surface water fraction
  DECLARE_DEVICE_VIEW(1DR8, h2osfc);        // standing water [mm]
  DECLARE_DEVICE_VIEW(1DR8, dz_h2osfc);     // SSW thickness [m]

  // ── Soil properties: (ncol, NLEVGRND) ───────────────────────────
  DECLARE_DEVICE_VIEW(2DR8, watsat);  // porosity
  DECLARE_DEVICE_VIEW(2DR8, tkmg);    // mineral TK [W/m/K]
  DECLARE_DEVICE_VIEW(2DR8, tkdry);   // dry TK [W/m/K]
  DECLARE_DEVICE_VIEW(2DR8, tksatu);  // saturated TK [W/m/K]
  DECLARE_DEVICE_VIEW(2DR8, csol);    // heat capacity solids [J/m³/K]
  DECLARE_DEVICE_VIEW(2DR8, sucsat);  // min soil suction [mm]
  DECLARE_DEVICE_VIEW(2DR8, bsw);     // Clapp-Hornberger "b"
  DECLARE_DEVICE_VIEW(1DI4, nlevbed);     // layers to bedrock

  // ── Surface boundary conditions ─────────────────────────────────
  DECLARE_DEVICE_VIEW(1DR8, hs_soil);       // soil heat flux [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, hs_top_snow);   // snow heat flux [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, hs_h2osfc);     // SSW heat flux [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, dhsdT);         // d(hs)/dT [W/m²/K]
  DECLARE_DEVICE_VIEW(2DR8, sabg_lyr);     // absorbed solar by layer [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, eflx_bot);      // bottom heat flux [W/m²]

  // ── Column type / landunit / flags ──────────────────────────────
  DECLARE_DEVICE_VIEW(1DI4, col_itype);        // column type code
  DECLARE_DEVICE_VIEW(1DI4, col_is_soil);      // bool
  DECLARE_DEVICE_VIEW(1DI4, col_is_crop);      // bool
  DECLARE_DEVICE_VIEW(1DI4, lun_itype);        // landunit type

  // ── Urban parameters ────────────────────────────────────────────
  DECLARE_DEVICE_VIEW(1DR8, t_building);           // building internal temp [K]
  DECLARE_DEVICE_VIEW(2DR8, thk_urban);           // (ncol, NLEVURB) prescribed within-layer conductivity
  DECLARE_DEVICE_VIEW(2DR8, cv_urban);            // (ncol, NLEVURB) prescribed heat capacity [J/m²]

  // ── Outputs: (ncol, NLEVTOT_P1) ────────────────────────────────
  DECLARE_DEVICE_VIEW(2DR8, t_soisno_out);     // updated T [K]
  DECLARE_DEVICE_VIEW(1DR8, t_h2osfc_out);      // updated SSW T [K]
  DECLARE_DEVICE_VIEW(2DR8, h2osoi_liq_out);   // updated liq [kg/m²]
  DECLARE_DEVICE_VIEW(2DR8, h2osoi_ice_out);   // updated ice [kg/m²]
  DECLARE_DEVICE_VIEW(1DR8, xmf);               // phase-change heat [W/m²]
  /// Per-layer snow freezing rate [kg/m²/s], (ncol, NLEVSNO) in ELM order --
  /// the ice a snow layer GAINED during phase change, positive definite.
  /// SnowAge_grain's re-freezing term is the only consumer, and this is the
  /// one input it cannot get from anywhere else.
  DECLARE_DEVICE_VIEW(2DR8, qflx_snofrz_lyr);
  DECLARE_DEVICE_VIEW(1DR8, t_grnd_out);        // updated ground T [K]
  DECLARE_DEVICE_VIEW(1DR8, eflx_building_heat); // urban nonroad building flux [W/m²]

  // ── Diagnostic intermediate: (ncol, NLEVTOT_P1) ────────────────
  DECLARE_DEVICE_VIEW(2DR8, fact_out);   // dtime/cv factor
  DECLARE_DEVICE_VIEW(2DR8, fn_out);     // heat flux [W/m²]

  // ── Constructor: allocate all views ─────────────────────────────
  SoilTemperatureData() : numCols(0), dtime(0.0) {}

  explicit SoilTemperatureData(int nc, double dt)
      : numCols(nc), dtime(dt) {
    const int N = NLEVTOT_P1;     // 21
    const int Np = NLEVTOT_P1 + 1; // 22 for interface
    const int ng = NLEVGRND;       // 15

    // Geometry
    ALLOCATE_DEVICE_VIEW_UNINIT(dz, Array2DR8, nc, N)
    ALLOCATE_DEVICE_VIEW_UNINIT(z, Array2DR8, nc, N)
    ALLOCATE_DEVICE_VIEW_UNINIT(zi, Array2DR8, nc, Np)

    // Snow
    ALLOCATE_DEVICE_VIEW_UNINIT(snl, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(imelt, Array2DI4, nc, ELMXX::NLEVTOT)

    // State
    ALLOCATE_DEVICE_VIEW_UNINIT(t_soisno, Array2DR8, nc, N)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osoi_liq, Array2DR8, nc, N)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osoi_ice, Array2DR8, nc, N)
    ALLOCATE_DEVICE_VIEW_UNINIT(t_h2osfc, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osno, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(snow_depth, Array1DR8, nc)

    // Fractions
    ALLOCATE_DEVICE_VIEW_UNINIT(frac_sno_eff, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(frac_h2osfc, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osfc, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(dz_h2osfc, Array1DR8, nc)

    // Soil properties
    ALLOCATE_DEVICE_VIEW_UNINIT(watsat, Array2DR8, nc, ng)
    ALLOCATE_DEVICE_VIEW_UNINIT(tkmg, Array2DR8, nc, ng)
    ALLOCATE_DEVICE_VIEW_UNINIT(tkdry, Array2DR8, nc, ng)
    ALLOCATE_DEVICE_VIEW_UNINIT(tksatu, Array2DR8, nc, ng)
    ALLOCATE_DEVICE_VIEW_UNINIT(csol, Array2DR8, nc, ng)
    ALLOCATE_DEVICE_VIEW_UNINIT(sucsat, Array2DR8, nc, ng)
    ALLOCATE_DEVICE_VIEW_UNINIT(bsw, Array2DR8, nc, ng)
    ALLOCATE_DEVICE_VIEW_UNINIT(nlevbed, Array1DI4, nc)

    // Surface BC
    ALLOCATE_DEVICE_VIEW_UNINIT(hs_soil, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(hs_top_snow, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(hs_h2osfc, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(dhsdT, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(sabg_lyr, Array2DR8, nc, N)
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_bot, Array1DR8, nc)

    // Column type / flags
    ALLOCATE_DEVICE_VIEW_UNINIT(col_itype, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(col_is_soil, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(col_is_crop, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(lun_itype, Array1DI4, nc)

    // Urban parameters
    ALLOCATE_DEVICE_VIEW_UNINIT(t_building, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(thk_urban, Array2DR8, nc, NLEVURB)
    ALLOCATE_DEVICE_VIEW_UNINIT(cv_urban, Array2DR8, nc, NLEVURB)

    // Outputs
    ALLOCATE_DEVICE_VIEW_UNINIT(t_soisno_out, Array2DR8, nc, N)
    ALLOCATE_DEVICE_VIEW_UNINIT(t_h2osfc_out, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW(qflx_snofrz_lyr, Array2DR8, nc, NLEVSNO)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osoi_liq_out, Array2DR8, nc, N)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osoi_ice_out, Array2DR8, nc, N)
    ALLOCATE_DEVICE_VIEW_UNINIT(xmf, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(t_grnd_out, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_building_heat, Array1DR8, nc)

    // Diagnostics
    ALLOCATE_DEVICE_VIEW_UNINIT(fact_out, Array2DR8, nc, N)
    ALLOCATE_DEVICE_VIEW_UNINIT(fn_out, Array2DR8, nc, N)
  }
};


} // namespace ELMXX

#endif // ELMXX_SOIL_TEMPERATURE_DATA_H
