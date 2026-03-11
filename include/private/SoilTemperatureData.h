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

#include <Kokkos_Core.hpp>

namespace ELMXX {

/// Total layers in the pentadiagonal system (snow + SSW + soil).
constexpr int NLEVTOT_P1 = NLEVSNO + 1 + NLEVGRND; // 21

// ── Kokkos view type aliases for Soil Temperature ──────────────────
// Use MemLayout (from DataTypes.h) for consistency with the rest of the
// codebase.  Previous code omitted the layout, which fell back to the
// Kokkos default for the execution space (LayoutRight on CPU), causing
// a mismatch with the LayoutLeft data sent through the C-API.

#define SOILTEMP_DECLARE_DEVICE_VIEW(TYPE, DIM, NAME) \
  Kokkos::View<TYPE DIM, MemLayout, Kokkos::DefaultExecutionSpace> NAME

#define SOILTEMP_ALLOCATE_DEVICE_VIEW(TYPE, DIM, NAME, ...) \
  NAME = Kokkos::View<TYPE DIM, MemLayout, Kokkos::DefaultExecutionSpace>( \
      Kokkos::view_alloc(Kokkos::WithoutInitializing, #NAME), __VA_ARGS__)

/// Column-level data for the SoilTemperature kernel (both natural and urban).
struct SoilTemperatureData {
  int numCols;  ///< number of active columns
  double dtime; ///< time step [s]

  // ── Geometry: (ncol, NLEVTOT_P1)  ────────────────────────────────
  SOILTEMP_DECLARE_DEVICE_VIEW(double, **, dz);   // layer thickness [m]
  SOILTEMP_DECLARE_DEVICE_VIEW(double, **, z);    // layer midpoint depth [m]
  SOILTEMP_DECLARE_DEVICE_VIEW(double, **, zi);   // interface depth [m], (ncol, NLEVTOT_P1+1)

  // ── Snow metadata ────────────────────────────────────────────────
  SOILTEMP_DECLARE_DEVICE_VIEW(int, *, snl);      // snow layer count (≤0)

  // ── State: (ncol, NLEVTOT_P1) ───────────────────────────────────
  SOILTEMP_DECLARE_DEVICE_VIEW(double, **, t_soisno);     // temperature [K]
  SOILTEMP_DECLARE_DEVICE_VIEW(double, **, h2osoi_liq);   // liquid water [kg/m²]
  SOILTEMP_DECLARE_DEVICE_VIEW(double, **, h2osoi_ice);   // ice [kg/m²]
  SOILTEMP_DECLARE_DEVICE_VIEW(double, *, t_h2osfc);      // SSW temperature [K]
  SOILTEMP_DECLARE_DEVICE_VIEW(double, *, h2osno);        // snow water equiv [mm]

  // ── Fractions ────────────────────────────────────────────────────
  SOILTEMP_DECLARE_DEVICE_VIEW(double, *, frac_sno_eff);  // effective snow fraction
  SOILTEMP_DECLARE_DEVICE_VIEW(double, *, frac_h2osfc);   // surface water fraction
  SOILTEMP_DECLARE_DEVICE_VIEW(double, *, h2osfc);        // standing water [mm]
  SOILTEMP_DECLARE_DEVICE_VIEW(double, *, dz_h2osfc);     // SSW thickness [m]

  // ── Soil properties: (ncol, NLEVGRND) ───────────────────────────
  SOILTEMP_DECLARE_DEVICE_VIEW(double, **, watsat);  // porosity
  SOILTEMP_DECLARE_DEVICE_VIEW(double, **, tkmg);    // mineral TK [W/m/K]
  SOILTEMP_DECLARE_DEVICE_VIEW(double, **, tkdry);   // dry TK [W/m/K]
  SOILTEMP_DECLARE_DEVICE_VIEW(double, **, tksatu);  // saturated TK [W/m/K]
  SOILTEMP_DECLARE_DEVICE_VIEW(double, **, csol);    // heat capacity solids [J/m³/K]
  SOILTEMP_DECLARE_DEVICE_VIEW(double, **, sucsat);  // min soil suction [mm]
  SOILTEMP_DECLARE_DEVICE_VIEW(double, **, bsw);     // Clapp-Hornberger "b"
  SOILTEMP_DECLARE_DEVICE_VIEW(int, *, nlevbed);     // layers to bedrock

  // ── Surface boundary conditions ─────────────────────────────────
  SOILTEMP_DECLARE_DEVICE_VIEW(double, *, hs_soil);       // soil heat flux [W/m²]
  SOILTEMP_DECLARE_DEVICE_VIEW(double, *, hs_top_snow);   // snow heat flux [W/m²]
  SOILTEMP_DECLARE_DEVICE_VIEW(double, *, hs_h2osfc);     // SSW heat flux [W/m²]
  SOILTEMP_DECLARE_DEVICE_VIEW(double, *, dhsdT);         // d(hs)/dT [W/m²/K]
  SOILTEMP_DECLARE_DEVICE_VIEW(double, **, sabg_lyr);     // absorbed solar by layer [W/m²]
  SOILTEMP_DECLARE_DEVICE_VIEW(double, *, eflx_bot);      // bottom heat flux [W/m²]

  // ── Column type / landunit / flags ──────────────────────────────
  SOILTEMP_DECLARE_DEVICE_VIEW(int, *, col_itype);        // column type code
  SOILTEMP_DECLARE_DEVICE_VIEW(int, *, col_is_soil);      // bool
  SOILTEMP_DECLARE_DEVICE_VIEW(int, *, col_is_crop);      // bool
  SOILTEMP_DECLARE_DEVICE_VIEW(int, *, lun_itype);        // landunit type

  // ── Urban parameters ────────────────────────────────────────────
  SOILTEMP_DECLARE_DEVICE_VIEW(double, *, t_building);           // building internal temp [K]
  SOILTEMP_DECLARE_DEVICE_VIEW(double, **, thk_urban);           // (ncol, NLEVURB) prescribed within-layer conductivity
  SOILTEMP_DECLARE_DEVICE_VIEW(double, **, cv_urban);            // (ncol, NLEVURB) prescribed heat capacity [J/m²]

  // ── Outputs: (ncol, NLEVTOT_P1) ────────────────────────────────
  SOILTEMP_DECLARE_DEVICE_VIEW(double, **, t_soisno_out);     // updated T [K]
  SOILTEMP_DECLARE_DEVICE_VIEW(double, *, t_h2osfc_out);      // updated SSW T [K]
  SOILTEMP_DECLARE_DEVICE_VIEW(double, **, h2osoi_liq_out);   // updated liq [kg/m²]
  SOILTEMP_DECLARE_DEVICE_VIEW(double, **, h2osoi_ice_out);   // updated ice [kg/m²]
  SOILTEMP_DECLARE_DEVICE_VIEW(double, *, xmf);               // phase-change heat [W/m²]
  SOILTEMP_DECLARE_DEVICE_VIEW(double, *, t_grnd_out);        // updated ground T [K]
  SOILTEMP_DECLARE_DEVICE_VIEW(double, *, eflx_building_heat); // urban nonroad building flux [W/m²]

  // ── Diagnostic intermediate: (ncol, NLEVTOT_P1) ────────────────
  SOILTEMP_DECLARE_DEVICE_VIEW(double, **, fact_out);   // dtime/cv factor
  SOILTEMP_DECLARE_DEVICE_VIEW(double, **, fn_out);     // heat flux [W/m²]

  // ── Constructor: allocate all views ─────────────────────────────
  SoilTemperatureData() : numCols(0), dtime(0.0) {}

  explicit SoilTemperatureData(int nc, double dt)
      : numCols(nc), dtime(dt) {
    const int N = NLEVTOT_P1;     // 21
    const int Np = NLEVTOT_P1 + 1; // 22 for interface
    const int ng = NLEVGRND;       // 15

    // Geometry
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, **, dz, nc, N);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, **, z, nc, N);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, **, zi, nc, Np);

    // Snow
    SOILTEMP_ALLOCATE_DEVICE_VIEW(int, *, snl, nc);

    // State
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, **, t_soisno, nc, N);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, **, h2osoi_liq, nc, N);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, **, h2osoi_ice, nc, N);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, *, t_h2osfc, nc);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, *, h2osno, nc);

    // Fractions
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, *, frac_sno_eff, nc);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, *, frac_h2osfc, nc);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, *, h2osfc, nc);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, *, dz_h2osfc, nc);

    // Soil properties
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, **, watsat, nc, ng);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, **, tkmg, nc, ng);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, **, tkdry, nc, ng);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, **, tksatu, nc, ng);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, **, csol, nc, ng);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, **, sucsat, nc, ng);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, **, bsw, nc, ng);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(int, *, nlevbed, nc);

    // Surface BC
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, *, hs_soil, nc);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, *, hs_top_snow, nc);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, *, hs_h2osfc, nc);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, *, dhsdT, nc);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, **, sabg_lyr, nc, N);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, *, eflx_bot, nc);

    // Column type / flags
    SOILTEMP_ALLOCATE_DEVICE_VIEW(int, *, col_itype, nc);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(int, *, col_is_soil, nc);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(int, *, col_is_crop, nc);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(int, *, lun_itype, nc);

    // Urban parameters
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, *, t_building, nc);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, **, thk_urban, nc, NLEVURB);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, **, cv_urban, nc, NLEVURB);

    // Outputs
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, **, t_soisno_out, nc, N);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, *, t_h2osfc_out, nc);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, **, h2osoi_liq_out, nc, N);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, **, h2osoi_ice_out, nc, N);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, *, xmf, nc);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, *, t_grnd_out, nc);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, *, eflx_building_heat, nc);

    // Diagnostics
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, **, fact_out, nc, N);
    SOILTEMP_ALLOCATE_DEVICE_VIEW(double, **, fn_out, nc, N);
  }
};

#undef SOILTEMP_DECLARE_DEVICE_VIEW
#undef SOILTEMP_ALLOCATE_DEVICE_VIEW

} // namespace ELMXX

#endif // ELMXX_SOIL_TEMPERATURE_DATA_H
