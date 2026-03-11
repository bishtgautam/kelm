#ifndef ELMXX_SURFRUNINFL_DATA_H
#define ELMXX_SURFRUNINFL_DATA_H

/// @file SurfRunInfilData.h
/// Kokkos view struct for the combined SurfaceRunoff + Infiltration kernel.
///
/// Column-level with two filters (hydrologyc, urbanc).
/// Combines SurfaceRunoff (Fortran SoilHydrologyMod.F90:44-290) and
/// Infiltration (SoilHydrologyMod.F90:293-769) into a single kernel.
///
/// 2D soil arrays use NLEVGRND-element second dimension.
/// Fortran layer j=1..15 maps to C++ index [0..14].
///
/// Config defaults for the 2x1_brazil I1850CNPRDCTCBCTOP case:
///   origflag=1, e_ice=6.0, h2osfcflag=1, use_modified_infil=true,
///   pc=0.5, mu=0.5, pondmx_urban=10.0, dtime=1800.0

#include "private/Constants.h"
#include "private/DataTypes.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

// ── Kokkos view type aliases for SurfRunInfil ───────────────────────
// Use MemLayout (from DataTypes.h) for consistency with the rest of the
// codebase.  Without it the views default to LayoutRight on CPU, which
// mismatches the LayoutLeft data sent through the C-API.

#define SURFRUNINFL_DECLARE_VIEW(TYPE, DIM, NAME) \
  Kokkos::View<TYPE DIM, MemLayout, Kokkos::DefaultExecutionSpace> NAME

#define SURFRUNINFL_ALLOCATE_VIEW(TYPE, DIM, NAME, ...) \
  NAME = Kokkos::View<TYPE DIM, MemLayout, Kokkos::DefaultExecutionSpace>( \
      Kokkos::view_alloc(Kokkos::WithoutInitializing, #NAME), __VA_ARGS__)

/// Column-level data for the combined SurfaceRunoff + Infiltration kernel.
struct SurfRunInfilData {
  int numCols;          ///< total columns in domain
  int numGridcells;     ///< total gridcells (for fover indexing)
  int numFilterHydro;   ///< length of hydrologyc filter
  int numFilterUrban;   ///< length of urbanc filter

  // ── Config scalars ────────────────────────────────────────────────
  int    origflag;           ///< 0 or 1: original CLM formulation flag
  int    h2osfcflag;         ///< 0 or 1: h2osfc scheme flag
  double e_ice;              ///< ice impedance exponent (typically 6.0)
  double pc;                 ///< threshold for h2osfc outflow (typically 0.5)
  double mu;                 ///< h2osfc outflow exponent (typically 0.5)
  double dtime;              ///< timestep [s]
  double pondmx_urban;       ///< urban ponding limit [mm]
  bool   use_modified_infil; ///< modified infiltration scheme

  // ══════════════════════════════════════════════════════════════════
  // Column metadata (nc)
  // ══════════════════════════════════════════════════════════════════

  SURFRUNINFL_DECLARE_VIEW(int, *, ctype);          // column type code
  SURFRUNINFL_DECLARE_VIEW(int, *, col_gridcell);   // column→gridcell (0-based)
  SURFRUNINFL_DECLARE_VIEW(int, *, snl);            // minus number of snow layers
  SURFRUNINFL_DECLARE_VIEW(int, *, nlevbed);        // layers to bedrock
  SURFRUNINFL_DECLARE_VIEW(int, *, col_is_soil);    // 0/1
  SURFRUNINFL_DECLARE_VIEW(int, *, col_is_crop);    // 0/1

  // ══════════════════════════════════════════════════════════════════
  // Column 2D soil arrays (nc, NLEVGRND)
  // ══════════════════════════════════════════════════════════════════

  SURFRUNINFL_DECLARE_VIEW(double, **, dz);          // layer thickness [m]
  SURFRUNINFL_DECLARE_VIEW(double, **, watsat);       // porosity [-]
  SURFRUNINFL_DECLARE_VIEW(double, **, hksat);        // saturated hydraulic conductivity [mm/s]
  SURFRUNINFL_DECLARE_VIEW(double, **, h2osoi_liq);   // liquid water [kg/m²] — modified for urban
  SURFRUNINFL_DECLARE_VIEW(double, **, h2osoi_ice);   // ice [kg/m²]

  // ══════════════════════════════════════════════════════════════════
  // Column 1D state (nc)
  // ══════════════════════════════════════════════════════════════════

  SURFRUNINFL_DECLARE_VIEW(double, *, wtfact);         // max saturated fraction [-]
  SURFRUNINFL_DECLARE_VIEW(double, *, zwt);            // water table depth [m]
  SURFRUNINFL_DECLARE_VIEW(double, *, zwt_perched);    // perched water table depth [m]
  SURFRUNINFL_DECLARE_VIEW(double, *, frost_table);    // frost table depth [m]
  SURFRUNINFL_DECLARE_VIEW(double, *, h2osfc_thresh);  // h2osfc threshold [mm]
  SURFRUNINFL_DECLARE_VIEW(double, *, topo_slope);     // topographic slope [degrees]
  SURFRUNINFL_DECLARE_VIEW(double, *, h2osfc);         // surface water [mm] — in/out
  SURFRUNINFL_DECLARE_VIEW(double, *, frac_h2osfc);    // fraction of h2osfc [-]
  SURFRUNINFL_DECLARE_VIEW(double, *, frac_h2osfc_act);// actual fraction (pre-snow adj) [-]
  SURFRUNINFL_DECLARE_VIEW(double, *, frac_sno_eff);   // effective snow fraction [-]

  // ══════════════════════════════════════════════════════════════════
  // Flux inputs (nc)
  // ══════════════════════════════════════════════════════════════════

  SURFRUNINFL_DECLARE_VIEW(double, *, qflx_top_soil);   // net water input [mm/s] — in/out
  SURFRUNINFL_DECLARE_VIEW(double, *, qflx_evap_grnd);  // ground evaporation [mm/s]
  SURFRUNINFL_DECLARE_VIEW(double, *, qflx_floodc);     // column flood flux [mm/s]
  SURFRUNINFL_DECLARE_VIEW(double, *, qflx_snow_h2osfc); // snow→h2osfc flux [mm/s]
  SURFRUNINFL_DECLARE_VIEW(double, *, qflx_ev_soil);    // soil evaporation [mm/s]
  SURFRUNINFL_DECLARE_VIEW(double, *, qflx_ev_h2osfc);  // h2osfc evaporation [mm/s]

  // ══════════════════════════════════════════════════════════════════
  // Gridcell level (ng)
  // ══════════════════════════════════════════════════════════════════

  SURFRUNINFL_DECLARE_VIEW(double, *, fover);  // [ng] decay factor for saturation fraction

  // ══════════════════════════════════════════════════════════════════
  // Filters (variable length)
  // ══════════════════════════════════════════════════════════════════

  SURFRUNINFL_DECLARE_VIEW(int, *, filter_hydrologyc);  // [nfc_h] 0-based
  SURFRUNINFL_DECLARE_VIEW(int, *, filter_urbanc);      // [nfc_u] 0-based

  // ══════════════════════════════════════════════════════════════════
  // Outputs (nc unless noted)
  // ══════════════════════════════════════════════════════════════════

  SURFRUNINFL_DECLARE_VIEW(double, *, qflx_surf);            // surface runoff [mm/s]
  SURFRUNINFL_DECLARE_VIEW(double, *, fsat);                 // saturated fraction [-]
  SURFRUNINFL_DECLARE_VIEW(double, *, fcov);                 // fractional impermeable area [-]
  SURFRUNINFL_DECLARE_VIEW(double, **, fracice);             // [nc, NLEVGRND] frac impermeability [-]
  SURFRUNINFL_DECLARE_VIEW(double, **, icefrac);             // [nc, NLEVGRND] ice fraction [-]
  SURFRUNINFL_DECLARE_VIEW(double, **, eff_porosity);        // [nc, NLEVGRND] effective porosity [-]
  SURFRUNINFL_DECLARE_VIEW(double, *, qflx_infl);           // infiltration [mm/s]
  SURFRUNINFL_DECLARE_VIEW(double, *, qflx_h2osfc_surf);    // h2osfc surface runoff [mm/s]
  SURFRUNINFL_DECLARE_VIEW(double, *, qflx_gross_infl_soil); // gross infiltration [mm/s]
  SURFRUNINFL_DECLARE_VIEW(double, *, qflx_gross_evap_soil); // gross evaporation [mm/s]

  // ══════════════════════════════════════════════════════════════════
  // Constructors
  // ══════════════════════════════════════════════════════════════════

  SurfRunInfilData()
      : numCols(0), numGridcells(0), numFilterHydro(0), numFilterUrban(0),
        origflag(1), h2osfcflag(1), e_ice(6.0), pc(0.5), mu(0.5),
        dtime(0.0), pondmx_urban(10.0), use_modified_infil(true) {}

  explicit SurfRunInfilData(int nc, int ng, int nfc_h, int nfc_u, double dt)
      : numCols(nc), numGridcells(ng),
        numFilterHydro(nfc_h), numFilterUrban(nfc_u),
        origflag(1), h2osfcflag(1), e_ice(6.0), pc(0.5), mu(0.5),
        dtime(dt), pondmx_urban(10.0), use_modified_infil(true) {

    // ── Column metadata ──
    SURFRUNINFL_ALLOCATE_VIEW(int, *, ctype, nc);
    SURFRUNINFL_ALLOCATE_VIEW(int, *, col_gridcell, nc);
    SURFRUNINFL_ALLOCATE_VIEW(int, *, snl, nc);
    SURFRUNINFL_ALLOCATE_VIEW(int, *, nlevbed, nc);
    SURFRUNINFL_ALLOCATE_VIEW(int, *, col_is_soil, nc);
    SURFRUNINFL_ALLOCATE_VIEW(int, *, col_is_crop, nc);

    // ── 2D soil arrays ──
    SURFRUNINFL_ALLOCATE_VIEW(double, **, dz, nc, NLEVGRND);
    SURFRUNINFL_ALLOCATE_VIEW(double, **, watsat, nc, NLEVGRND);
    SURFRUNINFL_ALLOCATE_VIEW(double, **, hksat, nc, NLEVGRND);
    SURFRUNINFL_ALLOCATE_VIEW(double, **, h2osoi_liq, nc, NLEVGRND);
    SURFRUNINFL_ALLOCATE_VIEW(double, **, h2osoi_ice, nc, NLEVGRND);

    // ── 1D state ──
    SURFRUNINFL_ALLOCATE_VIEW(double, *, wtfact, nc);
    SURFRUNINFL_ALLOCATE_VIEW(double, *, zwt, nc);
    SURFRUNINFL_ALLOCATE_VIEW(double, *, zwt_perched, nc);
    SURFRUNINFL_ALLOCATE_VIEW(double, *, frost_table, nc);
    SURFRUNINFL_ALLOCATE_VIEW(double, *, h2osfc_thresh, nc);
    SURFRUNINFL_ALLOCATE_VIEW(double, *, topo_slope, nc);
    SURFRUNINFL_ALLOCATE_VIEW(double, *, h2osfc, nc);
    SURFRUNINFL_ALLOCATE_VIEW(double, *, frac_h2osfc, nc);
    SURFRUNINFL_ALLOCATE_VIEW(double, *, frac_h2osfc_act, nc);
    SURFRUNINFL_ALLOCATE_VIEW(double, *, frac_sno_eff, nc);

    // ── Flux inputs ──
    SURFRUNINFL_ALLOCATE_VIEW(double, *, qflx_top_soil, nc);
    SURFRUNINFL_ALLOCATE_VIEW(double, *, qflx_evap_grnd, nc);
    SURFRUNINFL_ALLOCATE_VIEW(double, *, qflx_floodc, nc);
    SURFRUNINFL_ALLOCATE_VIEW(double, *, qflx_snow_h2osfc, nc);
    SURFRUNINFL_ALLOCATE_VIEW(double, *, qflx_ev_soil, nc);
    SURFRUNINFL_ALLOCATE_VIEW(double, *, qflx_ev_h2osfc, nc);

    // ── Gridcell level ──
    SURFRUNINFL_ALLOCATE_VIEW(double, *, fover, ng);

    // ── Filters ──
    SURFRUNINFL_ALLOCATE_VIEW(int, *, filter_hydrologyc, nfc_h);
    if (nfc_u > 0)
      SURFRUNINFL_ALLOCATE_VIEW(int, *, filter_urbanc, nfc_u);

    // ── Outputs ──
    SURFRUNINFL_ALLOCATE_VIEW(double, *, qflx_surf, nc);
    SURFRUNINFL_ALLOCATE_VIEW(double, *, fsat, nc);
    SURFRUNINFL_ALLOCATE_VIEW(double, *, fcov, nc);
    SURFRUNINFL_ALLOCATE_VIEW(double, **, fracice, nc, NLEVGRND);
    SURFRUNINFL_ALLOCATE_VIEW(double, **, icefrac, nc, NLEVGRND);
    SURFRUNINFL_ALLOCATE_VIEW(double, **, eff_porosity, nc, NLEVGRND);
    SURFRUNINFL_ALLOCATE_VIEW(double, *, qflx_infl, nc);
    SURFRUNINFL_ALLOCATE_VIEW(double, *, qflx_h2osfc_surf, nc);
    SURFRUNINFL_ALLOCATE_VIEW(double, *, qflx_gross_infl_soil, nc);
    SURFRUNINFL_ALLOCATE_VIEW(double, *, qflx_gross_evap_soil, nc);
  }
};

#undef SURFRUNINFL_DECLARE_VIEW
#undef SURFRUNINFL_ALLOCATE_VIEW

} // namespace ELMXX

#endif // ELMXX_SURFRUNINFL_DATA_H
