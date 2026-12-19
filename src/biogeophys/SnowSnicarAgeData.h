#ifndef KELM_SNOW_SNICAR_AGE_DATA_H
#define KELM_SNOW_SNICAR_AGE_DATA_H

/// @file SnowSnicarAgeData.h
/// Kokkos view struct for snow grain-size evolution (ELM SnowAge_grain).
///
/// This is the missing half of the SNICAR pair: SNICAR reads snw_rds, and
/// without this the radius never changes, so the solver would be handed a
/// permanently fresh 54.526 um grain and would return a permanently high
/// albedo. Grain growth is what makes old snow dark.
///
/// LAYER INDEXING: ELM-ordered slots 0..NLEVSNO-1 with NLEVSNO-1
/// soil-adjacent, matching SnowSnicarRTData.h and the recorded diagnostics.

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Aging lookup table axes (ELM idx_T_max / idx_Tgrd_max / idx_rhos_max).
constexpr int IDX_T_MAX    = 11;
constexpr int IDX_TGRD_MAX = 31;
constexpr int IDX_RHOS_MAX = 8;

/// Maximum allowed effective radius [microns]; SNW_RDS_MIN is in Constants.h.
constexpr double SNW_RDS_MAX = 1500.0;
/// Effective radius assigned to re-frozen liquid water [microns].
/// ELM picks 1500 with firn enabled and 1000 without; no firn here.
constexpr double SNW_RDS_REFRZ = 1000.0;

/// Brun (1989) wet-growth coefficients. C1 is deliberately zero -- dry
/// growth is handled by the lookup table instead, and keeping both would
/// double-count the offset.
constexpr double C1_LIQ_BRUN89 = 0.0;
constexpr double C2_LIQ_BRUN89 = 4.22e-13;


/// Best-fit grain growth parameters, resident on device.
///
/// Layout [T][Tgrd][rhos], which is the NetCDF file's own (T, dTdz, sno_dns)
/// C ordering and the same memory as Fortran's snowage_tau(rhos, Tgrd, T).
/// Verified against ELM's startup diagnostic: tau/kappa/drdt0 at
/// (rhos=3, Tgrd=11, T=9) 1-based reproduce 6.320580029826786,
/// 1.5669689418953008 and 5.487275502742264 exactly.
struct SnowAgeTables {
  DECLARE_DEVICE_VIEW(3DR8, tau);      // [hour]
  DECLARE_DEVICE_VIEW(3DR8, kappa);    // [unitless]
  DECLARE_DEVICE_VIEW(3DR8, drdt0);    // [um hr-1]

  SnowAgeTables() = default;

  void allocate() {
    ALLOCATE_DEVICE_VIEW_UNINIT(tau,   Array3DR8, IDX_T_MAX, IDX_TGRD_MAX, IDX_RHOS_MAX)
    ALLOCATE_DEVICE_VIEW_UNINIT(kappa, Array3DR8, IDX_T_MAX, IDX_TGRD_MAX, IDX_RHOS_MAX)
    ALLOCATE_DEVICE_VIEW_UNINIT(drdt0, Array3DR8, IDX_T_MAX, IDX_TGRD_MAX, IDX_RHOS_MAX)
  }
};


/// Column-level I/O for the grain-size update.
struct SnowAgeData {
  int numCols;
  double dtime;   ///< [s]
  bool modal_aer = false;   ///< ELM's MODAL_AER guard on dr_fresh

  // ── Inputs ───────────────────────────────────────────────────────
  /// Which of ELM's two column filters this column belongs to:
  ///   1 = snowc    (has snow layers; the aging loop runs)
  ///   2 = nosnowc  (no snow layers; only the fresh-radius reset applies)
  ///   0 = neither  (SnowAge_grain never touches it)
  ///
  /// This is recorded rather than derived. On 1x1_glc only 227 of the 454
  /// samples with snl < 0 are in snowc, and columns outside both filters can
  /// carry several kg/m2 of snow that ELM still leaves alone -- so inferring
  /// membership from snl or h2osno gets it wrong in both directions.
  DECLARE_DEVICE_VIEW(1DI4, filt_flag);
  DECLARE_DEVICE_VIEW(1DI4, snl);              // negative snow layer count
  DECLARE_DEVICE_VIEW(1DI4, do_capsnow);       // 1 = snow capping active
  DECLARE_DEVICE_VIEW(1DR8, frac_sno);         // effective snow cover fraction
  DECLARE_DEVICE_VIEW(1DR8, h2osno);           // column snow mass [kg/m2]
  DECLARE_DEVICE_VIEW(1DR8, qflx_snow_grnd);   // snowfall to ground [kg/m2/s]
  DECLARE_DEVICE_VIEW(1DR8, qflx_snwcp_ice);   // capped snow flux [kg/m2/s]
  /// (ncol, NLEVSNO+1): snow thicknesses plus the first soil layer. The
  /// bottom snow layer interpolates its temperature against the soil below,
  /// so dz must extend one slot past the pack.
  DECLARE_DEVICE_VIEW(2DR8, dz);
  /// (ncol, NLEVSNO+1): snow layers plus the first soil layer, which the
  /// bottom snow layer's temperature gradient reaches into.
  DECLARE_DEVICE_VIEW(2DR8, t_soisno);
  DECLARE_DEVICE_VIEW(2DR8, h2osoi_liq);       // (ncol, NLEVSNO) [kg/m2]
  DECLARE_DEVICE_VIEW(2DR8, h2osoi_ice);       // (ncol, NLEVSNO) [kg/m2]
  DECLARE_DEVICE_VIEW(2DR8, qflx_snofrz_lyr);  // (ncol, NLEVSNO) [kg/m2/s]

  // ── In/out ───────────────────────────────────────────────────────
  DECLARE_DEVICE_VIEW(2DR8, snw_rds);          // (ncol, NLEVSNO) radius [um]

  // ── Diagnostic outputs (top snow layer) ──────────────────────────
  DECLARE_DEVICE_VIEW(1DR8, snot_top);         // top layer temperature [K]
  DECLARE_DEVICE_VIEW(1DR8, dTdz_top);         // top layer gradient [K/m]
  DECLARE_DEVICE_VIEW(1DR8, snw_rds_top);      // top layer radius [um]
  DECLARE_DEVICE_VIEW(1DR8, sno_liq_top);      // top layer liquid fraction

  SnowAgeData() : numCols(0), dtime(0.0) {}

  SnowAgeData(int nc, double dt) : numCols(nc), dtime(dt) {
    ALLOCATE_DEVICE_VIEW_UNINIT(filt_flag,       Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(snl,             Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(do_capsnow,      Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(frac_sno,        Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osno,          Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_snow_grnd,  Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_snwcp_ice,  Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(dz,              Array2DR8, nc, NLEVSNO + 1)
    ALLOCATE_DEVICE_VIEW_UNINIT(t_soisno,        Array2DR8, nc, NLEVSNO + 1)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osoi_liq,      Array2DR8, nc, NLEVSNO)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osoi_ice,      Array2DR8, nc, NLEVSNO)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_snofrz_lyr, Array2DR8, nc, NLEVSNO)
    ALLOCATE_DEVICE_VIEW_UNINIT(snw_rds,         Array2DR8, nc, NLEVSNO)
    ALLOCATE_DEVICE_VIEW_UNINIT(snot_top,        Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(dTdz_top,        Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(snw_rds_top,     Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(sno_liq_top,     Array1DR8, nc)
  }
};

} // namespace KELM

#endif // KELM_SNOW_SNICAR_AGE_DATA_H
