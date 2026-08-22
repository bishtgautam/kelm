#ifndef ELMXX_SNICAR_DATA_H
#define ELMXX_SNICAR_DATA_H

/// @file SnicarData.h
/// Kokkos view struct for the SNICAR-AD snow radiative transfer kernel.
///
/// PORT SCOPE: CLEAN SNOW. ELM's SNICAR_AD_RT carries eight aerosol species
/// (black carbon x2, organic carbon x2, dust x4) through the Mie mixing that
/// builds each layer's optical properties. Measured on 1x1_glc by enabling
/// use_snicar_frc and differencing ELM's own zero-aerosol albsnd_pur against
/// albsnd, those aerosols move snow albedo by 0.0021 in the visible and
/// 0.0003 in the NIR on average (0.03 at worst) -- against the 0.31 error
/// they are being brought in to remove. So this port runs with zero aerosol
/// mass, which collapses the ~110-line weighted-Mie block to
///     tau = tau_snw,  omega = ss_alb_snw,  g = asm_prm_snw
/// and drops the BC/OC/dust optics tables entirely. Adding them back is a
/// contained change: restore the mixing sums and the six per-species arrays.
///
/// LAYER INDEXING. SNICAR is defined on snow layers only. ELM addresses them
/// -nlevsno+1..0 with 0 soil-adjacent; this struct uses ELM-ordered slots
/// 0..NLEVSNO-1 (slot NLEVSNO-1 soil-adjacent), matching the recorded
/// diagnostics, NOT the H7 convention used by the snow hydrology kernels.
/// ElmSnowSlot() in SnowIndexing.h bridges the two.

#include "private/Constants.h"
#include "private/DataTypes.h"
#include "private/KokkosViewMacros.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

/// Spectral bands used internally by SNICAR (1 visible + 4 NIR).
constexpr int NUMRAD_SNW = 5;
/// First and last NIR band, 0-based (ELM's nir_bnd_bgn=2, nir_bnd_end=5).
constexpr int NIR_BND_BGN = 1;
constexpr int NIR_BND_END = 4;
/// Grain-radius axis of the Mie lookup table [microns].
constexpr int SNW_RDS_MIN_TBL = 30;
constexpr int SNW_RDS_MAX_TBL = 1500;
constexpr int IDX_MIE_SNW_MX  = SNW_RDS_MAX_TBL - SNW_RDS_MIN_TBL + 1;  // 1471

// NUMRAD (2) and SNW_RDS_MIN (54.526) already live in Constants.h.
/// Minimum snow mass for which RT is attempted [kg/m2].
constexpr double MIN_SNW = 1.0e-30;

/// Grain shape. ELM's default is hexagonal_plate, not sphere -- so the
/// non-spherical asymmetry-factor correction is live, not dead code.
constexpr int SNOW_SHAPE_SPHERE          = 1;
constexpr int SNOW_SHAPE_SPHEROID        = 2;
constexpr int SNOW_SHAPE_HEXAGONAL_PLATE = 3;
constexpr int SNOW_SHAPE_KOCH_SNOWFLAKE  = 4;

/// Incident-flux flag.
constexpr int FLG_SLR_DIRECT  = 1;
constexpr int FLG_SLR_DIFFUSE = 2;


/// Mie lookup tables for pure ice grains, resident on device.
///
/// Layout (bnd, rds) with rds the (radius - SNW_RDS_MIN_TBL) index, matching
/// the NetCDF file's (wvl, radius_um) ordering. Loaded once from the fixture
/// written by tools/extract_snicar_optics.py.
struct SnicarOptics {
  DECLARE_DEVICE_VIEW(2DR8, ss_alb_drc);       // single-scatter albedo, direct
  DECLARE_DEVICE_VIEW(2DR8, asm_prm_drc);      // asymmetry parameter, direct
  DECLARE_DEVICE_VIEW(2DR8, ext_cff_mss_drc);  // mass extinction [m2/kg], direct
  DECLARE_DEVICE_VIEW(2DR8, ss_alb_dfs);       // single-scatter albedo, diffuse
  DECLARE_DEVICE_VIEW(2DR8, asm_prm_dfs);      // asymmetry parameter, diffuse
  DECLARE_DEVICE_VIEW(2DR8, ext_cff_mss_dfs);  // mass extinction [m2/kg], diffuse

  SnicarOptics() = default;

  void allocate() {
    ALLOCATE_DEVICE_VIEW_UNINIT(ss_alb_drc,      Array2DR8, NUMRAD_SNW, IDX_MIE_SNW_MX)
    ALLOCATE_DEVICE_VIEW_UNINIT(asm_prm_drc,     Array2DR8, NUMRAD_SNW, IDX_MIE_SNW_MX)
    ALLOCATE_DEVICE_VIEW_UNINIT(ext_cff_mss_drc, Array2DR8, NUMRAD_SNW, IDX_MIE_SNW_MX)
    ALLOCATE_DEVICE_VIEW_UNINIT(ss_alb_dfs,      Array2DR8, NUMRAD_SNW, IDX_MIE_SNW_MX)
    ALLOCATE_DEVICE_VIEW_UNINIT(asm_prm_dfs,     Array2DR8, NUMRAD_SNW, IDX_MIE_SNW_MX)
    ALLOCATE_DEVICE_VIEW_UNINIT(ext_cff_mss_dfs, Array2DR8, NUMRAD_SNW, IDX_MIE_SNW_MX)
  }
};


/// Column-level I/O for one SNICAR call (one incident-flux flavour).
struct SnicarData {
  int numCols;
  int flg_slr_in;   ///< 1 = direct beam, 2 = diffuse
  int snow_shape;   ///< SNOW_SHAPE_* ; ELM default is hexagonal plate

  // ── Inputs ───────────────────────────────────────────────────────
  DECLARE_DEVICE_VIEW(1DI4, snl);          // negative snow layer count
  DECLARE_DEVICE_VIEW(1DR8, coszen);       // cosine solar zenith [-]
  DECLARE_DEVICE_VIEW(1DR8, h2osno);       // total column snow mass [kg/m2]
  DECLARE_DEVICE_VIEW(2DR8, h2osno_liq);   // (ncol, NLEVSNO) liquid [kg/m2]
  DECLARE_DEVICE_VIEW(2DR8, h2osno_ice);   // (ncol, NLEVSNO) ice [kg/m2]
  DECLARE_DEVICE_VIEW(2DR8, snw_rds);      // (ncol, NLEVSNO) grain radius [um]
  DECLARE_DEVICE_VIEW(2DR8, albsfc);       // (ncol, NUMRAD) underlying albedo

  // ── Outputs ──────────────────────────────────────────────────────
  DECLARE_DEVICE_VIEW(2DR8, albout);       // (ncol, NUMRAD) snow albedo
  /// Absorbed flux per unit incident, (ncol, NLEVSNO+1, NUMRAD). The trailing
  /// slot NLEVSNO is the ground beneath the pack, ELM's interface index 1.
  DECLARE_DEVICE_VIEW(3DR8, flx_abs);

  SnicarData() : numCols(0), flg_slr_in(FLG_SLR_DIRECT),
                 snow_shape(SNOW_SHAPE_HEXAGONAL_PLATE) {}

  SnicarData(int nc, int flg, int shape)
      : numCols(nc), flg_slr_in(flg), snow_shape(shape) {
    ALLOCATE_DEVICE_VIEW_UNINIT(snl,        Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(coszen,     Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osno,     Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osno_liq, Array2DR8, nc, NLEVSNO)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osno_ice, Array2DR8, nc, NLEVSNO)
    ALLOCATE_DEVICE_VIEW_UNINIT(snw_rds,    Array2DR8, nc, NLEVSNO)
    ALLOCATE_DEVICE_VIEW_UNINIT(albsfc,     Array2DR8, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW_UNINIT(albout,     Array2DR8, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW_UNINIT(flx_abs,    Array3DR8, nc, NLEVSNO + 1, NUMRAD)
  }
};

} // namespace ELMXX

#endif // ELMXX_SNICAR_DATA_H
