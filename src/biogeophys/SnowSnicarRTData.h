#ifndef KELM_SNOW_SNICAR_RT_DATA_H
#define KELM_SNOW_SNICAR_RT_DATA_H

/// @file SnowSnicarRTData.h
/// Kokkos view struct for the SNICAR-AD snow radiative transfer kernel.
///
/// PORT SCOPE: AEROSOLS ARE IN (2026-09-09). This ran clean-snow until then,
/// on the strength of a measurement that aerosols move snow albedo by 0.0021
/// visible / 0.0003 NIR. That number was real but it was taken entirely on
/// the JANUARY reference binary, and it does not survive the season: ELM's
/// own albsnd_hst on 1x1_glc falls 0.9614 (Jan) -> 0.9146 (Mar) -> 0.8492
/// (Apr) as aerosol accumulates, against a grain radius that is FINER in
/// March than January -- so grain size cannot be the cause, and visible
/// albedo is only weakly grain-dependent in any case. Clean snow is what made
/// kELM's pack ~11% too bright in the visible and melt out a month late
/// (G26).
///
/// MASS, NOT CONCENTRATION. ELM carries mss_cnc_aer (kg aerosol / kg snow)
/// and forms L_aer = L_snw * mss_cnc. Since AerosolMod defines the
/// concentration as mss / (h2osoi_ice + h2osoi_liq) with no floor or clamp
/// (AerosolMod.F90:108,137) and L_snw is that same sum, the round trip
/// cancels exactly and L_aer IS the layer mass. So this struct carries the
/// masses and skips the concentration array entirely -- one fewer state to
/// keep in step.
///
/// AerosolMasses' snow-capping correction, which rescales the top layer's
/// aerosol mass by snowmass/(snowmass + qflx_snwcp_ice*dtime) when snow is
/// capped, mutates state and so is not here: AerosolMassesCappingColumn
/// (SnowHydrologyImpl.h), run after the snow layers are rebuilt.
///
/// LAYER INDEXING. SNICAR is defined on snow layers only. ELM addresses them
/// -nlevsno+1..0 with 0 soil-adjacent; this struct uses ELM-ordered slots
/// 0..NLEVSNO-1 (slot NLEVSNO-1 soil-adjacent), matching the recorded
/// diagnostics, NOT the H7 convention used by the snow hydrology kernels.
/// ElmSnowSlot() in SnowIndexing.h bridges the two.

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Spectral bands used internally by SNICAR (1 visible + 4 NIR).
constexpr int NUMRAD_SNW = 5;
/// First and last NIR band, 0-based (ELM's nir_bnd_bgn=2, nir_bnd_end=5).
constexpr int NIR_BND_BGN = 1;
constexpr int NIR_BND_END = 4;
/// Grain-radius axis of the Mie lookup table [microns].
constexpr int SNW_RDS_MIN_TBL = 30;
constexpr int SNW_RDS_MAX_TBL = 1500;
constexpr int IDX_MIE_SNW_MX  = SNW_RDS_MAX_TBL - SNW_RDS_MIN_TBL + 1;  // 1471

/// Snow grain sizes in the table of BC absorption enhancement (MODAL_AER).
constexpr int NICE_BCINT = 8;

// NUMRAD (2) and SNW_RDS_MIN (54.526) already live in Constants.h.
/// Minimum snow mass for which RT is attempted [kg/m2].
constexpr double MIN_SNW = 1.0e-30;

/// Grain shape. ELM's default is hexagonal_plate, not sphere -- so the
/// non-spherical asymmetry-factor correction is live, not dead code.
constexpr int SNOW_SHAPE_SPHERE          = 1;
constexpr int SNOW_SHAPE_SPHEROID        = 2;
constexpr int SNOW_SHAPE_HEXAGONAL_PLATE = 3;
constexpr int SNOW_SHAPE_KOCH_SNOWFLAKE  = 4;

/// Aerosol species carried through the Mie mixing, in ELM's order:
///   0 BC hydrophillic   1 BC hydrophobic
///   2 OC hydrophillic   3 OC hydrophobic
///   4-7 dust bins 1-4
/// This order is shared with the optics fixture and with SnowHydrology's
/// mss_* deposition; see extract_snicar_tables.py.
constexpr int NAER_SNW = 8;
/// ELM's DO_SNO_OC (SnowSnicarMod.F90:41): organic carbon is carried in the
/// pack (deposition, scavenging, h0) but NOT shown to the radiation --
/// SurfaceAlbedoMod leaves species 3-4 of the feedback array zero. Applied in
/// SnicarAdRt so that SNICAR's input stays the snowpack's real state.
constexpr bool DO_SNO_OC = false;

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

  // Aerosol Mie parameters, (species, band). No grain-radius axis: an
  // aerosol particle's optics do not depend on the snow grain around it.
  DECLARE_DEVICE_VIEW(2DR8, ss_alb_aer);       // single-scatter albedo
  DECLARE_DEVICE_VIEW(2DR8, asm_prm_aer);      // asymmetry parameter
  DECLARE_DEVICE_VIEW(2DR8, ext_cff_mss_aer);  // mass extinction [m2/kg]
  /// Absorption enhancement of BC inside ice grains, (ice grain size, band).
  /// 1 everywhere unless kelm_modal_aer, so the bulk optics are unchanged.
  // ELM: SnowSnicarMod bcenh, at BC size index 2 (100 nm)
  DECLARE_DEVICE_VIEW(2DR8, bcint_enh);

  SnicarOptics() = default;

  void allocate() {
    ALLOCATE_DEVICE_VIEW_UNINIT(ss_alb_drc,      Array2DR8, NUMRAD_SNW, IDX_MIE_SNW_MX)
    ALLOCATE_DEVICE_VIEW_UNINIT(asm_prm_drc,     Array2DR8, NUMRAD_SNW, IDX_MIE_SNW_MX)
    ALLOCATE_DEVICE_VIEW_UNINIT(ext_cff_mss_drc, Array2DR8, NUMRAD_SNW, IDX_MIE_SNW_MX)
    ALLOCATE_DEVICE_VIEW_UNINIT(ss_alb_dfs,      Array2DR8, NUMRAD_SNW, IDX_MIE_SNW_MX)
    ALLOCATE_DEVICE_VIEW_UNINIT(asm_prm_dfs,     Array2DR8, NUMRAD_SNW, IDX_MIE_SNW_MX)
    ALLOCATE_DEVICE_VIEW_UNINIT(ext_cff_mss_dfs, Array2DR8, NUMRAD_SNW, IDX_MIE_SNW_MX)
    ALLOCATE_DEVICE_VIEW(ss_alb_aer,      Array2DR8, NAER_SNW, NUMRAD_SNW)
    ALLOCATE_DEVICE_VIEW(asm_prm_aer,     Array2DR8, NAER_SNW, NUMRAD_SNW)
    ALLOCATE_DEVICE_VIEW(ext_cff_mss_aer, Array2DR8, NAER_SNW, NUMRAD_SNW)
    ALLOCATE_DEVICE_VIEW_UNINIT(bcint_enh, Array2DR8, NICE_BCINT, NUMRAD_SNW)
    Kokkos::deep_copy(bcint_enh, 1.0);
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
  /// Aerosol mass per layer, (ncol, NLEVSNO, NAER_SNW) [kg/m2]. This is
  /// ELM's L_aer directly -- see the MASS, NOT CONCENTRATION note above.
  DECLARE_DEVICE_VIEW(3DR8, mss_aer);
  /// fineTOP (ELM: use_finetop_rad): scale the snow mass by cos(slope)
  /// before the radiative transfer. cos_slope (ncol) is read only then.
  bool use_finetop = false;
  DECLARE_DEVICE_VIEW(1DReal, cos_slope);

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
    // Zero-initialised, not uninit: a build that forgets to push the masses
    // then runs clean snow, which is the old behaviour, rather than reading
    // garbage optical depths.
    ALLOCATE_DEVICE_VIEW(mss_aer,   Array3DR8, nc, NLEVSNO, NAER_SNW)
    ALLOCATE_DEVICE_VIEW_UNINIT(albout,     Array2DR8, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW_UNINIT(flx_abs,    Array3DR8, nc, NLEVSNO + 1, NUMRAD)
  }
};

} // namespace KELM

#endif // KELM_SNOW_SNICAR_RT_DATA_H
