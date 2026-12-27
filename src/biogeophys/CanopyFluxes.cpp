/// @file CanopyFluxes.cpp
/// Kokkos parallel_for launch for CanopyFluxes (vegetated patches).
///
/// Single kernel: CanopyFluxesPatch — per-patch with frac_veg_nosno guard.
///
/// Invoked from the C API via kELMComputeCanopyFluxes().

#include "main/ELMImpl.h"
#include "main/ColumnSurface.h"
#include "biogeophys/CanopyFluxesImpl.h"
#include "biogeophys/IrrigationImpl.h"
#include "utils/Timers.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Launch CanopyFluxes over all natural-vegetation patches.
///
/// First zeros all output fields for every patch (matching Fortran's
/// initialisation of shared fields).  Then computes the full kernel
/// only for vegetated patches (frac_veg_nosno != 0).
// ELM: CanopyFluxesMod :: CanopyFluxes (driver)
void ComputeCanopyFluxes(_p_kELM &elm, const ColumnSurfaceRef &s, const Real dtime) {
  // The phase-1 flux kernels read the NLEVTOT t_soisno mirror for the top
  // snow layer. CanopyHydrology may have just created that layer in this
  // same step, writing only t_soisno_sno, so refresh first (G5).
  ::RefreshCombinedFromSplitCol(s.col, s.nc);
  const int nPatches = s.np;
  const auto col   = s.col;
  const auto patch = s.patch;
  // Captured by value: the lambda runs on device and cannot dereference elm.
  const bool usePhoto = elm.usePhotosynthesis;
  const PhotoUniform photoUniform = elm.photoUniform;
  const bool usePhs = elm.useHydrStress && usePhoto;
  const bool crop_on = s.crop != nullptr;
  const auto crop_pft = elm.bgcPar.crop_pft;  // read on the crop surface only

  // Irrigation demand (crop plan C6), where ELM computes it: after the root
  // stress (kELM's runs at the top of the step), before the aerodynamics.
  // Crop surface only; at local 06:00 it restarts the day's irrigation.
  if (s.crop != nullptr) {
    KELM_TIMER("kELM::CanopyFluxes::IrrigationDemand", 1);
    const CropPatchData crop = *s.crop;
    const int time = elm.stepTod;
    const int idt = static_cast<int>(dtime);
    const Real firrig = elm.irrigFirrig;
    Kokkos::parallel_for(
        "IrrigationDemand", nPatches, KOKKOS_LAMBDA(const int p) {
          if (patch.frac_veg_nosno(p) != 0)
            IrrigationDemandPatch(p, col, patch, crop, time, idt, firrig);
        });
  }

  // ELM reduces the canopy displacement and roughness for sparse canopies
  // before starting the canopy-flux iteration.  These are persistent patch
  // state variables, so do this once per timestep rather than per Newton
  // iteration.  (CanopyFluxesMod.F90, "Modify aerodynamic parameters for
  // sparse/dense canopy".)
  {
  KELM_TIMER("kELM::CanopyFluxes::AerodynamicAdjustment", 1);
  constexpr Real tlsai_crit = 2.0;
  constexpr Real alpha_aero = 1.0;
  const Real aero_denominator = 1.0 - alpha_aero * Kokkos::exp(-tlsai_crit);
  Kokkos::parallel_for(
      "CanopyFluxesAerodynamicAdjustment", nPatches,
      KOKKOS_LAMBDA(const int p) {
        // ELM: PhotosynthesisType :: photosyns_vars_TimeStepInit zeroes
        // psn (not lmr) on every non-lake patch; CanopyFluxes then sets the
        // vegetated ones (B7a). A leafless patch keeps its old lmr, as ELM.
        if (patch.photoCN.psnsun.data() != nullptr) {
          patch.photoCN.psnsun(p) = 0.0;
          patch.photoCN.psnsha(p) = 0.0;
        }
        if (patch.frac_veg_nosno(p) != 0) {
          const int c = patch.patch_column(p);
          const Real lt = Kokkos::fmin(patch.elai(p) + patch.esai(p), tlsai_crit);
          const Real egvf = (1.0 - alpha_aero * Kokkos::exp(-lt)) /
                            aero_denominator;
          patch.displa(p) *= egvf;
          patch.z0mv(p) = Kokkos::exp(egvf * Kokkos::log(patch.z0mv(p)) +
                                      (1.0 - egvf) * Kokkos::log(col.z0mg(c)));
          patch.z0hv(p) = patch.z0mv(p);
          patch.z0qv(p) = patch.z0mv(p);
        }
      });
  }

  // The soil-to-root conductance, from the last soil water solve. ELM forms it
  // in every iteration, from inputs that do not change within the step.
  // ELM: PhotosynthesisMod :: PhotosynthesisHydraulicStress (root-soil interface conductance)
  if (usePhs) {
    KELM_TIMER("kELM::CanopyFluxes::SoilRootConductance", 1);
    Kokkos::parallel_for(
        "SoilRootConductance", nPatches, KOKKOS_LAMBDA(const int p) {
          if (patch.frac_veg_nosno(p) == 0) return;
          const int c = patch.patch_column(p);
          for (int j = 0; j < NLEVSOI; ++j)
            patch.phs.k_soil_root(p, j) = SoilRootConductance(
                j, patch.tlai(p), patch.tsai(p), patch.ps_slatop(p),
                patch.phs.froot_leaf(p), patch.phs.krmax(p), patch.rootfr(p, j),
                col.thermal.dz_soi(c, j), col.thermal.zc_soi(c, j), col.hksat(c, j),
                col.phs.hk_l(c, j), col.phs.smp_l(c, j),
                patch.phs.psi50(p, PhsCon::ROOT), patch.phs.ck(p, PhsCon::ROOT));
        });
  }

  KELM_TIMER("kELM::CanopyFluxes::Patch", 1);
  // Zero and compute outputs only for vegetated patches.
  // Bare-ground patches are left untouched (BareGroundFluxes handles them).
  Kokkos::parallel_for(
      "CanopyFluxesPatch", nPatches,
      KOKKOS_LAMBDA(const int p) {
        if (patch.frac_veg_nosno(p) != 0) {
          // Zero outputs for this vegetated patch
          patch.ram1(p)             = 0.0;
          patch.rb1(p)              = 0.0;
          patch.ustar(p)           = 0.0;
          patch.obu(p)             = 0.0;
          patch.um_patch(p)        = 0.0;
          patch.taux(p)             = 0.0;
          patch.tauy(p)             = 0.0;
          patch.eflx_sh_veg(p)    = 0.0;
          patch.eflx_sh_grnd(p)   = 0.0;
          patch.eflx_sh_tot(p)    = 0.0;
          patch.eflx_sh_snow(p)   = 0.0;
          patch.eflx_sh_soil(p)   = 0.0;
          patch.eflx_sh_h2osfc(p) = 0.0;
          patch.qflx_evap_veg(p)  = 0.0;
          patch.qflx_evap_soi(p)  = 0.0;
          patch.qflx_evap_tot(p)  = 0.0;
          patch.qflx_tran_veg(p)  = 0.0;
          patch.qflx_ev_snow(p)   = 0.0;
          patch.qflx_ev_soil(p)   = 0.0;
          patch.qflx_ev_h2osfc(p) = 0.0;
          patch.dlrad(p)           = 0.0;
          patch.ulrad(p)           = 0.0;
          patch.cgrnds(p)          = 0.0;
          patch.cgrndl(p)          = 0.0;
          patch.cgrnd(p)           = 0.0;
          patch.t_ref2m(p)         = 0.0;
          patch.q_ref2m(p)         = 0.0;
          patch.rh_ref2m(p)        = 0.0;
          patch.rssun(p)           = 0.0;
          patch.rssha(p)           = 0.0;

          const bool soybean = crop_on && crop_pft(patch.patch_itype(p)).soybean == 1.0;
          CanopyFluxesPatch(p, col, patch, dtime, usePhoto, photoUniform, soybean, usePhs);
        } else {
          // LEAFLESS PATCHES. ELM does this inside CanopyFluxes
          // (CanopyFluxesMod.F90, the frac_veg_nosno == 0 branch): the canopy
          // is switched off and the leaf is pinned to the air temperature.
          //
          // kELM skipped these patches entirely, so t_veg kept its 283 K
          // InitCold value. t_veg sets qsatl, and saturation vapour pressure
          // roughly doubles per 10 K, so a leaf 30 K too warm inflates the
          // leaf-to-air humidity gradient enormously. On the 1x1_glc cold
          // start that produced qflx_evap_soi = 1.4e-3 against ELM's 2.9e-5
          // and stripped half the top soil layer in the first step (G6).
          //
          // Invisible to test_canflx_val, which skips frac_veg_nosno == 0
          // patches -- the branch had no coverage at all.
          // Only t_veg. ELM's branch also zeroes btran and sets rssun/rssha,
          // but in ELM btran is computed inside CanopyFluxes, whereas kELM
          // has a separate RootStress kernel that owns it -- zeroing it here
          // clobbers that kernel's result and breaks test_rootstress_val.
          const int c = patch.patch_column(p);
          patch.t_veg(p) = col.snowsoil.forc_t_col(c);
        }
      });
  Kokkos::fence();
}

} // namespace KELM
