/// @file test_canflx_val.cpp
/// Data-driven validation of CanopyFluxes kernel against Fortran reference.
///
/// CanopyFluxes requires cantemp outputs (displa, z0mv, z0hv, z0qv) that lack
/// dedicated setters, so we first run CanopyTemperature then overlay canflx
/// inputs.  Only vegetated patches (frac_veg_nosno != 0) are compared.

#include "ValidationFixture.h"
#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>
#include <iostream>

using namespace kelm;

static constexpr int NLEVSOI = 10;

class CanFlxValidation : public ValidationFixture {
protected:
  static constexpr double RTOL = 1.0e-8;
  static constexpr double DTIME = 1800.0;

  /// Feed ELM's own per-iteration stomatal resistances into the kernel.
  ///
  /// CanopyFluxes READS rssun_iter/rssha_iter -- one value per Newton
  /// iteration, (patch, ITMAX) -- and does not compute them: in ELM they come
  /// from Photosynthesis, which kELM has not ported. Left unset the views are
  /// zero, and zero stomatal resistance is not "no stomatal model", it is
  /// stomata held wide open. So without this the kernel was being graded on a
  /// different physical problem from the one ELM solved.
  ///
  /// This test previously skipped rssun/rssha with the note "iteration data
  /// not in diagnostic binary". That is no longer true -- canflx_iter:rssun
  /// and canflx_iter:rssha are recorded at (patch, ITMAX), the full
  /// trajectory. Feeding them isolates the consumer: with ELM's resistances
  /// in, any remaining disagreement is CanopyFluxes itself, and once
  /// Photosynthesis is ported the same records grade the producer.
  void set_stomatal_resistance(kELMType elm, int ts) {
    RecordMap iter;
    iter["rssun"] = &reader().get(ts, "canflx_iter:rssun");
    iter["rssha"] = &reader().get(ts, "canflx_iter:rssha");
    set_patch_2d(elm, iter, {{"rssun", kELMSetRssunIter},
                             {"rssha", kELMSetRsshaIter}});
  }

  /// Set cantemp inputs from the cantemp binary data.
  void set_cantemp_inputs(kELMType elm, int ts) {
    kELMErrorCode ierr;
    auto inputs = reader().get_inputs("cantemp", ts);

    set_col_int(elm, inputs, {{"snl", kELMSetSnl}});
    set_col_1d(elm, inputs, {
      {"frac_sno", kELMSetFracSno}, {"frac_sno_eff", kELMSetFracSnoEff},
      {"frac_h2osfc", kELMSetFracH2osfc}, {"h2osfc", kELMSetH2osfc},
      {"h2osno", kELMSetH2osno}, {"t_h2osfc", kELMSetTH2osfc},
      {"smpmin", kELMSetSmpmin}, {"soilbeta", kELMSetSoilbeta},
    });
    set_col_2d(elm, inputs, {
      {"t_soisno", kELMSetTSoisno}, {"h2osoi_liq", kELMSetH2osoiLiq},
      {"h2osoi_ice", kELMSetH2osoiIce}, {"dz", kELMSetDz},
    });
    set_col_2d(elm, inputs, {
      {"watsat", kELMSetWatsat}, {"watfc", kELMSetWatfc},
      {"sucsat", kELMSetSucsat}, {"bsw", kELMSetBsw},
    });
    set_gc_to_col(elm, inputs, {
      {"forc_pbot", kELMSetForcPbotCol}, {"forc_q", kELMSetForcQCol},
      {"forc_th", kELMSetForcThCol},
    });
    // forc_t: dual-set to column AND patch
    {
      auto gc = get_1d(inputs, "forc_t");
      auto nat_col = broadcast_gc_to_col(gc);
      kELMSetForcTCol(elm, nat_col.data(), numNatCol_, &ierr);
      auto nat_patch = broadcast_gc_to_patch(gc);
      kELMSetForcT(elm, nat_patch.data(), numNatPatch_, &ierr);
    }
    set_gc_to_patch(elm, inputs, {{"forc_hgt", kELMSetForcHgtPatch}});
    // PFT params (raw, size 17)
    {
      auto data = get_1d(inputs, "z0mr_pft");
      kELMSetZ0mrPft(elm, data.data(), static_cast<int>(data.size()), &ierr);
    }
    {
      auto data = get_1d(inputs, "displar_pft");
      kELMSetDisplarPft(elm, data.data(), static_cast<int>(data.size()), &ierr);
    }
    kELMSetPatchColumn(elm, patch_column_natural_.data(), numNatPatch_, &ierr);
    set_patch_int(elm, inputs, {
      {"patch_itype", kELMSetPatchItype},
      {"frac_veg_nosno", kELMSetFracVegNosno},
    });
    set_patch_1d(elm, inputs, {
      {"elai", kELMSetElai}, {"esai", kELMSetEsai}, {"htop", kELMSetHtop},
    });
  }

  /// BGC mode (B7a): allocate the BGC containers, so CanopyFluxes stores
  /// its converged psn/lmr, and grade them against the bgc_s0 boundary of
  /// the same step (nothing between CanopyFluxes and EcosystemDynNoLeaching1
  /// writes them). Returns the worst relative error, or -1 if not graded.
  double bgc_photo_ = -1.0, bgc_cond_ = -1.0;
  int bgc_graded_ = 0, bgc_cond_n_ = 0;

  void validate_timestep(int ts, bool photo = false, bool bgc = false) {
    auto inputs = reader().get_inputs("canflx", ts);
    auto outputs = reader().get_outputs("canflx", ts);

    kELMType elm = nullptr;
    kELMErrorCode ierr;
    kELMCreate(numNatCol_, numNatPatch_, 0, &elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // ── Phase 1: Run CanopyTemperature to populate displa, z0mv, z0hv, z0qv ──
    set_cantemp_inputs(elm, ts);
    kELMComputeCanopyTemperature(elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // ── Phase 2: Overlay CanopyFluxes-specific inputs ──
    set_col_int(elm, inputs, {{"snl", kELMSetSnl}});
    set_col_1d(elm, inputs, {
      {"snow_depth", kELMSetSnowDepth}, {"t_grnd", kELMSetTGrnd},
      {"t_h2osfc", kELMSetTH2osfc}, {"thv", kELMSetThv},
      {"emg", kELMSetEmg}, {"htvp", kELMSetHtvp},
      {"z0mg", kELMSetZ0mg}, {"qg", kELMSetQg},
      {"qg_snow", kELMSetQgSnow}, {"qg_soil", kELMSetQgSoil},
      {"qg_h2osfc", kELMSetQgH2osfc}, {"dqgdT", kELMSetDqgdT},
      {"soilbeta", kELMSetSoilbeta}, {"frac_sno_eff", kELMSetFracSnoEff},
      {"frac_h2osfc", kELMSetFracH2osfc},
    });
    set_col_2d(elm, inputs, {{"t_soisno", kELMSetTSoisno}});
    set_gc_to_col(elm, inputs, {
      {"forc_pbot", kELMSetForcPbotCol}, {"forc_q", kELMSetForcQCol},
      {"forc_th", kELMSetForcThCol}, {"forc_rho", kELMSetForcRhoCol},
      {"forc_u", kELMSetForcUCol}, {"forc_v", kELMSetForcVCol},
      {"forc_lwrad", kELMSetForcLwradCol}, {"ugust", kELMSetUgustCol},
    });

    // ── Patch-level inputs ──
    kELMSetPatchColumn(elm, patch_column_natural_.data(), numNatPatch_, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // frac_veg_nosno — keep copy for masking output comparisons
    auto fvn_nat = extract_natural_patches_int(get_int(inputs, "frac_veg_nosno"));
    kELMSetFracVegNosno(elm, fvn_nat.data(), numNatPatch_, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // itype (canflx binary uses "itype" key, not "patch_itype")
    set_patch_int(elm, inputs, {{"itype", kELMSetPatchItype}});
    set_patch_1d(elm, inputs, {
      {"elai", kELMSetElai}, {"esai", kELMSetEsai},
      {"htop", kELMSetHtop}, {"thm", kELMSetThm},
      {"forc_hgt_u_patch", kELMSetForcHgtUPatch},
      {"sabv", kELMSetSabv}, {"emv", kELMSetEmv},
      {"t_veg", kELMSetTVeg}, {"btran", kELMSetBtran},
      {"laisun", kELMSetLaisun}, {"laisha", kELMSetLaisha},
      {"fdry", kELMSetFdry}, {"fwet", kELMSetFwet},
      {"h2ocan", kELMSetH2ocan}, {"dleaf_patch", kELMSetDleaf},
    });

    if (photo) {
      if (!have_photosyn_records(ts)) {
        std::cout << "  photosun records absent at ts " << ts
                  << " -- photosynthesis mode NOT graded on this binary\n";
        kELMDestroy(&elm, &ierr);
        return;
      }
      enable_photosynthesis(elm, ts);
    } else {
      set_stomatal_resistance(elm, ts);
    }

    if (bgc) {
      kELMAllocateBgc(elm, 15, 15, 8, 10, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
    }

    // ── Compute ──
    kELMComputeCanopyFluxes(elm, DTIME, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    if (bgc) {
      // B7a: the CH4 model's ground conductance, against bgc_s0 of the same
      // step (nothing between the flux kernels and EcosystemDyn writes it).
      const auto &soilp = reader().get(ts, "bgc_s0:soilp").idata;
      const auto &ref = reader().get(ts, "bgc_s0:ch4_vars%grnd_ch4_cond_patch").data1d;
      std::vector<double> got(numNatPatch_);
      kELMGetGrndCh4Cond(elm, got.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
      for (size_t k = 0; k < soilp.size(); ++k) {
        int i = -1;
        for (int n = 0; n < numNatPatch_; ++n)
          if (natural_patch_idx_[n] == soilp[k] - 1) i = n;
        ASSERT_GE(i, 0);
        if (fvn_nat[i] == 0) continue;
        const double e = ref[k], a = got[i];
        const double r = (a == e) ? 0.0 : std::abs(a - e) / std::max(1.0e-30, std::abs(e));
        bgc_cond_ = std::max(bgc_cond_, r);
        ++bgc_cond_n_;
        EXPECT_LT(r, RTOL) << "grnd_ch4_cond ts " << ts << " patch " << soilp[k]
                           << ": kELM " << a << " ELM " << e;
      }
    }
    if (bgc) {
      const auto &soilp = reader().get(ts, "bgc_s0:soilp").idata;
      struct Q { const char *label; Getter1D get; };
      const Q qs[] = {{"photosyns_vars%psnsun_patch", kELMGetPsnsun},
                      {"photosyns_vars%psnsha_patch", kELMGetPsnsha},
                      {"photosyns_vars%lmrsun_patch", kELMGetLmrsun},
                      {"photosyns_vars%lmrsha_patch", kELMGetLmrsha}};
      for (const auto &q : qs) {
        std::vector<double> got(numNatPatch_);
        q.get(elm, got.data(), numNatPatch_, &ierr);
        ASSERT_EQ(ierr, KELM_SUCCESS);
        const auto &ref = reader().get(ts, std::string("bgc_s0:") + q.label).data1d;
        for (size_t k = 0; k < soilp.size(); ++k) {
          int i = -1;
          for (int n = 0; n < numNatPatch_; ++n)
            if (natural_patch_idx_[n] == soilp[k] - 1) i = n;
          ASSERT_GE(i, 0);
          if (fvn_nat[i] == 0) continue;  // leafless: ELM keeps an old lmr
          const double e = ref[k], a = got[i];
          const double r = (a == e) ? 0.0 : std::abs(a - e) / std::max(1.0e-30, std::abs(e));
          bgc_photo_ = std::max(bgc_photo_, r);
          ++bgc_graded_;
          EXPECT_LT(r, RTOL) << q.label << " ts " << ts << " patch " << soilp[k]
                             << ": kELM " << a << " ELM " << e;
        }
      }
    }

    // ── Compare outputs (vegetated patches only) ──
    auto check_patch_1d = [&](const char *varname, Getter1D getter_fn) {
      auto full = get_1d(outputs, varname);
      if (full.empty()) return;
      auto expected = extract_natural_patches(full);
      std::vector<double> actual(numNatPatch_);
      getter_fn(elm, actual.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
      for (int i = 0; i < numNatPatch_; ++i) {
        if (fvn_nat[i] == 0) continue;
        double exp_val = expected[i];
        if (exp_val >= 1.0e+35) continue;
        double act_val = actual[i];
        // Both negligible in absolute terms: a relative criterion divides by
        // ~0 and manufactures an enormous error out of nothing. h2ocan comes
        // out at 5e-18 kg/m2 against ELM's exact 0, which is not a
        // disagreement about canopy water, it is a disagreement about which
        // way round-off fell. Same trap as errsoi in test_soilflx_val.
        if (std::abs(exp_val) < 1.0e-14 && std::abs(act_val) < 1.0e-14) continue;
        // h2ocan is a residue: h2ocan + (qflx_tran_veg - qflx_evap_veg)*dtime,
        // terms ~1e-2 kg/m2 cancelling to ~1e-8, so a 1e-16 kg/m2 rounding
        // difference is 1e-8 relative (AD year 11, BGC replay). Graded
        // absolutely below 1e-12 kg/m2.
        if (std::string(varname) == "h2ocan" && std::abs(act_val - exp_val) < 1.0e-12) continue;
        double relerr =
            std::abs(act_val - exp_val) / std::max(1.0e-30, std::abs(exp_val));
        EXPECT_LT(relerr, RTOL)
            << varname << "[" << i << "]: actual=" << act_val
            << " expected=" << exp_val << " relerr=" << relerr;
      }
    };

    check_patch_1d("t_veg", kELMGetTVeg);
    check_patch_1d("btran", kELMGetBtran);
    check_patch_1d("eflx_sh_veg", kELMGetEflxShVeg);
    check_patch_1d("eflx_sh_grnd", kELMGetEflxShGrnd);
    check_patch_1d("eflx_sh_snow", kELMGetEflxShSnow);
    check_patch_1d("eflx_sh_soil", kELMGetEflxShSoil);
    check_patch_1d("eflx_sh_h2osfc", kELMGetEflxShH2osfc);
    check_patch_1d("qflx_evap_veg", kELMGetQflxEvapVeg);
    check_patch_1d("qflx_tran_veg", kELMGetQflxTranVeg);
    check_patch_1d("qflx_evap_soi", kELMGetQflxEvapSoi);
    check_patch_1d("qflx_ev_snow", kELMGetQflxEvSnow);
    check_patch_1d("qflx_ev_soil", kELMGetQflxEvSoil);
    check_patch_1d("qflx_ev_h2osfc", kELMGetQflxEvH2osfc);
    check_patch_1d("taux", kELMGetTaux);
    check_patch_1d("u10", kELMGetU10Dust);  // the dust model's 10-m wind (recorded since 2026-12-02)
    check_patch_1d("tauy", kELMGetTauy);
    check_patch_1d("dlrad", kELMGetDlrad);
    check_patch_1d("ulrad", kELMGetUlrad);
    check_patch_1d("cgrnds", kELMGetCgrnds);
    check_patch_1d("cgrndl", kELMGetCgrndl);
    check_patch_1d("cgrnd", kELMGetCgrnd);
    check_patch_1d("ram1", kELMGetRam1);
    check_patch_1d("rb1", kELMGetRb1);
    check_patch_1d("ustar", kELMGetUstar);
    check_patch_1d("obu", kELMGetObu);
    check_patch_1d("um", kELMGetUmPatch);
    // rssun/rssha ARE checkable: see set_stomatal_resistance below.
    check_patch_1d("rssun", kELMGetRssun);
    check_patch_1d("rssha", kELMGetRssha);
    check_patch_1d("z0mv", kELMGetZ0mv);
    check_patch_1d("z0hv", kELMGetZ0hv);
    check_patch_1d("z0qv", kELMGetZ0qv);
    check_patch_1d("displa", kELMGetDispla);
    check_patch_1d("h2ocan", kELMGetH2ocan);
    check_patch_1d("t_ref2m", kELMGetTRef2m);
    check_patch_1d("t_ref2m_r", kELMGetTRef2mR);
    check_patch_1d("q_ref2m", kELMGetQRef2m);
    check_patch_1d("rh_ref2m", kELMGetRhRef2m);
    check_patch_1d("rh_ref2m_r", kELMGetRhRef2mR);

    kELMDestroy(&elm, &ierr);
  }
};

#ifdef KELM_CANFLX_BGC
// B7a, on a BGC recording (test_canflx_bgc_val): every recorded step, the
// full CanopyFluxes solve with the CN Photosynthesis, graded on its usual
// outputs and on the converged psn/lmr BGC reads. ELM's photosun records
// hold only the first Newton iteration, so only this end-to-end replay
// grades the values BGC actually sees.
TEST_F(CanFlxValidation, BgcConvergedPhotosynthesis) {
  int steps = 0, day = 0;
  double psn_max = 0.0;
  for (int ts : reader().timesteps()) {
    try { (void)reader().get(ts, "bgc_s0:photosyns_vars%psnsun_patch"); } catch (const std::exception &) { continue; }
    if (!have_photosyn_records(ts)) continue;
    validate_timestep(ts, true, true);
    ++steps;
    const auto &psn = reader().get(ts, "bgc_s0:photosyns_vars%psnsun_patch").data1d;
    double m = 0.0;
    for (double v : psn) if (v < 1.0e30) m = std::max(m, v);
    if (m > 0.0) ++day;
    psn_max = std::max(psn_max, m);
  }
  std::cout << "  " << steps << " steps (" << day << " with psnsun > 0, max " << psn_max << "), " << bgc_graded_
            << " psn/lmr values, worst relative " << bgc_photo_ << "; grnd_ch4_cond "
            << bgc_cond_n_ << " values, worst " << bgc_cond_ << "\n";
  EXPECT_GT(day, 10);
}
#else
TEST_F(CanFlxValidation, Timestep1) { validate_timestep(1); }
// ts 0 is the cold-start pass -- the step where the coupled run loses half
// the top soil layer. Reference binaries only gained a ts-0 record once
// ELM's diag_init stopped skipping the initialization pass (G6).
TEST_F(CanFlxValidation, Timestep0) {
  // Only reference binaries written after ELM's diag_init stopped
  // skipping the initialization pass carry a ts-0 record.
  if (reader().timesteps().empty() || reader().timesteps().front() != 0)
    GTEST_SKIP() << "reference binary has no ts-0 record";
  validate_timestep(0);
}
TEST_F(CanFlxValidation, Timestep50) { validate_timestep(50); }
TEST_F(CanFlxValidation, Timestep100) { validate_timestep(100); }
TEST_F(CanFlxValidation, Timestep200) { validate_timestep(200); }

// DAYTIME timesteps, and the reason they are here.
//
// The four above are all NIGHT at this site: parsun_z is 0, so ELM's rssun is
// 0, so every sunlit comparison is 0-vs-0 and is skipped. That left the
// daylight branch of CanopyFluxes -- the branch stomatal resistance exists for
// -- entirely ungraded. At ts 26 and 28, parsun_z is ~140 W/m2 and ELM's rssun
// is 2300-2800 s/m against rssha of 4500-6200.
TEST_F(CanFlxValidation, Timestep26Daytime) { validate_timestep(26); }
TEST_F(CanFlxValidation, Timestep28Daytime) { validate_timestep(28); }

// The same timesteps with the PORTED Photosynthesis computing the stomatal
// resistances inside the Newton loop, instead of being handed ELM's. This is
// the end-to-end check: an error in the leaf model, or in when it is called
// within the iteration, compounds here rather than cancelling.
TEST_F(CanFlxValidation, Timestep26Photosynthesis) { validate_timestep(26, true); }
TEST_F(CanFlxValidation, Timestep28Photosynthesis) { validate_timestep(28, true); }
TEST_F(CanFlxValidation, Timestep100Photosynthesis) { validate_timestep(100, true); }
#endif

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
