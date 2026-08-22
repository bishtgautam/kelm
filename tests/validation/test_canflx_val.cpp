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

using namespace elmxx;

static constexpr int NLEVSOI = 10;

class CanFlxValidation : public ValidationFixture {
protected:
  static constexpr double RTOL = 1.0e-8;
  static constexpr double DTIME = 1800.0;

  /// Feed ELM's own per-iteration stomatal resistances into the kernel.
  ///
  /// CanopyFluxes READS rssun_iter/rssha_iter -- one value per Newton
  /// iteration, (patch, ITMAX) -- and does not compute them: in ELM they come
  /// from Photosynthesis, which ELMxx has not ported. Left unset the views are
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
  void set_stomatal_resistance(ELMxxType elm, int ts) {
    RecordMap iter;
    iter["rssun"] = &reader().get(ts, "canflx_iter:rssun");
    iter["rssha"] = &reader().get(ts, "canflx_iter:rssha");
    set_patch_2d(elm, iter, {{"rssun", ELMxxSetRssunIter},
                             {"rssha", ELMxxSetRsshaIter}});
  }

  /// Set cantemp inputs from the cantemp binary data.
  void set_cantemp_inputs(ELMxxType elm, int ts) {
    ELMxxErrorCode ierr;
    auto inputs = reader().get_inputs("cantemp", ts);

    set_col_int(elm, inputs, {{"snl", ELMxxSetSnl}});
    set_col_1d(elm, inputs, {
      {"frac_sno", ELMxxSetFracSno}, {"frac_sno_eff", ELMxxSetFracSnoEff},
      {"frac_h2osfc", ELMxxSetFracH2osfc}, {"h2osfc", ELMxxSetH2osfc},
      {"h2osno", ELMxxSetH2osno}, {"t_h2osfc", ELMxxSetTH2osfc},
      {"smpmin", ELMxxSetSmpmin}, {"soilbeta", ELMxxSetSoilbeta},
    });
    set_col_2d(elm, inputs, {
      {"t_soisno", ELMxxSetTSoisno}, {"h2osoi_liq", ELMxxSetH2osoiLiq},
      {"h2osoi_ice", ELMxxSetH2osoiIce}, {"dz", ELMxxSetDz},
    });
    set_col_2d(elm, inputs, {
      {"watsat", ELMxxSetWatsat}, {"watfc", ELMxxSetWatfc},
      {"sucsat", ELMxxSetSucsat}, {"bsw", ELMxxSetBsw},
    });
    set_gc_to_col(elm, inputs, {
      {"forc_pbot", ELMxxSetForcPbotCol}, {"forc_q", ELMxxSetForcQCol},
      {"forc_th", ELMxxSetForcThCol},
    });
    // forc_t: dual-set to column AND patch
    {
      auto gc = get_1d(inputs, "forc_t");
      auto nat_col = broadcast_gc_to_col(gc);
      ELMxxSetForcTCol(elm, nat_col.data(), numNatCol_, &ierr);
      auto nat_patch = broadcast_gc_to_patch(gc);
      ELMxxSetForcT(elm, nat_patch.data(), numNatPatch_, &ierr);
    }
    set_gc_to_patch(elm, inputs, {{"forc_hgt", ELMxxSetForcHgtPatch}});
    // PFT params (raw, size 17)
    {
      auto data = get_1d(inputs, "z0mr_pft");
      ELMxxSetZ0mrPft(elm, data.data(), static_cast<int>(data.size()), &ierr);
    }
    {
      auto data = get_1d(inputs, "displar_pft");
      ELMxxSetDisplarPft(elm, data.data(), static_cast<int>(data.size()), &ierr);
    }
    ELMxxSetPatchColumn(elm, patch_column_natural_.data(), numNatPatch_, &ierr);
    set_patch_int(elm, inputs, {
      {"patch_itype", ELMxxSetPatchItype},
      {"frac_veg_nosno", ELMxxSetFracVegNosno},
    });
    set_patch_1d(elm, inputs, {
      {"elai", ELMxxSetElai}, {"esai", ELMxxSetEsai}, {"htop", ELMxxSetHtop},
    });
  }

  /// Configure the ported Photosynthesis instead of feeding a resistance
  /// trajectory, and switch it on.
  ///
  /// This is the difference between grading the CONSUMER and grading the whole
  /// chain. set_stomatal_resistance() hands CanopyFluxes ELM's answer;
  /// this makes it compute its own, from ELM's inputs, inside the Newton loop
  /// -- which is where the coupling lives and where a per-iteration error
  /// would compound rather than cancel.
  /// True if this binary carries the Photosynthesis input records.
  ///
  /// They were added to ELM's instrumentation after some binaries were
  /// written -- 1x1_glc's predates them. Without this the photosynthesis-mode
  /// tests throw out of DiagnosticReader::get and report as physics failures.
  bool have_photosyn_records(int ts) {
    try { (void)reader().get(ts, "photosun_in:vcmaxcint"); return true; }
    catch (const std::exception &) { return false; }
  }

  void enable_photosynthesis(ELMxxType elm, int ts) {
    ELMxxErrorCode ierr;
    RecordMap sun, sha;
    const char *in1[] = {"dayl_factor", "t10", "oair", "cair"};
    for (const char *v : in1) sun[v] = &reader().get(ts, std::string("photosun_in:") + v);
    sun["vcmaxcintsun"] = &reader().get(ts, "photosun_in:vcmaxcint");
    sun["parsun_z"]     = &reader().get(ts, "photosun_in:par_z");
    sun["tlai_z"]       = &reader().get(ts, "photosun_in:tlai_z");
    sha["vcmaxcintsha"] = &reader().get(ts, "photosha_in:vcmaxcint");
    sha["parsha_z"]     = &reader().get(ts, "photosha_in:par_z");

    set_patch_1d(elm, sun, {{"dayl_factor", ELMxxSetDaylFactor},
                            {"t10", ELMxxSetT10},
                            {"oair", ELMxxSetOair},
                            {"cair", ELMxxSetCair},
                            {"vcmaxcintsun", ELMxxSetVcmaxcintSun},
                            {"parsun_z", ELMxxSetParsunZ},
                            {"tlai_z", ELMxxSetTlaiZ}});
    set_patch_1d(elm, sha, {{"vcmaxcintsha", ELMxxSetVcmaxcintSha},
                            {"parsha_z", ELMxxSetParshaZ}});

    // The nine PFT-varying parameters, packed (patch, 9) in LayoutLeft.
    const char *pnames[9] = {"c3psn","leafcn","flnr","fnitr","slatop",
                             "qe","theta_cj","bbbopt","mbbopt"};
    std::vector<double> packed(static_cast<size_t>(numNatPatch_) * 9);
    for (int k = 0; k < 9; ++k) {
      const auto &full = reader().get(ts, std::string("photosun_par:") + pnames[k]).data1d;
      auto nat = extract_natural_patches(full);
      for (int i = 0; i < numNatPatch_; ++i)
        packed[static_cast<size_t>(k) * numNatPatch_ + i] = nat[i];
    }
    int psz[2] = {numNatPatch_, 9};
    ELMxxSetPhotoPftParams(elm, packed.data(), psz, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // The fourteen uniform ones. Taking element 0 is licensed by
    // test_photosyn_val, which asserts their spread across patches is zero.
    const char *unames[14] = {"fnr","act25","kcha","koha","cpha","vcmaxha",
                              "jmaxha","tpuha","lmrha","vcmaxhd","jmaxhd",
                              "tpuhd","lmrhd","lmrse"};
    double uni[14];
    for (int k = 0; k < 14; ++k)
      uni[k] = reader().get(ts, std::string("photosun_par:") + unames[k]).data1d[0];
    ELMxxSetPhotoUniform(elm, uni, 14, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    ELMxxSetUsePhotosynthesis(elm, 1, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);
  }

  void validate_timestep(int ts, bool photo = false) {
    auto inputs = reader().get_inputs("canflx", ts);
    auto outputs = reader().get_outputs("canflx", ts);

    ELMxxType elm = nullptr;
    ELMxxErrorCode ierr;
    ELMxxCreate(numNatCol_, numNatPatch_, 0, &elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── Phase 1: Run CanopyTemperature to populate displa, z0mv, z0hv, z0qv ──
    set_cantemp_inputs(elm, ts);
    ELMxxComputeCanopyTemperature(elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── Phase 2: Overlay CanopyFluxes-specific inputs ──
    set_col_int(elm, inputs, {{"snl", ELMxxSetSnl}});
    set_col_1d(elm, inputs, {
      {"snow_depth", ELMxxSetSnowDepth}, {"t_grnd", ELMxxSetTGrnd},
      {"t_h2osfc", ELMxxSetTH2osfc}, {"thv", ELMxxSetThv},
      {"emg", ELMxxSetEmg}, {"htvp", ELMxxSetHtvp},
      {"z0mg", ELMxxSetZ0mg}, {"qg", ELMxxSetQg},
      {"qg_snow", ELMxxSetQgSnow}, {"qg_soil", ELMxxSetQgSoil},
      {"qg_h2osfc", ELMxxSetQgH2osfc}, {"dqgdT", ELMxxSetDqgdT},
      {"soilbeta", ELMxxSetSoilbeta}, {"frac_sno_eff", ELMxxSetFracSnoEff},
      {"frac_h2osfc", ELMxxSetFracH2osfc},
    });
    set_col_2d(elm, inputs, {{"t_soisno", ELMxxSetTSoisno}});
    set_gc_to_col(elm, inputs, {
      {"forc_pbot", ELMxxSetForcPbotCol}, {"forc_q", ELMxxSetForcQCol},
      {"forc_th", ELMxxSetForcThCol}, {"forc_rho", ELMxxSetForcRhoCol},
      {"forc_u", ELMxxSetForcUCol}, {"forc_v", ELMxxSetForcVCol},
      {"forc_lwrad", ELMxxSetForcLwradCol}, {"ugust", ELMxxSetUgustCol},
    });

    // ── Patch-level inputs ──
    ELMxxSetPatchColumn(elm, patch_column_natural_.data(), numNatPatch_, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // frac_veg_nosno — keep copy for masking output comparisons
    auto fvn_nat = extract_natural_patches_int(get_int(inputs, "frac_veg_nosno"));
    ELMxxSetFracVegNosno(elm, fvn_nat.data(), numNatPatch_, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // itype (canflx binary uses "itype" key, not "patch_itype")
    set_patch_int(elm, inputs, {{"itype", ELMxxSetPatchItype}});
    set_patch_1d(elm, inputs, {
      {"elai", ELMxxSetElai}, {"esai", ELMxxSetEsai},
      {"htop", ELMxxSetHtop}, {"thm", ELMxxSetThm},
      {"forc_hgt_u_patch", ELMxxSetForcHgtUPatch},
      {"sabv", ELMxxSetSabv}, {"emv", ELMxxSetEmv},
      {"t_veg", ELMxxSetTVeg}, {"btran", ELMxxSetBtran},
      {"laisun", ELMxxSetLaisun}, {"laisha", ELMxxSetLaisha},
      {"fdry", ELMxxSetFdry}, {"fwet", ELMxxSetFwet},
      {"h2ocan", ELMxxSetH2ocan}, {"dleaf_patch", ELMxxSetDleaf},
    });

    if (photo) {
      if (!have_photosyn_records(ts)) {
        std::cout << "  photosun records absent at ts " << ts
                  << " -- photosynthesis mode NOT graded on this binary\n";
        ELMxxDestroy(&elm, &ierr);
        return;
      }
      enable_photosynthesis(elm, ts);
    } else {
      set_stomatal_resistance(elm, ts);
    }

    // ── Compute ──
    ELMxxComputeCanopyFluxes(elm, DTIME, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── Compare outputs (vegetated patches only) ──
    auto check_patch_1d = [&](const char *varname, Getter1D getter_fn) {
      auto full = get_1d(outputs, varname);
      if (full.empty()) return;
      auto expected = extract_natural_patches(full);
      std::vector<double> actual(numNatPatch_);
      getter_fn(elm, actual.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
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
        double relerr =
            std::abs(act_val - exp_val) / std::max(1.0e-30, std::abs(exp_val));
        EXPECT_LT(relerr, RTOL)
            << varname << "[" << i << "]: actual=" << act_val
            << " expected=" << exp_val << " relerr=" << relerr;
      }
    };

    check_patch_1d("t_veg", ELMxxGetTVeg);
    check_patch_1d("btran", ELMxxGetBtran);
    check_patch_1d("eflx_sh_veg", ELMxxGetEflxShVeg);
    check_patch_1d("eflx_sh_grnd", ELMxxGetEflxShGrnd);
    check_patch_1d("eflx_sh_snow", ELMxxGetEflxShSnow);
    check_patch_1d("eflx_sh_soil", ELMxxGetEflxShSoil);
    check_patch_1d("eflx_sh_h2osfc", ELMxxGetEflxShH2osfc);
    check_patch_1d("qflx_evap_veg", ELMxxGetQflxEvapVeg);
    check_patch_1d("qflx_tran_veg", ELMxxGetQflxTranVeg);
    check_patch_1d("qflx_evap_soi", ELMxxGetQflxEvapSoi);
    check_patch_1d("qflx_ev_snow", ELMxxGetQflxEvSnow);
    check_patch_1d("qflx_ev_soil", ELMxxGetQflxEvSoil);
    check_patch_1d("qflx_ev_h2osfc", ELMxxGetQflxEvH2osfc);
    check_patch_1d("taux", ELMxxGetTaux);
    check_patch_1d("tauy", ELMxxGetTauy);
    check_patch_1d("dlrad", ELMxxGetDlrad);
    check_patch_1d("ulrad", ELMxxGetUlrad);
    check_patch_1d("cgrnds", ELMxxGetCgrnds);
    check_patch_1d("cgrndl", ELMxxGetCgrndl);
    check_patch_1d("cgrnd", ELMxxGetCgrnd);
    check_patch_1d("ram1", ELMxxGetRam1);
    check_patch_1d("rb1", ELMxxGetRb1);
    check_patch_1d("ustar", ELMxxGetUstar);
    check_patch_1d("obu", ELMxxGetObu);
    check_patch_1d("um", ELMxxGetUmPatch);
    // rssun/rssha ARE checkable: see set_stomatal_resistance below.
    check_patch_1d("rssun", ELMxxGetRssun);
    check_patch_1d("rssha", ELMxxGetRssha);
    check_patch_1d("z0mv", ELMxxGetZ0mv);
    check_patch_1d("z0hv", ELMxxGetZ0hv);
    check_patch_1d("z0qv", ELMxxGetZ0qv);
    check_patch_1d("displa", ELMxxGetDispla);
    check_patch_1d("h2ocan", ELMxxGetH2ocan);
    check_patch_1d("t_ref2m", ELMxxGetTRef2m);
    check_patch_1d("t_ref2m_r", ELMxxGetTRef2mR);
    check_patch_1d("q_ref2m", ELMxxGetQRef2m);
    check_patch_1d("rh_ref2m", ELMxxGetRhRef2m);
    check_patch_1d("rh_ref2m_r", ELMxxGetRhRef2mR);

    ELMxxDestroy(&elm, &ierr);
  }
};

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

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
