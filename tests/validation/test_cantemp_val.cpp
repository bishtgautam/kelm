/// @file test_cantemp_val.cpp
/// Data-driven validation of CanopyTemperature kernel against Fortran reference.
///
/// Reads inputs/outputs from elm_diagnostics.bin (2x1_brazil case) and compares
/// kELM results against Fortran at rtol = 1e-12 (non-iterative kernel).
///
/// Note: Gridcell-level forcing (forc_hgt, forc_pbot, forc_q, forc_t, forc_th)
/// is broadcast to column/patch level via the gridcell mapping from the binary.
/// PFT parameters (z0mr_pft, displar_pft) are set directly (size 17).
///
/// Dimension note: The Fortran binary stores soil properties (watsat, watfc,
/// sucsat, bsw) with nlevgrnd=15 layers, and the C++ views are NLEVGRND=15 too,
/// so they are set whole. They must not be truncated to NLEVSOI: SoilTemperature
/// indexes watsat/sucsat/bsw over the full 0..NLEVGRND-1 range (its supercooling
/// term), so layers 10-14 have to carry real values.

#include <iostream>
#include "utils/DiagnosticReader.h"
#include "kELM.h"
#include "ValidationFixture.h"
#include "VarSpec.h"
#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

using namespace kelm;

// C++ NLEVSOI from Constants.h (KELM::NLEVSOI = 10)
static constexpr int NLEVSOI = 10;

// ─── Fixture ────────────────────────────────────────────────────────────

class CanTempValidation : public ValidationFixture {
protected:
  static constexpr double RTOL = 1.0e-12;

  void validate_timestep(int ts) {
    auto inputs = reader().get_inputs("cantemp", ts);
    auto outputs = reader().get_outputs("cantemp", ts);

    // Create kELM instance
    kELMType elm = nullptr;
    kELMErrorCode ierr;
    kELMCreate(numNatCol_, numNatPatch_, 0, &elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // ── Set column-level inputs ──

    set_col_int(elm, inputs, {{"snl", kELMSetSnl}});

    // Landunit type per column, from colmeta: a glacier column (istice)
    // takes CanopyTemperature's non-soil branch.
    {
      auto lun = natural_col_lun_itype(ts);
      kELMSetLunItype(elm, lun.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
    }

    set_col_1d(elm, inputs,
               {{"frac_sno", kELMSetFracSno},
                {"frac_sno_eff", kELMSetFracSnoEff},
                {"frac_h2osfc", kELMSetFracH2osfc},
                {"h2osfc", kELMSetH2osfc},
                {"h2osno", kELMSetH2osno},
                {"t_h2osfc", kELMSetTH2osfc},
                {"smpmin", kELMSetSmpmin},
                {"soilbeta", kELMSetSoilbeta}});

    set_col_2d(elm, inputs,
               {{"t_soisno", kELMSetTSoisno},
                {"h2osoi_liq", kELMSetH2osoiLiq},
                {"h2osoi_ice", kELMSetH2osoiIce},
                {"dz", kELMSetDz}});

    // Soil properties: truncate from nlevgrnd=15 to NLEVSOI=10
    set_col_2d(elm, inputs,
                     {{"watsat", kELMSetWatsat},
                      {"watfc", kELMSetWatfc},
                      {"sucsat", kELMSetSucsat},
                      {"bsw", kELMSetBsw}});

    // ── Gridcell-level forcing → broadcast to column/patch ──

    set_gc_to_col(elm, inputs,
                  {{"forc_pbot", kELMSetForcPbotCol},
                   {"forc_q", kELMSetForcQCol},
                   {"forc_th", kELMSetForcThCol}});

    // forc_t → column AND patch (dual-set)
    {
      auto gc = get_1d(inputs, "forc_t");
      auto nat_col = broadcast_gc_to_col(gc);
      kELMSetForcTCol(elm, nat_col.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
      auto nat_patch = broadcast_gc_to_patch(gc);
      kELMSetForcT(elm, nat_patch.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
    }

    set_gc_to_patch(elm, inputs, {{"forc_hgt", kELMSetForcHgtPatch}});

    // ── Set PFT parameters ──

    { // z0mr_pft (17,)
      auto data = get_1d(inputs, "z0mr_pft");
      kELMSetZ0mrPft(elm, data.data(), static_cast<int>(data.size()), &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
    }
    { // displar_pft (17,)
      auto data = get_1d(inputs, "displar_pft");
      kELMSetDisplarPft(elm, data.data(), static_cast<int>(data.size()),
                         &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
    }

    // ── Set patch-level inputs ──

    kELMSetPatchColumn(elm, patch_column_natural_.data(), numNatPatch_,
                        &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    set_patch_int(elm, inputs,
                  {{"patch_itype", kELMSetPatchItype},
                   {"frac_veg_nosno", kELMSetFracVegNosno}});

    set_patch_1d(elm, inputs,
                 {{"elai", kELMSetElai},
                  {"esai", kELMSetEsai},
                  {"htop", kELMSetHtop}});

    // ── Compute ──
    kELMComputeCanopyTemperature(elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // ── Compare column-level outputs ──

    compare_col_1d(elm, outputs,
                   {{"t_grnd", kELMGetTGrnd},
                    {"emg", kELMGetEmg},
                    {"htvp", kELMGetHtvp},
                    {"zii", kELMGetZii},
                    {"z0mg", kELMGetZ0mg},
                    {"z0hg", kELMGetZ0hg},
                    {"z0qg", kELMGetZ0qg},
                    {"qg", kELMGetQg},
                    {"qg_snow", kELMGetQgSnow},
                    {"qg_soil", kELMGetQgSoil},
                    {"qg_h2osfc", kELMGetQgH2osfc},
                    {"dqgdT", kELMGetDqgdT},
                    {"soilalpha", kELMGetSoilalpha},
                    {"soilbeta", kELMGetSoilbeta},
                    {"thv", kELMGetThv},
                    {"t_h2osfc_bef", kELMGetTH2osfcBef}},
                   RTOL);

    compare_col_2d(elm, outputs, {{"t_ssbef", kELMGetTSsbef}}, RTOL);

    // ── Compare patch-level outputs ──

    compare_patch_1d(elm, outputs,
                     {{"emv", kELMGetEmv},
                      {"thm", kELMGetThm},
                      {"z0m", kELMGetZ0m},
                      {"z0mv", kELMGetZ0mv},
                      {"z0hv", kELMGetZ0hv},
                      {"z0qv", kELMGetZ0qv},
                      {"displa", kELMGetDispla},
                      {"forc_hgt_u_patch", kELMGetForcHgtUPatch},
                      {"forc_hgt_t_patch", kELMGetForcHgtTPatch},
                      {"forc_hgt_q_patch", kELMGetForcHgtQPatch},
                      {"eflx_sh_tot", kELMGetEflxShTot},
                      {"eflx_lh_tot", kELMGetEflxLhTot},
                      {"eflx_sh_veg", kELMGetEflxShVeg},
                      {"cgrnd", kELMGetCgrnd},
                      {"cgrnds", kELMGetCgrnds},
                      {"cgrndl", kELMGetCgrndl},
                      {"qflx_evap_tot", kELMGetQflxEvapTot},
                      {"qflx_evap_veg", kELMGetQflxEvapVeg},
                      {"qflx_tran_veg", kELMGetQflxTranVeg}},
                     RTOL);

    // rootr_road_perv (32,10) — output but no getter (urban-related)
    // soilalpha_u — no getter

    kELMDestroy(&elm, &ierr);
  }
};

// ── Tests at multiple timesteps ──

TEST_F(CanTempValidation, Timestep1) { validate_timestep(1); }
// ts 0 is the cold-start pass -- the step where the coupled run loses half
// the top soil layer. Reference binaries only gained a ts-0 record once
// ELM's diag_init stopped skipping the initialization pass (G6).
TEST_F(CanTempValidation, Timestep0) {
  // Only reference binaries written after ELM's diag_init stopped
  // skipping the initialization pass carry a ts-0 record.
  if (reader().timesteps().empty() || reader().timesteps().front() != 0)
    GTEST_SKIP() << "reference binary has no ts-0 record";
  validate_timestep(0);
}
TEST_F(CanTempValidation, Timestep50) { validate_timestep(50); }
TEST_F(CanTempValidation, Timestep100) { validate_timestep(100); }
TEST_F(CanTempValidation, Timestep200) { validate_timestep(200); }

// ─── main ───────────────────────────────────────────────────────────────

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}

// Every recorded step, so a short or glacier binary (whose steps need not
// include the fixed ones above) is graded on all of them.
TEST_F(CanTempValidation, SweepAllTimesteps) {
  int n = 0;
  for (int ts : reader().timesteps()) {
    if (reader().get_inputs("cantemp", ts).empty()) continue;
    validate_timestep(ts);
    if (HasFailure()) { ADD_FAILURE() << "first failing step " << ts; return; }
    ++n;
  }
  std::cout << "  swept " << n << " steps" << std::endl;
  if (n == 0) GTEST_SKIP() << "no cantemp records";
}
