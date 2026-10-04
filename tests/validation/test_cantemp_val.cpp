/// @file test_cantemp_val.cpp
/// Data-driven validation of CanopyTemperature kernel against Fortran reference.
///
/// Reads inputs/outputs from elm_diagnostics.bin (2x1_brazil case) and compares
/// ELMxx results against Fortran at rtol = 1e-12 (non-iterative kernel).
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

#include "utils/DiagnosticReader.h"
#include "ELMxx.h"
#include "ValidationFixture.h"
#include "VarSpec.h"
#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

using namespace elmxx;

// C++ NLEVSOI from Constants.h (ELMXX::NLEVSOI = 10)
static constexpr int NLEVSOI = 10;

// ─── Fixture ────────────────────────────────────────────────────────────

class CanTempValidation : public ValidationFixture {
protected:
  static constexpr double RTOL = 1.0e-12;

  void validate_timestep(int ts) {
    auto inputs = reader().get_inputs("cantemp", ts);
    auto outputs = reader().get_outputs("cantemp", ts);

    // Create ELMxx instance
    ELMxxType elm = nullptr;
    ELMxxErrorCode ierr;
    ELMxxCreate(numNatCol_, numNatPatch_, 0, &elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── Set column-level inputs ──

    set_col_int(elm, inputs, {{"snl", ELMxxSetSnl}});

    set_col_1d(elm, inputs,
               {{"frac_sno", ELMxxSetFracSno},
                {"frac_sno_eff", ELMxxSetFracSnoEff},
                {"frac_h2osfc", ELMxxSetFracH2osfc},
                {"h2osfc", ELMxxSetH2osfc},
                {"h2osno", ELMxxSetH2osno},
                {"t_h2osfc", ELMxxSetTH2osfc},
                {"smpmin", ELMxxSetSmpmin},
                {"soilbeta", ELMxxSetSoilbeta}});

    set_col_2d(elm, inputs,
               {{"t_soisno", ELMxxSetTSoisno},
                {"h2osoi_liq", ELMxxSetH2osoiLiq},
                {"h2osoi_ice", ELMxxSetH2osoiIce},
                {"dz", ELMxxSetDz}});

    // Soil properties: truncate from nlevgrnd=15 to NLEVSOI=10
    set_col_2d(elm, inputs,
                     {{"watsat", ELMxxSetWatsat},
                      {"watfc", ELMxxSetWatfc},
                      {"sucsat", ELMxxSetSucsat},
                      {"bsw", ELMxxSetBsw}});

    // ── Gridcell-level forcing → broadcast to column/patch ──

    set_gc_to_col(elm, inputs,
                  {{"forc_pbot", ELMxxSetForcPbotCol},
                   {"forc_q", ELMxxSetForcQCol},
                   {"forc_th", ELMxxSetForcThCol}});

    // forc_t → column AND patch (dual-set)
    {
      auto gc = get_1d(inputs, "forc_t");
      auto nat_col = broadcast_gc_to_col(gc);
      ELMxxSetForcTCol(elm, nat_col.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
      auto nat_patch = broadcast_gc_to_patch(gc);
      ELMxxSetForcT(elm, nat_patch.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    set_gc_to_patch(elm, inputs, {{"forc_hgt", ELMxxSetForcHgtPatch}});

    // ── Set PFT parameters ──

    { // z0mr_pft (17,)
      auto data = get_1d(inputs, "z0mr_pft");
      ELMxxSetZ0mrPft(elm, data.data(), static_cast<int>(data.size()), &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // displar_pft (17,)
      auto data = get_1d(inputs, "displar_pft");
      ELMxxSetDisplarPft(elm, data.data(), static_cast<int>(data.size()),
                         &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // ── Set patch-level inputs ──

    ELMxxSetPatchColumn(elm, patch_column_natural_.data(), numNatPatch_,
                        &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    set_patch_int(elm, inputs,
                  {{"patch_itype", ELMxxSetPatchItype},
                   {"frac_veg_nosno", ELMxxSetFracVegNosno}});

    set_patch_1d(elm, inputs,
                 {{"elai", ELMxxSetElai},
                  {"esai", ELMxxSetEsai},
                  {"htop", ELMxxSetHtop}});

    // ── Compute ──
    ELMxxComputeCanopyTemperature(elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── Compare column-level outputs ──

    compare_col_1d(elm, outputs,
                   {{"t_grnd", ELMxxGetTGrnd},
                    {"emg", ELMxxGetEmg},
                    {"htvp", ELMxxGetHtvp},
                    {"zii", ELMxxGetZii},
                    {"z0mg", ELMxxGetZ0mg},
                    {"z0hg", ELMxxGetZ0hg},
                    {"z0qg", ELMxxGetZ0qg},
                    {"qg", ELMxxGetQg},
                    {"qg_snow", ELMxxGetQgSnow},
                    {"qg_soil", ELMxxGetQgSoil},
                    {"qg_h2osfc", ELMxxGetQgH2osfc},
                    {"dqgdT", ELMxxGetDqgdT},
                    {"soilalpha", ELMxxGetSoilalpha},
                    {"soilbeta", ELMxxGetSoilbeta},
                    {"thv", ELMxxGetThv},
                    {"t_h2osfc_bef", ELMxxGetTH2osfcBef}},
                   RTOL);

    compare_col_2d(elm, outputs, {{"t_ssbef", ELMxxGetTSsbef}}, RTOL);

    // ── Compare patch-level outputs ──

    compare_patch_1d(elm, outputs,
                     {{"emv", ELMxxGetEmv},
                      {"thm", ELMxxGetThm},
                      {"z0m", ELMxxGetZ0m},
                      {"z0mv", ELMxxGetZ0mv},
                      {"z0hv", ELMxxGetZ0hv},
                      {"z0qv", ELMxxGetZ0qv},
                      {"displa", ELMxxGetDispla},
                      {"forc_hgt_u_patch", ELMxxGetForcHgtUPatch},
                      {"forc_hgt_t_patch", ELMxxGetForcHgtTPatch},
                      {"forc_hgt_q_patch", ELMxxGetForcHgtQPatch},
                      {"eflx_sh_tot", ELMxxGetEflxShTot},
                      {"eflx_lh_tot", ELMxxGetEflxLhTot},
                      {"eflx_sh_veg", ELMxxGetEflxShVeg},
                      {"cgrnd", ELMxxGetCgrnd},
                      {"cgrnds", ELMxxGetCgrnds},
                      {"cgrndl", ELMxxGetCgrndl},
                      {"qflx_evap_tot", ELMxxGetQflxEvapTot},
                      {"qflx_evap_veg", ELMxxGetQflxEvapVeg},
                      {"qflx_tran_veg", ELMxxGetQflxTranVeg}},
                     RTOL);

    // rootr_road_perv (32,10) — output but no getter (urban-related)
    // soilalpha_u — no getter

    ELMxxDestroy(&elm, &ierr);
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
