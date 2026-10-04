/// @file test_urbanrad_val.cpp
/// Data-driven validation of UrbanRadiation kernel against Fortran reference.
///
/// Reads inputs/outputs from elm_diagnostics.bin (2x1_brazil case) and compares
/// ELMxx results against Fortran at rtol = 1e-10 (iterative LW + linear SW).
///
/// The binary stores:
///   - Landunit-level inputs (size 8): canyon_hwr, view factors, emissivities,
///     SW absorption factors
///   - Column-level inputs (size 32): t_grnd, frac_sno
///   - Patch-level inputs (size 64): forc_lwrad, forc_solad, forc_solai
///   - Patch-level outputs (size 64): eflx_lwrad_net, eflx_lwrad_out, sabg,
///     fsa, fsa_u
///
/// The C++ kernel operates on dense urban landunit arrays (size numUrbanLU=3).
/// This test remaps Fortran full arrays to dense urban arrays, exercises the
/// kernel via the C API, and compares per-surface outputs.
///
/// Layout note: DiagnosticReader stores 2D data row-major; Kokkos LayoutLeft
/// views expect column-major. Convert via to_layout_left().

#include "utils/DiagnosticReader.h"
#include "ELMxx.h"
#include "UrbanValidationFixture.h"
#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

using namespace elmxx;

// ─── Fixture ────────────────────────────────────────────────────────────

class UrbanRadValidation : public UrbanValidationFixture {
protected:
  // Iterative LW convergence allows slightly looser tolerance than
  // non-iterative natural-veg kernels.
  static constexpr double RTOL = 1.0e-10;

  void validate_timestep(int ts) {
    auto inputs = reader().get_inputs("urbanrad", ts);
    auto outputs = reader().get_outputs("urbanrad", ts);

    const int nLU = numUrbanLU_;

    // Create ELMxx instance: 0 natural columns/patches, nLU urban landunits
    ELMxxType elm = nullptr;
    ELMxxErrorCode ierr;
    ELMxxCreate(1, 1, nLU, &elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── Canyon geometry ──

    {
      auto v = extract_urban_lu(get_1d(inputs, "canyon_hwr"));
      ELMxxSetUrbanCanyonHWR(elm, v.data(), nLU, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto v = extract_urban_lu(get_1d(inputs, "wtroad_perv"));
      ELMxxSetUrbanWtRoadPerv(elm, v.data(), nLU, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // ── View factors ──

    {
      auto v = extract_urban_lu(get_1d(inputs, "vf_sr"));
      ELMxxSetUrbanViewFactorSR(elm, v.data(), nLU, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto v = extract_urban_lu(get_1d(inputs, "vf_sw"));
      ELMxxSetUrbanViewFactorSW(elm, v.data(), nLU, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto v = extract_urban_lu(get_1d(inputs, "vf_wr"));
      ELMxxSetUrbanViewFactorWR(elm, v.data(), nLU, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto v = extract_urban_lu(get_1d(inputs, "vf_rw"));
      ELMxxSetUrbanViewFactorRW(elm, v.data(), nLU, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto v = extract_urban_lu(get_1d(inputs, "vf_ww"));
      ELMxxSetUrbanViewFactorWW(elm, v.data(), nLU, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // ── Emissivities ──

    {
      auto v = extract_urban_lu(get_1d(inputs, "em_roof"));
      ELMxxSetUrbanEmissivityRoof(elm, v.data(), nLU, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto v = extract_urban_lu(get_1d(inputs, "em_wall"));
      ELMxxSetUrbanEmissivityWall(elm, v.data(), nLU, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto v = extract_urban_lu(get_1d(inputs, "em_improad"));
      ELMxxSetUrbanEmissivityImpRoad(elm, v.data(), nLU, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto v = extract_urban_lu(get_1d(inputs, "em_perroad"));
      ELMxxSetUrbanEmissivityPerRoad(elm, v.data(), nLU, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // ── Surface temperatures (from column-level t_grnd) ──

    {
      auto full = get_1d(inputs, "t_grnd");
      {
        auto v = extract_surface_col(full, roof_col_idx_);
        ELMxxSetUrbanTempRoof(elm, v.data(), nLU, &ierr);
        ASSERT_EQ(ierr, ELMXX_SUCCESS);
      }
      {
        auto v = extract_surface_col(full, sunwall_col_idx_);
        ELMxxSetUrbanTempSunWall(elm, v.data(), nLU, &ierr);
        ASSERT_EQ(ierr, ELMXX_SUCCESS);
      }
      {
        auto v = extract_surface_col(full, shadewall_col_idx_);
        ELMxxSetUrbanTempShadeWall(elm, v.data(), nLU, &ierr);
        ASSERT_EQ(ierr, ELMXX_SUCCESS);
      }
      {
        auto v = extract_surface_col(full, improad_col_idx_);
        ELMxxSetUrbanTempImpRoad(elm, v.data(), nLU, &ierr);
        ASSERT_EQ(ierr, ELMXX_SUCCESS);
      }
      {
        auto v = extract_surface_col(full, perroad_col_idx_);
        ELMxxSetUrbanTempPerRoad(elm, v.data(), nLU, &ierr);
        ASSERT_EQ(ierr, ELMXX_SUCCESS);
      }
    }

    // ── Atmospheric forcing ──

    {
      // forc_lwrad is at patch level (64). All urban patches of the same LU
      // share the same value. Extract one per LU.
      auto full = get_1d(inputs, "forc_lwrad");
      auto v = extract_forcing_per_lu(full);
      ELMxxSetUrbanForcLwDown(elm, v.data(), nLU, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      // forc_solad: (64, 2) at patch level → (nLU, 2) → LayoutLeft
      int n1, n2;
      auto full = get_2d(inputs, "forc_solad", n1, n2);
      auto dense = extract_forcing_per_lu_2d(full, n1, n2);
      auto cm = to_layout_left(dense, nLU, n2);
      int sz[2] = {nLU, n2};
      ELMxxSetUrbanForcSolad(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "forc_solai", n1, n2);
      auto dense = extract_forcing_per_lu_2d(full, n1, n2);
      auto cm = to_layout_left(dense, nLU, n2);
      int sz[2] = {nLU, n2};
      ELMxxSetUrbanForcSolai(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // ── SW absorption factors (landunit-level 2D: 8 × 2) ──

    auto set_sabs_2d = [&](const std::string &varname,
                           void (*setter)(ELMxxType, const double *,
                                          const int[2],
                                          ELMxxErrorCode *)) {
      int n1, n2;
      auto full = get_2d(inputs, varname, n1, n2);
      auto dense = extract_urban_lu_2d(full, n1, n2);
      auto cm = to_layout_left(dense, nLU, n2);
      int sz[2] = {nLU, n2};
      setter(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    };

    set_sabs_2d("sabs_roof_dir",       ELMxxSetUrbanSabsDirRoof);
    set_sabs_2d("sabs_roof_dif",       ELMxxSetUrbanSabsDifRoof);
    set_sabs_2d("sabs_sunwall_dir",    ELMxxSetUrbanSabsDirSunWall);
    set_sabs_2d("sabs_sunwall_dif",    ELMxxSetUrbanSabsDifSunWall);
    set_sabs_2d("sabs_shadewall_dir",  ELMxxSetUrbanSabsDirShadeWall);
    set_sabs_2d("sabs_shadewall_dif",  ELMxxSetUrbanSabsDifShadeWall);
    set_sabs_2d("sabs_improad_dir",    ELMxxSetUrbanSabsDirImpRoad);
    set_sabs_2d("sabs_improad_dif",    ELMxxSetUrbanSabsDifImpRoad);
    set_sabs_2d("sabs_perroad_dir",    ELMxxSetUrbanSabsDirPerRoad);
    set_sabs_2d("sabs_perroad_dif",    ELMxxSetUrbanSabsDifPerRoad);

    // ── Snow fractions ──

    {
      auto full = get_1d(inputs, "frac_sno");
      {
        auto v = extract_surface_col(full, roof_col_idx_);
        ELMxxSetUrbanFracSnoRoof(elm, v.data(), nLU, &ierr);
        ASSERT_EQ(ierr, ELMXX_SUCCESS);
      }
      {
        auto v = extract_surface_col(full, improad_col_idx_);
        ELMxxSetUrbanFracSnoImpRoad(elm, v.data(), nLU, &ierr);
        ASSERT_EQ(ierr, ELMXX_SUCCESS);
      }
      {
        auto v = extract_surface_col(full, perroad_col_idx_);
        ELMxxSetUrbanFracSnoPerRoad(elm, v.data(), nLU, &ierr);
        ASSERT_EQ(ierr, ELMXX_SUCCESS);
      }
    }

    // ════════════════════════════════════════════════════════════════════
    //  Run the kernel
    // ════════════════════════════════════════════════════════════════════

    ELMxxComputeUrbanRadiation(elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ════════════════════════════════════════════════════════════════════
    //  Compare outputs
    // ════════════════════════════════════════════════════════════════════

    // Fortran outputs are at the patch level (64). Extract per-surface values
    // grouped by urban landunit.
    auto out_lwnet = get_1d(outputs, "eflx_lwrad_net");
    auto out_lwup  = get_1d(outputs, "eflx_lwrad_out");
    auto out_sabg  = get_1d(outputs, "sabg");
    auto out_fsa   = get_1d(outputs, "fsa");
    auto out_fsa_u = get_1d(outputs, "fsa_u");

    // Helper to compare a per-surface output
    auto compare_surface = [&](const std::string &surf_name,
                               const std::vector<int> &patch_idx,
                               void (*getter_netlw)(ELMxxType, double *, int,
                                                    ELMxxErrorCode *),
                               void (*getter_uplw)(ELMxxType, double *, int,
                                                   ELMxxErrorCode *),
                               void (*getter_sabg)(ELMxxType, double *, int,
                                                   ELMxxErrorCode *),
                               void (*getter_fsa)(ELMxxType, double *, int,
                                                  ELMxxErrorCode *),
                               void (*getter_fsa_u)(ELMxxType, double *, int,
                                                    ELMxxErrorCode *)) {
      std::vector<double> actual(nLU);

      // Net longwave
      {
        getter_netlw(elm, actual.data(), nLU, &ierr);
        ASSERT_EQ(ierr, ELMXX_SUCCESS);
        auto expected = extract_surface_patch(out_lwnet, patch_idx);
        expect_near_1d(actual.data(), expected, nLU, RTOL,
                       surf_name + ".netLw");
      }

      // Upward longwave
      {
        getter_uplw(elm, actual.data(), nLU, &ierr);
        ASSERT_EQ(ierr, ELMXX_SUCCESS);
        auto expected = extract_surface_patch(out_lwup, patch_idx);
        expect_near_1d(actual.data(), expected, nLU, RTOL,
                       surf_name + ".upLw");
      }

      // Absorbed shortwave
      {
        getter_sabg(elm, actual.data(), nLU, &ierr);
        ASSERT_EQ(ierr, ELMXX_SUCCESS);
        auto expected = extract_surface_patch(out_sabg, patch_idx);
        expect_near_1d(actual.data(), expected, nLU, RTOL,
                       surf_name + ".sabg");
      }

      // Total absorbed solar
      {
        getter_fsa(elm, actual.data(), nLU, &ierr);
        ASSERT_EQ(ierr, ELMXX_SUCCESS);
        auto expected = extract_surface_patch(out_fsa, patch_idx);
        expect_near_1d(actual.data(), expected, nLU, RTOL,
                       surf_name + ".fsa");
      }

      // Urban-specific absorbed solar
      {
        getter_fsa_u(elm, actual.data(), nLU, &ierr);
        ASSERT_EQ(ierr, ELMXX_SUCCESS);
        auto expected = extract_surface_patch(out_fsa_u, patch_idx);
        expect_near_1d(actual.data(), expected, nLU, RTOL,
                       surf_name + ".fsa_u");
      }
    };

    // Compare all 5 surfaces
    compare_surface("roof", roof_patch_idx_,
                    ELMxxGetUrbanNetLwRoof, ELMxxGetUrbanUpLwRoof,
                    ELMxxGetUrbanSabgRoof, ELMxxGetUrbanFsaRoof,
                    ELMxxGetUrbanFsaURoof);

    compare_surface("sunwall", sunwall_patch_idx_,
                    ELMxxGetUrbanNetLwSunWall, ELMxxGetUrbanUpLwSunWall,
                    ELMxxGetUrbanSabgSunWall, ELMxxGetUrbanFsaSunWall,
                    ELMxxGetUrbanFsaUSunWall);

    compare_surface("shadewall", shadewall_patch_idx_,
                    ELMxxGetUrbanNetLwShadeWall, ELMxxGetUrbanUpLwShadeWall,
                    ELMxxGetUrbanSabgShadeWall, ELMxxGetUrbanFsaShadeWall,
                    ELMxxGetUrbanFsaUShadeWall);

    compare_surface("improad", improad_patch_idx_,
                    ELMxxGetUrbanNetLwImpRoad, ELMxxGetUrbanUpLwImpRoad,
                    ELMxxGetUrbanSabgImpRoad, ELMxxGetUrbanFsaImpRoad,
                    ELMxxGetUrbanFsaUImpRoad);

    compare_surface("perroad", perroad_patch_idx_,
                    ELMxxGetUrbanNetLwPerRoad, ELMxxGetUrbanUpLwPerRoad,
                    ELMxxGetUrbanSabgPerRoad, ELMxxGetUrbanFsaPerRoad,
                    ELMxxGetUrbanFsaUPerRoad);

    // Clean up
    ELMxxDestroy(&elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);
  }
};

// ─── Tests at multiple timesteps ─────────────────────────────────────────

TEST_F(UrbanRadValidation, Timestep001) { validate_timestep(1); }
TEST_F(UrbanRadValidation, Timestep050) { validate_timestep(50); }
TEST_F(UrbanRadValidation, Timestep100) { validate_timestep(100); }
TEST_F(UrbanRadValidation, Timestep200) { validate_timestep(200); }

// ─── Main with Kokkos lifecycle ──────────────────────────────────────────

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  ELMxxKokkosInitialize();
  int result = RUN_ALL_TESTS();
  ELMxxKokkosFinalize();
  return result;
}
