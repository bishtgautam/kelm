/// @file test_urbanrad_val.cpp
/// Data-driven validation of UrbanRadiation kernel against Fortran reference.
///
/// Reads inputs/outputs from elm_diagnostics.bin (2x1_brazil case) and compares
/// kELM results against Fortran at rtol = 1e-10 (iterative LW + linear SW).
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
#include "kELM.h"
#include "UrbanValidationFixture.h"
#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

using namespace kelm;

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

    // Create kELM instance: 0 natural columns/patches, nLU urban landunits
    kELMType elm = nullptr;
    kELMErrorCode ierr;
    kELMCreate(1, 1, nLU, &elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // ── Canyon geometry ──

    {
      auto v = extract_urban_lu(get_1d(inputs, "canyon_hwr"));
      kELMSetUrbanCanyonHWR(elm, v.data(), nLU, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
    }
    {
      auto v = extract_urban_lu(get_1d(inputs, "wtroad_perv"));
      kELMSetUrbanWtRoadPerv(elm, v.data(), nLU, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
    }

    // ── View factors ──

    {
      auto v = extract_urban_lu(get_1d(inputs, "vf_sr"));
      kELMSetUrbanViewFactorSR(elm, v.data(), nLU, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
    }
    {
      auto v = extract_urban_lu(get_1d(inputs, "vf_sw"));
      kELMSetUrbanViewFactorSW(elm, v.data(), nLU, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
    }
    {
      auto v = extract_urban_lu(get_1d(inputs, "vf_wr"));
      kELMSetUrbanViewFactorWR(elm, v.data(), nLU, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
    }
    {
      auto v = extract_urban_lu(get_1d(inputs, "vf_rw"));
      kELMSetUrbanViewFactorRW(elm, v.data(), nLU, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
    }
    {
      auto v = extract_urban_lu(get_1d(inputs, "vf_ww"));
      kELMSetUrbanViewFactorWW(elm, v.data(), nLU, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
    }

    // ── Emissivities ──

    {
      auto v = extract_urban_lu(get_1d(inputs, "em_roof"));
      kELMSetUrbanEmissivityRoof(elm, v.data(), nLU, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
    }
    {
      auto v = extract_urban_lu(get_1d(inputs, "em_wall"));
      kELMSetUrbanEmissivityWall(elm, v.data(), nLU, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
    }
    {
      auto v = extract_urban_lu(get_1d(inputs, "em_improad"));
      kELMSetUrbanEmissivityImpRoad(elm, v.data(), nLU, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
    }
    {
      auto v = extract_urban_lu(get_1d(inputs, "em_perroad"));
      kELMSetUrbanEmissivityPerRoad(elm, v.data(), nLU, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
    }

    // ── Surface temperatures (from column-level t_grnd) ──

    {
      auto full = get_1d(inputs, "t_grnd");
      {
        auto v = extract_surface_col(full, roof_col_idx_);
        kELMSetUrbanTempRoof(elm, v.data(), nLU, &ierr);
        ASSERT_EQ(ierr, KELM_SUCCESS);
      }
      {
        auto v = extract_surface_col(full, sunwall_col_idx_);
        kELMSetUrbanTempSunWall(elm, v.data(), nLU, &ierr);
        ASSERT_EQ(ierr, KELM_SUCCESS);
      }
      {
        auto v = extract_surface_col(full, shadewall_col_idx_);
        kELMSetUrbanTempShadeWall(elm, v.data(), nLU, &ierr);
        ASSERT_EQ(ierr, KELM_SUCCESS);
      }
      {
        auto v = extract_surface_col(full, improad_col_idx_);
        kELMSetUrbanTempImpRoad(elm, v.data(), nLU, &ierr);
        ASSERT_EQ(ierr, KELM_SUCCESS);
      }
      {
        auto v = extract_surface_col(full, perroad_col_idx_);
        kELMSetUrbanTempPerRoad(elm, v.data(), nLU, &ierr);
        ASSERT_EQ(ierr, KELM_SUCCESS);
      }
    }

    // ── Atmospheric forcing ──

    {
      // forc_lwrad is at patch level (64). All urban patches of the same LU
      // share the same value. Extract one per LU.
      auto full = get_1d(inputs, "forc_lwrad");
      auto v = extract_forcing_per_lu(full);
      kELMSetUrbanForcLwDown(elm, v.data(), nLU, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
    }
    {
      // forc_solad: (64, 2) at patch level → (nLU, 2) → LayoutLeft
      int n1, n2;
      auto full = get_2d(inputs, "forc_solad", n1, n2);
      auto dense = extract_forcing_per_lu_2d(full, n1, n2);
      auto cm = to_layout_left(dense, nLU, n2);
      int sz[2] = {nLU, n2};
      kELMSetUrbanForcSolad(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "forc_solai", n1, n2);
      auto dense = extract_forcing_per_lu_2d(full, n1, n2);
      auto cm = to_layout_left(dense, nLU, n2);
      int sz[2] = {nLU, n2};
      kELMSetUrbanForcSolai(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
    }

    // ── SW absorption factors (landunit-level 2D: 8 × 2) ──

    auto set_sabs_2d = [&](const std::string &varname,
                           void (*setter)(kELMType, const double *,
                                          const int[2],
                                          kELMErrorCode *)) {
      int n1, n2;
      auto full = get_2d(inputs, varname, n1, n2);
      auto dense = extract_urban_lu_2d(full, n1, n2);
      auto cm = to_layout_left(dense, nLU, n2);
      int sz[2] = {nLU, n2};
      setter(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
    };

    set_sabs_2d("sabs_roof_dir",       kELMSetUrbanSabsDirRoof);
    set_sabs_2d("sabs_roof_dif",       kELMSetUrbanSabsDifRoof);
    set_sabs_2d("sabs_sunwall_dir",    kELMSetUrbanSabsDirSunWall);
    set_sabs_2d("sabs_sunwall_dif",    kELMSetUrbanSabsDifSunWall);
    set_sabs_2d("sabs_shadewall_dir",  kELMSetUrbanSabsDirShadeWall);
    set_sabs_2d("sabs_shadewall_dif",  kELMSetUrbanSabsDifShadeWall);
    set_sabs_2d("sabs_improad_dir",    kELMSetUrbanSabsDirImpRoad);
    set_sabs_2d("sabs_improad_dif",    kELMSetUrbanSabsDifImpRoad);
    set_sabs_2d("sabs_perroad_dir",    kELMSetUrbanSabsDirPerRoad);
    set_sabs_2d("sabs_perroad_dif",    kELMSetUrbanSabsDifPerRoad);

    // ── Snow fractions ──

    {
      auto full = get_1d(inputs, "frac_sno");
      {
        auto v = extract_surface_col(full, roof_col_idx_);
        kELMSetUrbanFracSnoRoof(elm, v.data(), nLU, &ierr);
        ASSERT_EQ(ierr, KELM_SUCCESS);
      }
      {
        auto v = extract_surface_col(full, improad_col_idx_);
        kELMSetUrbanFracSnoImpRoad(elm, v.data(), nLU, &ierr);
        ASSERT_EQ(ierr, KELM_SUCCESS);
      }
      {
        auto v = extract_surface_col(full, perroad_col_idx_);
        kELMSetUrbanFracSnoPerRoad(elm, v.data(), nLU, &ierr);
        ASSERT_EQ(ierr, KELM_SUCCESS);
      }
    }

    // ════════════════════════════════════════════════════════════════════
    //  Run the kernel
    // ════════════════════════════════════════════════════════════════════

    kELMComputeUrbanRadiation(elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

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
                               void (*getter_netlw)(kELMType, double *, int,
                                                    kELMErrorCode *),
                               void (*getter_uplw)(kELMType, double *, int,
                                                   kELMErrorCode *),
                               void (*getter_sabg)(kELMType, double *, int,
                                                   kELMErrorCode *),
                               void (*getter_fsa)(kELMType, double *, int,
                                                  kELMErrorCode *),
                               void (*getter_fsa_u)(kELMType, double *, int,
                                                    kELMErrorCode *)) {
      std::vector<double> actual(nLU);

      // Net longwave
      {
        getter_netlw(elm, actual.data(), nLU, &ierr);
        ASSERT_EQ(ierr, KELM_SUCCESS);
        auto expected = extract_surface_patch(out_lwnet, patch_idx);
        expect_near_1d(actual.data(), expected, nLU, RTOL,
                       surf_name + ".netLw");
      }

      // Upward longwave
      {
        getter_uplw(elm, actual.data(), nLU, &ierr);
        ASSERT_EQ(ierr, KELM_SUCCESS);
        auto expected = extract_surface_patch(out_lwup, patch_idx);
        expect_near_1d(actual.data(), expected, nLU, RTOL,
                       surf_name + ".upLw");
      }

      // Absorbed shortwave
      {
        getter_sabg(elm, actual.data(), nLU, &ierr);
        ASSERT_EQ(ierr, KELM_SUCCESS);
        auto expected = extract_surface_patch(out_sabg, patch_idx);
        expect_near_1d(actual.data(), expected, nLU, RTOL,
                       surf_name + ".sabg");
      }

      // Total absorbed solar
      {
        getter_fsa(elm, actual.data(), nLU, &ierr);
        ASSERT_EQ(ierr, KELM_SUCCESS);
        auto expected = extract_surface_patch(out_fsa, patch_idx);
        expect_near_1d(actual.data(), expected, nLU, RTOL,
                       surf_name + ".fsa");
      }

      // Urban-specific absorbed solar
      {
        getter_fsa_u(elm, actual.data(), nLU, &ierr);
        ASSERT_EQ(ierr, KELM_SUCCESS);
        auto expected = extract_surface_patch(out_fsa_u, patch_idx);
        expect_near_1d(actual.data(), expected, nLU, RTOL,
                       surf_name + ".fsa_u");
      }
    };

    // Compare all 5 surfaces
    compare_surface("roof", roof_patch_idx_,
                    kELMGetUrbanNetLwRoof, kELMGetUrbanUpLwRoof,
                    kELMGetUrbanSabgRoof, kELMGetUrbanFsaRoof,
                    kELMGetUrbanFsaURoof);

    compare_surface("sunwall", sunwall_patch_idx_,
                    kELMGetUrbanNetLwSunWall, kELMGetUrbanUpLwSunWall,
                    kELMGetUrbanSabgSunWall, kELMGetUrbanFsaSunWall,
                    kELMGetUrbanFsaUSunWall);

    compare_surface("shadewall", shadewall_patch_idx_,
                    kELMGetUrbanNetLwShadeWall, kELMGetUrbanUpLwShadeWall,
                    kELMGetUrbanSabgShadeWall, kELMGetUrbanFsaShadeWall,
                    kELMGetUrbanFsaUShadeWall);

    compare_surface("improad", improad_patch_idx_,
                    kELMGetUrbanNetLwImpRoad, kELMGetUrbanUpLwImpRoad,
                    kELMGetUrbanSabgImpRoad, kELMGetUrbanFsaImpRoad,
                    kELMGetUrbanFsaUImpRoad);

    compare_surface("perroad", perroad_patch_idx_,
                    kELMGetUrbanNetLwPerRoad, kELMGetUrbanUpLwPerRoad,
                    kELMGetUrbanSabgPerRoad, kELMGetUrbanFsaPerRoad,
                    kELMGetUrbanFsaUPerRoad);

    // Clean up
    kELMDestroy(&elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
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
  kELMKokkosInitialize();
  int result = RUN_ALL_TESTS();
  kELMKokkosFinalize();
  return result;
}
