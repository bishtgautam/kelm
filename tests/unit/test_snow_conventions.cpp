/// @file test_snow_conventions.cpp
/// The snow index conventions, asserted rather than commented.
///
/// Six defects were closed on 2026-09-10/11 and the suite read 43/44 before
/// and after every one of them. Four were index-convention crossings:
///
///   G26  sabg_lyr read at an ELM-ordered index into the H7 patch array
///   G27  qflx_snofrz_lyr reflected a second time into SnowAge
///   G28  the divide cascade's snw_rds line, H7 on one side of the ifdef
///   G30  lyr[] filled from the ELM-ordered flx_abs* and indexed as H7
///
/// None was in kernel arithmetic; the existing validation tests all seed their
/// inputs from ELM's binary and so bypass exactly the wiring that was broken.
/// These tests need no binary: they assert the conventions themselves, and the
/// physical placement of a marker across each boundary.
///
/// SnowIndexing.h states the invariants in prose. Prose does not fail a build.
#include "private/Constants.h"
#include "private/SnowIndexing.h"
#include "private/GroundHeatFluxData.h"
#include "private/GroundHeatFluxImpl.h"

#include <Kokkos_Core.hpp>
#include <string>
#include <gtest/gtest.h>

using namespace ELMXX;

namespace {

/// H7: slot 0 is the SOIL-ADJACENT snow layer, slot |snl|-1 the top.
constexpr int H7TopSlot(int snl) { return -snl - 1; }
/// ELM order / NLEVTOT: the top ACTIVE snow layer sits at NLEVSNO + snl.
constexpr int ElmTopIndex(int snl) { return NLEVSNO + snl; }

} // namespace

// ── 1. The map itself ────────────────────────────────────────────────────

TEST(SnowConventions, ElmSnowSlotIsItsOwnInverse) {
  for (int s = 0; s < NLEVSNO; ++s)
    EXPECT_EQ(ElmSnowSlot(ElmSnowSlot(s)), s) << "slot " << s;
}

TEST(SnowConventions, ElmSnowSlotMapsEndpoints) {
  // H7 slot 0 is soil-adjacent; in ELM order that is the LAST snow slot.
  EXPECT_EQ(ElmSnowSlot(0), NLEVSNO - 1);
  // H7 slot NLEVSNO-1 is the top of a full pack; ELM order puts it first.
  EXPECT_EQ(ElmSnowSlot(NLEVSNO - 1), 0);
}

/// The identity G26 violated. The top active layer has an H7 slot and an
/// ELM-ordered index, and ElmSnowSlot is what converts between them. Anything
/// that computes one and uses it as the other is the G26 bug.
TEST(SnowConventions, TopLayerConvertsBetweenLayouts) {
  for (int snl = -1; snl >= -NLEVSNO; --snl) {
    EXPECT_EQ(ElmSnowSlot(H7TopSlot(snl)), ElmTopIndex(snl))
        << "snl = " << snl;
    EXPECT_EQ(ElmSnowSlot(ElmTopIndex(snl)), H7TopSlot(snl))
        << "snl = " << snl;
  }
}

/// Why G26 was subtle: the two expressions are NUMERICALLY EQUAL at snl == -3
/// and nowhere else, so a test at a single depth can pass on a wrong index.
/// This is a guard on the tests as much as on the code -- any convention test
/// that exercises only snl == -3 proves nothing.
TEST(SnowConventions, LayoutsCoincideOnlyAtSnlMinus3) {
  for (int snl = -1; snl >= -NLEVSNO; --snl) {
    if (snl == -3) EXPECT_EQ(H7TopSlot(snl), ElmTopIndex(snl));
    else           EXPECT_NE(H7TopSlot(snl), ElmTopIndex(snl)) << "snl = " << snl;
  }
}

// ── 2. FlipSnowLayers ────────────────────────────────────────────────────

TEST(SnowConventions, FlipSnowLayersReversesAndIsInvolutive) {
  Array2DReal v("v", 1, NLEVSNO);
  auto h = Kokkos::create_mirror_view(v);
  for (int j = 0; j < NLEVSNO; ++j) h(0, j) = 10.0 + j;  // distinguishable
  Kokkos::deep_copy(v, h);

  FlipSnowLayers(v, 1);
  Kokkos::deep_copy(h, v);
  for (int j = 0; j < NLEVSNO; ++j)
    EXPECT_DOUBLE_EQ(h(0, j), 10.0 + (NLEVSNO - 1 - j)) << "after one flip, j=" << j;

  FlipSnowLayers(v, 1);
  Kokkos::deep_copy(h, v);
  for (int j = 0; j < NLEVSNO; ++j)
    EXPECT_DOUBLE_EQ(h(0, j), 10.0 + j) << "after two flips, j=" << j;
}

// ── 3. G26 regression: the ground heat flux reads the physical top ───────

namespace {

/// One column, one patch, everything zero but the snow-layer absorbed solar.
/// With every other term zeroed, hs_top_snow reduces to sabg_lyr at the top
/// ACTIVE snow layer, so it reports which slot the kernel actually read.
double HsTopSnowWithMarkerAt(int snl, int h7_slot, double marker) {
  GroundHeatFluxData d;
  d.numCols = 1;
  d.sb = 0.0;  // kills every longwave term, leaving gnet_snow = sabg_lyr

  auto i1 = [](const std::string &n) { return Array1DI4(n, 1); };
  auto r1 = [](const std::string &n) { return Array1DReal(n, 1); };
  d.npfts = i1("npfts"); d.pfti = i1("pfti"); d.snl = i1("snl");
  d.frac_veg_nosno = i1("fvn"); d.patch_active = i1("active");
  d.emg = r1("emg"); d.htvp = r1("htvp"); d.t_grnd = r1("t_grnd");
  d.t_h2osfc = r1("t_h2osfc"); d.forc_lwrad = r1("forc_lwrad");
  d.wtcol = r1("wtcol"); d.sabg_soil = r1("sabg_soil");
  d.sabg_snow = r1("sabg_snow"); d.frac_sno_eff = r1("frac_sno_eff");
  d.sabg_chk = r1("sabg_chk"); d.dlrad = r1("dlrad"); d.cgrnd = r1("cgrnd");
  d.eflx_sh_soil = r1("shs"); d.eflx_sh_snow = r1("shn");
  d.eflx_sh_h2osfc = r1("shh"); d.qflx_ev_soil = r1("evs");
  d.qflx_ev_snow = r1("evn"); d.qflx_ev_h2osfc = r1("evh");
  d.hs_soil = r1("hs_soil"); d.hs_top_snow = r1("hs_top_snow");
  d.hs_h2osfc = r1("hs_h2osfc"); d.dhsdT = r1("dhsdT");
  d.t_soisno = Array2DReal("t_soisno", 1, NLEVTOT);
  d.sabg_lyr = Array2DReal("sabg_lyr", 1, NLEVSNO + 1);
  d.sabg_lyr_col = Array2DReal("sabg_lyr_col", 1, NLEVTOT);

  auto h_npfts = Kokkos::create_mirror_view(d.npfts);
  auto h_pfti = Kokkos::create_mirror_view(d.pfti);
  auto h_snl = Kokkos::create_mirror_view(d.snl);
  auto h_act = Kokkos::create_mirror_view(d.patch_active);
  auto h_wt = Kokkos::create_mirror_view(d.wtcol);
  auto h_lyr = Kokkos::create_mirror_view(d.sabg_lyr);
  h_npfts(0) = 1; h_pfti(0) = 0; h_snl(0) = snl; h_act(0) = 1; h_wt(0) = 1.0;
  for (int j = 0; j <= NLEVSNO; ++j) h_lyr(0, j) = 0.0;
  // sabg_lyr is addressed in H7 -- that is what naturalPatch.sabg_lyr holds
  // (SurfaceRadiationImpl writes it that way).
  h_lyr(0, h7_slot) = marker;
  Kokkos::deep_copy(d.npfts, h_npfts); Kokkos::deep_copy(d.pfti, h_pfti);
  Kokkos::deep_copy(d.snl, h_snl); Kokkos::deep_copy(d.patch_active, h_act);
  Kokkos::deep_copy(d.wtcol, h_wt); Kokkos::deep_copy(d.sabg_lyr, h_lyr);

  ComputeGroundHeatFlux(d);

  auto h_hs = Kokkos::create_mirror_view(d.hs_top_snow);
  Kokkos::deep_copy(h_hs, d.hs_top_snow);
  return h_hs(0);
}

} // namespace

/// G26: ComputeGroundHeatFlux built gnet_snow from d.sabg_lyr(p, NLEVSNO+snl)
/// -- the ELM-ordered index -- while d.sabg_lyr is the H7 patch array. That
/// reads an INACTIVE slot at every depth but snl == -3, so the top snow layer
/// absorbed zero solar. 1x1_brazil never saw it because snl == 0 there, where
/// the two expressions agree.
TEST(SnowConventions, GroundHeatFluxReadsPhysicalTopSnowLayer) {
  constexpr double kMarker = 137.0;
  for (int snl = 0; snl >= -NLEVSNO; --snl) {
    const int top = (snl < 0) ? H7TopSlot(snl) : NLEVSNO;
    EXPECT_NEAR(HsTopSnowWithMarkerAt(snl, top, kMarker), kMarker, 1e-12)
        << "snl = " << snl
        << ": hs_top_snow did not pick up the absorbed solar placed in the "
           "physical top snow layer (H7 slot " << top << ")";
  }
}

/// The negative control, and the one that actually pins the index. Energy in
/// any slot OTHER than the physical top must not reach hs_top_snow -- so a
/// kernel that summed the array, or read a fixed slot, fails here. Before the
/// G26 fix the kernel read NLEVSNO+snl, so at snl == -2 it would pass with the
/// marker in slot 3 and fail with it in slot 1, exactly inverted from this.
TEST(SnowConventions, GroundHeatFluxIgnoresEverySlotButTheTop) {
  constexpr double kMarker = 137.0;
  for (int snl = -1; snl >= -NLEVSNO; --snl) {
    const int top = H7TopSlot(snl);
    for (int slot = 0; slot <= NLEVSNO; ++slot) {
      if (slot == top) continue;
      EXPECT_NEAR(HsTopSnowWithMarkerAt(snl, slot, kMarker), 0.0, 1e-12)
          << "snl = " << snl << ": absorbed solar in H7 slot " << slot
          << " leaked into hs_top_snow, which must see only the top layer ("
          << top << ")";
    }
  }
}

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
