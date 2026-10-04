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
#include "main/Constants.h"
#include "main/SnowIndexing.h"
#include "biogeophys/SoilTemperature_GroundHeatFluxData.h"
#include "biogeophys/SoilTemperature_GroundHeatFluxImpl.h"

#include <Kokkos_Core.hpp>
#include <string>
#include <vector>

#include "ELMxx.h"
#include "biogeophys/SnowSnicarAgeData.h"
#include "biogeophys/SnowSnicarRTData.h"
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

  ComputeGroundHeatFluxAndDeriv(d);

  auto h_hs = Kokkos::create_mirror_view(d.hs_top_snow);
  Kokkos::deep_copy(h_hs, d.hs_top_snow);
  return h_hs(0);
}

} // namespace

/// G26: ComputeGroundHeatFluxAndDeriv built gnet_snow from d.sabg_lyr(p, NLEVSNO+snl)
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

// ── 4. G27 regression: refreeze reaches the layer it happened in ─────────
//
// G27 was in the loop that fills SnowAgeData (ELMxx.cpp): five H7 `_sno`
// views are reflected through ElmSnowSlot, correctly, and
// col.qflx_snofrz_lyr -- which is ALREADY ELM-ordered -- got swept along and
// reflected a second time. Net sa[e] = col[4-e]: zero for any pack shallower
// than NLEVSNO, a true reversal at a full pack.
//
// Constructing SnowAgeData directly would bypass that loop, which is exactly
// how test_snowage_val missed it. This drives the public entry point instead.

namespace {

/// Aged grain radius per ELM-ordered snow slot, after one SnowAge_grain call
/// with refreezing confined to ONE layer. Everything else is uniform across
/// layers, so any per-layer difference in the answer comes from where the
/// refreeze landed.
std::vector<double> SnwRdsAfterRefreezeIn(int snl, int elm_slot_of_refreeze) {
  ELMxxType elm = nullptr;
  ELMxxErrorCode ierr;
  ELMxxCreate(1, 1, 0, &elm, &ierr);
  EXPECT_EQ(ierr, ELMXX_SUCCESS);

  int patch_col[1] = {0};
  ELMxxSetPatchColumn(elm, patch_col, 1, &ierr);

  // SnowAge_grain reads elm->dtime, which only InitSharedMetadata sets. With
  // it left at 0 the refreeze term is identically zero and this test cannot
  // discriminate anything -- which is how the first draft of it "passed"
  // against broken code.
  constexpr double kDtime = 1800.0;
  ELMxxInitSharedMetadata(elm, 1, 1, 1, 1, 1, 0, kDtime, &ierr);
  EXPECT_EQ(ierr, ELMXX_SUCCESS);

  int snl_v[1] = {snl};
  ELMxxSetSnl(elm, snl_v, 1, &ierr);

  // Flat tables: aging is then identical in every layer, so the refreeze term
  // is the only thing that can distinguish them.
  constexpr int NT = IDX_T_MAX * IDX_TGRD_MAX * IDX_RHOS_MAX;
  std::vector<double> tau(NT, 1.0e6), kappa(NT, 1.0), drdt0(NT, 1.0);
  ELMxxSetSnowAgeTables(elm, tau.data(), kappa.data(), drdt0.data(), &ierr);
  EXPECT_EQ(ierr, ELMXX_SUCCESS);

  // SnowAgeGrainNatural is gated on snicarReady() = optics AND aging tables,
  // so the optics have to be present even though grain aging never reads
  // them. Dummies are fine; without them the call returns SUCCESS and does
  // NOTHING, which is a silent no-op a test can easily mistake for a pass.
  const int nopt = NUMRAD_SNW * IDX_MIE_SNW_MX;
  std::vector<double> o(nopt, 0.5);
  ELMxxSetSnicarOptics(elm, o.data(), o.data(), o.data(),
                             o.data(), o.data(), o.data(), &ierr);
  EXPECT_EQ(ierr, ELMXX_SUCCESS);

  const int nsno = NLEVSNO, ntot = NLEVSNO + 1;
  int sz2[2] = {1, nsno};
  // ELM-ordered inputs; the setters flip the ones that are H7 internally.
  std::vector<double> ice(nsno, 0.0), liq(nsno, 0.0), dz(nsno, 0.0),
                      tsno(nsno, TFRZ - 5.0), rds(nsno, 100.0), frz(nsno, 0.0);
  for (int j = ElmTopIndex(snl); j < nsno; ++j) {
    ice[j] = 10.0; liq[j] = 0.0; dz[j] = 0.05;
  }
  frz[elm_slot_of_refreeze] = 5.0 / kDtime;  // 5 kg/m2 refrozen this step

  ELMxxSetH2osoiIceSno(elm, ice.data(), sz2, &ierr);
  ELMxxSetH2osoiLiqSno(elm, liq.data(), sz2, &ierr);
  ELMxxSetDzSno(elm, dz.data(), sz2, &ierr);
  ELMxxSetTSoisnoSno(elm, tsno.data(), sz2, &ierr);
  ELMxxSetSnwRds(elm, rds.data(), sz2, &ierr);
  ELMxxSetQflxSnofrzLyr(elm, frz.data(), sz2, &ierr);

  double h2osno[1] = {10.0 * (nsno - ElmTopIndex(snl))};
  ELMxxSetH2osno(elm, h2osno, 1, &ierr);
  double fsno[1] = {1.0};
  ELMxxSetFracSno(elm, fsno, 1, &ierr);
  ELMxxSetFracSnoEff(elm, fsno, 1, &ierr);
  double zero1[1] = {0.0};
  ELMxxSetQflxSnwcpIce(elm, zero1, 1, &ierr);
  int nocap[1] = {0};
  ELMxxSetDoCapsnow(elm, nocap, 1, &ierr);
  // The bottom snow layer interpolates its gradient against soil layer 1.
  std::vector<double> tsoi(NLEVGRND, TFRZ - 5.0), dzsoi(NLEVGRND, 0.1);
  int szg[2] = {1, NLEVGRND};
  ELMxxSetTSoisnoSoi(elm, tsoi.data(), szg, &ierr);
  ELMxxSetDzSoi(elm, dzsoi.data(), szg, &ierr);

  ELMxxSnowAgeGrainNatural(elm, &ierr);
  EXPECT_EQ(ierr, ELMXX_SUCCESS);

  std::vector<double> out(nsno, 0.0);
  ELMxxGetSnwRds(elm, out.data(), sz2, &ierr);
  EXPECT_EQ(ierr, ELMXX_SUCCESS);
  ELMxxDestroy(&elm, &ierr);
  (void)ntot;
  return out;   // ELM-ordered, via the getter's flip
}

} // namespace

/// Refreezing in one layer must coarsen THAT layer -- SNW_RDS_REFRZ is 1000 um
/// against a 100 um start, so the affected layer moves sharply and its
/// neighbours do not. Run for every active layer of a shallow pack, which is
/// where G27's mirroring sent the term into an inactive slot.
TEST(SnowConventions, SnowAgeRefreezeCoarsensTheLayerItHappenedIn) {
  constexpr int kSnl = -2;
  for (int j = ElmTopIndex(kSnl); j < NLEVSNO; ++j) {
    const auto rds = SnwRdsAfterRefreezeIn(kSnl, j);
    for (int k = ElmTopIndex(kSnl); k < NLEVSNO; ++k) {
      if (k == j) {
        EXPECT_GT(rds[k], 150.0)
            << "snl = " << kSnl << ", refreeze placed in ELM slot " << j
            << ": that layer did not coarsen (got " << rds[k]
            << " um). G27 mirrored the refreeze into slot "
            << ElmSnowSlot(j) << ".";
      } else {
        EXPECT_LT(rds[k], 150.0)
            << "snl = " << kSnl << ", refreeze placed in ELM slot " << j
            << ": layer " << k << " coarsened too (" << rds[k]
            << " um) -- the refreeze reached the wrong layer.";
      }
    }
  }
}

// ── 5. G30 regression: the SNICAR profile arrives H7-oriented ────────────
//
// flx_absdv/dn/iv/in are ELM-ORDERED -- SNICAR indexes snl_top = NLEVSNO+snl,
// snl_btm = NLEVSNO-1, and HarvestSnicar scatters them unreflected.
// SurfaceRadiationImpl fills lyr[] from them and then indexes lyr[] as H7
// everywhere after, including patch.sabg_lyr, which G26's consumers read as
// H7. Filling lyr[] straight from flx_abs* mixes the two.
//
// The catch, and why G30 hid for so long: the error-redistribution branch
// WRITES H7, so wherever it fires it overwrites the mis-ordered profile with a
// consistent one. This test therefore constructs inputs where it does NOT
// fire -- sabg_snl_sum is made to equal sabg_snow exactly -- so the SNICAR
// profile survives to the output and its orientation is observable. A full
// pack (snl = -5) is used because that is the case where every slot is active
// and the sum is order-independent, i.e. exactly where G30 escaped.

namespace {

/// Put the whole snow-layer absorption in the PHYSICAL top layer, addressed
/// ELM-ordered as SNICAR would, and return sabg_lyr through ELMxxGetSabgLyr,
/// which reflects the H7 storage back to ELM order like every snow getter.
std::vector<double> SabgLyrForTopHeavySnicarProfile(int snl) {
  ELMxxType elm = nullptr;
  ELMxxErrorCode ierr;
  ELMxxCreate(1, 1, 0, &elm, &ierr);
  EXPECT_EQ(ierr, ELMXX_SUCCESS);

  int patch_col[1] = {0};
  ELMxxSetPatchColumn(elm, patch_col, 1, &ierr);
  int snl_v[1] = {snl};
  ELMxxSetSnl(elm, snl_v, 1, &ierr);

  int sz2[2] = {1, 2};
  double solad[2] = {200.0, 300.0}, solai[2] = {50.0, 100.0};
  ELMxxSetForcSolad(elm, solad, sz2, &ierr);
  ELMxxSetForcSolai(elm, solai, sz2, &ierr);

  // Snow albedo 0.8 VIS / 0.4 NIR, so the absorbed fractions are 0.2 and 0.6.
  double albsn[2] = {0.80, 0.40};
  ELMxxSetAlbsndHst(elm, albsn, sz2, &ierr);
  ELMxxSetAlbsniHst(elm, albsn, sz2, &ierr);
  double albgr[2] = {0.80, 0.40};   // full snow cover: composite == snow
  ELMxxSetAlbgrd(elm, albgr, sz2, &ierr);
  ELMxxSetAlbgri(elm, albgr, sz2, &ierr);
  double albso[2] = {0.10, 0.20};
  ELMxxSetAlbsod(elm, albso, sz2, &ierr);
  ELMxxSetAlbsoi(elm, albso, sz2, &ierr);

  double fsno[1] = {1.0};
  ELMxxSetFracSno(elm, fsno, 1, &ierr);
  double sdep[1] = {1.0};
  ELMxxSetSnowDepth(elm, sdep, 1, &ierr);

  // Bare ground, so sabv is 0 and sabg takes the whole incident flux.
  double zero2[2] = {0.0, 0.0};
  double alb_veg[2] = {0.80, 0.40};
  ELMxxSetAlbd(elm, alb_veg, sz2, &ierr);
  ELMxxSetAlbi(elm, alb_veg, sz2, &ierr);
  ELMxxSetFabd(elm, zero2, sz2, &ierr);
  ELMxxSetFabi(elm, zero2, sz2, &ierr);
  double one2[2] = {1.0, 1.0};
  ELMxxSetFtdd(elm, one2, sz2, &ierr);
  ELMxxSetFtid(elm, zero2, sz2, &ierr);
  ELMxxSetFtii(elm, one2, sz2, &ierr);
  double elai0[1] = {0.0};
  ELMxxSetElai(elm, elai0, 1, &ierr);
  double fsun0[1] = {0.0};
  ELMxxSetFsun(elm, fsun0, 1, &ierr);

  // ELM-ordered absorption factors, ALL of it in the physical top layer
  // (index NLEVSNO+snl). Each band sums to (1 - albedo) over the active slots
  // plus the soil, which makes sabg_snl_sum == sabg_snow, so the
  // redistribution branch does not fire and the profile survives.
  const int nlyr = NLEVSNO + 1;
  std::vector<double> fdv(nlyr, 0.0), fdn(nlyr, 0.0), fiv(nlyr, 0.0), fin(nlyr, 0.0);
  const int top = ElmTopIndex(snl);
  fdv[top] = 0.20; fdn[top] = 0.60; fiv[top] = 0.20; fin[top] = 0.60;
  int szl[2] = {1, nlyr};
  ELMxxSetFlxAbsdv(elm, fdv.data(), szl, &ierr);
  ELMxxSetFlxAbsdn(elm, fdn.data(), szl, &ierr);
  ELMxxSetFlxAbsiv(elm, fiv.data(), szl, &ierr);
  ELMxxSetFlxAbsin(elm, fin.data(), szl, &ierr);

  ELMxxComputeSurfaceRadiation(elm, &ierr);
  EXPECT_EQ(ierr, ELMXX_SUCCESS);

  std::vector<double> out(nlyr, 0.0);
  ELMxxGetSabgLyr(elm, out.data(), szl, &ierr);
  EXPECT_EQ(ierr, ELMXX_SUCCESS);
  ELMxxDestroy(&elm, &ierr);
  return out;
}

} // namespace

/// Absorption placed in the physical top layer, ELM-ordered on the way in,
/// must be stored at the H7 TOP slot -- not mirrored to the soil-adjacent end.
/// Read back through the (reflecting) getter, that is ELM's top index again; a
/// G30-style mirror lands at the soil-adjacent end in either order.
TEST(SnowConventions, SurfaceRadiationReflectsTheSnicarProfileIntoH7) {
  constexpr int kSnl = -NLEVSNO;          // full pack: no redistribution
  const auto lyr = SabgLyrForTopHeavySnicarProfile(kSnl);
  const int top = ElmTopIndex(kSnl);
  const double total = 0.20 * 200.0 + 0.60 * 300.0 + 0.20 * 50.0 + 0.60 * 100.0;

  EXPECT_NEAR(lyr[top], total, 1e-9)
      << "snl = " << kSnl << ": absorption placed in the physical top layer "
         "(ELM index " << top << ") did not come back there (H7 slot "
      << H7TopSlot(kSnl) << " in storage). G30 filled lyr[] from the ELM-ordered flx_abs* and then "
         "indexed it as H7, which mirrors the profile end for end.";

  for (int j = 0; j < NLEVSNO; ++j) {
    if (j == top) continue;
    EXPECT_NEAR(lyr[j], 0.0, 1e-9)
        << "ELM slot " << j << " picked up absorption that belongs at the top";
  }
}

// ── 6. G28 regression: the divide cascade ASSIGNS snw_rds ────────────────
//
// DivideSnowLayers pushes the top layer's excess above 0.02 m into layer 2
// once the pack thickens, then sets the receiving layer's grain radius. ELM
// has two versions of that line, selected at compile time
// (SnowHydrologyMod.F90:1374 and three more): a mass-weighted blend under
// #ifdef MODAL_AER, a straight rds(c,b) = rds(c,a) otherwise. ELMxx has no
// MODAL_AER symbol, so it must hardcode whichever branch the twin compiles --
// and the twin is 1850_DATM%QIA_ELM%SP_..., `-phys elm`, which is the
// ASSIGNMENT. This had the blend.
//
// The difference is not subtle once the cascade fires, but it only fires when
// the top layer exceeds 0.02 m, which test_snowlayers_val's eight steps never
// reach. Hence this.

namespace {

/// Grain radii (ELM-ordered) after one SnowLayers call on a pack whose top
/// layer is thick enough to cascade. The two layers start at deliberately
/// different radii so the receiving layer reports which rule was applied.
std::vector<double> SnwRdsAfterCascade(double rds_top, double rds_second) {
  ELMxxType elm = nullptr;
  ELMxxErrorCode ierr;
  ELMxxCreate(1, 1, 0, &elm, &ierr);
  EXPECT_EQ(ierr, ELMXX_SUCCESS);

  int patch_col[1] = {0};
  ELMxxSetPatchColumn(elm, patch_col, 1, &ierr);
  constexpr int kSnl = -2;
  int snl_v[1] = {kSnl};
  ELMxxSetSnl(elm, snl_v, 1, &ierr);

  const int nsno = NLEVSNO;
  const int top = ElmTopIndex(kSnl), second = top + 1;
  int sz2[2] = {1, nsno};

  // Top layer 0.03 m: above the 0.02 m the cascade keeps, so 0.01 m of it
  // moves down into `second`.
  std::vector<double> dz(nsno, 0.0), ice(nsno, 0.0), liq(nsno, 0.0),
                      tsno(nsno, TFRZ - 5.0), rds(nsno, 0.0);
  dz[top] = 0.03;    ice[top] = 9.0;
  dz[second] = 0.05; ice[second] = 15.0;
  rds[top] = rds_top; rds[second] = rds_second;

  ELMxxSetDzSno(elm, dz.data(), sz2, &ierr);
  ELMxxSetH2osoiIceSno(elm, ice.data(), sz2, &ierr);
  ELMxxSetH2osoiLiqSno(elm, liq.data(), sz2, &ierr);
  ELMxxSetTSoisnoSno(elm, tsno.data(), sz2, &ierr);
  ELMxxSetSnwRds(elm, rds.data(), sz2, &ierr);

  double h2osno[1] = {24.0};
  ELMxxSetH2osno(elm, h2osno, 1, &ierr);
  double one1[1] = {1.0};
  ELMxxSetFracSno(elm, one1, 1, &ierr);
  ELMxxSetFracSnoEff(elm, one1, 1, &ierr);
  double isnow[1] = {24.0};
  ELMxxSetIntSnow(elm, isnow, 1, &ierr);
  double nmelt[1] = {1.0};
  ELMxxSetNMelt(elm, nmelt, 1, &ierr);
  std::vector<double> tsoi(NLEVGRND, TFRZ - 5.0), dzsoi(NLEVGRND, 0.1);
  int szg[2] = {1, NLEVGRND};
  ELMxxSetTSoisnoSoi(elm, tsoi.data(), szg, &ierr);
  ELMxxSetDzSoi(elm, dzsoi.data(), szg, &ierr);

  ELMxxComputeSnowLayers(elm, 1800.0, &ierr);
  EXPECT_EQ(ierr, ELMXX_SUCCESS);

  std::vector<double> out(nsno, 0.0);
  ELMxxGetSnwRds(elm, out.data(), sz2, &ierr);
  EXPECT_EQ(ierr, ELMXX_SUCCESS);
  ELMxxDestroy(&elm, &ierr);
  return out;
}

} // namespace

/// The receiving layer takes the DONOR's radius outright. A mass-weighted
/// blend would barely move it -- the transferred sliver is a third of the top
/// layer against a heavier receiver -- which is exactly why G28 survived: the
/// blend looks almost like no change at all.
TEST(SnowConventions, SnowDivideCascadeAssignsGrainRadius) {
  constexpr double kTop = 200.0, kSecond = 400.0;
  const auto rds = SnwRdsAfterCascade(kTop, kSecond);
  const int top = ElmTopIndex(-2), second = top + 1;

  EXPECT_NEAR(rds[second], kTop, 1e-9)
      << "the cascade did not ASSIGN the donor's grain radius to the "
         "receiving layer: got " << rds[second] << " um, expected " << kTop
      << ". A mass-weighted blend of " << kSecond << " and " << kTop
      << " lands near 350 um -- that is the MODAL_AER branch, which this "
         "configuration does not compile (G28).";
  // The donor keeps its own radius; only mass leaves it.
  EXPECT_NEAR(rds[top], kTop, 1e-9) << "the donor layer's radius changed";
}

// ── 8. The SoilTemperature expand/collapse (_sno <-> _p1) ────────────────

namespace {

constexpr double kDtimeST = 1800.0;
constexpr double kDzSoi   = 0.1;   // uniform soil column, 1.5 m deep

/// What one SoilTemperature step, driven through the PUBLIC entry point
/// (expand -> kernel -> collapse), hands back in ELM order.
struct SnowRoundTrip {
  std::vector<double> ice, liq, t, fact;   // NLEVSNO, NLEVSNO, NLEVSNO, NLEVTOT
};

/// Every active layer carries a distinct ice mass and thickness, counted from
/// the top down, so a layer arriving in the wrong slot -- or with a neighbour's
/// geometry -- is visible. Everything is 10 K below freezing with no liquid, so
/// there is no phase change and every mass must come home unchanged.
double SeedIce(int k) { return 4.0 + 3.0 * k; }    // k = 0 is the top layer
double SeedDz(int k)  { return 0.02 + 0.03 * k; }

SnowRoundTrip StepSoilTemperature(int snl, double hs_top_snow) {
  constexpr int NTOT = NLEVSNO + NLEVGRND;
  ELMxxType elm = nullptr;
  ELMxxErrorCode ierr;
  ELMxxCreate(1, 1, 0, &elm, &ierr);
  ELMxxInitST(elm, 1, kDtimeST, &ierr);

  auto set1  = [&](auto fn, double v) { fn(elm, &v, 1, &ierr); };
  auto set1i = [&](auto fn, int v)    { fn(elm, &v, 1, &ierr); };
  const double tcold = TFRZ - 10.0;

  // ELM-ordered snow arrays; the _sno setters reflect them into H7.
  std::vector<double> ice(NLEVSNO, 0.0), liq(NLEVSNO, 0.0),
                      dz(NLEVSNO, 0.0), tsno(NLEVSNO, tcold);
  double h2osno = 0.0;
  for (int j = ElmTopIndex(snl); j < NLEVSNO; ++j) {
    const int k = j - ElmTopIndex(snl);
    ice[j] = SeedIce(k);
    dz[j]  = SeedDz(k);
    h2osno += ice[j];
  }
  int szs[2] = {1, NLEVSNO};
  ELMxxSetH2osoiIceSno(elm, ice.data(), szs, &ierr);
  ELMxxSetH2osoiLiqSno(elm, liq.data(), szs, &ierr);
  ELMxxSetTSoisnoSno(elm, tsno.data(), szs, &ierr);
  ELMxxSetDzSno(elm, dz.data(), szs, &ierr);

  // Frozen soil with no liquid: nothing to freeze or melt there either.
  std::vector<double> tsoi(NLEVGRND, tcold), icesoi(NLEVGRND, 30.0),
                      liqsoi(NLEVGRND, 0.0);
  int szg[2] = {1, NLEVGRND};
  ELMxxSetTSoisnoSoi(elm, tsoi.data(), szg, &ierr);
  ELMxxSetH2osoiIceSoi(elm, icesoi.data(), szg, &ierr);
  ELMxxSetH2osoiLiqSoi(elm, liqsoi.data(), szg, &ierr);
  ELMxxSetWatsat(elm, std::vector<double>(NLEVGRND, 0.4).data(), szg, &ierr);
  ELMxxSetTkmg(elm, std::vector<double>(NLEVGRND, 1.0).data(), szg, &ierr);
  ELMxxSetTkdry(elm, std::vector<double>(NLEVGRND, 0.3).data(), szg, &ierr);
  ELMxxSetTksatu(elm, std::vector<double>(NLEVGRND, 2.0).data(), szg, &ierr);
  ELMxxSetCsol(elm, std::vector<double>(NLEVGRND, 2.5e6).data(), szg, &ierr);
  ELMxxSetSucsat(elm, std::vector<double>(NLEVGRND, 100.0).data(), szg, &ierr);
  ELMxxSetBsw(elm, std::vector<double>(NLEVGRND, 5.0).data(), szg, &ierr);
  int szt[2] = {1, NTOT};
  ELMxxSetSabgLyrCol(elm, std::vector<double>(NTOT, 0.0).data(), szt, &ierr);

  // The soil half of the _p1 geometry is static, so it is seeded here; the
  // snow half and the standing-water node are what the expand rebuilds, and
  // are deliberately left zero.
  std::vector<double> dzp1(NTOT + 1, 0.0), zp1(NTOT + 1, 0.0),
                      zip1(NTOT + 2, 0.0);
  for (int j = 0; j < NLEVGRND; ++j) {
    const int pj = NLEVSNO + 1 + j;
    dzp1[pj] = kDzSoi;
    zp1[pj]  = kDzSoi * (j + 0.5);
    zip1[pj] = kDzSoi * j;
  }
  zip1[NTOT + 1] = kDzSoi * NLEVGRND;
  int szp[2] = {1, NTOT + 1}, szi[2] = {1, NTOT + 2};
  ELMxxSetDzP1(elm, dzp1.data(), szp, &ierr);
  ELMxxSetZP1(elm, zp1.data(), szp, &ierr);
  ELMxxSetZiP1(elm, zip1.data(), szi, &ierr);

  set1i(ELMxxSetSnl, snl);
  set1(ELMxxSetH2osno, h2osno);
  set1(ELMxxSetFracSnoEff, 1.0);
  set1(ELMxxSetFracH2osfc, 0.0);
  set1(ELMxxSetH2osfc, 0.0);
  set1(ELMxxSetDzH2osfc, 0.0);
  set1(ELMxxSetTH2osfc, tcold);
  set1(ELMxxSetEflxBot, 0.0);
  set1i(ELMxxSetNlevbed, NLEVGRND);
  set1i(ELMxxSetLunItype, 1);
  set1i(ELMxxSetColItype, 1);
  set1i(ELMxxSetColIsSoil, 1);
  set1i(ELMxxSetColIsCrop, 0);
  set1(ELMxxSetHsSoil, 0.0);
  set1(ELMxxSetHsTopSnow, hs_top_snow);
  set1(ELMxxSetHsH2osfc, 0.0);
  set1(ELMxxSetDhsdT, 0.0);

  ELMxxComputeSoilTemperatureNatural(elm, &ierr);
  EXPECT_EQ(ierr, ELMXX_SUCCESS) << "snl = " << snl;

  SnowRoundTrip out{std::vector<double>(NLEVSNO), std::vector<double>(NLEVSNO),
                    std::vector<double>(NLEVSNO), std::vector<double>(NTOT)};
  ELMxxGetH2osoiIceSno(elm, out.ice.data(), szs, &ierr);
  ELMxxGetH2osoiLiqSno(elm, out.liq.data(), szs, &ierr);
  ELMxxGetTSoisnoSno(elm, out.t.data(), szs, &ierr);
  ELMxxGetFact(elm, out.fact.data(), szt, &ierr);
  ELMxxDestroy(&elm, &ierr);
  return out;
}

} // namespace

/// Mass crosses _sno -> _p1 -> _sno and must land back in its own layer. A
/// reflection missing on one side of the round trip moves every layer of a
/// shallow pack into inactive slots; one missing on both sides cancels here,
/// which is what the next two tests are for.
TEST(SnowConventions, SoilTemperatureRoundTripKeepsEachLayersMass) {
  for (int snl = -1; snl >= -NLEVSNO; --snl) {
    const auto r = StepSoilTemperature(snl, 0.0);
    for (int j = 0; j < NLEVSNO; ++j) {
      const bool active = j >= ElmTopIndex(snl);
      const double want = active ? SeedIce(j - ElmTopIndex(snl)) : 0.0;
      EXPECT_NEAR(r.ice[j], want, 1e-12)
          << "snl = " << snl << ", ELM slot " << j
          << (active ? " (active)" : " (inactive)");
      EXPECT_NEAR(r.liq[j], 0.0, 1e-12) << "snl = " << snl << ", ELM slot " << j;
    }
  }
}

/// Heat delivered at the surface must warm the PHYSICAL top layer most. If
/// both the expand and the collapse mis-reflect, the mass test above still
/// passes, but the kernel sees the pack upside down in _p1 -- its active range
/// is NLEVSNO+snl .. NLEVSNO-1 -- and the warming lands elsewhere.
TEST(SnowConventions, SoilTemperatureWarmsTheTopSnowLayerFirst) {
  // ~2 K on a 4 kg top layer in one step: clearly warmer, nowhere near melt.
  constexpr double kHs = 10.0;   // W/m2 into the top snow layer
  for (int snl = -1; snl >= -NLEVSNO; --snl) {
    const auto r = StepSoilTemperature(snl, kHs);
    const int top = ElmTopIndex(snl);
    const double dtop = r.t[top] - (TFRZ - 10.0);
    EXPECT_GT(dtop, 0.1) << "snl = " << snl << ": the top layer did not warm";
    EXPECT_LT(r.t[top], TFRZ) << "snl = " << snl << ": melted; test premise broken";
    for (int j = top + 1; j < NLEVSNO; ++j)
      EXPECT_GT(dtop, r.t[j] - (TFRZ - 10.0))
          << "snl = " << snl << ": ELM slot " << j
          << " warmed more than the top layer " << top;
  }
}

/// The expand rebuilds dz/z/zi for the snow half, reflecting from H7. The
/// top layer's fact carries ELM's CAPR correction, which depends on its own
/// thickness and its neighbour's depth -- so it names the geometry the kernel
/// actually saw. With the layers' thicknesses all distinct, a reflected or
/// shifted rebuild changes it.
TEST(SnowConventions, SoilTemperatureRebuildsTheSnowGeometryInPlace) {
  for (int snl = -1; snl >= -NLEVSNO; --snl) {
    const auto r = StepSoilTemperature(snl, 0.0);
    const int top = ElmTopIndex(snl);
    const double dz_top = SeedDz(0);
    // z(next) - zi(top interface): through the top layer, then to the centre
    // of the one below -- the next snow layer, or soil layer 1 at snl == -1
    // (the zero-thickness standing-water node between them does not count).
    const double below = (snl == -1) ? 0.5 * kDzSoi : 0.5 * SeedDz(1);
    const double denom = 0.5 * (0.5 * dz_top + CAPR * (dz_top + below));
    const double cv_top = CPICE * SeedIce(0);   // frac_sno_eff = 1, no liquid
    const double want = kDtimeST / cv_top * dz_top / denom;
    EXPECT_NEAR(r.fact[top], want, 1e-12 * want)
        << "snl = " << snl << ": top-layer fact does not match the seeded "
           "geometry -- the expand rebuilt dz/z/zi from the wrong snow slot";
    for (int j = top + 1; j < NLEVSNO; ++j) {
      const double w = kDtimeST / (CPICE * SeedIce(j - top));
      EXPECT_NEAR(r.fact[j], w, 1e-12 * w)
          << "snl = " << snl << ", ELM slot " << j << ": heat capacity from "
             "the wrong layer's mass";
    }
  }
}

// ── 9. Snow getters with more than one column ────────────────────────────

/// Every snow getter hands back ELM order, whatever the storage order. The
/// host buffer is in the views' own layout -- LayoutLeft here, so column c,
/// layer j is v[j*nc + c] -- and a reflection that walks it as contiguous
/// per-column rows is only right when nc == 1. Every other test drives one
/// column, which is how that stayed hidden; a 1x1 case never has two natural
/// columns either. Set in ELM order, get back, must be the identity.
TEST(SnowConventions, SnowGettersRoundTripWithSeveralColumns) {
  constexpr int NC = 3;
  ELMxxType elm = nullptr;
  ELMxxErrorCode ierr;
  ELMxxCreate(NC, NC, 0, &elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);

  // Distinct in both column and layer: 100*c + j.
  std::vector<double> in(NC * NLEVSNO);
  for (int c = 0; c < NC; ++c)
    for (int j = 0; j < NLEVSNO; ++j) in[j * NC + c] = 100.0 * c + j;
  int sz[2] = {NC, NLEVSNO};

  using Set = void (*)(ELMxxType, const double *, const int[2], ELMxxErrorCode *);
  using Get = void (*)(ELMxxType, double *, const int[2], ELMxxErrorCode *);
  const struct { const char *name; Set set; Get get; } fields[] = {
    {"t_soisno_sno",   ELMxxSetTSoisnoSno,   ELMxxGetTSoisnoSno},
    {"h2osoi_liq_sno", ELMxxSetH2osoiLiqSno, ELMxxGetH2osoiLiqSno},
    {"h2osoi_ice_sno", ELMxxSetH2osoiIceSno, ELMxxGetH2osoiIceSno},
    {"dz_sno",         ELMxxSetDzSno,        ELMxxGetDzSno},
    {"snw_rds",        ELMxxSetSnwRds,       ELMxxGetSnwRds},
    {"mss_bcphi",      ELMxxSetMssBcphi,     ELMxxGetMssBcphi},
  };
  for (const auto &f : fields) {
    f.set(elm, in.data(), sz, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS) << f.name;
    std::vector<double> out(NC * NLEVSNO, -1.0);
    f.get(elm, out.data(), sz, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS) << f.name;
    for (int c = 0; c < NC; ++c)
      for (int j = 0; j < NLEVSNO; ++j)
        EXPECT_EQ(out[j * NC + c], 100.0 * c + j)
            << f.name << ": column " << c << ", ELM slot " << j;
  }
  ELMxxDestroy(&elm, &ierr);
}

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
