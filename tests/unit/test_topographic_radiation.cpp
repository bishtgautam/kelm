/// @file test_topographic_radiation.cpp
/// fineTOP grid-scale topographic radiation (ELM: use_finetop_rad).
///
/// TopographicEffectsOnRadiation (the forcing adjustment), SurfaceAlbedoCosinc
/// and OrbAzimuth against a line-for-line Fortran transcription of ELM's
/// atm2lndMod :: topographic_effects_on_radiation, SurfaceAlbedoMod's
/// cosinc_gcell block and shr_orb_mod :: shr_orb_azimuth (gfortran -O0), run
/// on these exact inputs. The five cases cover: a sunlit Sierra slope, a
/// steep south-facing slope, the same slope facing north (no direct beam),
/// a horizon above the sun (direct beam shaded), and night (shortwave left
/// alone, longwave still adjusted; cosinc floored at 0.1). The plane-parallel
/// copies must hold the unadjusted forcing.
#include "main/Constants.h"
#include "main/Atm2LndImpl.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <cmath>

using namespace KELM;

namespace {

struct FtCase {
  double jday, lat, lon, decl, slope, aspect, svf, tcf, hor[8];
  double solad[2], solai[2], lwrad, albd[2], albi[2], lwup;   // inputs
  double r_solad[2], r_solai[2], r_lwrad, r_cosinc, r_saa;    // ELM reference
};

const FtCase kCases[] = {
  {172.80, 0.6414, -2.0638, 0.40, 8.47, 12.56, 0.997, 0.0132, {1.8, 7.6, 2.5, 5.4, 2.2, 7.3, 3.8, 8.6},
   {400, 350}, {60, 70}, 300, {0.12, 0.30}, {0.15, 0.33}, 380,
   {3.88255397645707376E+02, 3.39723472939993940E+02}, {6.12403410130532677E+01, 7.22691509124086053E+01},
   3.07414220922470179E+02, 9.20913373540384161E-01, 2.52315827076222643E+00},
  {172.95, 0.6414, -2.0638, 0.40, 25.0, 180.0, 0.90, 0.08, {5, 10, 15, 20, 25, 20, 15, 10},
   {300, 250}, {80, 90}, 280, {0.20, 0.40}, {0.25, 0.45}, 350,
   {3.15711741439990305E+02, 2.63093117866658588E+02}, {8.65048288466593647E+01, 1.01775579245100246E+02},
   3.06051235578547960E+02, 7.30666773500334821E-01, 4.57812127433354199E+00},
  {173.10, 0.6414, -2.0638, 0.40, 25.0, 0.0, 0.90, 0.08, {5, 10, 15, 20, 25, 20, 15, 10},
   {300, 250}, {80, 90}, 280, {0.20, 0.40}, {0.25, 0.45}, 350,
   {0.0, 0.0}, {8.65048288466593647E+01, 1.01775579245100246E+02},
   3.06051235578547960E+02, 2.84221009902559052E-01, 1.17032308506991578E+00},
  {80.30, 0.4756, 1.5490, -0.10, 10.45, 281.35, 0.993, 0.0278, {40, 40, 40, 40, 40, 40, 40, 40},
   {200, 180}, {50, 55}, 320, {0.6, 0.5}, {0.7, 0.6}, 300,
   {2.08186692476232793E+02, 1.87368023228609502E+02}, {5.48690825455107358E+01, 5.90132190010783830E+01},
   3.31459399352498906E+02, 8.20295219760868388E-01, 3.64153967974166637E+00},
  {80.75, 0.5454, 1.5402, -0.10, 4.55, 277.57, 0.998, 0.005, {1, 1, 1, 1, 1, 1, 1, 1},
   {0, 0}, {0, 0}, 250, {0.1, 0.2}, {0.1, 0.2}, 290,
   {0.0, 0.0}, {0.0, 0.0}, 2.51738788705135988E+02, 1.00000000000000006E-01, 6.21260989977508427E+00},
};

void ExpectNear(double got, double want, const char *what) {
  EXPECT_NEAR(got, want, 1e-12 * std::fmax(1.0, std::fabs(want))) << what << " want " << want;
}

} // namespace

TEST(TopographicRadiation, ForcingAdjustmentMatchesElm) {
  const int n = static_cast<int>(sizeof(kCases) / sizeof(kCases[0]));
  CellData cell(n);
  auto h = [](auto v) { return Kokkos::create_mirror_view(v); };
  auto lat = h(cell.lat_rad), lon = h(cell.lon_rad), slope = h(cell.slope_deg),
       aspect = h(cell.aspect_deg), svf = h(cell.sky_view_factor),
       tcf = h(cell.terrain_config_factor), lw = h(cell.forc_lwrad), lwup = h(cell.l2a_lwup);
  auto hor = h(cell.horizon_angle_deg), sd = h(cell.forc_solad), si = h(cell.forc_solai),
       ad = h(cell.l2a_albd), ai = h(cell.l2a_albi);
  for (int g = 0; g < n; ++g) {
    const auto &k = kCases[g];
    lat(g) = k.lat; lon(g) = k.lon; slope(g) = k.slope; aspect(g) = k.aspect;
    svf(g) = k.svf; tcf(g) = k.tcf; lw(g) = k.lwrad; lwup(g) = k.lwup;
    for (int d = 0; d < NDIR_HORIZON_ANGLE; ++d) hor(g, d) = k.hor[d];
    for (int b = 0; b < NUMRAD; ++b) {
      sd(g, b) = k.solad[b]; si(g, b) = k.solai[b];
      ad(g, b) = k.albd[b]; ai(g, b) = k.albi[b];
    }
  }
  Kokkos::deep_copy(cell.lat_rad, lat); Kokkos::deep_copy(cell.lon_rad, lon);
  Kokkos::deep_copy(cell.slope_deg, slope); Kokkos::deep_copy(cell.aspect_deg, aspect);
  Kokkos::deep_copy(cell.sky_view_factor, svf); Kokkos::deep_copy(cell.terrain_config_factor, tcf);
  Kokkos::deep_copy(cell.forc_lwrad, lw); Kokkos::deep_copy(cell.l2a_lwup, lwup);
  Kokkos::deep_copy(cell.horizon_angle_deg, hor);
  Kokkos::deep_copy(cell.forc_solad, sd); Kokkos::deep_copy(cell.forc_solai, si);
  Kokkos::deep_copy(cell.l2a_albd, ad); Kokkos::deep_copy(cell.l2a_albi, ai);

  // Each case has its own date; run one cell at a time.
  for (int g = 0; g < n; ++g) {
    const double jday = kCases[g].jday, decl = kCases[g].decl;
    Kokkos::parallel_for("TestTopo", Kokkos::RangePolicy<>(g, g + 1),
        KOKKOS_LAMBDA(const int i) { TopographicEffectsOnRadiation(i, cell, jday, decl); });
  }
  Kokkos::fence();

  Kokkos::deep_copy(sd, cell.forc_solad); Kokkos::deep_copy(si, cell.forc_solai);
  Kokkos::deep_copy(lw, cell.forc_lwrad);
  auto sdpp = h(cell.forc_solad_pp), sipp = h(cell.forc_solai_pp);
  auto lwpp = h(cell.forc_lwrad_pp);
  Kokkos::deep_copy(sdpp, cell.forc_solad_pp); Kokkos::deep_copy(sipp, cell.forc_solai_pp);
  Kokkos::deep_copy(lwpp, cell.forc_lwrad_pp);
  for (int g = 0; g < n; ++g) {
    const auto &k = kCases[g];
    for (int b = 0; b < NUMRAD; ++b) {
      ExpectNear(sd(g, b), k.r_solad[b], "forc_solad");
      ExpectNear(si(g, b), k.r_solai[b], "forc_solai");
      EXPECT_EQ(sdpp(g, b), k.solad[b]);   // plane-parallel copies untouched
      EXPECT_EQ(sipp(g, b), k.solai[b]);
    }
    ExpectNear(lw(g), k.r_lwrad, "forc_lwrad");
    EXPECT_EQ(lwpp(g), k.lwrad);
  }
}

TEST(TopographicRadiation, CosincAndAzimuthMatchElm) {
  for (const auto &k : kCases) {
    ExpectNear(SurfaceAlbedoCosinc(k.jday, k.lat, k.lon, k.decl, k.slope, k.aspect),
               k.r_cosinc, "cosinc");
    const double z = std::acos(OrbCosz(k.jday, k.lat, k.lon, k.decl));
    ExpectNear(OrbAzimuth(k.jday, k.lat, k.lon, k.decl, z), k.r_saa, "azimuth");
  }
}

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  const int r = RUN_ALL_TESTS();
  Kokkos::finalize();
  return r;
}
