/// @file test_surface_albedo_top.cpp
/// TOP sub-grid topographic solar radiation (ELM: use_top_solar_rad).
///
/// Three properties, no binary needed:
///  1. AlbedoTopFactors reproduces ELM's Albedo_TOP_Adjustment regression.
///     The reference values come from a line-for-line Fortran transcription
///     of ELM's factor code (gfortran -O0), run on these exact inputs: two
///     Sierra Nevada and two Himalaya/Tibet cells of the top4 twins, a
///     clamped f_dir = -1, a southern-hemisphere afternoon, and the three
///     cases ELM skips (|lat| >= 60 deg, a flat cell, night).
///  2. The adjustment conserves energy: albedo + absorbed + transmitted into
///     the ground still sums to one, including the albedo-floor branch.
///  3. All-zero factors are an exact identity, so a run with TOP off is
///     bit-for-bit the run without the code.
#include "main/Constants.h"
#include "biogeophys/SurfaceAlbedoImpl.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <cmath>

using namespace KELM;

namespace {

struct TopCase {
  double cosz, lat, lon, decl, jday, stdev, sky, tc, sc, ss;  // inputs
  double f_dir, f_rdir, f_dif, f_rdif;                         // ELM reference
  bool active;
};

// Inputs and ELM's outputs (17 significant digits).
const TopCase kCases[] = {
  {0.80, 0.6414, -2.0638, 0.30, 172.75, 978.0, 0.997, 0.013, 0.030, 0.007,
   1.85946818050392038E-02, 2.40409999999998281E-03, 1.57561553789432787E-04, 2.48989999999999845E-03, true},
  {0.35, 0.6414, -2.0638, 0.30, 172.20, 978.0, 0.997, 0.013, 0.030, 0.007,
   -7.34964462987358208E-02, 2.55653333333334199E-03, -7.51893792496094449E-03, 2.52966666666666140E-03, true},
  {0.05, 0.4756, 1.5490, -0.40, 1.30, 1149.0, 0.996, 0.022, -0.032, -0.047,
   6.97999054886249581E-01, 4.45760000000000600E-03, -7.18676181271860059E-04, 3.96900000000000031E-03, true},
  {0.62, 0.4756, 1.5490, -0.40, 1.30, 1149.0, 0.996, 0.022, -0.032, -0.047,
   6.75614070029116331E-02, 3.76761333333333094E-03, 6.52819386675469217E-04, 3.91968000000000351E-03, true},
  {0.97, 0.5454, 1.5402, 0.10, 80.25, 320.0, 0.999, 0.005, 0.001, -0.007,
   2.80761494491062386E-04, 1.92325317040000377E-03, -1.68988657725784161E-03, 1.86654114160000493E-03, true},
  {0.999, 0.1, 4.0, 0.10, 200.95, 500.0, 0.95, 0.08, -0.2, 0.15,
   -4.02544876291731791E-04, 1.36849884156666716E-02, -1.48935964258367026E-01, 1.37581060543333390E-02, true},
  {0.20, 0.1, 4.0, 0.10, 200.55, 500.0, 0.95, 0.08, -0.2, 0.15,
   -1.00000000000000000E+00, 5.81900000000000125E-03, -2.17206211481475009E-01, 6.64899999999998825E-03, true},
  {0.50, 1.10, 0.3, 0.20, 100.50, 800.0, 0.99, 0.02, 0.05, 0.05, 0, 0, 0, 0, false},  // |lat| >= 60 deg
  {0.50, 0.50, 0.3, 0.20, 100.50, 0.0, 0.99, 0.02, 0.05, 0.05, 0, 0, 0, 0, false},    // flat
  {-0.10, 0.50, 0.3, 0.20, 100.50, 800.0, 0.99, 0.02, 0.05, 0.05, 0, 0, 0, 0, false}, // night
  {0.12, -0.70, 6.1, -0.35, 330.10, 2500.0, 0.90, 0.12, 0.30, -0.25,
   4.60354202153738623E-01, -1.25613333333333662E-03, -3.96210984289955104E-01, 5.58946666666666672E-03, true},
};

// Agreement to a few ulps of each factor's own magnitude: the Fortran and
// C++ evaluate the same expressions, but contraction to FMA may differ.
void ExpectNear(double got, double want) {
  EXPECT_NEAR(got, want, 1e-13 * std::fmax(1.0, std::fabs(want))) << "want " << want;
}

} // namespace

TEST(SurfaceAlbedoTop, FactorsMatchElm) {
  for (const auto &k : kCases) {
    AlbedoTopFactorSet f;
    const bool on = AlbedoTopFactors(k.cosz, k.lat, k.lon, k.decl, k.jday, k.stdev,
                                     k.sky, k.tc, k.sc, k.ss, f);
    EXPECT_EQ(on, k.active) << "cosz " << k.cosz << " lat " << k.lat;
    ExpectNear(f.f_dir, k.f_dir);
    ExpectNear(f.f_rdir, k.f_rdir);
    ExpectNear(f.f_dif, k.f_dif);
    ExpectNear(f.f_rdif, k.f_rdif);
  }
}

TEST(SurfaceAlbedoTop, AdjustmentConservesEnergy) {
  // A canopy-like split: albedo + absorbed + (1 - ground albedo) x transmitted
  // = 1, with an arbitrary partition. ELM rescales absorbed and transmitted by
  // the same factor fp that moves the albedo; the sum must stay one, whether
  // or not the albedo hits its zero floor.
  const double albg = 0.17;
  const double fx[]  = {0.0, 0.05, -0.08, 0.7, -1.0, 2.5};
  const double frx[] = {0.0, 0.003, 0.004, -0.002, 0.01, 0.0};
  for (double alb0 : {0.02, 0.09, 0.35, 0.8}) {
    for (int i = 0; i < 6; ++i) {
      const double ftdd0 = 0.4, ftid0 = 0.1;
      const double fab0 = 1.0 - alb0 - (1.0 - albg) * (ftdd0 + ftid0);
      double alb = alb0;
      const double fp = AlbedoTopAdjust(fx[i], frx[i], alb);
      EXPECT_GE(alb, 0.0);
      const double sum = alb + fab0 * fp + (1.0 - albg) * (ftdd0 + ftid0) * fp;
      EXPECT_NEAR(sum, 1.0, 1e-14) << "alb0 " << alb0 << " f_x " << fx[i];
    }
  }
}

TEST(SurfaceAlbedoTop, ZeroFactorsAreIdentity) {
  for (double alb0 : {0.0, 0.031, 0.25, 0.9999}) {
    double alb = alb0;
    const double fp = AlbedoTopAdjust(0.0, 0.0, alb);
    EXPECT_EQ(fp, 1.0);
    EXPECT_EQ(alb, alb0);
  }
}

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  const int r = RUN_ALL_TESTS();
  Kokkos::finalize();
  return r;
}
