/// @file test_modal_aer.cpp
/// ELM's MODAL_AER treatment of carbon in snow (kelm_modal_aer): where the
/// deposition lands, the sublimation transfer, the grain radius when a layer
/// overflows, and the BC enhancement factor. Each is checked with the switch
/// off too: off is ELM's bulk treatment and must not change.
#include "main/Constants.h"
#include "biogeophys/AerosolImpl.h"
#include "biogeophys/SnowHydrologyImpl.h"
#include "biogeophys/SnowSnicarRTImpl.h"
#include "biogeophys/SnowSnicarAgeImpl.h"
#include "kELM.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

using namespace KELM;

TEST(ModalAer, DepositionSplitMovesCarbonButKeepsTheTotal) {
  double phi, pho;
  CarbonDepositionSplit(1.0, 2.0, 4.0, /*modal_aer=*/false, phi, pho);
  EXPECT_EQ(phi, 5.0);  // ELM bulk: 1 + 3
  EXPECT_EQ(pho, 2.0);
  CarbonDepositionSplit(1.0, 2.0, 4.0, /*modal_aer=*/true, phi, pho);
  EXPECT_EQ(phi, 4.0);  // ELM MODAL_AER: 3
  EXPECT_EQ(pho, 3.0);
}

TEST(ModalAer, SublimatedFractionIsBounded) {
  EXPECT_DOUBLE_EQ(SublimatedFraction(1.0e-3, 1800.0, 1.0, 8.0), 0.2);
  EXPECT_EQ(SublimatedFraction(-1.0e-3, 1800.0, 1.0, 8.0), 0.0);  // frost
  EXPECT_EQ(SublimatedFraction(1.0, 1800.0, 1.0, 8.0), 1.0);      // capped
  EXPECT_EQ(SublimatedFraction(1.0e-3, 1800.0, 0.0, 0.0), 0.0);   // no mass
}

/// ELM's integer division: idx = r/50 below 125, 2 below 175, r/250 + 2 above.
TEST(ModalAer, EnhancementGrainIndex) {
  const int r[]   = {30, 49, 50, 99, 100, 124, 125, 174, 175, 249, 250, 499,
                     500, 1249, 1250, 1500};
  const int elm[] = {1,  1,  1,  1,  2,   2,   2,   2,   2,   2,   3,   3,
                     4,   6,    7,    8};
  for (int i = 0; i < 16; ++i)
    EXPECT_EQ(BcIntIceIndex(r[i]) + 1, elm[i]) << "radius " << r[i];
}

namespace {

/// A two-layer pack whose top layer (4 cm) overflows its 2 cm cap. Returns the
/// radius of the layer below.
double DivideRadius(bool modal, double *bc_total = nullptr) {
  SnowSoilColumnData col(1, NLEVGRND);
  Kokkos::parallel_for("seed", 1, KOKKOS_LAMBDA(const int c) {
    col.snl(c) = -2;
    col.frac_sno_eff(c) = 1.0;
    col.dz_sno(c, 1) = 0.04; col.h2osoi_ice_sno(c, 1) = 4.0;   // top
    col.dz_sno(c, 0) = 0.04; col.h2osoi_ice_sno(c, 0) = 8.0;
    col.h2osoi_liq_sno(c, 0) = 1.0;
    col.t_soisno_sno(c, 0) = 265.0; col.t_soisno_sno(c, 1) = 260.0;
    col.snw_rds(c, 1) = 60.0; col.snw_rds(c, 0) = 400.0;
    col.mss_bcphi(c, 1) = 1.0; col.mss_bcphi(c, 0) = 3.0;
  });
  Kokkos::parallel_for("divide", 1, KOKKOS_LAMBDA(const int c) {
    DivideSnowLayersColumn(c, col, modal);
  });
  Kokkos::fence();
  auto rds = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), col.snw_rds);
  auto bc  = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), col.mss_bcphi);
  if (bc_total) *bc_total = bc(0, 0) + bc(0, 1);
  return rds(0, 0);
}

/// One aerosol step on a one-layer pack; returns {bcphi, bcpho, ocphi, ocpho}.
void Deposit(bool modal, double qsub, double out[4]) {
  SnowSoilColumnData col(1, NLEVGRND);
  Kokkos::parallel_for("seed", 1, KOKKOS_LAMBDA(const int c) {
    col.snl(c) = -1;
    col.h2osoi_ice_sno(c, 0) = 8.0; col.h2osoi_liq_sno(c, 0) = 1.0;
    for (int k = 0; k < 6; ++k) col.forc_aer(c, k) = 1.0e-3 * (1 << k);
    col.qflx_sub_snow(c) = qsub;
  });
  Kokkos::parallel_for("deposit", 1, KOKKOS_LAMBDA(const int c) {
    AerosolFluxesColumn(c, col, modal, /*dtime=*/1000.0);
  });
  Kokkos::fence();
  auto a = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), col.mss_bcphi);
  auto b = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), col.mss_bcpho);
  auto d = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), col.mss_ocphi);
  auto e = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), col.mss_ocpho);
  out[0] = a(0, 0); out[1] = b(0, 0); out[2] = d(0, 0); out[3] = e(0, 0);
}

/// Grain radius after one dry step from `rds0`.
double Age(bool modal, double rds0) {
  SnowAgeTables t;
  t.allocate();
  Kokkos::deep_copy(t.tau, 10.0);
  Kokkos::deep_copy(t.kappa, 2.0);
  Kokkos::deep_copy(t.drdt0, 1.0);
  SnowAgeData d(1, 3600.0);
  d.modal_aer = modal;
  Kokkos::parallel_for("seed", 1, KOKKOS_LAMBDA(const int c) {
    d.filt_flag(c) = 1; d.snl(c) = -1; d.do_capsnow(c) = 0; d.frac_sno(c) = 1.0;
    d.h2osno(c) = 10.0; d.qflx_snow_grnd(c) = 0.0; d.qflx_snwcp_ice(c) = 0.0;
    for (int j = 0; j <= NLEVSNO; ++j) { d.dz(c, j) = 0.05; d.t_soisno(c, j) = 260.0; }
    for (int j = 0; j < NLEVSNO; ++j) {
      d.h2osoi_liq(c, j) = 0.0; d.h2osoi_ice(c, j) = 10.0;
      d.qflx_snofrz_lyr(c, j) = 0.0; d.snw_rds(c, j) = rds0;
    }
  });
  SnowAgeGrain(d, t);
  Kokkos::fence();
  auto r = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), d.snw_rds);
  return r(0, NLEVSNO - 1);
}

} // namespace

TEST(ModalAer, DivideBlendsTheGrainRadius) {
  double bc = 0.0;
  EXPECT_EQ(DivideRadius(false), 60.0);  // ELM bulk: a copy of the top layer
  // Half the top layer moves down: 2 kg at 60 um into 9 kg at 400 um.
  EXPECT_DOUBLE_EQ(DivideRadius(true, &bc), (400.0 * 9.0 + 60.0 * 2.0) / 11.0);
  EXPECT_DOUBLE_EQ(bc, 4.0);
}

TEST(ModalAer, DepositionThenSublimation) {
  double off[4], on[4], sub[4];
  Deposit(false, 4.5e-3, off);  // sublimation must do nothing when off
  EXPECT_DOUBLE_EQ(off[0], 5.0);  EXPECT_DOUBLE_EQ(off[1], 2.0);
  EXPECT_DOUBLE_EQ(off[2], 40.0); EXPECT_DOUBLE_EQ(off[3], 16.0);
  Deposit(true, 0.0, on);
  EXPECT_DOUBLE_EQ(on[0], 4.0);   EXPECT_DOUBLE_EQ(on[1], 3.0);
  EXPECT_DOUBLE_EQ(on[2], 32.0);  EXPECT_DOUBLE_EQ(on[3], 24.0);
  Deposit(true, 4.5e-3, sub);     // 4.5 of 9 kg sublimates: half moves
  EXPECT_DOUBLE_EQ(sub[0], 2.0);  EXPECT_DOUBLE_EQ(sub[1], 5.0);
  EXPECT_DOUBLE_EQ(sub[2], 16.0); EXPECT_DOUBLE_EQ(sub[3], 40.0);
}

TEST(ModalAer, AgingGuardOnlySnapsRoundOff) {
  const double fresh = SNW_RDS_MIN;
  EXPECT_EQ(Age(true, fresh + 5.0e-9) - 5.0e-9, Age(true, fresh));
  EXPECT_EQ(Age(true, fresh + 100.0), Age(false, fresh + 100.0));
}

TEST(ModalAer, EnhancementTableDefaultsToOne) {
  SnicarOptics o;
  o.allocate();
  auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), o.bcint_enh);
  for (int i = 0; i < NICE_BCINT; ++i)
    for (int b = 0; b < NUMRAD_SNW; ++b) EXPECT_EQ(h(i, b), 1.0);
}

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  const int r = RUN_ALL_TESTS();
  Kokkos::finalize();
  return r;
}
