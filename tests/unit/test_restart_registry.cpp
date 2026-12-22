/// @file test_restart_registry.cpp
/// The restart field registry (Stage 6): every persistent view round-trips
/// bit-exactly through the copy-in/copy-out API, writes land in the model's
/// LIVE state, and the active history accumulators are included.
///
/// The registry's static list is generated from the container headers; that
/// it is in sync with them is a separate CTest (RestartRegistrySync), which
/// re-runs tools/gen_restart_registry.py --check.

#include "kELM.h"
#include "main/ELMImpl.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <cmath>
#include <string>
#include <vector>

namespace {

constexpr int NC = 3;
constexpr int NP = 5;

class RestartRegistryTest : public ::testing::Test {
protected:
  kELMType elm = nullptr;
  kELMErrorCode ierr = KELM_SUCCESS;

  void SetUp() override {
    kELMCreate(NC, NP, 0, &elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
  }
  void TearDown() override { kELMDestroy(&elm, &ierr); }

  int count() {
    int n = 0;
    kELMRestartFieldCount(elm, &n, &ierr);
    EXPECT_EQ(ierr, KELM_SUCCESS);
    return n;
  }
  std::string info(int i, int &n1, int &n2, int &kind) {
    char buf[256];
    kELMRestartFieldInfo(elm, i, buf, sizeof(buf), &n1, &n2, &kind, &ierr);
    EXPECT_EQ(ierr, KELM_SUCCESS);
    return buf;
  }
  std::string info(int i, int &n1, int &n2) {
    int kind;
    return info(i, n1, n2, kind);
  }
  int find(const std::string &name) {
    for (int i = 0, n = count(); i < n; ++i) {
      int n1, n2;
      if (info(i, n1, n2) == name) return i;
    }
    return -1;
  }
};

/// The generated list carries every container view (676 at the time of
/// writing); a big drop means the generator stopped finding a container.
TEST_F(RestartRegistryTest, CoversEveryContainer) {
  const int n = count();
  EXPECT_GE(n, 676);
  int natcol = 0, natpatch = 0;
  for (int i = 0; i < n; ++i) {
    int n1, n2;
    const std::string nm = info(i, n1, n2);
    natcol += nm.rfind("natcol:", 0) == 0;
    natpatch += nm.rfind("natpatch:", 0) == 0;
  }
  EXPECT_GE(natcol, 200);
  EXPECT_GE(natpatch, 150);
}

/// Every allocated field: write a field-specific integral pattern (integral
/// so integer views hold it too), read it back, compare exactly. Done field
/// by field, so two names that alias one allocation do not fail spuriously.
TEST_F(RestartRegistryTest, EveryFieldRoundTripsExactly) {
  const int n = count();
  int exercised = 0;
  for (int i = 0; i < n; ++i) {
    int n1, n2;
    const std::string nm = info(i, n1, n2);
    const int len = n1 * (n2 > 0 ? n2 : 1);
    if (len == 0) continue;
    std::vector<double> in(len), out(len, -1.0);
    for (int k = 0; k < len; ++k) in[k] = static_cast<double>((i * 7 + k * 3) % 997 + 1);
    kELMRestartFieldSet(elm, i, in.data(), len, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS) << nm;
    kELMRestartFieldGet(elm, i, out.data(), len, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS) << nm;
    for (int k = 0; k < len; ++k) ASSERT_EQ(out[k], in[k]) << nm << "[" << k << "]";
    ++exercised;
  }
  EXPECT_GT(exercised, 300) << "too few allocated fields exercised";
}

/// A Set must reach the model's live view, not a copy: read it back through
/// an independent named getter.
TEST_F(RestartRegistryTest, SetReachesLiveState) {
  const int i = find("natcol:t_grnd");
  ASSERT_GE(i, 0);
  std::vector<double> in = {271.25, 272.5, 273.75};
  kELMRestartFieldSet(elm, i, in.data(), NC, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  std::vector<double> out(NC, 0.0);
  kELMGetTGrnd(elm, out.data(), NC, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  for (int c = 0; c < NC; ++c) EXPECT_EQ(out[c], in[c]);
}

/// 2D views flatten row-major (buf[i*n2 + j]), independent of layout.
TEST_F(RestartRegistryTest, TwoDimensionalFieldShape) {
  const int i = find("natcol:thermal.t_soisno_soi");
  ASSERT_GE(i, 0);
  int n1, n2;
  info(i, n1, n2);
  EXPECT_EQ(n1, NC);
  EXPECT_GT(n2, 0);
}

/// Active history accumulators are restart state, as is the sample count.
TEST_F(RestartRegistryTest, HistoryAccumulatorsAndNacs) {
  const int before = count();
  // One column-level field is enough; ActivateDefaults would also pull in
  // fields whose sources need state a bare kELMCreate does not set up.
  kELMHistoryActivate(elm, "TG", &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  EXPECT_EQ(kELMHistoryActiveCount(elm, &ierr), 1);
  EXPECT_EQ(count(), before + 1);

  const int i = find("hist:TG");
  ASSERT_GE(i, 0);
  int n1, n2;
  info(i, n1, n2);
  EXPECT_EQ(n1, NC);
  std::vector<double> in = {1.0, 2.0, 3.0}, out(NC, 0.0);
  kELMRestartFieldSet(elm, i, in.data(), NC, &ierr);
  kELMRestartFieldGet(elm, i, out.data(), NC, &ierr);
  for (int c = 0; c < NC; ++c) EXPECT_EQ(out[c], in[c]);

  kELMHistorySetNacs(elm, 17, &ierr);
  EXPECT_EQ(kELMHistoryGetNacs(elm, &ierr), 17);
}

/// The writer maps each field to global positions by its kind, so a kind
/// that disagrees with the field's real leading extent would scramble it.
/// Every allocated natural field must be sized by its kind's count.
TEST_F(RestartRegistryTest, KindMatchesLeadingExtent) {
  int checked = 0;
  for (int i = 0, n = count(); i < n; ++i) {
    int n1, n2, kind;
    const std::string nm = info(i, n1, n2, kind);
    if (n1 == 0) continue;
    if (kind == KELM_RESTART_KIND_NATCOL) { EXPECT_EQ(n1, NC) << nm; ++checked; }
    if (kind == KELM_RESTART_KIND_NATPATCH) { EXPECT_EQ(n1, NP) << nm; ++checked; }
  }
  EXPECT_GT(checked, 300);

  int n1, n2, kind;
  info(find("natcol:t_grnd"), n1, n2, kind);
  EXPECT_EQ(kind, KELM_RESTART_KIND_NATCOL);
  info(find("natpatch:t_veg"), n1, n2, kind);
  EXPECT_EQ(kind, KELM_RESTART_KIND_NATPATCH);
  info(find("natcol:col_gridcell"), n1, n2, kind);
  EXPECT_EQ(kind, KELM_RESTART_KIND_TOPO);
  info(find("natpatch:patch_column"), n1, n2, kind);
  EXPECT_EQ(kind, KELM_RESTART_KIND_TOPO);
}

/// Restart classes: master state is STATE, statics INIT, per-step work
/// SCRATCH, TOPO views INIT; every field has one of the three.
TEST_F(RestartRegistryTest, ClassesFollowTheClassList) {
  auto cls = [&](const std::string &nm) {
    int c = 0;
    kELMRestartFieldClass(elm, find(nm), &c, &ierr);
    EXPECT_EQ(ierr, KELM_SUCCESS) << nm;
    return c;
  };
  EXPECT_EQ(cls("natcol:thermal.t_soisno_soi"), KELM_RESTART_CLASS_STATE);
  EXPECT_EQ(cls("natcol:snowsoil.h2osno"), KELM_RESTART_CLASS_STATE);
  EXPECT_EQ(cls("natpatch:t_veg"), KELM_RESTART_CLASS_STATE);
  EXPECT_EQ(cls("natcol:watsat"), KELM_RESTART_CLASS_INIT);
  EXPECT_EQ(cls("natcol:albsat_col"), KELM_RESTART_CLASS_INIT);
  EXPECT_EQ(cls("natpatch:rb1"), KELM_RESTART_CLASS_SCRATCH);
  EXPECT_EQ(cls("natcol:t_soisno_p1"), KELM_RESTART_CLASS_SCRATCH);
  EXPECT_EQ(cls("natcol:col_gridcell"), KELM_RESTART_CLASS_INIT);
  int nstate = 0;
  for (int i = 0, n = count(); i < n; ++i) {
    int c = 0;
    kELMRestartFieldClass(elm, i, &c, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    EXPECT_TRUE(c == KELM_RESTART_CLASS_STATE || c == KELM_RESTART_CLASS_INIT ||
                c == KELM_RESTART_CLASS_SCRATCH);
    nstate += c == KELM_RESTART_CLASS_STATE;
  }
  EXPECT_GE(nstate, 100);
  int c = 0;
  kELMRestartFieldClass(elm, count(), &c, &ierr);
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT);
}

TEST_F(RestartRegistryTest, RejectsBadIndexAndLength) {
  int n1, n2, kind;
  char buf[64];
  kELMRestartFieldInfo(elm, count(), buf, sizeof(buf), &n1, &n2, &kind, &ierr);
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT);
  const int i = find("natcol:t_grnd");
  double v[NC + 1] = {0};
  kELMRestartFieldGet(elm, i, v, NC + 1, &ierr);
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT);
}

/// BGC mode (BGC plan §3a, B3b). In SP mode the BGC containers are empty, so
/// SP restart files are unchanged; kELMAllocateBgc sizes them over the
/// natural patches and columns with ELM's extents, filled with SPVAL, and
/// rank-3 views travel as (n1, n2*n3).
TEST_F(RestartRegistryTest, BgcContainersEmptyUntilAllocated) {
  int nbgc = 0;
  for (int i = 0, n = count(); i < n; ++i) {
    int n1, n2;
    const std::string nm = info(i, n1, n2);
    if (nm.rfind("bgcpatch:", 0) != 0 && nm.rfind("bgccol:", 0) != 0) continue;
    ++nbgc;
    EXPECT_EQ(n1, 0) << nm << " is allocated without kELMAllocateBgc";
  }
  EXPECT_GE(nbgc, 200);
}

TEST_F(RestartRegistryTest, BgcAllocationShapesKindsAndRoundTrip) {
  // The CTC/RD configuration: nlevdecomp = nlevsoi, nlevdecomp_full = nlevgrnd.
  constexpr int NLEVD = 10, NLEVDF = 15, NPOOLS = 8, NTRANS = 9;
  kELMAllocateBgc(elm, NLEVD, NLEVDF, NPOOLS, NTRANS, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);

  auto n2_of = [&](const std::string &nm) {
    int n1, n2;
    const int i = find(nm);
    EXPECT_GE(i, 0) << nm;
    info(i, n1, n2);
    return n2;
  };
  EXPECT_EQ(n2_of("bgcpatch:ns.base.leaf"), 0);
  EXPECT_EQ(n2_of("bgcpatch:cnstate.froot_prof"), NLEVDF);
  EXPECT_EQ(n2_of("bgccol:cs.base.decomp_pools_vr"), NLEVDF * NPOOLS);
  EXPECT_EQ(n2_of("bgccol:nf.base.decomp_cascade_transfer_vr"), NLEVDF * NTRANS);
  EXPECT_EQ(n2_of("bgccol:cf.decomp_k"), NLEVDF * NTRANS);
  EXPECT_EQ(n2_of("bgccol:pf.nutrient.col_plant_demand_vr"), NLEVD);
  EXPECT_EQ(n2_of("bgccol:pf.nutrient.pmf_decomp_cascade"), NLEVD * NTRANS);
  EXPECT_EQ(n2_of("bgccol:cf.fphr"), 15);  // nlevgrnd

  int nbgc = 0;
  for (int i = 0, n = count(); i < n; ++i) {
    int n1, n2, kind;
    const std::string nm = info(i, n1, n2, kind);
    const bool patch = nm.rfind("bgcpatch:", 0) == 0;
    if (!patch && nm.rfind("bgccol:", 0) != 0) continue;
    ++nbgc;
    EXPECT_EQ(kind, patch ? KELM_RESTART_KIND_NATPATCH : KELM_RESTART_KIND_NATCOL) << nm;
    EXPECT_EQ(n1, patch ? NP : NC) << nm;
    const int len = n1 * (n2 > 0 ? n2 : 1);
    std::vector<double> out(len, 0.0);
    kELMRestartFieldGet(elm, i, out.data(), len, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS) << nm;
    // ELM integers (peaklai, frac_veg_nosno_alb, the active-layer indices,
    // soil order) start at 0, the rest at SPVAL
    const bool is_int = nm == "bgcpatch:cnstate.peaklai" || nm == "bgcpatch:canopy.frac_veg_nosno_alb" ||
                        (nm.rfind("bgccol:biophys.", 0) == 0 &&
                         (nm.find("_indx") != std::string::npos || nm == "bgccol:biophys.isoilorder"));
    for (int k = 0; k < len; ++k) ASSERT_EQ(out[k], is_int ? 0.0 : 1.0e36) << nm << " starts at its fill";
    std::vector<double> in(len);
    for (int k = 0; k < len; ++k) in[k] = static_cast<double>((i * 7 + k * 3) % 997 + 1);
    kELMRestartFieldSet(elm, i, in.data(), len, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS) << nm;
    kELMRestartFieldGet(elm, i, out.data(), len, &ierr);
    for (int k = 0; k < len; ++k) ASSERT_EQ(out[k], in[k]) << nm << "[" << k << "]";
  }
  EXPECT_GE(nbgc, 200);

  auto cls = [&](const std::string &nm) {
    int c = 0;
    kELMRestartFieldClass(elm, find(nm), &c, &ierr);
    return c;
  };
  EXPECT_EQ(cls("bgcpatch:cs.base.leaf"), KELM_RESTART_CLASS_STATE);
  EXPECT_EQ(cls("bgcpatch:pf.base.plant_alloc"), KELM_RESTART_CLASS_STATE);
  EXPECT_EQ(cls("bgcpatch:nf.base.pool_to_leaf"), KELM_RESTART_CLASS_SCRATCH);
  EXPECT_EQ(cls("bgcpatch:cnstate.leaf_prof"), KELM_RESTART_CLASS_SCRATCH);
  EXPECT_EQ(cls("bgccol:ps.base.decomp_pools_vr"), KELM_RESTART_CLASS_STATE);
  EXPECT_EQ(cls("bgccol:nf.pot_f_nit_vr"), KELM_RESTART_CLASS_STATE);
  EXPECT_EQ(cls("bgccol:nf.f_denit_vr"), KELM_RESTART_CLASS_SCRATCH);
  EXPECT_EQ(cls("bgccol:cnstate.scalaravg"), KELM_RESTART_CLASS_STATE);
}

/// B3d: a BGC-mode restart closes on a standalone round trip. Model A holds
/// distinct values in every BGC view; "writing" keeps what kelmRestMod.F90
/// writes (every allocated STATE field, by name); a fresh model B "reads"
/// it as kelmRestMod does (every allocated STATE field must be on the file
/// with the same shape). Every STATE view then matches A bit-for-bit, the
/// rest of B is untouched (SPVAL), and an SP-mode model writes no BGC field.
TEST_F(RestartRegistryTest, BgcRestartRoundTrip) {
  constexpr int NLEVD = 10, NLEVDF = 15, NPOOLS = 8, NTRANS = 9;
  struct Field {
    int n1, n2;
    std::vector<double> v;
  };
  auto is_bgc = [](const std::string &nm) {
    return nm.rfind("bgcpatch:", 0) == 0 || nm.rfind("bgccol:", 0) == 0;
  };
  auto cls_of = [&](kELMType m, int i) {
    int c = 0;
    kELMRestartFieldClass(m, i, &c, &ierr);
    EXPECT_EQ(ierr, KELM_SUCCESS);
    return c;
  };
  auto name_of = [&](kELMType m, int i, int &n1, int &n2) {
    char buf[256];
    int kind;
    kELMRestartFieldInfo(m, i, buf, sizeof(buf), &n1, &n2, &kind, &ierr);
    EXPECT_EQ(ierr, KELM_SUCCESS);
    return std::string(buf);
  };
  // The writer: every allocated STATE field of model m, by name.
  auto write = [&](kELMType m) {
    std::vector<std::pair<std::string, Field>> file;
    int n = 0;
    kELMRestartFieldCount(m, &n, &ierr);
    for (int i = 0; i < n; ++i) {
      int n1, n2;
      const std::string nm = name_of(m, i, n1, n2);
      if (n1 == 0 || cls_of(m, i) != KELM_RESTART_CLASS_STATE) continue;
      Field f{n1, n2, std::vector<double>(n1 * (n2 > 0 ? n2 : 1))};
      kELMRestartFieldGet(m, i, f.v.data(), static_cast<int>(f.v.size()), &ierr);
      EXPECT_EQ(ierr, KELM_SUCCESS) << nm;
      file.emplace_back(nm, std::move(f));
    }
    return file;
  };

  // SP mode: no BGC field reaches the file.
  for (const auto &kv : write(elm)) EXPECT_FALSE(is_bgc(kv.first)) << kv.first << " written in SP mode";

  // Model A: every BGC view, of every class, distinct and not SPVAL.
  kELMAllocateBgc(elm, NLEVD, NLEVDF, NPOOLS, NTRANS, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  const int n = count();
  for (int i = 0; i < n; ++i) {
    int n1, n2;
    const std::string nm = name_of(elm, i, n1, n2);
    if (!is_bgc(nm)) continue;
    const int len = n1 * (n2 > 0 ? n2 : 1);
    std::vector<double> in(len);
    for (int k = 0; k < len; ++k) in[k] = 1.0 + 1.0e-3 * i + 1.0e-7 * k;
    kELMRestartFieldSet(elm, i, in.data(), len, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS) << nm;
  }
  const auto file = write(elm);
  int nbgc_state = 0;
  for (const auto &kv : file) nbgc_state += is_bgc(kv.first);
  EXPECT_EQ(nbgc_state, 216) << "BGC STATE fields written (B3b: 60; B4 (d): +65; (f): +9; (g): +12; (i): +3; (h): +27; VegStructUpdate: +9; balance: +1; CH4: +22; B7a biophys: +10; btran2: +1; grain to crop: -3)";

  // Model B: fresh, BGC mode, read strictly by name.
  kELMType b = nullptr;
  kELMCreate(NC, NP, 0, &b, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMAllocateBgc(b, NLEVD, NLEVDF, NPOOLS, NTRANS, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  int nb = 0;
  kELMRestartFieldCount(b, &nb, &ierr);
  ASSERT_EQ(nb, n);
  int nread = 0;
  for (int i = 0; i < nb; ++i) {
    int n1, n2;
    const std::string nm = name_of(b, i, n1, n2);
    if (n1 == 0 || cls_of(b, i) != KELM_RESTART_CLASS_STATE) continue;
    const Field *f = nullptr;
    for (const auto &kv : file)
      if (kv.first == nm) f = &kv.second;
    ASSERT_NE(f, nullptr) << nm << " is not on the file";
    ASSERT_EQ(f->n1, n1) << nm;
    ASSERT_EQ(f->n2, n2) << nm;
    kELMRestartFieldSet(b, i, f->v.data(), static_cast<int>(f->v.size()), &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS) << nm;
    ++nread;
  }
  EXPECT_EQ(nread, static_cast<int>(file.size()));

  // Every BGC view of B: STATE equals A bit-for-bit; the rest is untouched.
  int nstate = 0, nother = 0;
  for (int i = 0; i < nb; ++i) {
    int n1, n2;
    const std::string nm = name_of(b, i, n1, n2);
    if (!is_bgc(nm)) continue;
    const int len = n1 * (n2 > 0 ? n2 : 1);
    std::vector<double> va(len), vb(len);
    kELMRestartFieldGet(elm, i, va.data(), len, &ierr);
    kELMRestartFieldGet(b, i, vb.data(), len, &ierr);
    if (cls_of(b, i) == KELM_RESTART_CLASS_STATE) {
      ++nstate;
      for (int k = 0; k < len; ++k) ASSERT_EQ(vb[k], va[k]) << nm << "[" << k << "]";
    } else {
      ++nother;
      // Not read: still at its fill (0 for the integer active-layer index and soil order)
      const bool is_int = nm == "bgccol:biophys.alt_indx" || nm == "bgccol:biophys.isoilorder";
      for (int k = 0; k < len; ++k) ASSERT_EQ(vb[k], is_int ? 0.0 : 1.0e36) << nm << "[" << k << "] was read";
    }
  }
  EXPECT_EQ(nstate, 216);
  EXPECT_GE(nother, 140);
  kELMDestroy(&b, &ierr);
}

/// btran2 is restarted from bgcPatch.biophys, and the drivers (root stress,
/// FireArea) reach it through BgcInputs: both must be one view.
TEST_F(RestartRegistryTest, BgcInputsBtran2IsTheRestartedView) {
  KELM::_p_kELM e(NC, NP);
  KELM::BgcDims d;
  d.nlevdecomp = 10;
  d.nlevdecomp_full = 15;
  d.ndecomp_pools = 8;
  d.ndecomp_cascade_transitions = 9;
  e.AllocateBgc(d);
  ASSERT_NE(e.bgcPatch.biophys.btran2.data(), nullptr);
  EXPECT_EQ(e.bgcIn.btran2.data(), e.bgcPatch.biophys.btran2.data());
}

/// h2osoi_vol is not on the restart file; after a read it must come from the
/// restored liquid and ice, not keep its cold-start value.
TEST_F(RestartRegistryTest, RebuildsH2osoiVolFromLiquidAndIce) {
  const auto fill = [&](const std::string &name, double value) {
    int n1, n2;
    const int i = find(name);
    ASSERT_GE(i, 0) << name;
    info(i, n1, n2);
    const std::vector<double> v(n1 * n2, value);
    kELMRestartFieldSet(elm, i, v.data(), static_cast<int>(v.size()), &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS) << name;
  };
  fill("natcol:h2osoi_vol", 0.15);
  fill("natcol:thermal.dz_soi", 0.1);
  fill("natcol:snowsoil.h2osoi_liq_soi", 20.0);  // 0.2 m3/m3
  fill("natcol:snowsoil.h2osoi_ice_soi", 9.17);  // 0.1 m3/m3 at 917 kg/m3
  kELMRestartRebuildH2osoiVol(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);

  int n1, n2;
  const int i = find("natcol:h2osoi_vol");
  info(i, n1, n2);
  ASSERT_EQ(n1, NC);
  std::vector<double> vol(n1 * n2, 0.0);
  kELMRestartFieldGet(elm, i, vol.data(), static_cast<int>(vol.size()), &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  for (const double x : vol) EXPECT_NEAR(x, 0.3, 1e-12);

  kELMRestartRebuildH2osoiVol(nullptr, &ierr);
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT);
}

/// Crop surface (crop plan C4): empty until kELMAllocateCrop; then every
/// crop field is sized by its kind's count (CROPCOL / CROPPATCH), carries
/// the class of its natural or BGC twin, and needs BGC first.
TEST_F(RestartRegistryTest, CropAllocationKindsAndClasses) {
  constexpr int NCC = 4, NCP = 4;
  auto crop_tag = [](const std::string &nm) {
    return nm.rfind("cropcol:", 0) == 0 || nm.rfind("croppatch:", 0) == 0 ||
           nm.rfind("cropbgcpatch:", 0) == 0 || nm.rfind("cropbgccol:", 0) == 0;
  };
  int ncrop = 0;
  for (int i = 0, n = count(); i < n; ++i) {
    int n1, n2;
    const std::string nm = info(i, n1, n2);
    if (!crop_tag(nm)) continue;
    ++ncrop;
    EXPECT_EQ(n1, 0) << nm << " is allocated without kELMAllocateCrop";
  }
  EXPECT_GE(ncrop, 1000);

  kELMAllocateCrop(elm, NCC, NCP, &ierr);  // before BGC: refused
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT);
  kELMAllocateBgc(elm, 10, 15, 8, 9, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMAllocateCrop(elm, NCC, NCP, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMAllocateCrop(elm, NCC, NCP, &ierr);  // once only
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT);

  int checked = 0;
  for (int i = 0, n = count(); i < n; ++i) {
    int n1, n2, kind;
    const std::string nm = info(i, n1, n2, kind);
    if (!crop_tag(nm) || n1 == 0) continue;
    if (kind == KELM_RESTART_KIND_CROPCOL) { EXPECT_EQ(n1, NCC) << nm; ++checked; }
    else if (kind == KELM_RESTART_KIND_CROPPATCH) { EXPECT_EQ(n1, NCP) << nm; ++checked; }
    else EXPECT_EQ(kind, KELM_RESTART_KIND_TOPO) << nm;
  }
  EXPECT_GE(checked, 900);

  auto cls = [&](const std::string &nm) {
    int c = -1;
    kELMRestartFieldClass(elm, find(nm), &c, &ierr);
    EXPECT_EQ(ierr, KELM_SUCCESS) << nm;
    return c;
  };
  for (const char *leaf : {"thermal.t_soisno_soi", "watsat", "t_soisno_p1", "col_gridcell"})
    EXPECT_EQ(cls(std::string("cropcol:") + leaf), cls(std::string("natcol:") + leaf)) << leaf;
  EXPECT_EQ(cls("croppatch:t_veg"), KELM_RESTART_CLASS_STATE);
  EXPECT_EQ(cls("cropbgcpatch:cs.base.leaf"), cls("bgcpatch:cs.base.leaf"));
  EXPECT_EQ(cls("cropbgccol:cs.base.decomp_pools_vr"), cls("bgccol:cs.base.decomp_pools_vr"));
  int n1, n2, kind;
  info(find("cropcol:col_gridcell"), n1, n2, kind);
  EXPECT_EQ(kind, KELM_RESTART_KIND_TOPO);
}

TEST_F(RestartRegistryTest, BgcAllocationRejectsBadExtents) {
  kELMAllocateBgc(elm, 15, 10, 8, 9, &ierr);  // nlevdecomp_full < nlevdecomp
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT);
  kELMAllocateBgc(elm, 10, 15, 0, 9, &ierr);
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT);
}

} // namespace

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
