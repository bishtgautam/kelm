/// @file test_bgc_history.cpp
/// BGC history (B10): the generated masterlist (BgcHistory.inc, from ELM's
/// hist_addfld calls) is registered by kELMAllocateBgc, so
///   1. an SP run's masterlist is unchanged (no BGC name exists);
///   2. in BGC mode every field of ELM's BGC h0 (tools/bgc_h0_fields.txt) is
///      on by default, or is listed MISSING in BgcHistory.inc, or is one of
///      the fields named below that kELM does not write yet;
///   3. a field ELM registers inactive is registered inactive;
///   4. a pool or transition slice reads its own pool/transition, at the
///      right level, and a patch field is the wtcol mean (the strided
///      sources BgcHistory.cpp hands the kernels);
///   5. the crop fields (kELMHistoryRegisterCropFields) follow ELM's rules.

#include <kELM.h>

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <fstream>
#include <regex>
#include <set>
#include <sstream>
#include <string>
#include <vector>

namespace {

// ELM's BGC h0 fields kELM does not write yet, by reason. Each is a named gap,
// so a new one fails this test rather than going unnoticed.
// BGC-mode biophysics and CH4 coupling fields (not in the BGC types):
const std::set<std::string> kBgcNotYet = {
    "ALT", "ALTMAX", "ALTMAX_LASTYEAR", "FCH4", "NEM", "PCH4",
    "PSNSHA", "PSNSUN", "SOILPSI", "WF"};

std::set<std::string> ReferenceNames() {
  std::set<std::string> out;
  std::ifstream in(KELM_BGC_H0_FIELDS);
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    out.insert(line.substr(0, line.find(' ')));
  }
  return out;
}

std::set<std::string> IncNames(const std::string &macro) {
  std::set<std::string> out;
  std::ifstream in(KELM_BGC_HISTORY_INC);
  std::stringstream ss;
  ss << in.rdbuf();
  const std::string text = ss.str();
  std::regex re(macro + "\\(\"(\\w+)\"");
  for (std::sregex_iterator it(text.begin(), text.end(), re), end; it != end; ++it)
    out.insert((*it)[1].str());
  return out;
}

}  // namespace

// 2 columns / 4 patches, as test_history.cpp. Column 0: patches {0,1},
// wtcol {0.25, 0.75}; column 1: patches {2,3}, wtcol {1, 0}.
class BgcHistoryTest : public ::testing::Test {
protected:
  kELMType elm = nullptr;
  kELMErrorCode ierr;
  static constexpr int NC = 2;
  static constexpr int NP = 4;
  // ELM's CTC extents on brazil (elm_varpar).
  static constexpr int NLEVDECOMP = 10, NLEVFULL = 15, NPOOL = 8, NTRANS = 9;

  void SetUp() override {
    kELMCreate(NC, NP, 0, &elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    // History's SP diagnostics read the cell forcing (col_gridcell 0).
    kELMAllocateCells(elm, 1, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    int patch_column[NP] = {0, 0, 1, 1};
    kELMSetPatchColumn(elm, patch_column, NP, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    int col_npfts[NC] = {2, 2};
    int col_pfti[NC] = {0, 2};
    kELMSetColNpfts(elm, col_npfts, NC, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMSetColPfti(elm, col_pfti, NC, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    double wtcol[NP] = {0.25, 0.75, 1.0, 0.0};
    kELMSetWtcol(elm, wtcol, NP, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    int patch_active[NP] = {1, 1, 1, 1};
    kELMSetPatchActive(elm, patch_active, NP, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
  }
  void TearDown() override { kELMDestroy(&elm, &ierr); }

  void AllocateBgc() {
    kELMAllocateBgc(elm, NLEVDECOMP, NLEVFULL, NPOOL, NTRANS, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
  }

  // Set a registry field from f(i) over its flat row-major buffer.
  template <class F>
  void SetField(const char *name, F f, int *n1 = nullptr, int *n2 = nullptr) {
    int idx = -1;
    kELMRestartFieldFind(elm, name, &idx, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS) << name;
    char nm[128];
    int a = 0, b = 0, kind = 0;
    kELMRestartFieldInfo(elm, idx, nm, sizeof(nm), &a, &b, &kind, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    const int len = a * (b > 0 ? b : 1);
    std::vector<double> buf(len);
    for (int i = 0; i < len; ++i) buf[i] = f(i);
    kELMRestartFieldSet(elm, idx, buf.data(), len, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS) << name;
    if (n1) *n1 = a;
    if (n2) *n2 = b;
  }

  std::string LevDim(const std::string &name, int *nlev) {
    const int n = kELMHistoryActiveCount(elm, &ierr);
    for (int i = 0; i < n; ++i) {
      char buf[128];
      kELMHistoryActiveName(elm, i, buf, sizeof(buf), &ierr);
      if (name == buf) {
        *nlev = kELMHistoryActiveNlev(elm, i, &ierr);
        kELMHistoryActiveLevDim(elm, i, buf, sizeof(buf), &ierr);
        return buf;
      }
    }
    return "<inactive>";
  }
};

TEST_F(BgcHistoryTest, SpMasterlistUnchanged) {
  kELMHistoryActivateDefaults(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  const int sp = kELMHistoryActiveCount(elm, &ierr);
  // No BGC name exists without kELMAllocateBgc.
  for (const char *n : {"GPP", "TOTECOSYSC", "SOIL1C_vr", "LITR1_HR"}) {
    kELMHistoryActivate(elm, n, &ierr);
    EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT) << n;
  }
  EXPECT_EQ(kELMHistoryActiveCount(elm, &ierr), sp);
}

TEST_F(BgcHistoryTest, ElmBgcH0IsTheDefaultSet) {
  AllocateBgc();
  kELMHistoryActivateDefaults(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  std::set<std::string> active;
  const int n = kELMHistoryActiveCount(elm, &ierr);
  for (int i = 0; i < n; ++i) {
    char buf[128];
    kELMHistoryActiveName(elm, i, buf, sizeof(buf), &ierr);
    active.insert(buf);
  }
  const std::set<std::string> ref = ReferenceNames();
  ASSERT_GT(ref.size(), 390u);
  const std::set<std::string> missing = IncNames("KELM_BGC_HIST_MISSING");
  const std::set<std::string> generated_on = [&] {
    std::set<std::string> s;
    for (const auto &m : {std::string("KELM_BGC_HIST_1"), std::string("KELM_BGC_HIST_2")})
      for (const auto &x : IncNames(m)) s.insert(x);
    return s;
  }();
  std::vector<std::string> unexplained;
  int bgc_on = 0;
  for (const auto &r : ref) {
    if (active.count(r)) {
      bgc_on += generated_on.count(r) ? 1 : 0;
      continue;
    }
    if (missing.count(r) || kBgcNotYet.count(r)) continue;
    unexplained.push_back(r);
  }
  std::string list;
  for (const auto &u : unexplained) list += u + " ";
  // ELM's SP h0 fields kELM's SP history does not write either are not
  // B10's: they are listed, not asserted, so the SP gap stays visible.
  std::cout << "  reference " << ref.size() << ", BGC fields on " << bgc_on
            << ", MISSING " << missing.size() << ", not yet (BGC) " << kBgcNotYet.size()
            << "\n  not written in SP or BGC: " << list << "\n";
  EXPECT_EQ(bgc_on, 308);
  EXPECT_EQ(active.count("HTOP"), 1u);  // by hand, BgcHistory.cpp
  for (const auto &m : missing) EXPECT_EQ(active.count(m), 0u) << m;
  for (const auto &m : kBgcNotYet) EXPECT_EQ(active.count(m), 0u) << m << " is written now";
  // Every unexplained name must be an SP field: nothing BGC-generated.
  for (const auto &u : unexplained) EXPECT_EQ(generated_on.count(u), 0u) << u;
}

TEST_F(BgcHistoryTest, ElmInactiveStaysInactive) {
  AllocateBgc();
  kELMHistoryActivateDefaults(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  int nlev = 0;
  // ELM: default='inactive' (col_cs_init's *_1m, col_cf_init's *_HR_vr).
  EXPECT_EQ(LevDim("SOIL1C_1m", &nlev), "<inactive>");
  EXPECT_EQ(LevDim("LITR1_HR_vr", &nlev), "<inactive>");
  // ...and activatable by name, as kelm_hist_fincl does.
  kELMHistoryActivate(elm, "SOIL1C_1m", &ierr);
  EXPECT_EQ(ierr, KELM_SUCCESS);
}

TEST_F(BgcHistoryTest, SlicesReadTheirPoolTransitionAndLevel) {
  AllocateBgc();
  // Distinct values everywhere: (c, t) -> 100c + t; (c, j, q) -> 1000c + 10j + q.
  int a = 0, b = 0;
  SetField("bgccol:cf.decomp_cascade_hr",
           [](int i) { return 100.0 * (i / NTRANS) + (i % NTRANS); }, &a, &b);
  ASSERT_EQ(a, NC);
  ASSERT_EQ(b, NTRANS);
  SetField("bgccol:cs.base.decomp_pools_vr", [](int i) {
    const int c = i / (NLEVFULL * NPOOL), r = i % (NLEVFULL * NPOOL);
    return 1000.0 * c + 10.0 * (r / NPOOL) + (r % NPOOL);
  }, &a, &b);
  ASSERT_EQ(b, NLEVFULL * NPOOL);
  SetField("bgcpatch:cf.gpp", [](int p) { return 1.0 + p; });

  kELMHistoryActivateDefaults(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMHistoryAccumulate(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMHistoryAccumulate(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMHistoryNormalize(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);

  // CTC transitions (DecompCascadeCNMod): 0 L1S1 .. 3 S1S2, 6 S4 (to atm).
  const std::vector<std::pair<const char *, int>> hr = {
      {"LITR1_HR", 0}, {"LITR2_HR", 1}, {"LITR3_HR", 2}, {"SOIL1_HR", 3},
      {"SOIL4_HR", 6}};
  for (const auto &[name, t] : hr) {
    double v[NC];
    kELMHistoryGetField(elm, name, v, NC, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS) << name;
    for (int c = 0; c < NC; ++c) EXPECT_DOUBLE_EQ(v[c], 100.0 * c + t) << name;
  }

  // Pools (CTC): 0 LITR1 .. 3 CWD, 4 SOIL1 .. 7 SOIL4; levdcmp = nlevdecomp_full.
  for (const auto &[name, q] : std::vector<std::pair<const char *, int>>{
           {"LITR1C_vr", 0}, {"CWDC_vr", 3}, {"SOIL2C_vr", 5}, {"SOIL4C_vr", 7}}) {
    int nlev = 0;
    EXPECT_EQ(LevDim(name, &nlev), "levdcmp") << name;
    ASSERT_EQ(nlev, NLEVFULL) << name;
    std::vector<double> v(NC * NLEVFULL);
    kELMHistoryGetField(elm, name, v.data(), static_cast<int>(v.size()), &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS) << name;
    for (int l = 0; l < NLEVFULL; ++l)
      for (int c = 0; c < NC; ++c)
        EXPECT_DOUBLE_EQ(v[l * NC + c], 1000.0 * c + 10.0 * l + q) << name << " c" << c << " l" << l;
  }

  // Patch -> column by wtcol: col 0 = 0.25*1 + 0.75*2, col 1 = patch 2 (3).
  double g[NC];
  kELMHistoryGetField(elm, "GPP", g, NC, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  EXPECT_DOUBLE_EQ(g[0], 0.25 * 1.0 + 0.75 * 2.0);
  EXPECT_DOUBLE_EQ(g[1], 3.0);

  // A levgrnd CH4 profile keeps its own dimension.
  int nlev = 0;
  EXPECT_EQ(LevDim("CONC_CH4_SAT", &nlev), "levgrnd");
  EXPECT_EQ(nlev, 15);
}

// ELM counts lake, urban and glacier as 0 in most BGC fields, leaves them out
// of others, and writes the N deposition alike everywhere (bgc_h0_rules.txt).
// Column 0: half natural, half lake; column 1: all lake.
TEST_F(BgcHistoryTest, SpecialLandunitsFollowElmsRules) {
  AllocateBgc();
  kELMAllocateLakeSurface(elm, NC, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  const int lake_of[NC] = {0, 1};
  const double wn[NC] = {0.5, 0.0}, wl[NC] = {0.5, 1.0};
  kELMHistorySetLandunitWeights(elm, lake_of, wn, wl, NC, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  SetField("bgcpatch:cf.gpp", [](int p) { return 1.0 + p; });
  SetField("bgccol:cs.base.decomp_pools_vr", [](int) { return 8.0; });
  SetField("bgccol:nf.nutrient.dep_to_smin", [](int) { return 3.0; });
  SetField("bgccol:cnstate.fpi_vr", [](int) { return 0.6; });
  SetField("bgcpatch:cnstate.croot_prof",
           [](int i) { return 100.0 * (i / NLEVFULL) + (i % NLEVFULL); });
  kELMHistoryActivateDefaults(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMHistoryActivate(elm, "CROOT_PROF", &ierr);  // off by default
  ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMHistoryAccumulate(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMHistoryNormalize(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  double v[NC];
  kELMHistoryGetField(elm, "GPP", v, NC, &ierr);  // ZERO
  EXPECT_DOUBLE_EQ(v[0], 0.5 * 1.75);
  EXPECT_DOUBLE_EQ(v[1], 0.0);
  kELMHistoryGetField(elm, "NDEP_TO_SMINN", v, NC, &ierr);  // CELL
  EXPECT_DOUBLE_EQ(v[0], 3.0);
  EXPECT_DOUBLE_EQ(v[1], 3.0);
  std::vector<double> p(NC * NLEVFULL);
  kELMHistoryGetField(elm, "SOIL1C_vr", p.data(), NC * NLEVFULL, &ierr);  // ZERO
  EXPECT_DOUBLE_EQ(p[0], 4.0);
  EXPECT_DOUBLE_EQ(p[1], 0.0);
  kELMHistoryGetField(elm, "FPI_vr", p.data(), NC * NLEVFULL, &ierr);  // MISSING
  EXPECT_DOUBLE_EQ(p[0], 0.6);
  EXPECT_GT(p[1], 1.0e30);
  // A patch profile is weighted onto its column: 0.25 * j + 0.75 * (100 + j).
  kELMHistoryGetField(elm, "CROOT_PROF", p.data(), NC * NLEVFULL, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  EXPECT_DOUBLE_EQ(p[2 * NC], 0.5 * (0.25 * 2.0 + 0.75 * 102.0));
}

// ELM's crop_prog fields (crop plan C10). Column 0 is half natural, half crop
// (one crop column, two patches of cell weight 0.2 and 0.3); column 1 is
// natural. A yield is missing off crop and before the harvest; a fertilizer
// rate is 0 on natural patches.
TEST_F(BgcHistoryTest, CropFieldsFollowElmsRules) {
  const double spval = 1.0e36;
  kELMHistoryRegisterCropFields(elm, &ierr);
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT) << "crop fields need BGC";
  AllocateBgc();
  kELMAllocateCrop(elm, 1, 2, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  const int no_lake[NC] = {-1, -1};
  const double wn[NC] = {0.5, 1.0}, wl[NC] = {0.0, 0.0};
  kELMHistorySetLandunitWeights(elm, no_lake, wn, wl, NC, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  const int cptr[NC + 1] = {0, 1, 1}, cidx[1] = {0}, pptr[NC + 1] = {0, 2, 2}, pidx[2] = {0, 1};
  const double cwt[1] = {0.5}, pwt[2] = {0.2, 0.3};
  kELMHistorySetCropWeights(elm, cptr, cidx, cwt, 1, pptr, pidx, pwt, 2, NC, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMHistoryRegisterCropFields(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMHistoryRegisterCropFields(elm, &ierr);
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT) << "registered twice";
  for (const char *n : {"DMYIELD", "HARVESTDAY", "NSYNTHFERT", "FERT_TO_SMINN"}) {
    kELMHistoryActivate(elm, n, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS) << n;
  }
  SetField("crop:nf.synthfert", [](int p) { return 1.0 + p; });
  SetField("cropcolumn:fert_to_sminn", [](int) { return 4.0; });
  SetField("crop:dmyield", [=](int) { return spval; });
  SetField("crop:harvday", [](int) { return 999.0; });
  kELMHistoryAccumulate(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  // Patch 0 is harvested. ELM's maximum stays missing once a sample was, so
  // this interval has no yield; the minimum harvest day shows at once.
  SetField("crop:dmyield", [=](int p) { return p == 0 ? 6.0 : spval; });
  SetField("crop:harvday", [](int p) { return p == 0 ? 240.0 : 999.0; });
  kELMHistoryAccumulate(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMHistoryNormalize(elm, &ierr);
  double v[NC];
  kELMHistoryGetField(elm, "DMYIELD", v, NC, &ierr);
  EXPECT_DOUBLE_EQ(v[0], spval);
  EXPECT_DOUBLE_EQ(v[1], spval);
  kELMHistoryGetField(elm, "HARVESTDAY", v, NC, &ierr);
  EXPECT_DOUBLE_EQ(v[0], (0.2 * 240.0 + 0.3 * 999.0) / 0.5);
  EXPECT_DOUBLE_EQ(v[1], spval);
  kELMHistoryGetField(elm, "NSYNTHFERT", v, NC, &ierr);
  EXPECT_DOUBLE_EQ(v[0], 0.2 * 1.0 + 0.3 * 2.0);
  EXPECT_DOUBLE_EQ(v[1], 0.0);
  kELMHistoryGetField(elm, "FERT_TO_SMINN", v, NC, &ierr);
  EXPECT_DOUBLE_EQ(v[0], 0.5 * 4.0);
  EXPECT_DOUBLE_EQ(v[1], 0.0);
  // The next interval starts from the harvested state.
  kELMHistoryReset(elm, &ierr);
  kELMHistoryAccumulate(elm, &ierr);
  kELMHistoryNormalize(elm, &ierr);
  kELMHistoryGetField(elm, "DMYIELD", v, NC, &ierr);
  EXPECT_DOUBLE_EQ(v[0], 6.0);
}

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
