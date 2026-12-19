/// @file BgcHistory.cpp
/// The BGC history masterlist (B10): ELM's BGC hist_addfld fields, each an
/// alias into the BGC containers, registered once kELMAllocateBgc has
/// allocated them. The list is generated (tools/gen_bgc_history.py ->
/// BgcHistory.inc) from ELM's own hist_addfld calls, mapped through the
/// container labels CNZero.inc carries; which fields are on by default is
/// read off the ELM twin's h0 (tools/bgc_h0_fields.txt).
///
/// ELM: VegetationDataType / ColumnDataType :: veg_*_init, col_*_init,
///      CNStateType :: InitHistory, CH4Mod :: InitHistory (hist_addfld*)

#include "kELM.h"
#include "main/ELMImpl.h"
#include "main/HistData.h"

#include <stdexcept>
#include <string>

struct _p_kELM : public KELM::_p_kELM {
  using KELM::_p_kELM::_p_kELM;
};

namespace KELM {

namespace {

/// A source as history reads it: first element of column 0, the column
/// stride, the level stride and the level count (0: single-level).
struct BgcHistSource {
  const Real *p;
  long s0, s1;
  int nlev;
};

// Single-level: the whole 1-D view, or slice `q` along a 2-D view's last
// extent (one pool or transition).
BgcHistSource Slice1(const Array1DReal &v, int q) {
  if (q >= 0) throw std::logic_error("BgcHistory: slice of a 1-D view");
  return {v.data(), static_cast<long>(v.stride_0()), 0, 0};
}
BgcHistSource Slice1(const Array2DReal &v, int q) {
  if (q < 0 || q >= static_cast<int>(v.extent(1)))
    throw std::logic_error("BgcHistory: 2-D view needs a slice in range");
  return {v.data() + q * v.stride_1(), static_cast<long>(v.stride_0()), 0, 0};
}

// (column, level): the whole 2-D view, or slice `q` along a 3-D view's last
// extent.
BgcHistSource Slice2(const Array2DReal &v, int q) {
  if (q >= 0) throw std::logic_error("BgcHistory: slice of a 2-D level view");
  return {v.data(), static_cast<long>(v.stride_0()), static_cast<long>(v.stride_1()),
          static_cast<int>(v.extent(1))};
}
BgcHistSource Slice2(const Array3DReal &v, int q) {
  if (q < 0 || q >= static_cast<int>(v.extent(2)))
    throw std::logic_error("BgcHistory: 3-D view needs a slice in range");
  return {v.data() + q * v.stride_2(), static_cast<long>(v.stride_0()),
          static_cast<long>(v.stride_1()), static_cast<int>(v.extent(1))};
}

/// What ELM's field holds over the lake, urban and glacier landunits
/// (tools/bgc_h0_rules.txt, read off ELM's h0): MISSING is left out of the
/// cell mean, ZERO counts as 0, LAKE_ZERO is 0 over lake and missing over
/// the others, CELL is the natural column's value everywhere.
enum class BgcSurfaceRule { MISSING, ZERO, LAKE_ZERO, CELL };

void RegisterBgcHistoryField(_p_kELM &elm, const char *name, HistLevel level,
                             const BgcHistSource &s, const char *levdim,
                             const char *units, const char *long_name,
                             AvgFlag flag, BgcSurfaceRule rule, bool default_active) {
  if (elm.hist.by_name.count(name) != 0) {
    throw std::logic_error(std::string("RegisterBgcHistoryField: duplicate name ") + name);
  }
  if (s.p == nullptr) {
    throw std::logic_error(std::string("RegisterBgcHistoryField: unallocated source for ") +
                           name);
  }
  HistFieldDef f;
  f.name = name;
  f.units = units;
  f.long_name = long_name;
  f.level = level;
  f.avgflag = flag;
  f.default_active = default_active;
  f.bgc_src = s.p;
  f.bgc_s0 = s.s0;
  f.bgc_s1 = s.s1;
  f.bgc_nlev = s.nlev;
  if (s.nlev > 0) f.levdim = levdim;
  if (rule == BgcSurfaceRule::ZERO) {
    f.lake_rule = LakeRule::ZERO;
    f.glc_rule = GlacierRule::ZERO;
    f.urban_rule = UrbanRule::ZERO;
  } else if (rule == BgcSurfaceRule::LAKE_ZERO) {
    f.lake_rule = LakeRule::ZERO;
  }
  f.cell_value = (rule == BgcSurfaceRule::CELL);
  elm.hist.by_name[name] = elm.hist.masterlist.size();
  elm.hist.masterlist.push_back(std::move(f));
}

} // namespace

/// Register the BGC fields. Called by kELMAllocateBgc, so BGC mode only:
/// an SP run's masterlist is unchanged. The host must allocate BGC before
/// kelm_hist_init activates the defaults.
void RegisterBgcHistoryFields(_p_kELM &elm) {
#define KELM_BGC_HIST_1(name, level, view, q, units, ln, flag, rule, act)            \
  RegisterBgcHistoryField(elm, name, HistLevel::level, Slice1(elm.view, q), "",      \
                          units, ln, AvgFlag::flag, BgcSurfaceRule::rule, act);
#define KELM_BGC_HIST_2(name, level, view, q, levdim, units, ln, flag, rule, act)    \
  RegisterBgcHistoryField(elm, name, HistLevel::level, Slice2(elm.view, q), levdim,  \
                          units, ln, AvgFlag::flag, BgcSurfaceRule::rule, act);
#define KELM_BGC_HIST_MISSING(name, elm_member, why)
#include "main/BgcHistory.inc"
  // BGC-mode biophysics fields, outside the BGC types (by hand).
  // ELM: CanopyStateType :: InitHistory, HTOP when use_cn (htop_patch)
  RegisterBgcHistoryField(elm, "HTOP", HistLevel::PATCH_TO_COL,
                          Slice1(elm.bgcPatch.canopy.htop, -1), "", "m", "canopy top",
                          AvgFlag::AVG, BgcSurfaceRule::ZERO, true);
#undef KELM_BGC_HIST_1
#undef KELM_BGC_HIST_2
#undef KELM_BGC_HIST_MISSING
}

} // namespace KELM
