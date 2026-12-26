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
#include "dyn_subgrid/dynSubgridDriver.h"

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

/// The fields of BgcHistory.inc's missing list that only transient land use
/// fills. ELM's DWT_CONV_CFLUX_DRIBBLED is left out: ELM never sets it.
// ELM: GridcellDataType grc_cf/nf/pf_init, ColumnDataType col_cf/nf/pf_init, VegetationDataType veg_cf/nf/pf_init, CNStateType :: InitHistory
void RegisterBgcHistoryDynPft(_p_kELM &elm) {
  const DynPftBgcPatchData &h = elm.dynPftBgcPatch;
  const DynPftBgcColumnData &d = elm.dynPftBgcColumn;
  // The gridcell's conversion flux: the natural column's, or with crop areas
  // the sum over both surfaces.
  const DynCropWork &w = elm.dynCropWork;
  const Array1DReal conv_c = w.on ? w.conv_c : elm.bgcColumn.cf.base.dwt_conv_flux;
  const Array1DReal conv_n = w.on ? w.conv_n : elm.bgcColumn.nf.base.dwt_conv_flux;
  const Array1DReal conv_p = w.on ? w.conv_p : elm.bgcColumn.pf.base.dwt_conv_flux;
#define F(name, level, view, units, ln, rule, act)                                                  \
  RegisterBgcHistoryField(elm, name, HistLevel::level, Slice1(view, -1), "", units, ln, AvgFlag::AVG, \
                          BgcSurfaceRule::rule, act)
  F("DWT_CONV_CFLUX_GRC", COL, conv_c, "gC/m^2/s",
    "conversion C flux (immediate loss to atm) (0 at all times except first timestep of year)", CELL, true);
  F("DWT_SLASH_CFLUX", COL, d.c.dwt_slash_flux, "gC/m^2/s", "slash C flux to litter and CWD due to land use",
    ZERO, true);
  F("DWT_CONV_NFLUX_GRC", COL, conv_n, "gN/m^2/s",
    "conversion C flux (immediate loss to atm) (0 at all times except first timestep of year)", CELL, true);
  F("DWT_SLASH_NFLUX", COL, d.n.dwt_slash_flux, "gN/m^2/s", "slash N flux to litter and CWD due to land use",
    ZERO, true);
  F("DWT_CONV_PFLUX_GRC", COL, conv_p, "gP/m^2/s",
    "conversion C flux (immediate loss to atm) (0 at all times except first timestep of year)", CELL, true);
  F("DWT_SLASH_PFLUX", COL, d.p.dwt_slash_flux, "gP/m^2/s", "slash P flux to litter and CWD due to land use",
    ZERO, true);
  F("WOOD_HARVESTC", PATCH_TO_COL, h.wood_harvestc, "gC/m^2/s", "wood harvest carbon (to product pools)", ZERO,
    true);
  F("WOOD_HARVESTN", PATCH_TO_COL, h.wood_harvestn, "gN/m^2/s", "wood harvest N (to product pools)", ZERO,
    true);
  F("WOOD_HARVESTP", PATCH_TO_COL, h.wood_harvestp, "gP/m^2/s", "wood harvest P (to product pools)", ZERO,
    false);
  F("LFC2", COL, d.lfc2, "per sec", "conversion area fraction of BET and BDT that burned", ZERO, true);
#undef F
  if (!w.on) return;
  // Crop's own values. ELM's "wood" harvest of a crop patch is its crop harvest
  // (veg_cf_summary, iscft); there are no trees to deforest, so LFC2 is 0.
  auto twin = [&](const char *name, const Array1DReal &v) {
    HistFieldDef &f = elm.hist.masterlist[elm.hist.by_name.at(name)];
    f.crop_bgc_src = v.data();
    f.crop_bgc_s0 = static_cast<long>(v.stride_0());
  };
  twin("DWT_SLASH_CFLUX", w.bgcColumn.c.dwt_slash_flux);
  twin("DWT_SLASH_NFLUX", w.bgcColumn.n.dwt_slash_flux);
  twin("DWT_SLASH_PFLUX", w.bgcColumn.p.dwt_slash_flux);
  twin("WOOD_HARVESTC", elm.crop.cf.base.hrv_crop_to_prod1);
  twin("WOOD_HARVESTN", elm.crop.nf.base.hrv_crop_to_prod1);
  twin("WOOD_HARVESTP", elm.crop.pf.base.hrv_crop_to_prod1);
  twin("LFC2", w.bgcColumn.lfc2);
}

namespace {

/// What ELM's crop fields hold off the crop landunit, read off ELM's cold
/// start (InitCold and SetValues of each type). ZERO: 0 on every other
/// landunit. SOIL_ZERO: 0 on natural patches, missing on the special
/// landunits. CROP_ONLY: missing everywhere but on crop.
enum class CropOnlyRule { ZERO, SOIL_ZERO, CROP_ONLY };

void RegisterCropOnlyField(_p_kELM &elm, const char *name, HistLevel level,
                           const Array1DReal &v, const char *units,
                           const char *long_name, CropOnlyRule rule,
                           bool default_active, AvgFlag flag = AvgFlag::AVG) {
  HistFieldDef f;
  f.name = name;
  f.units = units;
  f.long_name = long_name;
  f.level = level;
  f.avgflag = flag;
  f.default_active = default_active;
  if (v.data() != nullptr) {   // null on a rank without a crop cell
    f.crop_bgc_src = v.data();
    f.crop_bgc_s0 = static_cast<long>(v.stride_0());
  }
  f.off_crop = (rule == CropOnlyRule::CROP_ONLY) ? 2 : 1;
  if (rule == CropOnlyRule::ZERO) {
    f.lake_rule = LakeRule::ZERO;
    f.glc_rule = GlacierRule::ZERO;
    f.urban_rule = UrbanRule::ZERO;
  }
  elm.hist.by_name[name] = elm.hist.masterlist.size();
  elm.hist.masterlist.push_back(std::move(f));
}

} // namespace

/// The fields ELM adds under crop_prog, and the ones only a crop patch gives
/// a value (crop plan C10). Their members live in the crop containers, so
/// the host asks for them in a crop run (kELMHistoryRegisterCropFields), on
/// every rank: the file is written collectively, so the field list may not
/// depend on whether the rank owns a crop cell. Units, flags, long names and
/// defaults are ELM's.
void RegisterCropOnlyFields(_p_kELM &elm) {
  // ELM zeroes these over the lake, urban and glacier columns only under
  // use_crop; without crop they stay missing there (tools/bgc_h0_rules.txt).
  // ELM: ColumnDataType :: col_cf_setvalues, col_nf_setvalues (if (use_crop))
  for (const char *n : {"SOMC_FIRE", "PRODUCT_CLOSS", "SR", "LITFIRE", "SOMFIRE", "TOTFIRE",
                        "NEP", "NBP", "CWDC_LOSS", "SOMC_ERO", "SOMC_DEP", "SOMC_YLD",
                        "F_NIT_vr", "F_DENIT_vr"}) {
    const auto it = elm.hist.by_name.find(n);
    if (it == elm.hist.by_name.end()) continue;
    HistFieldDef &f = elm.hist.masterlist[it->second];
    f.lake_rule = LakeRule::ZERO;
    f.glc_rule = GlacierRule::ZERO;
    f.urban_rule = UrbanRule::ZERO;
  }
  const CropPatchData &cp = elm.crop;
  const CropColumnData &cc = elm.cropColumn;
  const HistLevel P = HistLevel::PATCH_TO_COL, C = HistLevel::COL;
  const CropOnlyRule Z = CropOnlyRule::ZERO, S = CropOnlyRule::SOIL_ZERO,
                     X = CropOnlyRule::CROP_ONLY;
  // ELM: VegetationDataType :: veg_cs_init, veg_ns_init, veg_ps_init
  RegisterCropOnlyField(elm, "GRAINC", P, cp.cs.base.grain, "gC/m^2", "grain C", Z, false);
  RegisterCropOnlyField(elm, "GRAINN", P, cp.ns.base.grain, "gN/m^2", "grain N", Z, false);
  RegisterCropOnlyField(elm, "GRAINP", P, cp.ps.base.grain, "gP/m^2", "grain P", Z, false);
  RegisterCropOnlyField(elm, "CROPSEEDC_DEFICIT", P, cp.cs.base.cropseed_deficit, "gC/m^2",
                        "C used for crop seed that needs to be repaid", Z, true);
  RegisterCropOnlyField(elm, "CROPSEEDN_DEFICIT", P, cp.ns.base.cropseed_deficit, "gN/m^2",
                        "N used for crop seed that needs to be repaid", Z, true);
  RegisterCropOnlyField(elm, "CROPSEEDP_DEFICIT", P, cp.ps.base.cropseed_deficit, "gP/m^2",
                        "P used for crop seed that needs to be repaid", Z, true);
  // ELM: VegetationDataType :: veg_nf_init, veg_pf_init
  RegisterCropOnlyField(elm, "NSYNTHFERT", P, cp.nf.synthfert, "gN/m^2/s",
                        "Synthetic fertilizer N added", Z, true);
  RegisterCropOnlyField(elm, "NMANURE", P, cp.nf.manure, "gN/m^2/s",
                        "Manure added according to the ELM default", Z, true);
  RegisterCropOnlyField(elm, "NFERTILIZATION", P, cp.nf.nfertilization, "gN/m^2/s",
                        "Total fertilizer N added", Z, true);
  RegisterCropOnlyField(elm, "SOYFIXN", P, cp.nf.soyfixn, "gN/m^2/s", "soybean fixation", Z,
                        true);
  RegisterCropOnlyField(elm, "FERT_COUNTER", P, cp.nf.fert_counter, "seconds",
                        "time left to fertilize", S, true);
  RegisterCropOnlyField(elm, "FERT_P", P, cp.pf.fert_p, "gP/m^2/s", "fertilizer P added", Z,
                        true);
  // ELM: ColumnDataType :: col_nf_init, col_pf_init
  RegisterCropOnlyField(elm, "FERT_TO_SMINN", C, cc.fert_to_sminn, "gN/m^2/s",
                        "fertilizer to soil mineral N", Z, true);
  RegisterCropOnlyField(elm, "SOYFIXN_TO_SMINN", C, cc.soyfixn_to_sminn, "gN/m^2/s",
                        "Soybean fixation to soil mineral N", Z, true);
  RegisterCropOnlyField(elm, "FERT_TO_LABILEP", C, cc.fert_p_to_sminp, "gP/m^2/s",
                        "fertilizer to soil mineral P", Z, true);
  // ELM: CropType :: InitHistory
  RegisterCropOnlyField(elm, "CRPYLD", P, cp.crpyld, "bu/acre", "Crop yield (bu/acre)", X, true,
                        AvgFlag::MAX);
  RegisterCropOnlyField(elm, "DMYIELD", P, cp.dmyield, "t/ha", "Crop yield (t/ha)", X, true,
                        AvgFlag::MAX);
  RegisterCropOnlyField(elm, "PLANTMONTH", P, cp.plantmonth, "1", "Month of planting", X, true,
                        AvgFlag::MAX);
  RegisterCropOnlyField(elm, "PLANTDAY", P, cp.plantday, "doy", "Date of planting", X, true,
                        AvgFlag::MIN);
  RegisterCropOnlyField(elm, "HARVESTDAY", P, cp.harvday, "doy", "Date of harvest", X, true,
                        AvgFlag::MIN);
  // ELM: VegetationDataType :: veg_pf_init, FERT_P_COUNTER. ELM never changes
  // fert_p_counter from its 0: the fertilizer clock is fert_counter for P too.
  HistFieldDef f;
  f.name = "FERT_P_COUNTER";
  f.units = "seconds";
  f.long_name = "time left to fertilize";
  f.level = P;
  f.default_active = f.is_const = f.const_natural_only = true;
  elm.hist.by_name[f.name] = elm.hist.masterlist.size();
  elm.hist.masterlist.push_back(f);
}

} // namespace KELM
