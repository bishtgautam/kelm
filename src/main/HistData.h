/// @file HistData.h
/// Minimal history-output registry: a runtime-selectable masterlist of
/// aliased state Views (ELM's hist_addfld1d/hist_fincl split), device-side
/// accumulation, and month-end normalize/read-back.
///
/// See plans/active/2026_08_23_kelm_history_output_plan.md for the design
/// this implements ("Design — C++ side").
#ifndef KELM_HIST_DATA_H
#define KELM_HIST_DATA_H

#include "utils/DataTypes.h"

#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

#include "main/Constants.h"

namespace KELM {

/// Native subgrid level a field is accumulated at — ELM's type1d/type1d_out.
/// COL: source is already a column-level View. PATCH_TO_COL: source is a
/// patch-level View, wtcol-weighted-summed onto its column every step.
enum class HistLevel { COL, PATCH_TO_COL };

/// What a field is over the LAKE landunit, so a cell's value is ELM's
/// landunit-weighted mean (plan Stage 6.5, L5). Each rule is ELM's own: what
/// its h0 shows over a 100% lake cell (brazil_lake100 twin, 2026-10-04).
///   NATURAL_ONLY  ELM's value is missing (spval) over lake, so the lake is
///                 excluded from the cell mean: the cell is the natural value.
///   ZERO          ELM's lake value is zero (set_lake=0, or never set).
///   CONST         ELM's lake value is a constant (its cold start, never
///                 updated over lake): lake_const.
///   COL           the lake surface's own field, lakeCol.<lake_name>,
///                 resolved at accumulate time (the lake surface is allocated
///                 after registration). Fields ELM keeps on the lake patch
///                 are COL too: one patch, of weight 1, per lake column.
///   LAKE_ONLY_COL a lake-only field (ELM set_nolake=spval): the cell value
///                 IS the lake's, spval without lake.
enum class LakeRule { NATURAL_ONLY, ZERO, CONST, COL, LAKE_ONLY_COL };

/// How a history field takes the glacier landunit into the cell mean (glacier
/// plan, G5), read off ELM's own h0 over a 100% glacier cell (glc_gla100
/// twin, 2026-11-22). The same cases as LakeRule:
///   NATURAL_ONLY     spval over glacier in ELM: the glacier is left out.
///   ZERO             ELM's glacier value is zero.
///   CONST            a constant glacier value: glc_const.
///   COL              the glacier surface's own field, glacier.<glc_name>.
///   GLACIER_ONLY_COL a glacier-only field (ELM l2g_scale_type 'ice': QICE,
///                    QICE_FRZ, QICE_MELT): the cell value IS the glacier's,
///                    spval without glacier.
enum class GlacierRule { NATURAL_ONLY, ZERO, CONST, COL, GLACIER_ONLY_COL };

/// What a field is over the URBAN landunits (plan Stage 6.7, U6), so a
/// cell's value is ELM's landunit-weighted mean over natural + lake + urban.
/// The rules mirror LakeRule and are read off ELM's own h0 over a 100% urban
/// cell (brazil_urban100), not guessed.
///   UNSET         no urban value yet: the cell value is spval wherever the
///                 cell carries urban weight -- never a natural+lake mean
///                 mislabelled as the cell's (the first cut of U6).
///   NATURAL_ONLY  ELM's value is missing (spval) over urban: urban is
///                 excluded from the cell mean.
///   ZERO / CONST  ELM's urban value is zero / a constant (urban_const).
///   COL / PATCH   the urban surface's own field (<urban_name> on each of
///                 the five surface records), averaged over the landunit's
///                 columns by ELM's c2l with urban_scale (subgridAveMod
///                 create_scale_c2l); a column holding spval is skipped.
///   URBAN_ONLY_COL / URBAN_ONLY_PATCH   an urban-only field (ELM
///                 set_nourb=spval): the cell value IS the urban landunits'
///                 mean, spval without urban.
enum class UrbanRule { UNSET, NATURAL_ONLY, ZERO, CONST, COL, PATCH,
                       URBAN_ONLY_COL, URBAN_ONLY_PATCH };

/// ELM's c2l_scale_type for an urban column (subgridAveMod create_scale_c2l).
enum class UrbanScale { UNITY, URBANF, URBANS };

/// How a step's value combines into hbuf — ELM's avgflag ('A','I','X','M').
enum class AvgFlag { AVG, INST, MAX, MIN };

/// One masterlist entry: a name-keyed alias into existing persistent state,
/// plus its accumulation buffer once activated. `source` is a shallow,
/// reference-counted Kokkos::View copy (safe across memory spaces) — never
/// a fresh allocation, so registering a field costs nothing until it's
/// activated.
struct HistFieldDef {
  std::string name;
  std::string units;
  std::string long_name;
  HistLevel level = HistLevel::COL;
  AvgFlag avgflag = AvgFlag::AVG;
  bool default_active = false; // single source of truth for the namelist default
  bool active = false;
  Array1DReal source; // alias into naturalCol/naturalPatch state
  // Optional second factor. When set, the value accumulated each step is
  // source(c)*source2(c) rather than source(c) -- ELM's
  // snowdp = snow_depth * frac_sno_eff. The product has to be formed per
  // step and then averaged; averaging the two factors separately and
  // multiplying the monthly means is a different (wrong) quantity.
  // COL level only, enforced in RegisterHistoryField.
  Array1DReal source2;
  Array1DReal hbuf; // accumulator, allocated at activation time
  // Multi-level (ELM levgrnd) field: source2d is a (column, level) view and
  // hbuf2d its (column, level) accumulator; nlev is source2d's level extent,
  // set at activation. A multi-level field has no `source`/`hbuf`, takes the
  // natural column only (ELM's "vegetated landunits only"), and is spval
  // where the cell has no natural landunit -- unless its rules count another
  // landunit as 0 (BGC profiles), or it is a cell_value.
  int nlev = 0;
  Array2DReal source2d;
  // A BGC container view, possibly one pool/transition slice of it (B10):
  // a raw pointer with element strides, since a slice of a LayoutRight view
  // is strided. Set by RegisterBgcHistoryField (BgcHistory.cpp), after
  // kELMAllocateBgc; the containers outlive the masterlist.
  const Real *bgc_src = nullptr;
  long bgc_s0 = 1, bgc_s1 = 0;
  int bgc_nlev = 0;  // > 0: a (column, level) field
  Array2DReal hbuf2d;
  std::string levdim;  // the file's level dimension name, e.g. "levgrnd"
  // Lake-only multi-level field (1: t_lake, 2: lake_icefrac on levlak): the
  // cell's lake column profile, spval where the cell has no lake. Resolved
  // per accumulate call, like LakeView (the lake surface is allocated later).
  int lake2d = 0;
  // Glacier-only multi-level field (1: t_soisno, 2: h2osoi_liq, 3: h2osoi_ice
  // on levgrnd; ELM's *_ICE, set_nonice=spval): the cell's glacier column
  // profile, spval where the cell has no glacier.
  int glc2d = 0;
  // A field whose value kELM knows structurally rather than computes: zero
  // for a process it does not model and ELM reports as zero without it
  // (dynamic land use, irrigation). Every cell takes const_val; no
  // lake/urban blending.
  bool is_const = false;
  double const_val = 0.0;
  // A constant ELM holds on soil and crop only: missing over lake, urban
  // and glacier, and in a cell with neither natural nor crop weight.
  bool const_natural_only = false;
  // A cell value ELM writes on every landunit alike (the atmospheric
  // forcing): the natural column's copy in every cell, no blending.
  bool cell_value = false;
  // With fineTOP on, a cell value whose urban landunits take a different
  // value (ELM: urban patches' fsds_* come from the plane-parallel forcing):
  // that value per natural column, blended in by urban landunit weight.
  Array1DReal cell_value_urban;
  // The crop surface's twin of the natural source (crop plan C5): the same
  // field registered again with the crop containers swapped in
  // (RegisterCropHistorySources). Null where the field has no crop value
  // of its own (no natural source, or a source the swap does not change).
  Array1DReal crop_source, crop_source2;
  Array2DReal crop_source2d;
  const Real *crop_bgc_src = nullptr;
  long crop_bgc_s0 = 1, crop_bgc_s1 = 0;
  // A field only the crop surface holds (RegisterCropOnlyFields), by what
  // ELM's natural patches hold: 0 not such a field, 1 zero, 2 missing.
  int off_crop = 0;
  LakeRule lake_rule = LakeRule::NATURAL_ONLY;
  std::string lake_name;  // COL / LAKE_ONLY_COL: lakeCol field
  std::string lake_name2; // optional second factor, as source2
  double lake_const = 0.0;
  GlacierRule glc_rule = GlacierRule::NATURAL_ONLY;
  std::string glc_name;   // COL / GLACIER_ONLY_COL: glacier field
  std::string glc_name2;  // optional second factor
  double glc_const = 0.0;
  UrbanRule urban_rule = UrbanRule::UNSET;
  UrbanScale urban_scale = UrbanScale::UNITY;
  std::string urban_name;  // COL/PATCH: the urban surface records' field
  std::string urban_name2; // optional second factor, as source2
  // ELM set_nourb=0: a cell mean in which every non-urban landunit counts
  // as zero (URBAN_AC, URBAN_HEAT, WASTEHEAT, HEAT_FROM_AC).
  bool natural_zero = false;
  double urban_const = 0.0;
  // The lake and urban views above, resolved by name once and kept: the
  // name lookups on every step were 80% of the history time over lake
  // (2026-11-08). Keyed on the rule they were resolved for (-1: not yet),
  // since a field's live rule can change (urban physics turning on). Safe to
  // keep: every view they resolve to is allocated once and never resized.
  int lake_cache_rule = -1;
  Array1DReal lake_cache, lake_cache2;
  int glc_cache_rule = -1;
  Array1DReal glc_cache, glc_cache2;
  int urban_cache_rule = -1;
  Array1DReal urban_cache[5], urban_cache2[5];
};

/// One active field as the fused accumulation kernels see it: its views as
/// raw device pointers (every source is a contiguous 1D or 2D view) and its
/// rules as plain values. HistoryAccumulate builds these on the host each
/// step and launches one kernel per kind (1D, multi-level, constant) over
/// all fields, instead of one kernel per field: on a GPU the per-field
/// launches, about 150 a step, cost more than the work they carried.
/// Trivially copyable, and zeroed (padding too) before it is filled, so a
/// whole table compares by memcmp.
struct HistKernel1D {
  Real *hbuf;
  const Real *src, *src2, *lsrc, *lsrc2, *gsrc, *gsrc2, *uscale;
  const Real *usrc[5], *usrc2[5];
  const Real *cvu;  // cell_value fields: the urban landunits' value, or null
  const Real *csrc, *csrc2;  // the crop surface's twin of src/src2, or null
  long csst;                 // csrc's element stride; 0 means contiguous
  double lconst, gconst, uconst;
  int flag, rule, grule, urule;
  bool no_natural, is_product, patch_level, natural_zero, cell_value;
  int off_crop;  // HistFieldDef::off_crop
  bool lake_only, glc_only, urban_none, urban_only, urban_product, scaled;
  long sst;  // src's element stride (a BGC slice); 0 means contiguous
};
struct HistKernel2D {
  Real *hbuf;
  const Real *src, *lsrc, *gsrc;
  long hs0, hs1, ss0, ss1, ls0, ls1, gs0, gs1; // element strides (column, level)
  double cval;
  int nlev, flag;
  bool cst, lk2, have_lake, gk2, have_glc;
  bool patch_level;  // src is (patch, level): wtcol-weighted onto the column
  bool cell_value;   // the natural column's value whatever the cell holds
  // BGC profiles (bgc_h0_rules.txt): these landunits count as 0 in the mean.
  bool lake_zero, glc_zero, urb_zero;
  double off_val;    // what they hold instead of 0 (a cold-start constant)
  const Real *csrc;  // the crop surface's twin of src, or null
  long cs0, cs1;
};
struct HistKernelConst {
  Real *hbuf;
  double cval;
  int flag;
  bool nat_only;
};

/// The surface a subgrid-tape entry lives on (kELMHistSurface in kELM.h);
/// urban surface s (roof, sunlit wall, ...) is HIST_SURF_URBAN + s, indexed by
/// packed urban landunit.
enum : int { HIST_SURF_NATURAL = 0, HIST_SURF_CROP = 1, HIST_SURF_LAKE = 2,
             HIST_SURF_GLACIER = 3, HIST_SURF_URBAN = 4 };

/// One field of the subgrid tape h1: a masterlist entry accumulated on every
/// column or patch. buf and cnt are (entry, level), level 0 only for a
/// single-level field; cnt counts the entry's own samples, as ELM's nacs(k,j),
/// since an entry whose value is missing is not sampled.
struct HistSubField {
  size_t idx = 0;      // masterlist index
  bool patch = false;  // on the patch dimension, else the column one
  int nlev = 0;
  Array2DReal buf, cnt;
};

/// The subgrid tape (HistorySubgrid.cpp). ELM's columns and patches in ELM's
/// order: the surface holding each, its index there, its cell, and whether
/// ELM has it active. A patch also carries its column's index.
struct HistorySubgridData {
  bool layout_set = false;
  int ncol = 0, npatch = 0;
  Array1DI4 col_surf, col_idx, col_cell, col_active;
  Array1DI4 pch_surf, pch_idx, pch_colidx, pch_cell, pch_active;
  Array1DI4 pch_col;  // the patch's entry in the column list
  std::vector<HistSubField> fields;
};

/// Per-model history state: the masterlist and which of it is active.
struct HistoryData {
  // The fused kernels' field tables: host copies as last sent, and the
  // device copies (redeployed only when a table changes).
  std::vector<HistKernel1D> k1d_host;
  std::vector<HistKernel2D> k2d_host;
  std::vector<HistKernelConst> kc_host;
  Kokkos::View<HistKernel1D *> k1d;
  Kokkos::View<HistKernel2D *> k2d;
  Kokkos::View<HistKernelConst *> kc;

  std::vector<HistFieldDef> masterlist;
  std::unordered_map<std::string, size_t> by_name;
  std::vector<size_t> active; // masterlist indices currently accumulating
  int nacs = 0;                // steps accumulated since the last reset
  HistorySubgridData sub;      // the per-column/per-patch tape, h1
  // Per natural column (= per cell): the cell's lake column (packed, -1 for
  // none) and the two landunit weights on the cell. Unset -> natural only.
  Array1DI4 lake_of_natcol;
  Array1DReal wt_nat, wt_lake;
  // Per natural column (= per cell): the cell's glacier column (packed, -1
  // for none) and the glacier landunit's weight on the cell. Unset -> no
  // glacier in the mean (kELMHistorySetGlacierWeights).
  Array1DI4 glc_of_natcol;
  Array1DReal wt_glc;
  // Per natural column (= per cell), the cell's packed urban landunits as a
  // CSR list: urb_lun_idx(urb_lun_ptr(c) .. urb_lun_ptr(c+1)-1). Packed urban
  // landunit k owns urban columns 5k..5k+4 (roof, sunlit wall, shaded wall,
  // impervious road, pervious road), one patch each (p = c). Per landunit its
  // weight on the cell; per urban column its weight on the landunit and
  // ELM's urbanf/urbans c2l scale factors. Unset -> no urban in the mean.
  Array1DI4 urb_lun_ptr, urb_lun_idx;
  Array1DReal wt_urb_lun;
  Array1DReal urb_col_wt, urb_col_sf, urb_col_ss;
  // Per natural column (= per cell), the cell's ACTIVE crop columns and
  // patches as CSR lists (crop plan C5): crop_col_idx(crop_col_ptr(c) ..
  // crop_col_ptr(c+1)-1) are packed crop columns, crop_col_wt their weight
  // on the cell; likewise the patches. Crop is a vegetated landunit like the
  // natural one, so it joins every field's soil value. Unset -> no crop.
  Array1DI4 crop_col_ptr, crop_col_idx, crop_pch_ptr, crop_pch_idx;
  Array1DReal crop_col_wt, crop_pch_wt;

  // History-only diagnostics, recomputed each step before accumulation from
  // state kELM already holds (HistoryDiagnostics in History.cpp). ELM
  // computes each of these in its physics for history output only.
  Array1DReal dg_fsds;       // patch: incident solar, sum of the 4 bands
  Array1DReal dg_fsds_pp;    // col: the cell's plane-parallel (pre-fineTOP) incident solar
  // col: the same by band (vis direct, vis diffuse, nir direct, nir diffuse),
  // what ELM's urban patches report as FSDSVD/VI/ND/NI under fineTOP
  Array1DReal dg_fsdsvd_pp, dg_fsdsvi_pp, dg_fsdsnd_pp, dg_fsdsni_pp;
  Array1DReal dg_wind;       // col: sqrt(forc_u^2 + forc_v^2)
  Array1DReal dg_snowliq, dg_snowice, dg_h2osno_top, dg_qsnofrz;   // col
  Array1DReal dg_bc_col, dg_bc_top, dg_oc_col, dg_oc_top, dg_dst_col, dg_dst_top;
  Array1DReal dg_tsoi10, dg_sw10; // col: top-10cm soil T and liq+ice
  Array1DReal dg_tg_r;       // col: top snow/soil layer T (ELM t_grnd_r)
  // The crop surface's copies of the natural-sized diagnostics above (crop
  // plan C5), held in a second HistoryData that only its dg_ members use;
  // SwapSoilDiag exchanges the two sets around the crop pass.
  std::shared_ptr<HistoryData> crop_diag;
  // Lake columns' counterparts, sized by the lake surface on first use:
  // snow aerosol mass over the pack and in its top layer.
  Array1DReal dg_lk_bc_col, dg_lk_bc_top, dg_lk_oc_col, dg_lk_oc_top;
  // The glacier columns' counterparts of the snow diagnostics above (and
  // TSOI_10CM), sized by the glacier surface on first use.
  Array1DReal dg_glc_snowliq, dg_glc_snowice, dg_glc_h2osno_top, dg_glc_qsnofrz,
      dg_glc_bc_col, dg_glc_bc_top, dg_glc_oc_col, dg_glc_oc_top, dg_glc_dst_col,
      dg_glc_dst_top, dg_glc_tsoi10, dg_glc_tws;
  Array1DReal dg_lk_dst_col, dg_lk_dst_top;
  // Urban surfaces' counterparts, per surface s (roof, sunlit wall, shaded
  // wall, impervious road, pervious road) and urban landunit, sized on first
  // use: snow ice and liquid, top-layer snow, column snow freezing, and snow
  // aerosol mass over the pack and in its top layer.
  Array1DReal dg_u_snowice[5], dg_u_snowliq[5], dg_u_h2osno_top[5], dg_u_qsnofrz[5];
  Array1DReal dg_u_bc_col[5], dg_u_bc_top[5], dg_u_oc_col[5], dg_u_oc_top[5];
  Array1DReal dg_u_dst_col[5], dg_u_dst_top[5];
};

/// The coupler export's table: ELM's lnd2atm gridcell means, one INST value
/// per field and cell (src/main/Lnd2Atm.cpp). Field order is shared with
/// kelmLndExportMod.F90 (checked there through kELMLnd2AtmFieldCount).
namespace L2A {
enum : int {
  FIRE = 0, H2OSNO, ALBD_VIS, ALBD_NIR, ALBI_VIS, ALBI_NIR, TREF, QREF, RAM1,
  TAUX, TAUY, LH, SH, EVAP, FSA, QSUR, QSURP, QSUB, QSUBP, QGWL, QICE, COSZEN,
  FV, U10, FLXDST1, FLXDST2, FLXDST3, FLXDST4, NEE, NFIELD
};
} // namespace L2A

/// kELM-only. The export's own natural patch map (naturalCol's reaches the
/// device only at the first step; the coupler takes an export at init), its
/// output, the albedo band copies its kernel reads, and its kernel table.
struct Lnd2AtmData {
  bool mapped = false;   // patch map set (kELMLnd2AtmSetPatchMap)
  bool built = false;    // table built for the current lake/urban state
  bool lake = false, urb = false, glc = false;
  Array1DI4 col_npfts, col_pfti;
  Array1DReal wtcol;
  Array1DReal out;       // out(f*ncell + c), ncell = numNaturalColumns
  // albd vis, albd nir, albi vis, albi nir: natural patches, lake patches,
  // and each urban surface's patch (indexed by urban landunit).
  Array1DReal nat_alb[4], lake_alb[4], urb_alb[4][5];
  Array1DReal glc_alb[4];  // the glacier patches' (= columns')
  Array1DReal crop_alb[4];  // the crop patches' (crop plan C5)
  Array1DReal crop_nee;     // the crop columns' col_cf%nee
  bool crop = false;
  // Natural columns' col_cf%nee [gC/m2/s], 0 in SP and before the first BGC
  // step (Lnd2AtmCopyNee).
  Array1DReal nat_nee;
  Kokkos::View<HistKernel1D *> k1d;
  // fineTOP only: the four reflected-solar cell means the apparent albedo
  // needs (ELM: lnd2atm_vars%fsr_{vis,nir}_{d,i}_grc), and their table.
  Array1DReal fsr_out;   // fsr_out(f*ncell + c), f = vis_d, vis_i, nir_d, nir_i
  Kokkos::View<HistKernel1D *> k1d_fsr;
  bool fsr_built = false;
};

/// Combine one step's value into hbuf per avgflag — ELM's hist_update_hbuf
/// per-field switch. `nacs` is the count of steps already accumulated
/// (0 on the first step of a new interval), needed so the first MAX/MIN
/// sample isn't compared against a stale hbuf left over from the previous,
/// already-reset interval. A missing sample sets MAX and MIN to missing, as in
/// ELM: MIN recovers at the next valid sample, MAX stays missing.
KOKKOS_INLINE_FUNCTION
void Combine(Real &hbuf, Real val, AvgFlag flag, int nacs) {
  switch (flag) {
  case AvgFlag::AVG:
    hbuf += val;
    break;
  case AvgFlag::INST:
    hbuf = val;
    break;
  case AvgFlag::MAX:
    hbuf = (nacs == 0) ? val : Kokkos::max(hbuf, val);
    break;
  case AvgFlag::MIN:
    hbuf = (nacs == 0 || val == SPVAL) ? val : Kokkos::min(hbuf, val);
    break;
  }
}

struct _p_kELM;

/// The 1-D field kernel shared by history and the coupler export: each
/// field's cell value -- the natural column (or its patches summed by
/// wtcol), the lake landunit and the urban landunits, by ELM's landunit
/// weights -- combined into k.hbuf[c] by k.flag. One thread per (field,
/// cell). The patch map is a parameter because the export carries its own.
void RunHistKernel1D(_p_kELM &elm, const Kokkos::View<HistKernel1D *> &k1, int n1,
                     int nacs, const Array1DI4 &col_npfts, const Array1DI4 &col_pfti,
                     const Array1DReal &wtcol);

/// A field's kernel table entry: its views on every surface and its rules
/// (History.cpp). Shared by h0 and the subgrid tape.
HistKernel1D BuildHistKernel1D(_p_kELM &elm, HistFieldDef &f);
HistKernel2D BuildHistKernel2D(_p_kELM &elm, HistFieldDef &f);

/// A field's level count, 0 for a single-level one. Its views are allocated.
int HistFieldNlev(const HistFieldDef &f);

/// ELM's crop_prog history fields (BgcHistory.cpp), by kELMHistoryRegisterCropFields.
void RegisterCropOnlyFields(_p_kELM &elm);

/// The subgrid tape's step and reset (HistorySubgrid.cpp); called by h0's.
void HistorySubgridAccumulate(_p_kELM &elm);
void HistorySubgridReset(_p_kELM &elm);

/// TSOI_10CM and SOILWATER_10CM, natural then crop. The step calls it where
/// ELM computes them, at the end of HydrologyNoDrainage: HydrologyDrainage
/// then moves the top layers' water (excess ice, saturation), which the
/// history-time diagnostics would see. No-op before history is registered.
void HistoryTopSoil(_p_kELM &elm);

} // namespace KELM

#endif // KELM_HIST_DATA_H
