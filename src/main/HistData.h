/// @file HistData.h
/// Minimal history-output registry: a runtime-selectable masterlist of
/// aliased state Views (ELM's hist_addfld1d/hist_fincl split), device-side
/// accumulation, and month-end normalize/read-back.
///
/// See plans/active/2026_08_23_elmxx_history_output_plan.md for the design
/// this implements ("Design — C++ side").
#ifndef ELMXX_HIST_DATA_H
#define ELMXX_HIST_DATA_H

#include "utils/DataTypes.h"

#include <string>
#include <unordered_map>
#include <vector>

namespace ELMXX {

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
///   COL / PATCH   the lake surface's own field, lakeCol.<lake_name> /
///                 lakePatch.<lake_name>, resolved at accumulate time (the
///                 lake surface is allocated after registration).
///   LAKE_ONLY_COL / LAKE_ONLY_PATCH   a lake-only field (ELM set_nolake=
///                 spval): the cell value IS the lake's, spval without lake.
enum class LakeRule { NATURAL_ONLY, ZERO, CONST, COL, PATCH,
                      LAKE_ONLY_COL, LAKE_ONLY_PATCH };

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
  LakeRule lake_rule = LakeRule::NATURAL_ONLY;
  std::string lake_name;  // COL/PATCH: lakeCol/lakePatch field
  std::string lake_name2; // optional second factor, as source2
  double lake_const = 0.0;
};

/// Per-model history state: the masterlist and which of it is active.
struct HistoryData {
  std::vector<HistFieldDef> masterlist;
  std::unordered_map<std::string, size_t> by_name;
  std::vector<size_t> active; // masterlist indices currently accumulating
  int nacs = 0;                // steps accumulated since the last reset
  // Per natural column (= per cell): the cell's lake column (packed, -1 for
  // none) and the two landunit weights on the cell. Unset -> natural only.
  Array1DI4 lake_of_natcol;
  Array1DReal wt_nat, wt_lake;
};

/// Combine one step's value into hbuf per avgflag — ELM's hist_update_hbuf
/// per-field switch. `nacs` is the count of steps already accumulated
/// (0 on the first step of a new interval), needed so the first MAX/MIN
/// sample isn't compared against a stale hbuf left over from the previous,
/// already-reset interval.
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
    hbuf = (nacs == 0) ? val : Kokkos::min(hbuf, val);
    break;
  }
}

} // namespace ELMXX

#endif // ELMXX_HIST_DATA_H
