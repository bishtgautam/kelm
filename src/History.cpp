/// @file History.cpp
/// Minimal monthly (h0-equivalent) history output: masterlist registration,
/// activation, per-step device accumulation, and month-end
/// normalize/read-back/reset.
///
/// See plans/active/2026_08_23_elmxx_history_output_plan.md ("Design — C++
/// side") for the design this implements, including why the earlier
/// hardcoded-struct and always-fence drafts were wrong.

#include "ELMxx.h"
#include "private/ELMImpl.h"
#include "private/GetViewHelpers.h"
#include "private/HistData.h"
#include "private/Validation.h"

#include <Kokkos_Core.hpp>

#include <cstring>
#include <stdexcept>

// Complete the opaque handle type (same bridge as ELMxx.cpp / ELMxxSetters.cpp).
struct _p_ELMxx : public ELMXX::_p_ELMxx {
  using ELMXX::_p_ELMxx::_p_ELMxx;
};

namespace ELMXX {

namespace {

/// Register one masterlist entry. Internal-only (called from ELMxxCreate,
/// right after the source View already exists) — not part of the C API,
/// since *what* fields exist is a compile-time property (a new
/// RegisterHistoryField call plus a rebuild), unlike activation.
void RegisterHistoryField(_p_ELMxx &elm, const std::string &name,
                          HistLevel level, Array1DReal source,
                          const std::string &units,
                          const std::string &long_name, bool default_active,
                          AvgFlag avgflag = AvgFlag::AVG) {
  if (elm.hist.by_name.count(name) != 0) {
    throw std::logic_error("RegisterHistoryField: duplicate name " + name);
  }
  HistFieldDef f;
  f.name = name;
  f.units = units;
  f.long_name = long_name;
  f.level = level;
  f.avgflag = avgflag;
  f.default_active = default_active;
  f.source = source;
  elm.hist.by_name[name] = elm.hist.masterlist.size();
  elm.hist.masterlist.push_back(std::move(f));
}

/// PATCH_TO_COL's reduction assumes sum(wtcol) over a column's patch range
/// is 1.0 (see plan: "PATCH_TO_COL's missing-value handling, scoped down,
/// not skipped" — ELMxx's fixed-subgrid twins have no dynamic land use or
/// spval-masked patches, so this invariant should always hold; check it
/// rather than assume it, in the spirit of
/// elmxx_kokkos_check_map_invariants). Host-side, topology-only — cheap at
/// v1 field/column counts.
bool CheckWtcolInvariant(const _p_ELMxx &elm) {
  const int numCols = elm.numNaturalColumns;
  auto npfts_h = Kokkos::create_mirror_view(elm.naturalCol.col_npfts);
  auto pfti_h = Kokkos::create_mirror_view(elm.naturalCol.col_pfti);
  auto wtcol_h = Kokkos::create_mirror_view(elm.naturalPatch.wtcol);
  Kokkos::deep_copy(npfts_h, elm.naturalCol.col_npfts);
  Kokkos::deep_copy(pfti_h, elm.naturalCol.col_pfti);
  Kokkos::deep_copy(wtcol_h, elm.naturalPatch.wtcol);

  constexpr double kTol = 1.0e-6;
  for (int c = 0; c < numCols; ++c) {
    double sum = 0.0;
    const int np = npfts_h(c);
    const int p0 = pfti_h(c);
    for (int pi = 0; pi < np; ++pi) sum += wtcol_h(p0 + pi);
    if (Kokkos::abs(sum - 1.0) > kTol) return false;
  }
  return true;
}

/// Shared by ELMxxHistoryActivate and ELMxxHistoryActivateDefaults.
ELMxxErrorCode ActivateIndex(_p_ELMxx &elm, size_t idx) {
  HistFieldDef &f = elm.hist.masterlist[idx];
  if (f.active) return ELMXX_ERR_INVALID_ARGUMENT; // duplicate activation

  if (f.level == HistLevel::PATCH_TO_COL && !CheckWtcolInvariant(elm)) {
    return ELMXX_ERR_INTERNAL;
  }

  f.hbuf = Array1DReal("hist_hbuf_" + f.name, elm.numNaturalColumns);
  Kokkos::deep_copy(f.hbuf, 0.0);
  f.active = true;
  elm.hist.active.push_back(idx);
  return ELMXX_SUCCESS;
}

/// Copy a std::string into a caller-owned char buffer, always
/// NUL-terminated (truncated if it doesn't fit).
void CopyToBuffer(const std::string &s, char *buf, int buflen) {
  if (buflen <= 0) return;
  const int n = std::min<int>(buflen - 1, static_cast<int>(s.size()));
  std::memcpy(buf, s.data(), n);
  buf[n] = '\0';
}

} // namespace

/// Called once from ELMxxCreate, right after naturalCol/naturalPatch are
/// allocated. Unconditional, like ELM's hist_addfld1d calls — every
/// candidate field is registered regardless of which kernels are active
/// yet; only ELMxxHistoryActivate(Defaults) decides what actually
/// accumulates.
///
/// Tier 1's first audited-and-wired set only (plan's implementation
/// sequence, step 1) — TG, TV, H2OSNO, FSA, EFLX_LH_TOT, FSH, QOVER, QDRAI.
/// The rest of Tier 1 is an audited-but-not-yet-wired backlog; add more
/// RegisterHistoryField calls here, one at a time, each checked against its
/// actual source View the way these eight were (see the plan's "Corrections
/// from review" for what happens when that step is skipped).
void RegisterAllHistoryFields(_p_ELMxx &elm) {
  RegisterHistoryField(elm, "TG", HistLevel::COL, elm.naturalCol.t_grnd, "K",
                       "ground temperature", true);
  RegisterHistoryField(elm, "TV", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.t_veg, "K", "vegetation temperature",
                       true);
  RegisterHistoryField(elm, "H2OSNO", HistLevel::COL, elm.naturalCol.h2osno,
                       "mm", "snow water equivalent", true);
  RegisterHistoryField(elm, "FSA", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.fsa, "W/m^2",
                       "absorbed solar radiation", true);
  RegisterHistoryField(elm, "EFLX_LH_TOT", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.eflx_lh_tot, "W/m^2",
                       "total latent heat flux", true);
  // FSH: the plain getter, not the SF_-prefixed one -- see plan's "Tier 2"
  // section for why elm->soilFluxes.eflx_sh_tot would be wrong here (never
  // populated by the coupled path).
  RegisterHistoryField(elm, "FSH", HistLevel::PATCH_TO_COL,
                       elm.naturalPatch.eflx_sh_tot, "W/m^2",
                       "total sensible heat flux", true);
  RegisterHistoryField(elm, "QOVER", HistLevel::COL, elm.naturalCol.qflx_surf,
                       "mm/s", "surface runoff", true);
  RegisterHistoryField(elm, "QDRAI", HistLevel::COL, elm.naturalCol.qflx_drain,
                       "mm/s", "sub-surface drainage", true);
}

/// One call per step: N tiny device kernels, one per active field. Never
/// crosses to Fortran regardless of field count (Stage 3's
/// crossing-minimization rule). No fence here -- nothing downstream in the
/// same step reads hbuf; ELMxxHistoryNormalize fences before it does.
void HistoryAccumulate(_p_ELMxx &elm) {
  const int nacs = elm.hist.nacs;
  Array1DI4 col_npfts = elm.naturalCol.col_npfts;
  Array1DI4 col_pfti = elm.naturalCol.col_pfti;
  Array1DReal wtcol = elm.naturalPatch.wtcol;

  for (size_t idx : elm.hist.active) {
    HistFieldDef &f = elm.hist.masterlist[idx];
    Array1DReal hbuf = f.hbuf;
    Array1DReal src = f.source;
    const AvgFlag flag = f.avgflag;

    if (f.level == HistLevel::COL) {
      Kokkos::parallel_for(
          "HistoryAccumulateCol", elm.numNaturalColumns,
          KOKKOS_LAMBDA(const int c) { Combine(hbuf(c), src(c), flag, nacs); });
    } else { // PATCH_TO_COL
      Kokkos::parallel_for(
          "HistoryAccumulatePatchToCol", elm.numNaturalColumns,
          KOKKOS_LAMBDA(const int c) {
            Real acc = 0.0;
            const int np = col_npfts(c);
            const int p0 = col_pfti(c);
            for (int pi = 0; pi < np; ++pi) {
              const int p = p0 + pi;
              // wtcol(p) > 0.0 checked BEFORE the multiply: 0*NaN is NaN,
              // so this is not the same as multiplying by wtcol and relying
              // on a zero weight to exclude an inactive patch's src value.
              if (wtcol(p) > 0.0) acc += src(p) * wtcol(p);
            }
            Combine(hbuf(c), acc, flag, nacs);
          });
    }
  }
  elm.hist.nacs += 1;
}

} // namespace ELMXX

extern "C" {

void ELMxxHistoryActivateDefaults(ELMxxType elm, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputs(elm, status)) return;
  try {
    for (size_t idx = 0; idx < elm->hist.masterlist.size(); ++idx) {
      if (!elm->hist.masterlist[idx].default_active) continue;
      const ELMxxErrorCode rc = ELMXX::ActivateIndex(*elm, idx);
      if (rc != ELMXX_SUCCESS) {
        *status = rc;
        return;
      }
    }
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

void ELMxxHistoryActivate(ELMxxType elm, const char *name,
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, name, status)) return;
  try {
    const auto it = elm->hist.by_name.find(name);
    if (it == elm->hist.by_name.end()) {
      *status = ELMXX_ERR_INVALID_ARGUMENT; // unknown field name
      return;
    }
    *status = ELMXX::ActivateIndex(*elm, it->second);
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

int ELMxxHistoryActiveCount(ELMxxType elm, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputs(elm, status)) return 0;
  *status = ELMXX_SUCCESS;
  return static_cast<int>(elm->hist.active.size());
}

void ELMxxHistoryActiveName(ELMxxType elm, int i, char *buf, int buflen,
                            ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, buf, status)) return;
  if (i < 0 || i >= static_cast<int>(elm->hist.active.size())) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  ELMXX::CopyToBuffer(elm->hist.masterlist[elm->hist.active[i]].name, buf,
                      buflen);
  *status = ELMXX_SUCCESS;
}

void ELMxxHistoryActiveUnits(ELMxxType elm, int i, char *buf, int buflen,
                             ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, buf, status)) return;
  if (i < 0 || i >= static_cast<int>(elm->hist.active.size())) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  ELMXX::CopyToBuffer(elm->hist.masterlist[elm->hist.active[i]].units, buf,
                      buflen);
  *status = ELMXX_SUCCESS;
}

void ELMxxHistoryActiveLongName(ELMxxType elm, int i, char *buf, int buflen,
                                ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, buf, status)) return;
  if (i < 0 || i >= static_cast<int>(elm->hist.active.size())) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  ELMXX::CopyToBuffer(elm->hist.masterlist[elm->hist.active[i]].long_name, buf,
                      buflen);
  *status = ELMXX_SUCCESS;
}

int ELMxxHistoryActiveIsAvg(ELMxxType elm, int i, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputs(elm, status)) return 0;
  if (i < 0 || i >= static_cast<int>(elm->hist.active.size())) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return 0;
  }
  *status = ELMXX_SUCCESS;
  return elm->hist.masterlist[elm->hist.active[i]].avgflag == ELMXX::AvgFlag::AVG
             ? 1
             : 0;
}

void ELMxxHistoryAccumulate(ELMxxType elm, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputs(elm, status)) return;
  try {
    ELMXX::HistoryAccumulate(*elm);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

void ELMxxHistoryNormalize(ELMxxType elm, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputs(elm, status)) return;
  try {
    Kokkos::fence(); // last HistoryAccumulate step's kernels must be done
    const int nacs = elm->hist.nacs;
    if (nacs > 0) {
      for (size_t idx : elm->hist.active) {
        ELMXX::HistFieldDef &f = elm->hist.masterlist[idx];
        if (f.avgflag != ELMXX::AvgFlag::AVG) continue; // already the answer
        ELMXX::Array1DReal hbuf = f.hbuf;
        const ELMXX::Real inv_nacs = 1.0 / static_cast<ELMXX::Real>(nacs);
        Kokkos::parallel_for(
            "HistoryNormalize", elm->numNaturalColumns,
            KOKKOS_LAMBDA(const int c) { hbuf(c) *= inv_nacs; });
      }
      Kokkos::fence();
    }
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

void ELMxxHistoryGetField(ELMxxType elm, const char *name, double *values,
                          int length, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, name, status)) return;
  const auto it = elm->hist.by_name.find(name);
  if (it == elm->hist.by_name.end() || !elm->hist.masterlist[it->second].active) {
    *status = ELMXX_ERR_INVALID_ARGUMENT; // unknown or not-active field name
    return;
  }
  ELMXX::GetView1D(elm->hist.masterlist[it->second].hbuf, values, length,
                   status);
}

void ELMxxHistoryReset(ELMxxType elm, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputs(elm, status)) return;
  try {
    for (size_t idx : elm->hist.active) {
      Kokkos::deep_copy(elm->hist.masterlist[idx].hbuf, 0.0);
    }
    elm->hist.nacs = 0;
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

} // extern "C"
