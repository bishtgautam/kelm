/// @file HistorySubgrid.cpp
/// The subgrid history tape, h1: the same masterlist fields as h0, one value
/// per column or per patch instead of a cell mean. ELM's second tape with
/// hist_dov2xy = .false. (histFileMod.F90, the "do not map to gridcell"
/// branch of hist_update_hbuf_field_1d/2d).
///
/// The host hands over ELM's column and patch lists, every landunit and every
/// zero-weight entry included, each entry naming the kELM surface that holds
/// it. A field's value on an entry is what its h0 rules (LakeRule,
/// GlacierRule, UrbanRule, the crop source) say that surface holds, read
/// from the same kernel tables h0 uses. Physics-agnostic: SP, BGC and crop
/// fields all come through here.
///
/// As ELM: an inactive entry and a missing value are not sampled, each entry
/// counts its own samples, and one with none is written as spval.
#include "kELM.h"
#include "main/ELMImpl.h"
#include "main/HistData.h"
#include "main/UrbanSurface.h"
#include "utils/Timers.h"
#include "utils/Validation.h"

#include <cstring>
#include <string>
#include <vector>

/// The opaque handle's definition, as in every C API file.
struct _p_kELM : public KELM::_p_kELM {
  using KELM::_p_kELM::_p_kELM;
};

namespace KELM {
namespace {

/// kELM-only. Fields ELM keeps on the patch that kELM registers at HistLevel::COL,
/// because only one-patch columns (lake, urban) hold a value.
bool PatchFieldOnColumn(const std::string &n) {
  return n == "EFLX_GRND_LAKE" || n == "FSH_U" || n == "FIRA_U" || n == "TSA_U" ||
         n == "WASTEHEAT" || n == "HEAT_FROM_AC";
}

/// kELM-only. Fields ELM averages over the vegetated landunits alone
/// (l2g_scale_type='veg') although its urban columns hold a value too: h0's
/// rules rightly leave that value out, h1 shows it. The integrated snowfall is
/// on every snow-bearing urban surface (0 on the walls); the water-table
/// fields are on the pervious road, the one urban column with soil hydrology,
/// and hold their cold start on a lake. INT_SNOW stays missing on a lake, where
/// kELM does not carry it.
void AddUrbanValues(_p_kELM &e, const std::string &n, HistKernel1D &k) {
  const bool snow = (n == "INT_SNOW");
  const bool runoff = (n == "FSAT" || n == "FCOV");
  const bool table = (n == "ZWT" || n == "ZWT_PERCH" || n == "FROST_TABLE" || n == "WA" ||
                      n == "QCHARGE");
  if (!snow && !runoff && !table) return;
  // ELM's cold start on a lake: zwt 0, wa_col = 5000 mm (SoilHydrologyType).
  if (n == "ZWT") k.rule = static_cast<int>(LakeRule::ZERO);
  if (n == "WA") {
    k.rule = static_cast<int>(LakeRule::CONST);
    k.lconst = 5000.0;
  }
  if (e.numUrbanLandunits == 0 || !e.urbanPhysicsOn) return;
  k.urule = static_cast<int>(UrbanRule::COL);
  k.urban_product = false;
  for (int s = 0; s < 5; ++s) k.usrc[s] = nullptr;
  if (snow) {
    for (int s = 0; s < 5; ++s) k.usrc[s] = MakeUrbanSurfaceRef(e, s).snowsoil.int_snow.data();
    return;
  }
  const UrbanSurfaceRef r = MakeUrbanSurfaceRef(e, 4);
  k.usrc[4] = (n == "FSAT")        ? r.water.fsat.data()
            : (n == "FCOV")        ? r.water.fcov.data()
            : (n == "ZWT")         ? r.soil.zwt.data()
            : (n == "ZWT_PERCH")   ? r.soil.zwt_perched.data()
            : (n == "FROST_TABLE") ? r.soil.frost_table.data()
            : (n == "WA")          ? r.soil.wa.data()
                                   : r.soil.qcharge.data();
}

struct Entries {
  Array1DI4 surf, idx, colidx, cell, active;
};

/// One value on natural (0) or crop (1) entry e, single level.
KOKKOS_INLINE_FUNCTION
Real SoilValue(const HistKernel1D &k, bool patch, bool crop, int i, int ic) {
  if (k.lake_only || k.glc_only || k.urban_only) return SPVAL;
  if (k.natural_zero) return 0.0;
  const Real *src = crop ? k.csrc : k.src;
  const Real *src2 = crop ? k.csrc2 : k.src2;
  // A crop-only field on a natural entry: ELM's 0, or missing.
  if (src == nullptr) return (!crop && k.off_crop == 1) ? 0.0 : SPVAL;
  const long raw = crop ? k.csst : k.sst;
  const long st = (raw > 0) ? raw : 1;
  const int j = (patch && k.patch_level) ? i : ic;
  const Real v = src[j * st];
  if (v == SPVAL || src2 == nullptr) return v;
  return v * src2[j];
}

void Accumulate1D(const HistKernel1D &k, const HistSubField &f, const Entries &e,
                  int n, const Array1DI4 &col_npfts, const Array1DI4 &col_pfti,
                  const Array1DReal &wtcol) {
  const bool patch = f.patch;
  const Array2DReal buf = f.buf, cnt = f.cnt;
  const Entries en = e;
  Kokkos::parallel_for("HistorySubgrid1D", n, KOKKOS_LAMBDA(const int i) {
    if (en.active(i) == 0) return;
    const int s = en.surf(i), j = en.idx(i);
    Real v = SPVAL;
    if (k.cell_value) {
      const int c = en.cell(i);
      if (s >= HIST_SURF_URBAN && k.cvu != nullptr) {
        v = k.cvu[c];
      } else if (k.patch_level) {
        const long st = (k.sst > 0) ? k.sst : 1;
        v = 0.0;
        for (int p = col_pfti(c); p < col_pfti(c) + col_npfts(c); ++p)
          if (wtcol(p) > 0.0) v += k.src[p * st] * wtcol(p);
      } else {
        v = k.src[c * ((k.sst > 0) ? k.sst : 1)];
        if (k.is_product) v *= k.src2[c];
      }
    } else if (s == HIST_SURF_NATURAL || s == HIST_SURF_CROP) {
      v = SoilValue(k, patch, s == HIST_SURF_CROP, j, en.colidx(i));
    } else if (s == HIST_SURF_LAKE) {
      const LakeRule r = static_cast<LakeRule>(k.rule);
      if (r == LakeRule::ZERO) v = 0.0;
      else if (r == LakeRule::CONST) v = k.lconst;
      else if (r != LakeRule::NATURAL_ONLY && k.lsrc != nullptr) {
        v = k.lsrc[j];
        if (v != SPVAL && k.lsrc2 != nullptr) v *= k.lsrc2[j];
      }
    } else if (s == HIST_SURF_GLACIER) {
      const GlacierRule r = static_cast<GlacierRule>(k.grule);
      if (r == GlacierRule::ZERO) v = 0.0;
      else if (r == GlacierRule::CONST) v = k.gconst;
      else if (r != GlacierRule::NATURAL_ONLY && k.gsrc != nullptr) {
        v = k.gsrc[j];
        if (v != SPVAL && k.gsrc2 != nullptr) v *= k.gsrc2[j];
      }
    } else {
      const UrbanRule r = static_cast<UrbanRule>(k.urule);
      const int u = s - HIST_SURF_URBAN;
      if (r == UrbanRule::ZERO) v = 0.0;
      else if (r == UrbanRule::CONST) v = k.uconst;
      else if (r != UrbanRule::UNSET && r != UrbanRule::NATURAL_ONLY && k.usrc[u] != nullptr) {
        v = k.usrc[u][j];
        if (v != SPVAL && k.urban_product) v *= k.usrc2[u][j];
      }
    }
    const int seen = (cnt(i, 0) > 0.0) ? 1 : 0;
    // An average skips a missing sample. For MAX and MIN it counts when it is
    // the interval's first: a maximum then stays missing, as ELM's does.
    if (v == SPVAL && (seen == 1 || k.flag == static_cast<int>(AvgFlag::AVG))) return;
    Combine(buf(i, 0), v, static_cast<AvgFlag>(k.flag), seen);
    cnt(i, 0) = (k.flag == static_cast<int>(AvgFlag::AVG)) ? cnt(i, 0) + 1.0 : 1.0;
  });
}

void Accumulate2D(const HistKernel2D &k, const HistSubField &f, const Entries &e, int n,
                  const Array1DI4 &col_npfts, const Array1DI4 &col_pfti,
                  const Array1DReal &wtcol) {
  const bool patch = f.patch;
  const Array2DReal buf = f.buf, cnt = f.cnt;
  const Entries en = e;
  Kokkos::parallel_for("HistorySubgrid2D", static_cast<long>(n) * f.nlev,
                       KOKKOS_LAMBDA(const long q) {
    const int nlev = static_cast<int>(buf.extent(1));
    const int i = static_cast<int>(q / nlev), l = static_cast<int>(q % nlev);
    if (en.active(i) == 0) return;
    const int s = en.surf(i), j = en.idx(i);
    Real v = SPVAL;
    if (k.cst) {
      v = k.cval;
    } else if (k.lk2) {
      if (s == HIST_SURF_LAKE && k.have_lake) v = k.lsrc[j * k.ls0 + l * k.ls1];
    } else if (k.gk2) {
      if (s == HIST_SURF_GLACIER && k.have_glc) v = k.gsrc[j * k.gs0 + l * k.gs1];
    } else if (k.cell_value) {
      const int c = en.cell(i);
      if (k.patch_level) {
        v = 0.0;
        for (int p = col_pfti(c); p < col_pfti(c) + col_npfts(c); ++p)
          if (wtcol(p) > 0.0) v += k.src[p * k.ss0 + l * k.ss1] * wtcol(p);
      } else {
        v = k.src[c * k.ss0 + l * k.ss1];
      }
    } else if (s == HIST_SURF_NATURAL) {
      const int m = (patch && k.patch_level) ? j : en.colidx(i);
      v = k.src[m * k.ss0 + l * k.ss1];
    } else if (s == HIST_SURF_CROP) {
      const int m = (patch && k.patch_level) ? j : en.colidx(i);
      if (k.csrc != nullptr) v = k.csrc[m * k.cs0 + l * k.cs1];
    } else if ((s == HIST_SURF_LAKE && k.lake_zero) || (s == HIST_SURF_GLACIER && k.glc_zero) ||
               (s >= HIST_SURF_URBAN && k.urb_zero)) {
      v = k.off_val;
    }
    const int seen = (cnt(i, l) > 0.0) ? 1 : 0;
    // An average skips a missing sample. For MAX and MIN it counts when it is
    // the interval's first: a maximum then stays missing, as ELM's does.
    if (v == SPVAL && (seen == 1 || k.flag == static_cast<int>(AvgFlag::AVG))) return;
    Combine(buf(i, l), v, static_cast<AvgFlag>(k.flag), seen);
    cnt(i, l) = (k.flag == static_cast<int>(AvgFlag::AVG)) ? cnt(i, l) + 1.0 : 1.0;
  });
}

void AccumulateConst(const HistFieldDef &d, const HistSubField &f, const Entries &e, int n) {
  const Array2DReal buf = f.buf, cnt = f.cnt;
  const Entries en = e;
  const Real val = d.const_val;
  const bool nat_only = d.const_natural_only;
  const AvgFlag flag = d.avgflag;
  Kokkos::parallel_for("HistorySubgridConst", n, KOKKOS_LAMBDA(const int i) {
    if (en.active(i) == 0) return;
    if (nat_only && en.surf(i) != HIST_SURF_NATURAL && en.surf(i) != HIST_SURF_CROP) return;
    Combine(buf(i, 0), val, flag, (cnt(i, 0) > 0.0) ? 1 : 0);
    cnt(i, 0) = (flag == AvgFlag::AVG) ? cnt(i, 0) + 1.0 : 1.0;
  });
}

Array1DI4 ToDevice(const char *name, const std::vector<int> &a) {
  Array1DI4 v(std::string(name), a.empty() ? 1 : a.size());
  auto m = Kokkos::create_mirror_view(v);
  for (size_t i = 0; i < a.size(); ++i) m(i) = a[i];
  Kokkos::deep_copy(v, m);
  return v;
}

/// The number of entries surface s holds, or -1 for an unknown surface.
int SurfaceSize(const _p_kELM &e, int s, bool patch) {
  switch (s) {
  case HIST_SURF_NATURAL: return patch ? e.numNaturalPatches : e.numNaturalColumns;
  case HIST_SURF_CROP: return patch ? e.numCropPatches : e.numCropColumns;
  case HIST_SURF_LAKE: return e.numLakeColumns;
  case HIST_SURF_GLACIER: return e.numGlacierColumns;
  default:
    return (s >= HIST_SURF_URBAN && s < HIST_SURF_URBAN + 5) ? e.numUrbanLandunits : -1;
  }
}

} // namespace

void HistorySubgridAccumulate(_p_kELM &elm) {
  HistorySubgridData &h = elm.hist.sub;
  if (h.fields.empty()) return;
  KELM_TIMER("kELM::History::Subgrid", 2);
  const Entries col{h.col_surf, h.col_idx, h.col_idx, h.col_cell, h.col_active};
  const Entries pch{h.pch_surf, h.pch_idx, h.pch_colidx, h.pch_cell, h.pch_active};
  const Array1DI4 np = elm.naturalCol.col_npfts, p0 = elm.naturalCol.col_pfti;
  const Array1DReal wt = elm.naturalPatch.wtcol;
  for (const HistSubField &f : h.fields) {
    HistFieldDef &d = elm.hist.masterlist[f.idx];
    const Entries &e = f.patch ? pch : col;
    const int n = f.patch ? h.npatch : h.ncol;
    if (n == 0) continue;
    if (f.nlev > 0) Accumulate2D(BuildHistKernel2D(elm, d), f, e, n, np, p0, wt);
    else if (d.is_const) AccumulateConst(d, f, e, n);
    else {
      HistKernel1D k = BuildHistKernel1D(elm, d);
      AddUrbanValues(elm, d.name, k);
      Accumulate1D(k, f, e, n, np, p0, wt);
    }
  }
}

void HistorySubgridReset(_p_kELM &elm) {
  for (const HistSubField &f : elm.hist.sub.fields) {
    Kokkos::deep_copy(f.buf, 0.0);
    Kokkos::deep_copy(f.cnt, 0.0);
  }
}

} // namespace KELM

extern "C" {

void kELMHistorySubgridSetLayout(kELMType elm, int ncol, const int *col_surf,
                                 const int *col_idx, const int *col_cell,
                                 const int *col_active, int npatch, const int *pch_surf,
                                 const int *pch_idx, const int *pch_col,
                                 const int *pch_active, kELMErrorCode *status) {
  if (!KELM::ValidateInputs(elm, status)) return;
  *status = KELM_ERR_INVALID_ARGUMENT;
  if (ncol < 0 || npatch < 0) return;
  if (ncol > 0 && (!col_surf || !col_idx || !col_cell || !col_active)) return;
  if (npatch > 0 && (!pch_surf || !pch_idx || !pch_col || !pch_active)) return;
  if (!elm->hist.sub.fields.empty()) return;  // the layout comes before the fields
  for (int c = 0; c < ncol; ++c)
    if (col_idx[c] < 0 || col_idx[c] >= KELM::SurfaceSize(*elm, col_surf[c], false) ||
        col_cell[c] < 0 || col_cell[c] >= elm->numNaturalColumns) return;
  for (int p = 0; p < npatch; ++p)
    if (pch_idx[p] < 0 || pch_idx[p] >= KELM::SurfaceSize(*elm, pch_surf[p], true) ||
        pch_col[p] < 0 || pch_col[p] >= ncol || pch_surf[p] != col_surf[pch_col[p]]) return;
  try {
    auto &h = elm->hist.sub;
    auto vec = [](const int *a, int n) { return std::vector<int>(a, a + n); };
    std::vector<int> pci(npatch), pce(npatch);
    for (int p = 0; p < npatch; ++p) {
      pci[p] = col_idx[pch_col[p]];
      pce[p] = col_cell[pch_col[p]];
    }
    h.ncol = ncol;
    h.npatch = npatch;
    h.col_surf = KELM::ToDevice("hist1_col_surf", vec(col_surf, ncol));
    h.col_idx = KELM::ToDevice("hist1_col_idx", vec(col_idx, ncol));
    h.col_cell = KELM::ToDevice("hist1_col_cell", vec(col_cell, ncol));
    h.col_active = KELM::ToDevice("hist1_col_active", vec(col_active, ncol));
    h.pch_surf = KELM::ToDevice("hist1_pch_surf", vec(pch_surf, npatch));
    h.pch_idx = KELM::ToDevice("hist1_pch_idx", vec(pch_idx, npatch));
    h.pch_active = KELM::ToDevice("hist1_pch_active", vec(pch_active, npatch));
    h.pch_col = KELM::ToDevice("hist1_pch_col", vec(pch_col, npatch));
    h.pch_colidx = KELM::ToDevice("hist1_pch_colidx", pci);
    h.pch_cell = KELM::ToDevice("hist1_pch_cell", pce);
    h.layout_set = true;
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMHistorySubgridActivate(kELMType elm, const char *name, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, name, status)) return;
  try {
    auto &h = elm->hist.sub;
    const auto it = elm->hist.by_name.find(name);
    *status = KELM_ERR_INVALID_ARGUMENT;
    if (!h.layout_set || it == elm->hist.by_name.end()) return;
    for (const auto &g : h.fields)
      if (g.idx == it->second) return;  // named twice
    KELM::HistFieldDef &d = elm->hist.masterlist[it->second];
    d.nlev = KELM::HistFieldNlev(d);    // the kernel tables read it, h0-active or not
    KELM::HistSubField f;
    f.idx = it->second;
    f.nlev = d.nlev;
    f.patch = (d.level == KELM::HistLevel::PATCH_TO_COL && !d.cell_value) ||
              KELM::PatchFieldOnColumn(d.name);
    const int n = f.patch ? h.npatch : h.ncol, nl = f.nlev > 0 ? f.nlev : 1;
    f.buf = KELM::Array2DReal("hist1_buf_" + d.name, n, nl);
    f.cnt = KELM::Array2DReal("hist1_cnt_" + d.name, n, nl);
    h.fields.push_back(f);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

int kELMHistorySubgridCount(kELMType elm, kELMErrorCode *status) {
  if (!KELM::ValidateInputs(elm, status)) return 0;
  *status = KELM_SUCCESS;
  return static_cast<int>(elm->hist.sub.fields.size());
}

void kELMHistorySubgridInfo(kELMType elm, int i, char *name, int name_len, char *units,
                            int units_len, char *long_name, int long_name_len,
                            char *levdim, int levdim_len, int *is_patch, int *nlev,
                            int *avgflag, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, name, status)) return;
  if (i < 0 || i >= static_cast<int>(elm->hist.sub.fields.size()) || !units || !long_name ||
      !levdim || !is_patch || !nlev || !avgflag) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  const auto &f = elm->hist.sub.fields[i];
  const auto &d = elm->hist.masterlist[f.idx];
  auto put = [](const std::string &s, char *buf, int len) {
    if (len <= 0) return;
    std::strncpy(buf, s.c_str(), len - 1);
    buf[len - 1] = '\0';
  };
  put(d.name, name, name_len);
  put(d.units, units, units_len);
  put(d.long_name, long_name, long_name_len);
  put(f.nlev > 0 ? d.levdim : std::string(), levdim, levdim_len);
  *is_patch = f.patch ? 1 : 0;
  *nlev = f.nlev;
  *avgflag = static_cast<int>(d.avgflag);
  *status = KELM_SUCCESS;
}

void kELMHistorySubgridGet(kELMType elm, int i, double *values, int length,
                           kELMErrorCode *status) {
  if (!KELM::ValidateInputs(elm, status)) return;
  *status = KELM_ERR_INVALID_ARGUMENT;
  if (i < 0 || i >= static_cast<int>(elm->hist.sub.fields.size())) return;
  const auto &f = elm->hist.sub.fields[i];
  const int n = static_cast<int>(f.buf.extent(0)), nl = static_cast<int>(f.buf.extent(1));
  if (length != n * nl || (length > 0 && values == nullptr)) return;
  try {
    Kokkos::fence();
    auto b = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), f.buf);
    auto c = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), f.cnt);
    const bool avg = elm->hist.masterlist[f.idx].avgflag == KELM::AvgFlag::AVG;
    for (int l = 0; l < nl; ++l)
      for (int e = 0; e < n; ++e)
        values[l * n + e] = !(c(e, l) > 0.0) ? KELM::SPVAL : avg ? b(e, l) / c(e, l) : b(e, l);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

} // extern "C"
