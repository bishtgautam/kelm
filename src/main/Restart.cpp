/// @file Restart.cpp
/// Restart field registry: every piece of persistent state, by name, with a
/// copy-in/copy-out C API the Fortran restart writer iterates generically.
///
/// The static part of the list -- every device view in the state containers
/// -- is generated from their headers by tools/gen_restart_registry.py into
/// RestartRegistry.inc, and a CTest fails if the two drift. The active
/// history accumulators are appended at query time, so a mid-month restart
/// reproduces that month's h0.
///
/// Only STATE views go to the restart file (2026-11-25). Writing every view
/// (the Stage 6 design) made the region05 restart 211 GB, most of it
/// per-step scratch and statics re-read at init. Each view carries its class
/// from tools/restart_classes.txt; the Fortran writer and reader skip INIT
/// and SCRATCH views. kELMRestartPoisonScratch is the check on that list.
///
/// Every accessor resolves the view through the model at CALL time, never a
/// stored handle: some containers (shared, lakeState, lakeCol) are
/// reallocated after kELMCreate, and a captured View would keep pointing at
/// the old allocation.
///
/// Data crosses as a flat host double buffer in row-major order
/// (buf[i*n2 + j] = v(i, j)), independent of the views' memory layout.
/// Integers cross as doubles, which is exact for I4.

#include "kELM.h"
#include "main/ELMImpl.h"
#include "dyn_subgrid/dynSubgridDriver.h"
#include "utils/Validation.h"

#include <Kokkos_Core.hpp>

#include <cfenv>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fnmatch.h>
#include <functional>
#include <limits>
#include <unistd.h>
#include <string>
#include <type_traits>
#include <vector>

// The opaque C handle's concrete type, as every translation unit spells it
// (kELM.cpp, History.cpp).
struct _p_kELM : public KELM::_p_kELM {
  using KELM::_p_kELM::_p_kELM;
};

namespace {

using KELM::Real;

struct RestartField {
  std::string name;
  int kind = KELM_RESTART_KIND_TOPO; // kELMRestartKind: what the leading index runs over
  int cls = KELM_RESTART_CLASS_STATE; // kELMRestartClass: whether it is restarted
  // n1, n2 (n2 = 0 for rank 1; extent(1)*extent(2) for rank 3, the BGC
  // decomposition views); both 0 when the view is not allocated.
  std::function<void(_p_kELM &, int &, int &)> extents;
  std::function<void(_p_kELM &, double *)> get;
  std::function<void(_p_kELM &, const double *)> set;
  std::function<bool(_p_kELM &)> poison;   // SNaN-fill; false if not real/allocated
  // The view's data and strides, for DynCropKeepInactive.
  std::function<KELM::RestartRawField(_p_kELM &)> raw;
  // Elements still holding the poison bits, and the total (testing aid).
  std::function<long(_p_kELM &, long &)> untouched;
};

template <class V> void Extents(const V &v, int &n1, int &n2) {
  if (v.data() == nullptr || v.size() == 0) { n1 = 0; n2 = 0; return; }
  n1 = static_cast<int>(v.extent(0));
  if constexpr (V::rank == 1) n2 = 0;
  else if constexpr (V::rank == 2) n2 = static_cast<int>(v.extent(1));
  else n2 = static_cast<int>(v.extent(1) * v.extent(2));
}

template <class V> KELM::RestartRawField Raw(const V &v) {
  using T = typename V::non_const_value_type;
  static_assert(std::is_same_v<T, Real> || std::is_same_v<T, int>, "restart views hold Real or int");
  KELM::RestartRawField f{};
  Extents(v, f.n1, f.n2);
  f.n2 = f.n3 = 1;
  if constexpr (std::is_same_v<T, Real>) f.r = v.data();
  else f.i = v.data();
  f.s0 = static_cast<long>(v.stride(0));
  if constexpr (V::rank >= 2) { f.n2 = static_cast<int>(v.extent(1)); f.s1 = static_cast<long>(v.stride(1)); }
  if constexpr (V::rank >= 3) { f.n3 = static_cast<int>(v.extent(2)); f.s2 = static_cast<long>(v.stride(2)); }
  return f;
}

template <class V> void CopyOut(const V &v, double *buf) {
  if (v.data() == nullptr || v.size() == 0) return;
  auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), v);
  if constexpr (V::rank == 1) {
    for (size_t i = 0; i < h.extent(0); ++i) buf[i] = static_cast<double>(h(i));
  } else if constexpr (V::rank == 2) {
    const size_t n2 = h.extent(1);
    for (size_t i = 0; i < h.extent(0); ++i)
      for (size_t j = 0; j < n2; ++j) buf[i * n2 + j] = static_cast<double>(h(i, j));
  } else {
    // Rank 3 flattens row-major over the last two indices: (i, j*n3 + k).
    const size_t n2 = h.extent(1), n3 = h.extent(2);
    for (size_t i = 0; i < h.extent(0); ++i)
      for (size_t j = 0; j < n2; ++j)
        for (size_t k = 0; k < n3; ++k)
          buf[(i * n2 + j) * n3 + k] = static_cast<double>(h(i, j, k));
  }
}

template <class V> void CopyIn(const V &v, const double *buf) {
  if (v.data() == nullptr || v.size() == 0) return;
  using T = typename V::non_const_value_type;
  auto h = Kokkos::create_mirror_view(Kokkos::HostSpace(), v);
  if constexpr (V::rank == 1) {
    for (size_t i = 0; i < h.extent(0); ++i) h(i) = static_cast<T>(buf[i]);
  } else if constexpr (V::rank == 2) {
    const size_t n2 = h.extent(1);
    for (size_t i = 0; i < h.extent(0); ++i)
      for (size_t j = 0; j < n2; ++j) h(i, j) = static_cast<T>(buf[i * n2 + j]);
  } else {
    const size_t n2 = h.extent(1), n3 = h.extent(2);
    for (size_t i = 0; i < h.extent(0); ++i)
      for (size_t j = 0; j < n2; ++j)
        for (size_t k = 0; k < n3; ++k)
          h(i, j, k) = static_cast<T>(buf[(i * n2 + j) * n3 + k]);
  }
  Kokkos::deep_copy(v, h);
}

/// One field from an accessor `f(elm) -> View&`.
/// Fill a real view with signaling NaN; integer views are left alone (a bad
/// index would corrupt memory rather than show up).
template <class V> bool Poison(const V &v) {
  using T = typename V::non_const_value_type;
  if constexpr (!std::is_floating_point_v<T>) {
    return false;
  } else {
    if (v.data() == nullptr || v.size() == 0) return false;
    auto h = Kokkos::create_mirror_view(Kokkos::HostSpace(), v);
    const T snan = std::numeric_limits<T>::signaling_NaN();
    T *d = h.data();
    for (size_t i = 0; i < h.span(); ++i) std::memcpy(&d[i], &snan, sizeof(T));
    Kokkos::deep_copy(v, h);
    return true;
  }
}
/// Count elements of a real view still holding the exact SNaN bits Poison
/// wrote: nothing has stored to them since.
template <class V> long Untouched(const V &v, long &total) {
  using T = typename V::non_const_value_type;
  total = 0;
  if constexpr (!std::is_floating_point_v<T>) {
    return 0;
  } else {
    if (v.data() == nullptr || v.size() == 0) return 0;
    auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), v);
    const T snan = std::numeric_limits<T>::signaling_NaN();
    const T *d = h.data();
    long n = 0;
    for (size_t i = 0; i < h.span(); ++i)
      if (std::memcmp(&d[i], &snan, sizeof(T)) == 0) ++n;
    total = static_cast<long>(h.span());
    return n;
  }
}
template <class F> RestartField Make(const char *name, int kind, int cls, F f) {
  using V = std::decay_t<decltype(f(std::declval<_p_kELM &>()))>;
  static_assert(V::rank >= 1 && V::rank <= 3,
                "restart registry handles rank-1 to rank-3 views only "
                "(rank 3 is written as (n1, n2*n3))");
  RestartField r;
  r.name = name;
  r.kind = kind;
  r.cls = cls;
  r.poison = [f](_p_kELM &e) { return Poison(f(e)); };
  r.untouched = [f](_p_kELM &e, long &t) { return Untouched(f(e), t); };
  r.extents = [f](_p_kELM &e, int &n1, int &n2) { Extents(f(e), n1, n2); };
  r.raw = [f](_p_kELM &e) { return Raw(f(e)); };
  r.get = [f](_p_kELM &e, double *buf) { CopyOut(f(e), buf); };
  r.set = [f](_p_kELM &e, const double *buf) { CopyIn(f(e), buf); };
  return r;
}

const std::vector<RestartField> &StaticFields() {
  static const std::vector<RestartField> fields = [] {
    std::vector<RestartField> v;
#define KELM_RESTART_FIELD(NAME, PATH, KIND, CLASS)                           \
  v.push_back(Make(NAME, KELM_RESTART_KIND_##KIND, KELM_RESTART_CLASS_##CLASS, \
                   [](_p_kELM &e) -> auto & { return e.PATH; }));
#include "RestartRegistry.inc"
#undef KELM_RESTART_FIELD
    return v;
  }();
  return fields;
}

/// KELM_RESTART_STATE_EXTRA: comma-separated fnmatch patterns of views to
/// treat as STATE whatever their class. A testing aid for narrowing the class
/// list without a rebuild; production runs leave it unset.
bool ExtraState(const std::string &name) {
  static const std::vector<std::string> pats = [] {
    std::vector<std::string> v;
    const char *env = std::getenv("KELM_RESTART_STATE_EXTRA");
    if (env == nullptr) return v;
    std::string s(env), item;
    for (char ch : s + ",") {
      if (ch == ',') { if (!item.empty()) v.push_back(item); item.clear(); }
      else if (ch != ' ') item += ch;
    }
    return v;
  }();
  for (const auto &p : pats)
    if (fnmatch(p.c_str(), name.c_str(), 0) == 0) return true;
  return false;
}
int ClassOf(const RestartField &f) {
  if (f.cls != KELM_RESTART_CLASS_STATE && f.kind != KELM_RESTART_KIND_TOPO &&
      ExtraState(f.name))
    return KELM_RESTART_CLASS_STATE;
  return f.cls;
}

/// Name of the Kokkos kernel running now, for the poison test's FPE trap.
/// Written by the Kokkos Tools begin callbacks; read by the signal handler.
char g_kernel[160] = "(none)";
void RecordKernel(const char *name, const uint32_t, uint64_t *) {
  std::strncpy(g_kernel, name, sizeof(g_kernel) - 1);
  g_kernel[sizeof(g_kernel) - 1] = '\0';
}
void OnFpe(int) {
  const char pre[] = "kELM restart poison: floating-point trap in kernel ";
  (void)!write(2, pre, sizeof(pre) - 1);
  (void)!write(2, g_kernel, std::strlen(g_kernel));
  (void)!write(2, "\n", 1);
  std::_Exit(86);
}

/// The full list for this model right now is the static containers, then one
/// "hist:<NAME>" accumulator per active history field, in activation order,
/// then the subgrid tape's "hist1:<NAME>" sums and "hist1_n:<NAME>" counts.
/// Field indices run over that list; it is never materialized (a copy of the
/// static part per call made every lookup O(registry), and the per-step
/// urban trace makes hundreds of lookups a step).
int FieldCount(_p_kELM &elm) {
  return static_cast<int>(StaticFields().size() + elm.hist.active.size() +
                          2 * elm.hist.sub.fields.size());
}

/// Subgrid-tape field h/2's sum (h even) or sample count (h odd).
RestartField HistSubgridField(_p_kELM &elm, size_t h) {
  const size_t k = h / 2;
  const bool count = (h % 2) == 1;
  const KELM::HistSubField &f = elm.hist.sub.fields[k];
  RestartField r;
  r.name = (count ? "hist1_n:" : "hist1:") + elm.hist.masterlist[f.idx].name;
  r.kind = f.patch ? KELM_RESTART_KIND_SUBPATCH : KELM_RESTART_KIND_SUBCOL;
  auto view = [k, count](_p_kELM &e) {
    return count ? e.hist.sub.fields[k].cnt : e.hist.sub.fields[k].buf;
  };
  r.extents = [view](_p_kELM &e, int &n1, int &n2) { Extents(view(e), n1, n2); };
  r.get = [view](_p_kELM &e, double *buf) { CopyOut(view(e), buf); };
  r.set = [view](_p_kELM &e, const double *buf) { CopyIn(view(e), buf); };
  return r;
}

/// The h-th active history accumulator as a registry field.
RestartField HistField(_p_kELM &elm, size_t h) {
  const size_t k = elm.hist.active[h];
  RestartField r;
  r.name = "hist:" + elm.hist.masterlist[k].name;
  r.kind = KELM_RESTART_KIND_CELL;
  // A multi-level accumulator is the rank-2 (cell, level) hbuf2d.
  if (elm.hist.masterlist[k].nlev > 0) {
    r.extents = [k](_p_kELM &e, int &n1, int &n2) {
      Extents(e.hist.masterlist[k].hbuf2d, n1, n2);
    };
    r.get = [k](_p_kELM &e, double *buf) { CopyOut(e.hist.masterlist[k].hbuf2d, buf); };
    r.set = [k](_p_kELM &e, const double *buf) { CopyIn(e.hist.masterlist[k].hbuf2d, buf); };
    return r;
  }
  r.extents = [k](_p_kELM &e, int &n1, int &n2) {
    Extents(e.hist.masterlist[k].hbuf, n1, n2);
  };
  r.get = [k](_p_kELM &e, double *buf) { CopyOut(e.hist.masterlist[k].hbuf, buf); };
  r.set = [k](_p_kELM &e, const double *buf) { CopyIn(e.hist.masterlist[k].hbuf, buf); };
  return r;
}

/// Field i, or nullptr when out of range. A history accumulator is built into
/// `scratch`; a static field is returned in place.
const RestartField *FieldAt(_p_kELM &elm, int i, RestartField &scratch) {
  const auto &st = StaticFields();
  const int ns = static_cast<int>(st.size());
  if (i >= 0 && i < ns) return &st[i];
  const int h = i - ns;
  if (h >= 0 && h < static_cast<int>(elm.hist.active.size())) {
    scratch = HistField(elm, static_cast<size_t>(h));
    return &scratch;
  }
  const int h1 = h - static_cast<int>(elm.hist.active.size());
  if (h1 >= 0 && h1 < static_cast<int>(2 * elm.hist.sub.fields.size())) {
    scratch = HistSubgridField(elm, static_cast<size_t>(h1));
    return &scratch;
  }
  return nullptr;
}

} // namespace

namespace KELM {
/// One soil surface's volumetric soil water, from its liquid and ice.
// ELM: ColumnDataType :: col_ws_restart (flag == 'read', volumetric soil water)
void RebuildH2osoiVol(const NaturalColumnData &col, int nc) {
  if (nc <= 0) return;
  const auto liq = col.snowsoil.h2osoi_liq_soi;
  const auto ice = col.snowsoil.h2osoi_ice_soi;
  const auto dz = col.thermal.dz_soi;
  const auto vol = col.h2osoi_vol;
  const int nl = static_cast<int>(Kokkos::min(vol.extent(1), dz.extent(1)));
  Kokkos::parallel_for(
      "RestartRebuildH2osoiVol", nc, KOKKOS_LAMBDA(const int c) {
        for (int j = 0; j < nl; ++j)
          vol(c, j) = liq(c, j) / (dz(c, j) * DENH2O) + ice(c, j) / (dz(c, j) * DENICE);
      });
  Kokkos::fence();
}

/// The restarted fields of the crop surface are exactly what a column carries
/// from step to step, so they are what one without area must keep. Left out:
/// what ELM updates on it all the same before the albedo (the day length, a
/// gridcell value there, and the 10-day temperature mean). Added: the methane
/// total, which the balance check compares when the column comes back.
void BuildCropKeep(_p_kELM &base) {
  auto &e = static_cast<::_p_kELM &>(base);
  DynCropKeep &k = e.dynCropWork.keep;
  std::vector<RestartRawField> col, pch;
  long n = 0;
  for (const RestartField &f : StaticFields()) {
    const bool is_col = f.kind == KELM_RESTART_KIND_CROPCOL;
    if (!is_col && f.kind != KELM_RESTART_KIND_CROPPATCH) continue;
    if (f.cls != KELM_RESTART_CLASS_STATE && f.name != "cropbgccol:ch4.totcolch4") continue;
    if (f.name == "croppatch:t10" || f.name == "cropbgccol:biophys.dayl" ||
        f.name == "cropbgccol:biophys.prev_dayl" || f.name.rfind("dyncrop:", 0) == 0)
      continue;
    RestartRawField r = f.raw(e);
    if (r.n1 == 0) continue;
    r.offset = n;
    n += static_cast<long>(r.n1) * r.n2 * r.n3;
    (is_col ? col : pch).push_back(r);
  }
  auto send = [](const std::vector<RestartRawField> &v, const char *name) {
    Kokkos::View<RestartRawField *> d(std::string(name), v.size());
    const auto h = Kokkos::create_mirror_view(d);
    for (size_t i = 0; i < v.size(); ++i) h(i) = v[i];
    Kokkos::deep_copy(d, h);
    return d;
  };
  k.col = send(col, "dyncrop_keep_col");
  k.pch = send(pch, "dyncrop_keep_patch");
  k.ncolf = static_cast<int>(col.size());
  k.npchf = static_cast<int>(pch.size());
  k.copy = Kokkos::View<double *>("dyncrop_keep_copy", n);
  k.built = true;
}
} // namespace KELM

extern "C" {

void kELMRestartFieldCount(kELMType elm, int *count, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, count, status)) return;
  try {
    *count = FieldCount(*elm);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMRestartFieldInfo(kELMType elm, int i, char *name, int namelen,
                           int *n1, int *n2, int *kind, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, name, status)) return;
  if (n1 == nullptr || n2 == nullptr || kind == nullptr) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    RestartField scratch;
    const RestartField *f = FieldAt(*elm, i, scratch);
    if (f == nullptr) { *status = KELM_ERR_INVALID_ARGUMENT; return; }
    f->extents(*elm, *n1, *n2);
    *kind = f->kind;
    if (namelen > 0) {
      std::strncpy(name, f->name.c_str(), namelen - 1);
      name[namelen - 1] = '\0';
    }
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMRestartFieldFind(kELMType elm, const char *name, int *index,
                           kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, index, status)) return;
  if (name == nullptr) { *status = KELM_ERR_INVALID_ARGUMENT; return; }
  try {
    const auto &st = StaticFields();
    for (size_t k = 0; k < st.size(); ++k) {
      if (st[k].name == name) {
        *index = static_cast<int>(k);
        *status = KELM_SUCCESS;
        return;
      }
    }
    for (size_t h = 0; h < elm->hist.active.size(); ++h) {
      if ("hist:" + elm->hist.masterlist[elm->hist.active[h]].name == name) {
        *index = static_cast<int>(st.size() + h);
        *status = KELM_SUCCESS;
        return;
      }
    }
    *index = -1;
    *status = KELM_ERR_INVALID_ARGUMENT;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMRestartFieldGet(kELMType elm, int i, double *buf, int length,
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, buf, status)) return;
  try {
    RestartField scratch;
    const RestartField *f = FieldAt(*elm, i, scratch);
    if (f == nullptr) { *status = KELM_ERR_INVALID_ARGUMENT; return; }
    int n1 = 0, n2 = 0;
    f->extents(*elm, n1, n2);
    if (length != n1 * (n2 > 0 ? n2 : 1)) { *status = KELM_ERR_INVALID_ARGUMENT; return; }
    f->get(*elm, buf);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMRestartFieldSet(kELMType elm, int i, const double *buf, int length,
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, buf, status)) return;
  try {
    RestartField scratch;
    const RestartField *f = FieldAt(*elm, i, scratch);
    if (f == nullptr) { *status = KELM_ERR_INVALID_ARGUMENT; return; }
    int n1 = 0, n2 = 0;
    f->extents(*elm, n1, n2);
    if (length != n1 * (n2 > 0 ? n2 : 1)) { *status = KELM_ERR_INVALID_ARGUMENT; return; }
    f->set(*elm, buf);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMRestartFieldClass(kELMType elm, int i, int *cls, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, cls, status)) return;
  try {
    RestartField scratch;
    const RestartField *f = FieldAt(*elm, i, scratch);
    if (f == nullptr) { *status = KELM_ERR_INVALID_ARGUMENT; return; }
    *cls = ClassOf(*f);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMRestartPoisonScratch(kELMType elm, int trap, int *count,
                               kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, count, status)) return;
  try {
    int n = 0;
    if (trap == 2) {
      // Report: SCRATCH fields some element of which no kernel has stored
      // to since the poisoning. Those are set only at init (class INIT).
      for (const auto &f : StaticFields()) {
        if (ClassOf(f) != KELM_RESTART_CLASS_SCRATCH) continue;
        long total = 0;
        const long u = f.untouched(*elm, total);
        if (u > 0) {
          ++n;
          std::printf("kELM restart poison: untouched %s %ld/%ld\n",
                      f.name.c_str(), u, total);
        }
      }
      std::fflush(stdout);
      *count = n;
      *status = KELM_SUCCESS;
      return;
    }
    for (const auto &f : StaticFields())
      if (ClassOf(f) == KELM_RESTART_CLASS_SCRATCH && f.poison(*elm)) ++n;
    Kokkos::fence();
    *count = n;
    if (trap) {
      Kokkos::Tools::Experimental::set_begin_parallel_for_callback(RecordKernel);
      Kokkos::Tools::Experimental::set_begin_parallel_reduce_callback(RecordKernel);
      Kokkos::Tools::Experimental::set_begin_parallel_scan_callback(RecordKernel);
      std::signal(SIGFPE, OnFpe);
      feclearexcept(FE_ALL_EXCEPT);
#if defined(__GLIBC__)
      feenableexcept(FE_INVALID);  // glibc only; elsewhere (macOS) no trap: poison still set
#endif
    }
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

// ELM: ColumnDataType :: col_ws_restart (flag == 'read', volumetric soil water)
void kELMRestartRebuildH2osoiVol(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    KELM::RebuildH2osoiVol(elm->naturalCol, elm->numNaturalColumns);
    if (elm->cropAllocated) KELM::RebuildH2osoiVol(elm->cropCol, elm->numCropColumns);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

int kELMHistoryGetNacs(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return 0;
  }
  *status = KELM_SUCCESS;
  return elm->hist.nacs;
}

void kELMHistorySetNacs(kELMType elm, int nacs, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  elm->hist.nacs = nacs;
  *status = KELM_SUCCESS;
}

} // extern "C"
