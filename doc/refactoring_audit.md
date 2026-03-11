# ELMxx Refactoring Audit

> Generated from a systematic review of the full `elmxx/` codebase.

---

## 1 — Driver.cpp Phase Repetition  *(HIGH priority)*

### What
`driver/driver.cpp` (3 465 lines) runs 12 phases that each follow an identical four-step protocol: **(a)** define helper lambdas, **(b)** set inputs, **(c)** compute, **(d)** compare outputs + print summary.
Helpers such as `setCol1D`, `setPatch1D`, `cmpCol1D`, `cmpPatch2D`, and the summary block are **copy-pasted per phase** with only three knobs that vary:

| Delta between phases | Example |
|---|---|
| Prefix string ("sr", "ch", "ct", …) | `setCol1D` prints `"sr setCol1D …"` vs `"ch setCol1D …"` |
| Tolerance | `1e-12` vs `1e-6` |
| Index arrays | `natColIdx` vs `urbanColBySurf` |

This pattern appears **10–12 times** (Phases 1–12) and accounts for ~2 000 lines of near-duplicate code.

### Where
`driver/driver.cpp` every ~250 lines from line 280 to 3 400.

### Refactored Design
Introduce a `PhaseRunner` helper struct / free function:

```cpp
struct PhaseRunner {
  const DiagnosticReader &reader;
  const std::string       prefix;
  double                  rtol;
  // natural or urban index array
  std::span<const int>    colIdx;
  std::span<const int>    patchIdx;

  void set_col_1d (ELMxxType elm, const char *diag, const char *api);
  void set_col_2d (ELMxxType elm, const char *diag, const char *api, int n2);
  bool cmp_col_1d (ELMxxType elm, const char *diag, const char *api);
  bool cmp_patch_2d(ELMxxType elm, const char *diag, const char *api, int n2);
  void print_summary(int pass, int fail, int skip);
};
```

Each phase collapses to a table of `{"diag_name", "api_name"}` pairs + one `PhaseRunner::run(elm, inputs, outputs)` call.

### Impact
~2 000 lines removed; each new kernel phase becomes ≈20 lines instead of ≈250.

---

## 2 — Topology Discovery Duplication  *(HIGH priority)*

### What
Natural-column and urban-topology parsing logic is implemented **three separate times**:

| Location | Scope |
|---|---|
| `driver/driver.cpp` lines 130–275 | natural + urban topology for driver |
| `tests/validation/ValidationFixture.h` lines 75–212 | natural + urban topology for validation tests |
| `tests/validation/UrbanValidationFixture.h` lines 89–230 | urban-only topology for urban tests |

Each independently:
- reads `filter_nourbanp` / `filter_urbanc`, `gridc_itype_lunit`, `gridc_lun_coli`, `gridc_lun_colf`, `gridp_itype`
- builds natural and urban column/patch index vectors
- maps landunits → columns by surface type

### Where
Three files listed above.

### Refactored Design
Create `include/private/Topology.h` (or `tests/common/Topology.h`):

```cpp
namespace elmxx {

struct NaturalTopology {
  int numNatCol, numNatPatch;
  std::vector<int> colIdx, patchIdx;
  static NaturalTopology discover(const DiagnosticReader &r);
};

struct UrbanTopology {
  int numUrbanLun;
  // urbanColBySurf[lun * 5 + surf] → global column index
  std::vector<int> colBySurf;
  std::vector<int> roofColIdx, sunwallColIdx, shadewallColIdx,
                   improadColIdx, perroadColIdx;
  static UrbanTopology discover(const DiagnosticReader &r);
};

} // namespace elmxx
```

`driver.cpp`, `ValidationFixture`, and `UrbanValidationFixture` all call `NaturalTopology::discover()` / `UrbanTopology::discover()`.

### Impact
~400 lines of triplicated parsing → 1 shared implementation.

---

## 3 — Two Incompatible DiagnosticReader Implementations  *(HIGH priority)*

### What
Two completely separate header-only classes named `DiagnosticReader`:

| File | Namespace | I/O | 2-D layout | API style | `getSnapshots`? |
|---|---|---|---|---|---|
| `driver/DiagnosticReader.h` | `ELMXX` | `fread` | column-major (LayoutLeft) | camelCase (`getInputs`) | ✅ |
| `include/private/DiagnosticReader.h` | `elmxx` | `ifstream` | row-major (transposed) | snake_case (`get_inputs`) | ❌ |

`test_integration.cpp` includes **both** (line 31 + indirectly via `ValidationFixture.h` line 15) and uses `using namespace elmxx; using namespace ELMXX;` to access both — a fragile arrangement.

### Where
`driver/DiagnosticReader.h`, `include/private/DiagnosticReader.h`, consumed everywhere.

### Refactored Design
Consolidate into **one** `DiagnosticReader` in `include/private/`:

1. Keep `ifstream`-based I/O (safer, more portable).
2. Add `get_snapshots()` (mirrors driver version's `getSnapshots`).
3. Store 2-D data in **LayoutLeft** order (the natural Kokkos layout the C-API expects); adjust callers.
4. Pick one naming convention (snake_case matches rest of `elmxx` namespace).
5. Remove `driver/DiagnosticReader.h` entirely; update `driver.cpp` and `test_integration.cpp` to use the unified reader.

### Impact
Eliminates a major confusion/bug vector. One reader to maintain. The integration test stops needing two namespaces.

---

## 4 — UrbanValidationFixture Duplicates ValidationFixture Helpers  *(MEDIUM priority)*

### What
`UrbanValidationFixture.h` (365 lines) copy-pastes these helpers from `ValidationFixture.h`:
- `to_layout_left()`
- `expect_near_1d()`
- `get_1d()`, `get_2d()`, `get_int()`

### Where
`tests/validation/UrbanValidationFixture.h` vs `tests/validation/ValidationFixture.h`.

### Refactored Design
Two options:

**A) Inheritance** — `UrbanValidationFixture` inherits `ValidationFixture` and adds urban-specific data.

**B) Free-function extraction** — Move `to_layout_left`, `expect_near_1d`, `get_1d`, `get_2d`, `get_int` into a `TestUtils.h` header, then both fixtures call them.

Option B is safer (avoids diamond inheritance if both fixture types are ever combined).

### Impact
~120 lines of duplicated helpers removed.

---

## 5 — Data-Header Macro Inconsistency  *(MEDIUM priority)*

### What
There are two macro families for declaring and allocating Kokkos views in data headers:

| Pattern | Headers | Macro source |
|---|---|---|
| **Tier 1** — shared macros | `NaturalColumnData.h`, `NaturalPatchData.h`, `LakeData.h`, `LakeHydrologyData.h`, `LakeTemperatureData.h`, `UrbanData.h` | `KokkosViewMacros.h` (`DECLARE_DEVICE_VIEW`, `ALLOCATE_DEVICE_VIEW`) |
| **Tier 2** — per-header private macros | `SoilTemperatureData.h`, `SoilFluxesData.h`, `SurfRunInfilData.h`, `RootWaterUpdateData.h`, `HydrologyDrainageData.h` | Each file defines its own `*_DECLARE_VIEW` / `*_ALLOCATE_VIEW` with explicit `MemLayout` |

Both expand to the same thing—`Kokkos::View<T*, MemLayout, Kokkos::DefaultExecutionSpace::memory_space>`. The Tier-2 macros were introduced as a quick MemLayout fix but now duplicate `KokkosViewMacros.h`.

### Where
5 Tier-2 files in `include/private/`.

### Refactored Design
Migrate Tier-2 headers to use `KokkosViewMacros.h`:

```cpp
// Before (SoilFluxesData.h)
#define SOILFLX_DECLARE_VIEW_1D(type, name) Kokkos::View<type*, MemLayout, ...> name
SOILFLX_DECLARE_VIEW_1D(Real, qflx_evap_grnd);

// After
#include "KokkosViewMacros.h"
DECLARE_DEVICE_VIEW(1DReal, qflx_evap_grnd);
```

If `KokkosViewMacros.h` needs extra type variants (e.g., `DECLARE_DEVICE_VIEW(1DInt, …)`), add them there once.

### Impact
~150 lines of private macro definitions removed; one macro vocabulary project-wide.

---

## 6 — Validation Test Boilerplate  *(MEDIUM priority)* ✅

### What
Each of the 17 validation `*_val.cpp` files repeats the same multi-line ceremony for every variable:

```cpp
// Setting inputs:
{
  auto v = extract_natural_patches(get_1d(inputs, "forc_solad"));
  ELMxxSetForcSolad(elm, v.data(), numNatPatch_, &ierr);
  ASSERT_EQ(ierr, 0);
}

// Comparing outputs:
{
  std::vector<double> actual(numNatPatch_);
  ELMxxGetSabg(elm, actual.data(), numNatPatch_, &ierr);
  auto expected = extract_natural_patches(get_1d(outputs, "sabg"));
  expect_near_1d("sabg", expected, actual, RTOL);
}
```

A single test may have 30–60 such blocks.

### Where
All 17 files under `tests/validation/`.

### Refactored Design
Created `VarSpec.h` with lightweight spec structs (`Var1D`, `Var2D`, `VarInt`,
`Out1D`, `Out2D`, `OutInt`) that pair a diagnostic-reader variable name with a
C-API function pointer. Added 15 table-driven helper methods to
`ValidationFixture.h`:

- **Input helpers**: `set_col_1d`, `set_col_2d`, `set_col_2d_trunc`,
  `set_col_int`, `set_patch_1d`, `set_patch_2d`, `set_patch_int`,
  `set_gc_to_col`, `set_gc_to_patch`, `set_col_to_patch`
- **Output helpers**: `compare_patch_1d`, `compare_col_1d`, `compare_patch_2d`,
  `compare_col_2d`, `compare_col_int`

Each test file becomes compact spec tables + helper calls:

```cpp
set_col_1d(elm, inputs, {
  {"frac_sno", ELMxxSetFracSno}, {"t_grnd", ELMxxSetTGrnd}, ...
});
ELMxxComputeSurfaceRadiation(elm, &ierr);
compare_patch_1d(elm, outputs, {{"sabg", ELMxxGetSabg}, ...}, RTOL);
```

### Migrated (6 natural fixture-based tests)
| File | Before | After | Reduction |
|------|--------|-------|-----------|
| test_surfrad_val.cpp | 319 | 126 | 60% |
| test_canhydro_val.cpp | 250 | 136 | 46% |
| test_sunshade_val.cpp | 154 | 106 | 31% |
| test_cantemp_val.cpp | 363 | 192 | 47% |
| test_bgflux_val.cpp | 348 | 134 | 61% |
| test_canflx_val.cpp | 569 | 207 | 64% |
| **Total** | **2003** | **901** | **55%** |

Plus 89 lines of new shared infrastructure (VarSpec.h) and ~200 lines of helpers
in ValidationFixture.h.

Urban tests (urbanrad, urbanflux) and direct-kernel tests were not migrated —
urban uses a different fixture/extraction pattern and direct-kernel tests bypass
the C-API entirely.

### Impact
55% reduction across 6 test files. New kernel tests can be added as compact
tables rather than verbose per-variable blocks.

---

## 7 — test_integration.cpp `kv::` Namespace Duplication  *(MEDIUM priority)* ✅

### What
`test_integration.cpp` defines a `kv::` namespace (lines 62–145) with 10 template helpers (`set`, `get`, `set_row`, `get_row`, `set_row_20to21`, `set_zi_21to22`, `bulk`, `bulk_int`, `bulk_2d`). These are utility functions potentially useful to any test that manipulates Kokkos views from host data.

### Where
`tests/integration/test_integration.cpp` lines 62–145.

### Refactored Design
Move `kv::` to `tests/common/KokkosViewHelpers.h`:

```cpp
// tests/common/KokkosViewHelpers.h
#pragma once
#include <Kokkos_Core.hpp>
#include "DiagnosticReader.h"  // for DiagRecord

namespace kv { ... }  // unchanged code
```

Include from `test_integration.cpp` and also from any future Data-struct test that needs host↔device view transfers.

### Impact
Removes coupling between view-management utilities and the integration test; enables reuse.

---

## 8 — `relClose` / `extract*` / `to_layout_left` Scattered Utilities  *(LOW priority)* ✅

### What
Small utility functions are implemented in multiple locations:

| Function | driver.cpp | ValidationFixture.h | UrbanValidationFixture.h |
|---|---|---|---|
| `relClose` / relative comparison | ✅ (line 74) | ✅ (`expect_near_1d`) | ✅ (`expect_near_1d`) |
| `extract1D` / `extractInt1D` | ✅ (lines 40–65) | refactored into `extract_natural_*` | copy of `extract…` |
| `extract2D` | ✅ (line 67) | `extract_natural_*_2d` | — |
| `to_layout_left` | — | ✅ (line 224) | ✅ (line 37) |

### Where
As shown in table.

### Refactored Design
Create `tests/common/CompareUtils.h` with:

```cpp
bool rel_close(double a, double b, double rtol);

std::vector<double> extract_by_index(
    const std::vector<double> &full, const std::vector<int> &idx);

std::vector<double> to_layout_left(
    const double *row_major, int nrows, int ncols);
```

### Impact
Small line savings (~60 lines), but eliminates a recurring source of subtle divergence (e.g., if the tolerance formula changes).

---

## 9 — Summary/Reporting Block in driver.cpp  *(LOW priority)*

### What
Every phase in `driver.cpp` ends with an almost identical 10–15 line block:

```cpp
printf("Phase %d %-22s: %d pass, %d fail, %d skip\n",
       phase, name, pass, fail, skip);
totalPass += pass; totalFail += fail; totalSkip += skip;
```

Repeated 12 times.

### Where
`driver/driver.cpp` — end of each phase block.

### Refactored Design
Single function:

```cpp
void report_phase(const char *name, int phase, int pass, int fail, int skip,
                  int &totalPass, int &totalFail, int &totalSkip);
```

### Impact
~100 lines → 12 one-liner calls. Trivial but easy win.

---

## 10 — 20↔21 Layer Expansion/Contraction  *(LOW priority)* ✅

### What
The SoilTemperature kernel uses 21 layers (NLEVTOT + standing-surface-water layer) while the diagnostic file stores 20. The expansion logic (insert SSW at index `NLEVSNO`) and the reverse contraction appear in:

- `driver/driver.cpp` (~lines 2420–2470)
- `tests/integration/test_integration.cpp` (`kv::set_row_20to21`, `kv::set_zi_21to22`)

### Where
As listed.

### Refactored Design
Add `expand_20_to_21()` and `contract_21_to_20()` free functions in a shared header, parameterised by `NLEVSNO` and `NLEVGRND`.

### Impact
Small line savings; mainly guards against the two copies diverging.

---

## 11 — Split Driver into Validation Harness + Production Driver  *(HIGH priority)*

### What
`driver/driver.cpp` is not a production time-stepping driver — it is a **per-phase validation harness**. Each of the 12 phases independently reads inputs from a Fortran diagnostic binary, sets them via `ELMxxSet*`, calls `ELMxxCompute*`, then reads outputs via `ELMxxGet*` to compare against Fortran reference data. State does **not** flow between phases; every phase is force-fed its own inputs from the reference file.

This results in **661 setter/getter calls** across 3,524 lines. In a real ELM time loop, only atmospheric forcing should be set at the top of each timestep; internal state flows between kernels through the opaque `ELMxxType` without crossing the C API boundary.

The current driver obscures the actual physics calling sequence and makes it difficult to reason about the time-stepping logic needed for the Fortran driver.

### Where
`driver/driver.cpp` (entire file).

### Refactored Design
Split into two separate files:

**A) Validation driver** (`tests/validation/integration_driver.cpp`):
Relocate the current `driver.cpp` here. This remains the per-phase test harness that injects Fortran reference values at each phase boundary. Apply Items #1 and #6 (`PhaseRunner` + table-driven specs) to compress the boilerplate.

**B) Production driver** (`driver/driver.cpp`):
A clean time-stepping loop where only atmospheric forcing is set per timestep and internal state flows between kernels:

```cpp
// One-time setup
ELMxxCreate(...);
ELMxxSetPatchColumn(...);
ELMxxSetTopography(...);    // constant fields

for (int ts : timesteps) {
    // Atmospheric forcing — the ONLY setters in the loop
    ELMxxSetForcSolad(elm, ...);
    ELMxxSetForcSolai(elm, ...);
    ELMxxSetForcLwrad(elm, ...);
    ELMxxSetForcRain(elm, ...);
    ELMxxSetForcSnow(elm, ...);
    ELMxxSetForcT(elm, ...);

    // Physics sequence — internal state flows between kernels
    ELMxxComputeSurfaceRadiation(elm, &ierr);
    ELMxxComputeUrbanRadiation(elm, &ierr);
    ELMxxComputeCanopyHydrology(elm, dtime, &ierr);
    ELMxxComputeCanopySunShadeFractions(elm, &ierr);
    ELMxxComputeCanopyTemperature(elm, &ierr);
    ELMxxComputeBareGroundFluxes(elm, &ierr);
    ELMxxComputeCanopyFluxes(elm, dtime, &ierr);
    ELMxxComputeUrbanFluxes(elm, &ierr);
    ELMxxComputeSoilTemperature(elm, &ierr);
    ELMxxComputeSoilFluxes(elm, &ierr);
    ELMxxComputeSurfRunInfil(elm, &ierr);
    ELMxxComputeRootWaterUpdate(elm, &ierr);
    ELMxxComputeHydrologyDrainage(elm, &ierr);

    // Optional: getters only for output/diagnostics
    if (write_output) { ... }
}
```

### Impact
The production driver becomes ~100 lines (from 3,524). The time-stepping logic is immediately readable and maps 1:1 to the Fortran driver sequence. The validation harness is preserved but lives where it belongs — in the test suite.

---

## Summary Table

| # | Opportunity | Priority | Est. lines saved | Files touched |
|---|---|---|---|---|
| 1 | Driver phase template (`PhaseRunner`) | **HIGH** | ~2 000 | driver.cpp |
| 2 | Shared topology discovery | **HIGH** | ~400 | driver.cpp, ValidationFixture.h, UrbanValidationFixture.h, new Topology.h |
| 3 | Consolidate DiagnosticReader | **HIGH** | ~240 | driver/DiagnosticReader.h (delete), include/private/DiagnosticReader.h, driver.cpp, test_integration.cpp |
| 4 | UrbanValidationFixture dedup | **MEDIUM** | ~120 | UrbanValidationFixture.h, (optionally) new TestUtils.h |
| 5 | Data-header macro unification | **MEDIUM** | ~150 | 5 Tier-2 Data.h files, KokkosViewMacros.h |
| 6 | Validation test table-driven inputs/outputs | **MEDIUM** ✅ | ~1 100 saved | 6 *_val.cpp files, VarSpec.h, ValidationFixture.h |
| 7 | `kv::` namespace extraction | **MEDIUM** ✅ | ~80 | test_integration.cpp, KokkosViewHelpers.h |
| 8 | Shared `relClose`/`extract`/`to_layout_left` | **LOW** ✅ | ~60 | TestUtils.h (relClose), `to_layout_left` already shared |
| 9 | Summary/reporting block | **LOW** | ~100 | driver.cpp |
| 10 | 20↔21 layer helpers | **LOW** ✅ | ~40 | KokkosViewHelpers.h (merged with Item 7) |
| 11 | Split driver: validation + production | **HIGH** | ~3 400 | driver.cpp → tests/validation/integration_driver.cpp, new clean driver.cpp |

**Total estimated savings: ~10 000+ lines** (out of ~11 000 in driver + tests).

---

## Recommended Execution Order

1. ~~**Item 3** — Consolidate DiagnosticReader first; everything else depends on a single reader.~~ ✅
2. ~~**Item 2** — Shared topology; unblocks items 1, 4, 6, 11.~~ ✅
3. ~~**Item 11** — Split driver into validation harness + clean production driver. Move current `driver.cpp` to `tests/validation/integration_driver.cpp`; create new minimal `driver/driver.cpp` with only forcing setters + compute calls.~~ ✅
4. ~~**Item 1** — `PhaseRunner` for the relocated validation driver (biggest single win on test code).~~ ✅
5. ~~**Item 4** — UrbanValidationFixture dedup (small, self-contained).~~ ✅
6. ~~**Item 5** — Data-header macros (mechanical, low risk).~~ ✅
7. ~~**Item 6** — Table-driven validation tests (6 natural fixture-based tests migrated, 55% line reduction).~~ ✅
8. ~~**Items 7–10** — Low-hanging fruit, do opportunistically.~~ ✅ Items 7+10 merged into `KokkosViewHelpers.h`; Item 8 `relClose` added to `TestUtils.h`; Item 9 stays as-is (summary blocks in integration_driver.cpp).
9. **Item 12** — Wire up forcing/state setters in production driver (`driver/driver.cpp`). The timestep loop has placeholder TODO comments for `ELMxxSetForc*` calls; implement them so the driver is runnable end-to-end.
