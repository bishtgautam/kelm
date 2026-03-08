# ELMxx — Data-Driven Validation Plan

## Motivation

The current ELMxx test suite uses hand-crafted programmatic inputs with
physical-consistency assertions (sign checks, ordering, energy conservation).
While this validates kernel logic in isolation, it cannot detect quantitative
errors — a factor-of-2 bug in a conductance term could pass if the result
still has the correct sign.

Before implementing more physics (lake, soil temperature, hydrology), we
validate each implemented kernel against **Fortran reference data** produced by
`ElmDiagnostics.F90`. This follows the same approach proven in ELMpy's
standalone test infrastructure.

## Reference Binary

**File:** `elm_diagnostics.bin` from the `1x1_brazil` case

**Location:**
```
e3sm/cime/scripts/1x1_brazil.I1850ELM.PNNL-L07D666226.gnu11/run/elm_diagnostics.bin
```

**Properties:**
| Property | Value |
|----------|-------|
| Format | ELMDIAG1 (stream-access binary) |
| Timesteps | 240 |
| Total records | 177,120 |
| Unique labels | 736 |
| Routines | 19 |
| Label length | 64 chars (fixed) |

## Binary Format

The `ElmDiagnostics.F90` module produces stream-access unformatted binary:

```
Header:
  char[8]  magic     = "ELMDIAG1"
  int32    label_len = 64

Records (repeated):
  int32    timestep            (1-based)
  char[64] label               e.g. "surfrad_in:forc_solad"
  int32    ndims
  payload:
    ndims ==  0 → float64[1]                (scalar)
    ndims ==  1 → int32 n, float64[n]       (1D array)
    ndims ==  2 → int32 n1, int32 n2, float64[n1*n2]  (2D, Fortran col-major)
    ndims == -1 → int32 n, int32[n]         (1D integer)
```

**Label convention:**
- `routine_in:varname` — input snapshot before the routine call
- `routine_out:varname` — output snapshot after the routine call
- `forcing:varname` — atmospheric forcing snapshot
- `colmeta:varname` — grid topology metadata

## Grid Topology (1x1_brazil)

| Entity | Total | Natural | Urban |
|--------|-------|---------|-------|
| Gridcells | 2 | 2 | — |
| Landunits | 8 | 2 | 6 (3 density classes × 2 gridcells) |
| Columns | 32 | 2 | 30 (5 urban col types × 3 classes × 2 gridcells) |
| Patches | 64 | 34 | 30 |

**Key filter arrays (from `colmeta:`):**
- `filter_nourbanp` — 6 elements (1-based): natural/non-urban patch indices
- `filter_urbanc` — 15 elements: urban column indices
- `filter_urbanl` — 3 elements: `[4, 6, 8]` (urban landunit indices)
- `patch_column` — 64 elements: patch→column mapping (1-based)

## Implementation Approach

### Language and Framework

- **C++ binary reader** — header-only, no Python/ctypes dependency
- **GoogleTest** — consistent with existing ELMxx tests
- **CMake integration** — configurable binary path via `ELMXX_DIAG_BINARY_PATH`
- **Auto-skip** — tests skip gracefully (`GTEST_SKIP()`) if binary not found

### Index Mapping Challenge

The Fortran binary stores arrays for **all** columns/patches (including urban)
in 1-based notation. ELMxx natural kernels operate on **dense natural-only**
arrays indexed from 0.

**Mapping strategy:**
1. Read filter arrays (`filter_nourbanp`, `patch_column`, etc.) from `colmeta:` records
2. For patch-level fields: extract elements at natural patch indices, reindex to 0-based dense
3. For column-level fields: extract elements at natural column indices, reindex to 0-based dense
4. For 2D fields (e.g., `t_soisno(ncolumns, nlevgrnd)`): extract natural column rows

Example for `surfrad_in:forc_solad` with shape `(64, 2)`:
```
Fortran: forc_solad(1:64, 1:2)  — all patches, 2 wavebands
Natural patch indices: [5, 7, 15, 22, 24, 32]  (1-based from filter_nourbanp)
Extract: forc_solad[4,6,14,21,23,31, :]  (0-based)
→ dense array: forc_solad_natural(6, 2)  passed to ELMxx
```

## File Layout

```
elmxx/
├── include/private/
│   └── DiagnosticReader.h            # Header-only binary reader
├── tests/
│   └── validation/
│       ├── CMakeLists.txt             # Validation test targets
│       ├── ValidationFixture.h        # Shared GTest fixture (natural veg)
│       ├── UrbanValidationFixture.h   # Shared GTest fixture (urban topology)
│       ├── test_surfrad_val.cpp
│       ├── test_canhydro_val.cpp
│       ├── test_sunshade_val.cpp
│       ├── test_cantemp_val.cpp
│       ├── test_bgflux_val.cpp
│       ├── test_canflx_val.cpp
│       ├── test_urbanrad_val.cpp
│       └── test_urbanflux_val.cpp
└── tests/unit/                        # (existing hand-crafted tests unchanged)
```

## Component 1: DiagnosticReader (C++ Header-Only)

`include/private/DiagnosticReader.h`

### Public Interface

```cpp
namespace elmxx {

struct DiagRecord {
    int timestep;
    std::string label;
    int ndims;
    // Payload (exactly one populated):
    double scalar;                              // ndims == 0
    std::vector<double> data1d;                 // ndims == 1
    std::vector<double> data2d;                 // ndims == 2 (row-major after transpose)
    int n1, n2;                                 // 2D dimensions
    std::vector<int> idata;                     // ndims == -1
};

class DiagnosticReader {
public:
    explicit DiagnosticReader(const std::string& path);

    // Get all records for a given timestep and label prefix
    // e.g., get_inputs("surfrad", 1) returns all "surfrad_in:*" at timestep 1
    std::map<std::string, DiagRecord> get_inputs(const std::string& routine, int timestep) const;
    std::map<std::string, DiagRecord> get_outputs(const std::string& routine, int timestep) const;

    // Get a specific variable
    const DiagRecord& get(int timestep, const std::string& full_label) const;

    // Topology helpers (from colmeta: records at timestep 0 or 1)
    std::vector<int> get_filter_nourbanp() const;
    std::vector<int> get_filter_urbanc() const;
    std::vector<int> get_filter_urbanl() const;
    std::vector<int> get_patch_column() const;

    int num_timesteps() const;
    std::vector<std::string> labels() const;
};

} // namespace elmxx
```

### Design Notes

- Reads the entire binary into memory on construction (the 1x1_brazil file is
  ~140 MB — fits easily in RAM)
- Records indexed by `(timestep, label)` in a `std::map` for O(log n) lookup
- 2D data transposed from Fortran column-major to C++ row-major on read
- Integer arrays (`ndims == -1`) stored separately for filter/mapping arrays

## Component 2: ValidationFixture (Shared GTest Fixture)

`tests/validation/ValidationFixture.h`

### Responsibilities

1. **Load binary** — one `DiagnosticReader` instance per test suite (expensive
   to construct, reuse across tests via `SetUpTestSuite`)
2. **Parse topology** — extract filter arrays, column/patch mappings
3. **Index remapping helpers:**

```cpp
// Extract natural-patch elements from a full patch-level array
// filter_nourbanp contains 1-based Fortran indices
std::vector<double> extract_natural_patches(const std::vector<double>& full_array) const;

// Same for 2D: extract rows at natural patch/column indices
std::vector<double> extract_natural_patch_2d(
    const std::vector<double>& full_2d, int n1_full, int n2) const;

// Extract natural-column elements
std::vector<double> extract_natural_columns(const std::vector<double>& full_array) const;
std::vector<double> extract_natural_column_2d(
    const std::vector<double>& full_2d, int n1_full, int n2) const;
```

4. **Comparison helpers:**

```cpp
void expect_near_1d(const double* elmxx_out, const std::vector<double>& fortran_out,
                    int n, double rtol, const std::string& varname) const;

void expect_near_2d(const double* elmxx_out, const std::vector<double>& fortran_out,
                    int n1, int n2, double rtol, const std::string& varname) const;
```

## Component 3: Per-Kernel Validation Tests

### General Pattern

Each test file follows this structure:

```cpp
class SurfRadValidation : public ValidationFixture {
protected:
    void validate_timestep(int ts) {
        // 1. Read Fortran inputs for this timestep
        auto inputs = reader().get_inputs("surfrad", ts);

        // 2. Create ELMxx instance, set all inputs via C API
        ELMxx* elm;
        int status;
        ELMxxCreate(numNaturalColumns, numNaturalPatches, numUrbanLandunits, &elm, &status);

        // 3. Extract natural-patch/column subsets & set on ELMxx
        auto forc_solad = extract_natural_patches_2d(inputs["forc_solad"].data2d, 64, 2);
        ELMxxSetForcSolad(elm, forc_solad.data(), 6, 2, &status);
        // ... (all other inputs)

        // 4. Compute
        ELMxxComputeSurfaceRadiation(elm, &status);

        // 5. Read Fortran outputs, extract natural subsets, compare
        auto outputs = reader().get_outputs("surfrad", ts);
        auto expected = extract_natural_patches(outputs["sabg_lyr"].data1d);
        std::vector<double> actual(numNaturalPatches);
        ELMxxGetSabgLyr(elm, actual.data(), numNaturalPatches, &status);
        expect_near_1d(actual.data(), expected, numNaturalPatches, 1e-12, "sabg_lyr");

        ELMxxDestroy(&elm, &status);
    }
};

TEST_F(SurfRadValidation, Timestep1)  { validate_timestep(1); }
TEST_F(SurfRadValidation, Timestep50) { validate_timestep(50); }
TEST_F(SurfRadValidation, Timestep100){ validate_timestep(100); }
```

### Kernel-Specific Details

#### 1. SurfaceRadiation (`test_surfrad_val.cpp`)

| Category | Count | Key Fields |
|----------|-------|------------|
| Inputs | 30 | `forc_solad(64,2)`, `forc_solai(64,2)`, `albd(64,2)`, `albi(64,2)`, `fabd(64,2)`, `fabi(64,2)`, `ftdd(64,2)`, `ftid(64,2)`, `ftii(64,2)`, `elai(64,)`, `esai(64,)`, `coszen(2,)`, `frac_sno(32,)` |
| Outputs | 25 | `sabg_lyr(64,)`, `sabg(64,)`, `sabv(64,)`, `fsa(64,)`, `fsr(64,)`, `fsds_vis_d(64,)`, `fsds_vis_i(64,)`, `sabg_soil(64,)`, `sabg_snow(64,)`, `sabg_chk(64,)` |
| Tolerance | `1e-12` | Non-iterative linear radiation budget |
| Index level | Patch | Use `filter_nourbanp` for extraction |

#### 2. CanopyHydrology (`test_canhydro_val.cpp`)

| Category | Count | Key Fields |
|----------|-------|------------|
| Inputs | 24 | `forc_rain(32,)`, `forc_snow(32,)`, `elai(64,)`, `esai(64,)`, `h2ocan(64,)`, `irrig_rate(64,)`, `frac_veg_nosno(64,)` |
| Outputs | 17 | `h2ocan(64,)`, `qflx_prec_grnd(64,)`, `qflx_snwcp_liq(64,)`, `qflx_snwcp_ice(64,)`, `qflx_rain_grnd(64,)`, `qflx_snow_grnd(64,)` |
| Tolerance | `1e-12` | Non-iterative interception/throughfall |
| Index level | Patch + Column | Mixed patch/column fields |

#### 3. CanopySunShadeFractions (`test_sunshade_val.cpp`)

| Category | Count | Key Fields |
|----------|-------|------------|
| Inputs | 10 | `elai(64,)`, `esai(64,)`, `nrad(64,)`, `coszen(2,)`, `tlai_z(64,46)`, `tsai_z(64,46)`, `vcmaxcintsun(64,)`, `vcmaxcintsha(64,)` |
| Outputs | 7 | `laisun(64,)`, `laisha(64,)`, `laisun_z(64,46)`, `laisha_z(64,46)`, `parsun_z(64,46)`, `parsha_z(64,46)` |
| Tolerance | `1e-12` | Direct sun/shade partitioning |
| Index level | Patch | Use `filter_nourbanp` |

#### 4. CanopyTemperature (`test_cantemp_val.cpp`)

| Category | Count | Key Fields |
|----------|-------|------------|
| Inputs | 53 | `t_grnd(32,)`, `forc_t(32,)`, `forc_hgt_u(32,)`, `forc_hgt_t(32,)`, `displa(64,)`, `z0mr_pft(17,)`, `z0hg(32,)`, `t_soisno(32,6)`, `watsat(32,6)`, `emv(64,)` |
| Outputs | 38 | `thm(64,)`, `thv(64,)`, `emg(32,)`, `z0mg(32,)`, `z0hg(32,)`, `z0qg(32,)`, `beta(32,)`, `zii(32,)`, `soilbeta(32,)` |
| Tolerance | `1e-12` | Non-iterative property calculations |
| Index level | Patch + Column | Mixed; PFT-level params need special handling |
| Note | `z0mr_pft(17,)` is a PFT-indexed parameter array, not column/patch |

#### 5. BareGroundFluxes (`test_bgflux_val.cpp`)

| Category | Count | Key Fields |
|----------|-------|------------|
| Inputs | 42 | `forc_t(32,)`, `forc_u(32,)`, `forc_v(32,)`, `forc_q(32,)`, `forc_rho(32,)`, `t_grnd(32,)`, `z0mg(32,)`, `z0hg(32,)`, `thm(64,)`, `thv(64,)`, `displa(64,)` |
| Outputs | 23 | `dlrad(64,)`, `ulrad(64,)`, `cgrnds(64,)`, `cgrndl(64,)`, `eflx_sh_grnd(64,)`, `eflx_sh_tot(64,)`, `qflx_evap_soi(64,)`, `qflx_evap_tot(64,)`, `taux(64,)`, `tauy(64,)`, `t_ref2m(64,)` |
| Tolerance | `1e-10` | 3-iteration Monin-Obukhov stability loop |
| Index level | Patch + Column | Bare ground patches only (subset of natural) |

#### 6. CanopyFluxes (`test_canflx_val.cpp`)

| Category | Count | Key Fields |
|----------|-------|------------|
| Inputs | 56 | `forc_t(32,)`, `forc_u(32,)`, `forc_v(32,)`, `forc_q(32,)`, `forc_pbot(32,)`, `forc_co2(32,)`, `forc_o2(32,)`, `t_veg(64,)`, `t_grnd(32,)`, `elai(64,)`, `esai(64,)`, `parsun_z(64,46)`, `parsha_z(64,46)` |
| Outputs | 39 | `eflx_sh_veg(64,)`, `eflx_sh_grnd(64,)`, `qflx_evap_veg(64,)`, `qflx_tran_veg(64,)`, `rssun(64,)`, `rssha(64,)`, `psnsun(64,)`, `psnsha(64,)`, `rb1(64,)`, `t_veg(64,)` |
| Tolerance | `1e-8` | Up to 40 photosynthesis iterations within canopy flux solver |
| Index level | Patch + Column | Vegetated patches only |

#### 7. UrbanRadiation (`test_urbanrad_val.cpp`)

| Category | Count | Key Fields |
|----------|-------|------------|
| Inputs | 36 | `canyon_hwr(8,)`, `vf_sr(8,)`, `vf_sw(8,)`, `vf_wr(8,)`, `vf_rw(8,)`, `vf_ww(8,)`, `em_roof(8,)`, `em_wall(8,)`, `em_improad(8,)`, `em_perroad(8,)`, `t_grnd(32,)`, `forc_lwrad(64,)`, `forc_solad(64,2)`, `forc_solai(64,2)`, `sabs_*_dir(8,2)`, `sabs_*_dif(8,2)`, `frac_sno(32,)` |
| Outputs | 7 | `eflx_lwrad_net(64,)`, `eflx_lwrad_net_u(64,)`, `eflx_lwrad_out(64,)`, `fsa(64,)`, `fsa_u(64,)`, `sabg(64,)`, `sabv(64,)` |
| Tolerance | `1e-10` | Iterative LW multi-reflection (50 max iter) + linear SW |
| Index level | Landunit + Column + Patch | Urban topology remapping via `UrbanValidationFixture` |
| Routine | `urbanrad` | |

#### 8. UrbanFluxes (`test_urbanflux_val.cpp`)

| Category | Count | Key Fields |
|----------|-------|------------|
| Inputs | 46 | `canyon_hwr(8,)`, `z_0_town(8,)`, `z_d_town(8,)`, `ht_roof(8,)`, `wtlunit_roof(8,)`, `wind_hgt_canyon(8,)`, `wtroad_perv(8,)`, `forc_t(2,)`, `forc_th(2,)`, `forc_q(2,)`, `forc_pbot(2,)`, `forc_rho(2,)`, `forc_u(2,)`, `forc_v(2,)`, `forc_hgt_u_patch(64,)`, `forc_hgt_t_patch(64,)`, `t_grnd(32,)`, `taf(8,)`, `qaf(8,)`, `snow_depth(32,)`, `h2osoi_liq1(32,)`, `h2osoi_ice1(32,)` |
| Outputs validated (18) | `taf(8,)`, `qaf(8,)`, `cgrnds(64,)` ×5 surfaces, `cgrndl(64,)` roof only, `eflx_sh_grnd(64,)` ×5 surfaces, `qflx_evap_soi(64,)` roof+perroad, `qflx_tran_veg(64,)` perroad |
| Outputs deferred (11) | `eflx_sh_tot`, `eflx_sh_tot_u`, `eflx_sh_snow/soil/h2osfc`, `taux`, `tauy`, `ram1`, `dlrad`, `ulrad`, `t_ref2m`, `t_ref2m_u`, `q_ref2m`, `rh_ref2m`, `rh_ref2m_u`, `t_veg`, `eflx_wasteheat`, `eflx_traffic`, `eflx_heat_from_ac`, `t_building` |
| Tolerance | `1e-10` | 3-iteration Monin-Obukhov stability loop |
| Index level | Landunit + Column + Patch | Gridcell→LU forcing broadcast via `lun_gridcell` |
| Routine | `urbanflux` | |

**Note on routine naming:** The Fortran diagnostic binary stores the routine as
`urbanflux` (not `urbanflx`). An earlier inspection used the wrong name and
incorrectly concluded the data was missing.

**Note on wet fractions:** The binary does not store `fwetRoof`/`fwetImproad`
directly. These are computed in the test from `snow_depth` and
`h2osoi_liq1 + h2osoi_ice1` using the same formula as the Fortran kernel:
```
fwet = min(snow_depth / 0.05, 1.0)        if snow_depth > 0
fwet = min(max(0, liq)^(2/3) / PONDMX^(2/3), 1.0)  otherwise
```
where `PONDMX = 0.0002` for urban surfaces and `liq = h2osoi_liq1 + h2osoi_ice1`.

## CMake Integration

### `tests/validation/CMakeLists.txt`

```cmake
# Data-driven validation tests
# These require elm_diagnostics.bin from a 1x1_brazil case run

set(ELMXX_DIAG_BINARY_PATH "" CACHE FILEPATH
    "Path to elm_diagnostics.bin for validation tests")

if(ELMXX_DIAG_BINARY_PATH AND EXISTS "${ELMXX_DIAG_BINARY_PATH}")
    message(STATUS "Validation tests enabled: ${ELMXX_DIAG_BINARY_PATH}")

    set(VAL_TESTS
        test_surfrad_val
        test_canhydro_val
        test_sunshade_val
        test_cantemp_val
        test_bgflux_val
        test_canflx_val
        test_urbanrad_val
        test_urbanflux_val
    )

    foreach(test ${VAL_TESTS})
        add_executable(${test} ${test}.cpp)
        target_link_libraries(${test} PRIVATE elmxx GTest::gtest_main)
        target_include_directories(${test} PRIVATE
            ${CMAKE_SOURCE_DIR}/include
            ${CMAKE_SOURCE_DIR}/include/private)
        target_compile_definitions(${test} PRIVATE
            ELMXX_DIAG_BINARY_PATH="${ELMXX_DIAG_BINARY_PATH}")
        add_test(NAME ${test} COMMAND ${test})
    endforeach()
else()
    message(STATUS "Validation tests DISABLED (set ELMXX_DIAG_BINARY_PATH to enable)")
endif()
```

### Build Command

```bash
cd build
cmake .. \
  -DKokkos_ENABLE_OPENMP=ON \
  -DCMAKE_BUILD_TYPE=Debug \
  -DELMXX_DIAG_BINARY_PATH=/path/to/elm_diagnostics.bin
make -j8
ctest --output-on-failure
```

## Tolerance Rationale

| Kernel | rtol | Justification |
|--------|------|---------------|
| SurfaceRadiation | `1e-12` | Pure linear algebra, no iteration |
| CanopyHydrology | `1e-12` | Conditional branches, no iteration |
| SunShadeFractions | `1e-12` | Direct partition, no iteration |
| CanopyTemperature | `1e-12` | Property lookups, no iteration |
| BareGroundFluxes | `1e-10` | 3-iter Monin-Obukhov stability loop |
| CanopyFluxes | `1e-8` | Up to 40 photosynthesis iterations |
| UrbanRadiation | `1e-10` | Iterative LW multi-reflection (50 max iter) + linear SW |
| UrbanFluxes | `1e-10` | 3-iter Monin-Obukhov loop over canyon geometry |

If a kernel fails at its target tolerance, we:
1. Inspect the failing field for systematic offset vs. random noise
2. Check for PFT-indexing or column/patch-level confusion
3. Check for missing input fields (value defaulting to 0)
4. Tighten or relax tolerance only with documented justification

## Implementation Order

| Step | Deliverable | Depends On |
|------|-------------|------------|
| 1 | `DiagnosticReader.h` — binary reader + unit test | — |
| 2 | `ValidationFixture.h` — topology parsing, index remapping | Step 1 |
| 3 | `test_surfrad_val.cpp` — first kernel validation | Steps 1–2 |
| 4 | `test_canhydro_val.cpp` | Steps 1–2 |
| 5 | `test_sunshade_val.cpp` | Steps 1–2 |
| 6 | `test_cantemp_val.cpp` | Steps 1–2 |
| 7 | `test_bgflux_val.cpp` | Steps 1–2 |
| 8 | `test_canflx_val.cpp` | Steps 1–2 |
| 9 | `UrbanValidationFixture.h` — urban topology, per-surface extraction | Steps 1–2 |
| 10 | `test_urbanrad_val.cpp` — urban radiation (LW + SW) | Step 9 |
| 11 | `test_urbanflux_val.cpp` — urban turbulent fluxes (MO loop) | Step 9 |
| 12 | CMake wiring + CI integration | Steps 1–11 |

Steps 3–8 can be developed in any order once the fixture is ready.
Each step should be committed independently with passing tests.

## Cross-References

- **Porting plan:** [porting_plan.md](porting_plan.md) — architecture, phases, design decisions
- **ELMpy DiagnosticReader:** `elmpy/harness/diagnostic_reader.py` — Python reference implementation
- **Fortran diagnostics:** `e3sm/components/elm/src/main/ElmDiagnostics.F90` — binary format source
