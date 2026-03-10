# ELMxx

ELMxx is a C++/Kokkos library exposing E3SM Land Model (ELM) physics kernels
through a clean C API with Fortran interface wrappers.  It is designed for
selective reuse of individual ELM kernels outside the full E3SM stack.

## Repository layout

```
include/          Public C header (ELMxx.h) and Fortran module (elmxx_mod.F90)
include/private/  Kernel data-struct headers and Impl headers (internal)
src/              C++ library sources (libelmxx.a)
driver/           Example drivers (C++ and Fortran)
tests/            Validation test suite (CTest)
externals/kokkos  Kokkos submodule
```

## Prerequisites

| Requirement | Version |
|-------------|---------|
| CMake       | ≥ 3.16  |
| C++17 compiler (GCC/Clang/Intel) | — |
| MPI         | any     |
| Fortran 2003 compiler | for the Fortran driver |
| Kokkos      | bundled in `externals/kokkos` |

## Building

```bash
# Clone (with submodules)
git clone <repo-url> elmxx
cd elmxx
git submodule update --init --recursive

# Configure (out-of-source)
cmake -B build -S . \
  -DCMAKE_BUILD_TYPE=Release \
  -DENABLE_OPENMP=ON \
  -DENABLE_SERIAL=ON

# Build everything (library + drivers + tests)
cmake --build build -j8

# Run the test suite
cd build && ctest --output-on-failure
```

### GPU builds

Enable the appropriate Kokkos backend at configure time:

```bash
# CUDA
cmake -B build -S . -DENABLE_CUDA=ON -DENABLE_OPENMP=OFF

# HIP (AMD)
cmake -B build -S . -DENABLE_HIP=ON -DENABLE_OPENMP=OFF
```

### Other CMake options

| Option | Default | Description |
|--------|---------|-------------|
| `ENABLE_OPENMP` | `ON` | Kokkos OpenMP host backend |
| `ENABLE_SERIAL` | `ON` | Kokkos Serial host backend |
| `ENABLE_CUDA` | `OFF` | CUDA device backend |
| `ENABLE_HIP` | `OFF` | HIP/ROCm device backend |
| `ENABLE_SYCL` | `OFF` | SYCL device backend |
| `SINGLE_PRECISION` | `OFF` | Use `float` instead of `double` |
| `LAYOUT_LEFT` | `ON` | Kokkos LayoutLeft (column-major) |
| `LAYOUT_RIGHT` | `OFF` | Kokkos LayoutRight (row-major) |
| `BUILD_TESTING` | `ON` | Build CTest validation suite |

---

## Running the C++ driver

The C++ driver (`elmxx_driver`) reads a pre-recorded ELM diagnostic binary
produced by a Fortran ELM run, exercises the SurfaceRadiation and
UrbanRadiation kernels for every timestep, and compares the C++ results
against the Fortran reference values.

```bash
# Usage
mpirun -n 1 build/driver/elmxx_driver /path/to/elm_diagnostics.bin
```

The diagnostic binary is produced by a standard ELM simulation when the
`ELMDIAG1` history stream is active.  The path recorded in `CMakeCache.txt`
during the configure step is used by the CTest validation tests.

**Expected output (truncated example):**

```
=== ELMxx Driver ===
TimeSeries: 48 timesteps, 2 columns (1 natural, 1 urban)
[ts  0] SurfRad  max_err = 0.0000e+00   UrbanRad max_err = 0.0000e+00
...
PASS: all timesteps within tolerance.
```

---

## Running the Fortran driver

The Fortran driver (`elmxx_driver_f`) runs a hard-coded bare-ground
SurfaceRadiation scenario (1 column, 1 patch, no snow, no vegetation),
prints the computed and expected values, and reports PASS/FAIL.

```bash
# Usage
mpirun -n 1 build/driver/elmxx_driver_f
```

No input files are needed.

**Expected output:**

```
=== ELMxx Fortran Driver ===
MPI Size:  1
Created ELMxx model (1 column, 1 patch)

--- SurfaceRadiation results (bare ground) ---
  fsa    =     545.0000  expected =     545.0000
  fsr    =     105.0000  expected =     105.0000
  sabv   =       0.0000  expected =       0.0000
  sabg   =     545.0000  expected =     545.0000
  parveg =       0.0000  expected =       0.0000
PASS: all values match expected.
Destroyed ELMxx model
```

The scenario uses:
- Incoming SW: VIS direct = 200 W/m², VIS diffuse = 50 W/m²,
  NIR direct = 300 W/m², NIR diffuse = 100 W/m²
- Ground albedo: VIS = 0.10, NIR = 0.20
- Expected absorbed = 650 × (1 − weighted albedo) = 545 W/m²

---

## Running the tests

The CTest suite contains 28 validation tests covering all implemented kernels:

```bash
cd build
ctest --output-on-failure        # run all tests
ctest -R soiltemp                # run only tests matching "soiltemp"
ctest -j4 --output-on-failure    # run in parallel
```

| Test name | Kernel validated |
|-----------|-----------------|
| `test_surfrad_val` | SurfaceRadiation |
| `test_urbanrad_val` | UrbanRadiation |
| `test_canhydro_val` | CanopyHydrology |
| `test_sunshade_val` | CanopySunShadeFractions |
| `test_cantemp_val` | CanopyTemperature |
| `test_bgflux_val` | BareGroundFluxes |
| `test_canflx_val` | CanopyFluxes |
| `test_urbanflux_val` | UrbanFluxes |
| `test_soiltemp_val` | SoilTemperature (non-urban) |
| `test_soiltemp_urban_val` | SoilTemperature (urban) |
| `test_soilflx_val` | SoilFluxes |
| `test_hydrodrain_val` | HydrologyDrainage |
| `test_surfruninf_val` | SurfRunInfil |
| `test_rootwu_val` | RootWaterUpdate |
| `test_lakeflux_val` | LakeFluxes |
| `test_laketemp_val` | LakeTemperature |
| `test_lakehydro_val` | LakeHydrology |
| `test_integration` | End-to-end integration |

---

## C API overview

The library exposes a C API (`ELMxx.h`) usable from C, C++, Fortran, and Python.
Standard workflow:

```c
ELMxxType elm;
ELMxxErrorCode status;

// 1. Create model
ELMxxCreate(numCols, numPatches, numUrbanLandunits, &elm, &status);

// 2. Set inputs
ELMxxSetSnl(elm, snl, numCols, &status);
// ... more setters ...

// 3. Compute kernel
ELMxxComputeSurfaceRadiation(elm, &status);

// 4. Get outputs
ELMxxGetFsa(elm, fsa, numPatches, &status);

// 5. Destroy
ELMxxDestroy(elm, &status);
```

The Fortran module `elmxx_mod` provides identical functionality via
`use elmxx_mod`.  The `ELMxxCallA` macro (defined in `ELMxxFortranMacros.h`)
aborts on non-zero status, simplifying error handling in driver code.
