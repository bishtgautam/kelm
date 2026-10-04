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
produced by a Fortran ELM run and executes the full ELM physics sequence
(SurfaceRadiation → UrbanRadiation → CanopyHydrology → CanopySunShadeFractions
→ CanopyTemperature → BareGroundFluxes → CanopyFluxes → UrbanFluxes →
LakeFluxes → LakeTemperature → SoilTemperature → SoilFluxes → SurfaceRunoffInfiltration
→ RootWaterUpdate → HydrologyDrainage → LakeHydrology) for every timestep.

```bash
# Usage
mpirun -n 1 build/driver/elmxx_driver /path/to/elm_diagnostics.bin
```

The diagnostic binary is produced by a standard ELM simulation when the
`ELMDIAG1` history stream is active.  The path recorded in `CMakeCache.txt`
during the configure step is used by the CTest validation tests.

**Expected output (example — numbers depend on the binary):**

```
ELMxx driver: 2 natural cols, 3 patches, 2 urban LUs, 1 lake cols, 48 timesteps
  Timestep 0 complete
  Timestep 47 complete
Done (48 timesteps)
```

---

## Running the Fortran driver

The Fortran driver (`elmxx_driver_f`) mirrors the C++ driver exactly: it reads
the same ELM diagnostic binary and runs the identical full physics sequence
through the Fortran-language C API bindings.

```bash
# Usage
mpirun -n 1 build/driver/elmxx_driver_f /path/to/elm_diagnostics.bin
```

**Expected output (example — numbers depend on the binary):**

```
 === ELMxx Fortran Driver ===
 MPI Size:  1
 Reading: /path/to/elm_diagnostics.bin
  Timesteps: 48  NatCols: 2  NatPatches: 3  UrbanLuns: 2
  LakeCols: 1  LakePatches: 1  LakeTopo: 1  LakeGC: 1
  Timestep 0 complete
  Timestep 47 complete
```

---

## Running the tests

The CTest suite contains 28 tests (10 unit + 17 data-driven validation + 1
end-to-end integration) covering all implemented kernels:

```bash
cd build
ctest --output-on-failure        # run all tests
ctest -R soiltemp                # run only tests matching "soiltemp"
ctest -R lake                    # run only lake tests
ctest -j4 --output-on-failure    # run in parallel
```

**Unit tests** (googletest, no external data required):

| Test name | Coverage |
|-----------|----------|
| `ELMxxBasicTests` | ELMxxCreate / ELMxxDestroy / error codes |
| `SurfaceRadiationTests` | SurfaceRadiation |
| `UrbanRadiationTests` | UrbanRadiation |
| `CanopyHydrologyTests` | CanopyHydrology |
| `CanopySunShadeFractionsTests` | CanopySunShadeFractions |
| `CanopyTemperatureTests` | CanopyTemperature |
| `MoninObukhovTests` | Monin-Obukhov similarity |
| `BareGroundFluxesTests` | BareGroundFluxes |
| `CanopyFluxesTests` | CanopyFluxes |
| `UrbanFluxesTests` | UrbanFluxes |

**Data-driven validation tests** (compare against Fortran ELM reference binary):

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
| `test_surfruninf_val` | SurfaceRunoffInfiltration |
| `test_rootwu_val` | RootWaterUpdate |
| `test_lakeflux_val` | LakeFluxes |
| `test_laketemp_val` | LakeTemperature |
| `test_lakehydro_val` | LakeHydrology |
| `test_integration` | End-to-end (all kernels chained) |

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
