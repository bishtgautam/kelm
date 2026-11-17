# kELM

kELM is a C++/Kokkos implementation of the E3SM Land Model (ELM)
biogeophysics. It is used in two ways:

- **Inside E3SM**, as the `kelm` land component (compsets `IKELM` and
  `I1850KELM`). This repository is the `components/kelm/external_models/kelm`
  submodule of E3SM; there, kELM builds only `libkelm.a` and uses the Kokkos
  that E3SM provides.
- **Standalone**, with its own bundled Kokkos, example drivers and test suite.
  The standalone build is what this README covers.

The library is exposed through a C API (`include/kELM.h`) with Fortran bindings
(`include/kelm_mod.F90`). A whole model step runs through one call,
`kELMRunStep`, which executes the kernels in ELM's driver order. Each kernel
also has its own entry point (`kELMCompute*`).

> kELM was called ELMxx until November 2026. Old build directories configured
> with `-DELMXX_*` cache variables still work; CMake forwards those values to
> the matching `KELM_*` names and prints a deprecation warning.

## Repository layout

```
include/            Public C header (kELM.h), Fortran module (kelm_mod.F90),
                    Fortran helper macros (finclude/kELMFortranMacros.h)
src/main/           Model object, setters/getters, step driver, history, restart
src/biogeophys/     Physics kernels (*Impl.h) and their per-kernel data structs
src/biogeochem/     Satellite phenology
src/data_types/     Packed per-landunit containers (natural, urban, lake, ...)
src/utils/          Kokkos helpers, timers, diagnostic-binary reader
src/f90-mod/        Fortran Kokkos init/finalize bindings
driver/             Example drivers: kelm_driver (C++) and kelm_driver_f (Fortran)
tests/unit/         googletest unit tests (no external data)
tests/validation/   Replay tests against instrumented-ELM reference binaries
tests/integration/  End-to-end tests chaining all kernels
tests/data/         Reference files shipped with the repo, and the script that
                    makes the 2x1 Brazil subset (see tests/data/README.md)
tools/              Code generators and data-extraction scripts
config/             Convenience build script
docs/               Design notes (data_structures.md)
externals/kokkos    Kokkos submodule (E3SM-Project fork, 4.5.1)
```

## Prerequisites

| Requirement | Notes |
|---|---|
| CMake ≥ 3.16 | |
| C++17 compiler | GCC, Clang or AppleClang |
| Fortran compiler | gfortran tested; needed for the Fortran library, driver and test |
| MPI | C, C++ and Fortran bindings (e.g. Open MPI, MPICH) |
| Python 3 | optional; enables the `RestartRegistrySync` test |
| Kokkos | bundled as a submodule in `externals/kokkos` |

## Getting the code

```bash
git clone --recursive git@github.com:bishtgautam/kelm.git
cd kelm
# If you cloned without --recursive:
git submodule update --init --recursive
```

Until the GitHub repository is renamed, the URL is
`git@github.com:bishtgautam/elmxx.git`.

## Building the standalone library, drivers and tests

The build is a normal out-of-source CMake build. The default backends are
Serial plus OpenMP.

### Linux, or any compiler with OpenMP

```bash
CC=mpicc CXX=mpicxx FC=mpif90 \
cmake -B build -S . -DCMAKE_BUILD_TYPE=Release
cmake --build build -j8
```

### macOS with AppleClang (no OpenMP)

AppleClang has no OpenMP, so turn that backend off and build Serial-only:

```bash
export SDKROOT=$(xcrun --show-sdk-path)   # lets gfortran's linker find the SDK
CC=mpicc CXX=mpicxx FC=mpif90 \
cmake -B build -S . -DCMAKE_BUILD_TYPE=Release -DENABLE_OPENMP=OFF
cmake --build build -j8
```

Make sure your `mpicxx` wraps AppleClang (`mpicxx --version`). If Homebrew's
LLVM (`/opt/homebrew/opt/llvm/bin`) is first on `PATH`, the wrapper picks up
its `clang++` and the build fails with *"<cstdio> tried including <stdio.h>
but didn't find libc++'s <stdio.h> header"*. Remove it from `PATH` for the
build.

### macOS with Homebrew GCC (OpenMP)

`config/build_standalone.sh` configures with the newest Homebrew `g++-N`,
enables OpenMP, builds, and runs the tests:

```bash
./config/build_standalone.sh            # builds in ./build
./config/build_standalone.sh /tmp/kb    # or in a directory of your choice
```

On Linux the script uses the default compilers.

### Build products

| Path in the build directory | What it is |
|---|---|
| `src/libkelm.a` | C++ library |
| `src/libkelm_fortran.a`, `mod/` | Fortran bindings library and `.mod` files |
| `driver/kelm_driver` | C++ example driver |
| `driver/kelm_driver_f` | Fortran example driver |
| `tests/...` | Test executables (registered with CTest) |

### CMake options

| Option | Default | Description |
|---|---|---|
| `ENABLE_SERIAL` | `ON` | Kokkos Serial backend |
| `ENABLE_OPENMP` | `ON` | Kokkos OpenMP backend |
| `ENABLE_CUDA` | `OFF` | Kokkos CUDA backend |
| `ENABLE_HIP` | `OFF` | Kokkos HIP backend |
| `ENABLE_SYCL` | `OFF` | Kokkos SYCL backend |
| `SINGLE_PRECISION` | `OFF` | Use `float` instead of `double` |
| `LAYOUT_LEFT` / `LAYOUT_RIGHT` | `ON` / `OFF` | Kokkos view layout |
| `BUILD_TESTING` | `ON` | Build the CTest suite |
| `KELM_PACER_DIR`, `KELM_GPTL_INCLUDE_DIRS` | unset | Enable the C++ timers through Pacer/GPTL (E3SM sets these); unset, the timers are no-ops |

For a GPU build, turn on the device backend, e.g.
`-DENABLE_CUDA=ON -DENABLE_OPENMP=OFF` or `-DENABLE_HIP=ON -DENABLE_OPENMP=OFF`.

## Running the tests

```bash
cd build
ctest --output-on-failure          # everything
ctest -j8 --output-on-failure      # in parallel
ctest -R soiltemp                  # only tests whose name matches "soiltemp"
ctest -N                           # list tests without running them
```

The suite has three groups.

**Unit tests** (`tests/unit`, e.g. `SurfaceRadiationTests`, `CanopyFluxesTests`,
`SnowMultilayerTests`, `HistoryTests`, `RestartRegistryTests`). These need no
external data and always run. `RestartRegistrySync` checks that the generated
restart field list (`src/main/RestartRegistry.inc`) matches the container
headers; if it fails, regenerate it with `python3 tools/gen_restart_registry.py`.

**Validation tests** (`tests/validation`, named `test_<label>_val`). Each test
replays inputs recorded by an instrumented Fortran ELM run and compares the
kELM kernel's outputs with ELM's.
[tests/validation/README.md](tests/validation/README.md) maps each test to its
ELM subroutine and kELM kernel.

Most of them run out of the box against
`tests/data/elm_diag_2x1_brazil.bin`, a 22 MB subset of a 2x1 Brazil
recording that keeps only the timesteps the tests read.
[tests/data/README.md](tests/data/README.md) says how it was made and how to
regenerate it. `test_snicar_aer_val` also uses a shipped reference. The
remaining tests need their own reference binaries, given at configure time:

| CMake variable | Reference binary | Tests that use it |
|---|---|---|
| `KELM_DIAG_BINARY_PATH` | natural/urban case; defaults to the shipped 2x1 Brazil subset | most `*_val`, `test_integration`, `test_integration_f` |
| `KELM_LAKE_DIAG_BINARY_PATH` | from a case with lake columns | `test_lake*_val`, lake integration |
| `KELM_URBAN_DIAG_BINARY_PATH` | from an urban case (`urbanalb_*` records) | `test_urbanalb_val` |
| `KELM_SNICAR_DIAG_BINARY_PATH` | from a `use_snicar_frc=.true.` run | `test_snicar_val` |
| `KELM_SOILHYDRO_DIAG_BINARY_PATH` | trimmed binary with `watertable_*`/`drainage_*` records | `test_soilhydro_val` |

```bash
cmake -B build -S . \
  -DKELM_DIAG_BINARY_PATH=/path/to/elm_diagnostics.bin \
  -DKELM_LAKE_DIAG_BINARY_PATH=/path/to/lake/elm_diagnostics.bin
```

A path that is set but does not exist stops the configure step. A path set to
`""` makes the tests that use it skip, and **CTest reports a skipped
googletest as Passed**, so read the test output for `SKIPPED` before taking a
green run as agreement with ELM. With the default settings the lake, snow,
urban-dominated and soil-hydrology tests skip, because their references are
not shipped.

Against the shipped subset, 48 of 52 tests pass. The 4 known failures are
listed in
[docs/generating_reference_binaries.md](docs/generating_reference_binaries.md#known-gaps-with-a-fresh-2x1-brazil-binary).

**Integration tests** (`tests/integration`). `test_integration` (C++) chains
all kernels in ELM's driver order against the reference binaries.
`test_integration_f` and `test_lake_integration_f` do the same through the
Fortran bindings; they are registered only when their binary path is set.

Agreement with ELM is checked against tolerances, not bit-for-bit: kELM is an
independent implementation, so exact equality is not expected.

## Running the example drivers

Both drivers read an ELM diagnostic binary and run the full physics sequence
for every recorded timestep.

```bash
mpirun -n 1 build/driver/kelm_driver   /path/to/elm_diagnostics.bin
mpirun -n 1 build/driver/kelm_driver_f /path/to/elm_diagnostics.bin
```

To try them without making a recording, pass the shipped subset,
`tests/data/elm_diag_2x1_brazil.bin`.

The C++ driver prints the problem size, one line per timestep, and
`Done (N timesteps)`. The Fortran driver prints the same, preceded by
`=== kELM Fortran Driver ===`.

On a laptop, Open MPI may need its shared-memory transport selected
explicitly: `mpirun --mca pml ob1 --mca btl self,sm -n 1 ...`.

### Producing a diagnostic binary

Reference binaries come from an instrumented ELM on the E3SM branch
`bishtgautam/lnd/elm-binaries-for-kelm`, run with the `ELM_DIAG` environment
variable set. A standard ELM run does not produce one.
[docs/generating_reference_binaries.md](docs/generating_reference_binaries.md)
gives the full recipe.

## Using the C API

```c
#include "kELM.h"

kELMType elm;
kELMErrorCode status;

kELMKokkosInitialize();                          /* once per process   */
kELMCreate(numCols, numPatches, numUrbanLandunits, &elm, &status);

kELMSetSnl(elm, snl, numCols, &status);          /* set inputs ...     */
kELMComputeSurfaceRadiation(elm, &status);       /* ... run a kernel   */
kELMGetFsa(elm, fsa, numPatches, &status);       /* ... read outputs   */

kELMDestroy(&elm, &status);
kELMKokkosFinalize();
```

To run a whole step instead of individual kernels, use `kELMRunStep`. Its
inputs and the step-hook interface are documented in `include/kELM.h`;
`driver/driver.cpp` shows the full setup.

From Fortran, `use kelm_mod` gives the same calls. `finclude/kELMFortranMacros.h`
defines `kELMCallA(...)`, which calls a routine and aborts on a non-zero
`status`.

## Further reading

- [tests/validation/README.md](tests/validation/README.md): validation test → ELM subroutine → kELM kernel map
- [docs/generating_reference_binaries.md](docs/generating_reference_binaries.md): how to make the ELM reference binaries the tests read
- [docs/data_structures.md](docs/data_structures.md): how model state is laid out in Kokkos views
- Every kernel names its ELM origin in a comment (`// ELM: SoilTemperatureMod :: Phasechange_beta`);
  `grep -rn "ELM: .*:: <subroutine>" src/` finds the port of any ELM subroutine.
