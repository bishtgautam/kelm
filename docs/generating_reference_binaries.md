# Generating ELM reference binaries

kELM's validation and integration tests compare kELM against Fortran ELM. The
ELM side comes from a *diagnostic binary* (`elm_diagnostics.bin`): a record of
the inputs and outputs of each ELM physics routine at every timestep, written
by an instrumented ELM. This note describes how to produce one.

## Where the instrumentation lives

The instrumented ELM is on the E3SM branch
**`bishtgautam/lnd/elm-binaries-for-kelm`** in
[github.com/bishtgautam/e3sm](https://github.com/bishtgautam/e3sm).

- It is E3SM master (`a899004464`, 2026-08-13) plus a self-contained series of
  commits that touch only `components/elm`: `src/main/ElmDiagnostics.F90`
  (the writer) and recording calls in about 20 physics modules.
- `bishtgautam/lnd/kelm`, the branch that adds kELM as an E3SM land component,
  is built on top of it. So one checkout can both produce a reference from ELM
  (an `I1850ELM` case) and run kELM (an `I1850KELM` case) from the same ELM
  source.
- **Recording is off by default.** Nothing is written unless the environment
  variable `ELM_DIAG` is set when the model runs. With it unset, the model's
  results are bit-for-bit those of plain ELM. (Checked: a 48-step 2x1 Brazil
  run gives identical restart-file data with recording on and off.)

Binaries made before November 2026 came from the older branch
`bishtgautam/lnd/python` (based on E3SM master of 2026-02-22). That branch is
kept as an archive and is no longer developed.

## Recipe: 2x1 Brazil reference

This is the case most validation tests are written against
(`KELM_DIAG_BINARY_PATH`). The commands below were run on a macOS laptop
(machine `PNNL-L07D666226`, compiler `gnu11`, Open MPI). Change the machine,
compiler and data paths for your system.

```bash
# 1. Check out the instrumented branch (or bishtgautam/lnd/kelm, which contains it)
git clone -b bishtgautam/lnd/elm-binaries-for-kelm git@github.com:bishtgautam/e3sm.git
cd e3sm && git submodule update --init cime externals/mct externals/scorpio \
    externals/scorpio_classic components/elm/src/external_models/fates \
    components/elm/src/external_models/mpp components/elm/src/external_models/sbetr

# 2. Create the case. Use the MCT driver: the default MOAB driver cannot read
#    the 2x1 domain file.
D=/path/to/2x1_brazil      # holds domain_2x1_brazil_c260222.nc and surfdata_2x1_brazil_c260222.nc
cd cime/scripts
./create_newcase --case $CASE --res ELM_USRDAT --compset I1850ELM \
    --mach PNNL-L07D666226 --compiler gnu11 --driver mct
cd $CASE
./xmlchange DATM_CLMNCEP_YR_END=1948,PIO_TYPENAME=netcdf,MPILIB=openmpi,PIO_VERSION=2,NTASKS=1
./xmlchange RUNDIR=$PWD/run,EXEROOT=$PWD/bld
./xmlchange LND_DOMAIN_PATH=$D,ATM_DOMAIN_PATH=$D
./xmlchange LND_DOMAIN_FILE=domain_2x1_brazil_c260222.nc,ATM_DOMAIN_FILE=domain_2x1_brazil_c260222.nc
./xmlchange STOP_OPTION=nsteps,STOP_N=272
echo "fsurdat = '$D/surfdata_2x1_brazil_c260222.nc'" >> user_nl_elm

# 3. Build
./case.setup && ./case.build

# 4. Run with recording on. ELM_DIAG must be set in the environment the model
#    process itself sees; for a batch job that is the job's environment.
export ELM_DIAG=$PWD/run/elm_diagnostics.bin
./case.submit
```

The direct `mpirun` launch in the macOS section below is the form that has
been tested; check that `elm_diagnostics.bin` appears after the first few
steps whichever way you launch.

**Run length.** The tests read fixed timesteps (50, 100 and 200), so the run
must be at least 201 steps; 272 is what the existing tests were written
against. A shorter run makes those tests fail with
`DiagnosticReader::get: not found (50, ...)`.

**Size.** A recording grows quickly: about 67 MB for 48 steps and 376 MB for
272 steps on this 2-gridcell case, or roughly 1 GB per simulated month per
column. The reader loads the whole file into memory.

**macOS: running without `case.submit`.** On a laptop `case.submit` may fail
before the model starts with *"at least one node does NOT support binding
processes to cpus"*, because the machine's `mpirun` arguments include
`--bind-to`, which macOS does not support. In that case `case.submit` has
still staged the namelists in `run/`, so launch the executable directly.
Open MPI only passes `ELM_DIAG` to the model if you name it with `-x`:

```bash
cd $CASE/run
ELM_DIAG=$PWD/elm_diagnostics.bin \
  mpirun --mca pml ob1 --mca btl self,sm -x ELM_DIAG -np 1 ../bld/e3sm.exe
grep -c 'SUCCESSFUL TERMINATION' cpl.log.*     # expect 1
```

## Using the binary in kELM's tests

kELM ships a 22 MB subset of a 2x1 Brazil recording,
`tests/data/elm_diag_2x1_brazil.bin`, and `KELM_DIAG_BINARY_PATH` points to
it by default. After a new recording, regenerate the subset with
`tests/data/make_reference_subset.py`; [tests/data/README.md](../tests/data/README.md)
gives the command and the timesteps to keep.

To test against a full recording instead, or to point another test group at
its reference, set the matching CMake variable when configuring kELM (see the
README) and rebuild:

```bash
cmake -B build -S . -DKELM_DIAG_BINARY_PATH=/path/to/elm_diagnostics.bin
cmake --build build -j8 && (cd build && ctest --output-on-failure)
```

| CMake variable | Kind of case |
|---|---|
| `KELM_DIAG_BINARY_PATH` | natural + urban columns, e.g. the 2x1 Brazil recipe above |
| `KELM_LAKE_DIAG_BINARY_PATH` | a grid with lake columns (the same recipe with a lake surface dataset) |
| `KELM_URBAN_DIAG_BINARY_PATH` | an urban-dominated grid (records `urbanalb_*`) |
| `KELM_SNICAR_DIAG_BINARY_PATH` | a snowy case run with `use_snicar_frc = .true.` in `user_nl_elm` |
| `KELM_SOILHYDRO_DIAG_BINARY_PATH` | any case, trimmed with `make_reference_subset.py --steps all --labels watertable_,drainage_,colmeta` |

Only the 2x1 Brazil recipe has been run on the new branch so far. The others
use the same steps with a different grid, surface dataset or namelist; their
exact settings have not been written down yet.

## Known gaps with a fresh 2x1 Brazil binary

Against a binary made with the recipe above (November 2026), or the subset
shipped in `tests/data`, 48 of 52 tests pass. The four failures are kELM-side
test issues, not recording problems:

- `HistoryTests`: expects 43 default history fields and finds 156. Fails with
  or without a binary.
- `test_hydrodrain_val`, `test_integration`: compare urban runoff
  (`qflx_runoff_u`) over every non-lake column. Since kELM stopped carrying
  ELM's urban/rural flux splits on its natural surface (kELM commit
  `6dbaf6c`), kELM reports zero there, while ELM's urban columns do not.
- `test_groundheat_val`: needs at least two snow-covered timesteps, and 2x1
  Brazil has none. It needs a snowy reference.

One test passes only because it skips: `test_rootwu_val` needs
`rootwu_in:nlevbed`, which the instrumented ELM does not record. Adding that
record on `elm-binaries-for-kelm` would let it run.

## Adding recording for a new routine

Recording calls go in the ELM routine on `bishtgautam/lnd/elm-binaries-for-kelm`,
inside an `if (diag_enabled) then ... end if` block, before and after the
physics:

```fortran
use ElmDiagnostics, only : diag_enabled, diag_snapshot_1d
...
if (diag_enabled) then
   call diag_snapshot_1d('mykernel_in:t_grnd', t_grnd(bounds%begc:bounds%endc), nc)
end if
```

Labels are `<routine>_in:<variable>` and `<routine>_out:<variable>`; kELM's
tests look records up by these labels and by timestep. Commit recording
changes on `elm-binaries-for-kelm` only, then rebase `bishtgautam/lnd/kelm`
onto it, so the instrumentation stays a separate layer that can be dropped
from the kELM branch.
