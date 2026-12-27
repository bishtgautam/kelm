# Test data

Small reference files that ship with kELM so the tests run on a fresh clone,
with nothing to download or configure. Each entry says where the file came
from and how to make it again.

| File | Size | Used by | CMake variable (default) |
|---|---|---|---|
| `elm_diag_2x1_brazil.bin` | 22 MB | most `test_*_val`, `test_integration`, `test_integration_f` | `KELM_DIAG_BINARY_PATH` |
| `dust_ref_glc4.bin` | 2.9 MB | `test_dust_val` | `KELM_DUST_DIAG_BINARY_PATHS` |
| `dust_ref_gla20_s2.bin` | 1.8 MB | `test_dust_val` | `KELM_DUST_DIAG_BINARY_PATHS` |
| `snicar_aer_ref.bin` | 371 KB | `test_snicar_aer_val` | `KELM_SNICAR_AER_DIAG_BINARY_PATH` |
| `snicar_optics_snow_5bnd.bin` | 345 KB | SNICAR tests | `KELM_SNICAR_OPTICS_PATH` |
| `snicar_optics_aerosol_5bnd.bin` | 1 KB | `test_snicar_aer_val` | `KELM_SNICAR_AEROSOL_OPTICS_PATH` |
| `snicar_aging.bin` | 64 KB | `test_snowage_val` | `KELM_SNICAR_AGING_PATH` |

Any of these can be replaced at configure time by passing the CMake variable,
for example a full recording instead of the subset:
`-DKELM_DIAG_BINARY_PATH=/path/to/elm_diagnostics.bin`. Setting a variable to
`""` skips the tests that use it. A path that is set but does not exist stops
the configure step, because a missing binary would make those tests skip and
CTest would report them as Passed.

## `elm_diag_2x1_brazil.bin`

A subset of an ELM diagnostic recording (the ELMDIAG1 format read by
`src/utils/DiagnosticReader.h`), cut down to the timesteps the tests read.
Records are copied unchanged, so a test gives the same result against this
file as against the full recording.

**Source recording.** 2x1 Brazil, `I1850ELM`, 272 steps, recorded in November
2026 from E3SM branch `bishtgautam/lnd/elm-binaries-for-kelm` at commit
`3508953b3e`. The full recording is 376 MB. The recipe is in
[docs/generating_reference_binaries.md](../../docs/generating_reference_binaries.md).

**Timesteps kept.** 0, 1, 4, 10, 26, 28, 33, 50, 100, 120, 123, 145, 200, 208,
209, 210, 240. These are all the timesteps up to 272 that a test names: for
example 26 and 28 are daytime steps for the photosynthesis checks, and 208 to
210 are the soil-temperature steps. Tests that loop over "every timestep" loop
over these. Steps named above 272 (350, 600, 1219 and later) are snow cases
that need a longer recording with snow; with this file those tests skip.

**Regenerate** after a new recording:

```bash
python3 tests/data/make_reference_subset.py /path/to/elm_diagnostics.bin \
    tests/data/elm_diag_2x1_brazil.bin \
    --steps 0,1,4,10,26,28,33,50,100,120,123,145,200,208,209,210,240
```

The script stops with an error if a requested timestep is missing from the
recording. If you add a test that reads a new timestep, add that step to the
list above and regenerate the file.

**Size.** About 1.3 MB per timestep. Git stores objects compressed, and this
file compresses to about 1.5 MB, so it adds that much to a clone.

**What it does not cover.**

- Lake, snow, urban-dominated and soil-hydrology tests use their own
  references (`KELM_LAKE_…`, `KELM_URBAN_…`, `KELM_SNICAR_…`,
  `KELM_SOILHYDRO_…`). 2x1 Brazil has no lake columns and no snow, so those
  tests skip.
- `test_rootwu_val` skips: it needs `rootwu_in:nlevbed`, which the
  instrumented ELM does not record.
- With this file, 48 of 52 tests pass. The 4 failures are the ones listed in
  [docs/generating_reference_binaries.md](../../docs/generating_reference_binaries.md#known-gaps-with-a-fresh-2x1-brazil-binary),
  the same as with the full recording.

## `snicar_aer_ref.bin`

The 1x1_glc April-1 probe recording (107 MB), cut to the records
`test_snicar_aer_val` reads (`snicar_in/out`, `snowlayer_out:mss_*`) and to the
one vegetated column. It was cut with a one-off script that was not kept; to
redo it, `make_reference_subset.py --labels snicar_,snowlayer_out:mss_` does
the record selection but not the column cut.

## SNICAR tables

`snicar_optics_snow_5bnd.bin` and `snicar_aging.bin` are extracted from ELM's
SNICAR NetCDF input files by
[tools/extract_snicar_tables.py](../../tools/extract_snicar_tables.py); its
header gives the source files and layout. `snicar_optics_aerosol_5bnd.bin`
holds the aerosol Mie parameters for `test_snicar_aer_val`, described in that
test's header comment.

## `dust_ref_glc4.bin`, `dust_ref_gla20_s2.bin`

Recorded by the instrumented ELM (`dust_in`/`dust_out`, 2026-12-02), cut with
`tools/cut_diag_binary.py <in> <out> 0 N dust`.

- `dust_ref_glc4.bin`: glc4 (f19 Greenland, Alaska, Pamir, nhcell), ts 0–24,
  scheme 1. It has natural, glacier, lake and urban (MD, HD) patches, so dry
  deposition is graded on every surface.
- `dust_ref_gla20_s2.bin`: glc_gla20 January, ts 0–48, with
  `dust_emis_scheme = 2`.

## `bgc_ref_*.bin`

ELM BGC boundary recordings (`ElmBgcDiagMod`, `ELM_DIAG`; kELM BGC plan, B1)
on 1x1_brazil `I1850CNPRDCTCBC`, cut to the boundaries and members that
`test_bgc_val` reads:

```bash
python3 components/kelm/tools/cut_bgc_binary.py <window>.bin bgc_ref_<window>.bin \
    0 24 bgc_s0,bgc_s1,bgc_s2,bgc_s3 "$(paste -sd, bgc_ref_members.txt)"
```

The windows come from `cime/scripts/bgc_record_all.sh`, which records them
from the shared spinup (`bgc_spinup_chain.sh`, run 2, on the `_cnp` surface
file with soil P pools). Add a test's members to `bgc_ref_members.txt` and
recut every reference.

- `bgc_ref_ad_cold.bin`: AD cold start (ts 0-24).
- `bgc_ref_ad_y11_jul.bin`, `bgc_ref_ad_y21_jan.bin`, `bgc_ref_ad_y41_jan.bin`:
  AD years 11 (July 1), 21 and 41 (January 1), ts 0-24. They cover the three
  year branches of decomp_rate_constants_cn: year 41 has scalaravg 0.60 and
  the divide active.
- `bgc_ref_nrm_exit.bin`: normal mode from the year-51 AD restart. The exit
  transform is applied at the read.
- `bgc_ref_nrm_y61_jan.bin`: normal year 61, from the end of the 10-year
  normal run.

Every cut keeps ts 0-24 (0 is the startup's first pass; 00Z-12Z, so mostly
local night at 60 W) and boundaries s0-s3, about 5.2 MB each. The full
2-day windows are in `kelm_bgc_refs/bin/` (STATUS.md): point
`KELM_BGC_DIAG_BINARY_PATHS` at them for daytime coverage.

## `phs_ref_*.bin`

ELM plant hydraulics (`use_hydrstress`) on 2x1_brazil, SP mode, cold start,
soil columns only (`create_crop_landunit = .false.`). Recorded by
PhotosynthesisMod (`phs_in`, `phs_par`, `phs_out`) and SoilWaterMovementMod
(`phssink_in`, with `rootwu_in`, `rootwu_out`), cut with
`make_reference_subset.py --labels phs,rootwu_`.

- `phs_ref_brazil.bin`: `clm_params_c180301_phs.nc`, whose kmax, psi50 and ck
  are the same in every plant segment. ts 3,10,26,28,50,92,152,193.
- `phs_ref_synth.bin`: made-up parameters that differ by segment, so that a
  wrong segment index changes the answer, and weaker plants, so that btran
  reaches 0. ts 23,31,36,59,98,126,186,234.

`test_phs_val` reads both; `KELM_PHS_DIAG_BINARY_PATHS` points it at longer
recordings.
