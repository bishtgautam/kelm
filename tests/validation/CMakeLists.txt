# Data-driven validation tests for kELM
# These require elm_diagnostics.bin from a 2x1_brazil case run.
# Lake tests require a separate binary from a brazil_with_lakes case.
#
# Usage:
#   cmake .. -DKELM_DIAG_BINARY_PATH=/path/to/elm_diagnostics.bin
#            -DKELM_LAKE_DIAG_BINARY_PATH=/path/to/lake/elm_diagnostics.bin
#
# KELM_DIAG_BINARY_PATH defaults to the subset shipped in tests/data and is
# set, with an existence check for all the paths below, in tests/CMakeLists.txt.
# Tests skip (GTEST_SKIP) when their binary path is empty.

set(KELM_LAKE_DIAG_BINARY_PATH "" CACHE FILEPATH
    "Path to elm_diagnostics.bin with lake columns for lake validation tests")

# SNICAR validation needs its own reference: a run with use_snicar_frc=.true.,
# which is what makes ELM record the zero-aerosol albsnd_pur/albsni_pur the
# clean-snow port is compared against. The ordinary reference has those fields
# present but identically zero, so pointing this at it would silently compare
# against nothing.
set(KELM_SNICAR_DIAG_BINARY_PATH "" CACHE FILEPATH
    "Path to elm_diagnostics.bin from a use_snicar_frc=.true. run")

# WaterTable/Drainage validation needs its own reference too, for a practical
# reason rather than a physical one: the records it replays only exist in a
# trace taken after 2026-09-03, and the full 4-month trace is 4 GB while
# DiagnosticReader loads whole files into memory. Point this at the trimmed
# subset (watertable_*/drainage_*/colmeta only), not at the full binary.
set(KELM_SOILHYDRO_DIAG_BINARY_PATH "" CACHE FILEPATH
    "Path to an elm_diagnostics binary carrying watertable_*/drainage_* records")

set(KELM_SNICAR_OPTICS_PATH
    "${PROJECT_SOURCE_DIR}/tests/data/snicar_optics_snow_5bnd.bin"
    CACHE FILEPATH "Pure-snow SNICAR Mie table fixture")

# SNICAR WITH aerosol is graded against ELM's real albsnd/flx_abs. Its
# reference ships in the repo: tests/data/snicar_aer_ref.bin is the 1x1_glc
# 04-01 probe cut to the records the test reads (snicar_*, snowlayer_out:mss_*)
# and to the one vegetated column (380 KB), so the test runs in every build.
# Point this at any ordinary ELM binary with snow, sun and aerosol to widen it.
set(KELM_SNICAR_AER_DIAG_BINARY_PATH
    "${PROJECT_SOURCE_DIR}/tests/data/snicar_aer_ref.bin" CACHE FILEPATH
    "Path to an elm_diagnostics binary with snicar_* and snowlayer_out:mss_* records")
# fineTOP case: region05 natural cell 37 (5.24 deg slope, use_finetop_rad on),
# ts 490-530, cut to the same records plus soilflx_in:slope_deg (122 KB).
set(KELM_SNICAR_AER_FINETOP_DIAG_BINARY_PATH
    "${PROJECT_SOURCE_DIR}/tests/data/snicar_aer_finetop_ref.bin" CACHE FILEPATH
    "Path to an elm_diagnostics binary from a use_finetop_rad run, for SNICAR with aerosol")
set(KELM_SNICAR_AEROSOL_OPTICS_PATH
    "${PROJECT_SOURCE_DIR}/tests/data/snicar_optics_aerosol_5bnd.bin"
    CACHE FILEPATH "SNICAR aerosol Mie table fixture")

set(KELM_SNICAR_AGING_PATH
    "${PROJECT_SOURCE_DIR}/tests/data/snicar_aging.bin"
    CACHE FILEPATH "Snow grain-aging best-fit table fixture")

if(KELM_DIAG_BINARY_PATH)
    message(STATUS "Validation tests enabled: ${KELM_DIAG_BINARY_PATH}")
else()
    message(STATUS "KELM_DIAG_BINARY_PATH is empty: validation tests will skip at runtime")
endif()

if(KELM_LAKE_DIAG_BINARY_PATH)
    message(STATUS "Lake validation tests enabled: ${KELM_LAKE_DIAG_BINARY_PATH}")
endif()

if(KELM_SOILHYDRO_DIAG_BINARY_PATH)
    message(STATUS "Soil-hydrology validation enabled: ${KELM_SOILHYDRO_DIAG_BINARY_PATH}")
endif()

# Include paths
include_directories(${PROJECT_SOURCE_DIR}/include)
include_directories(${PROJECT_SOURCE_DIR}/src)
include_directories(${PROJECT_SOURCE_DIR}/externals/kokkos/tpls/gtest/gtest)

set(VAL_TESTS
    test_surfrad_val
    test_canhydro_val
    test_snowwater_val
    test_snowcompaction_val
    test_snowlayers_val
    test_sunshade_val
    test_cantemp_val
    test_bgflux_val
    test_canflx_val
    test_urbanrad_val
    test_urbanflux_val
    test_soiltemp_val
    test_soiltemp_collapse_val
    test_soiltemp_urban_val
    test_soilflx_val
    test_groundheat_val
    test_rootstress_val
    test_soilwater_val
    test_hydrodrain_val
    test_surfruninf_val
    test_rootwu_val
    test_photosyn_val
)

foreach(test ${VAL_TESTS})
    if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/${test}.cpp")
        add_executable(${test} ${test}.cpp)
        target_link_libraries(${test} PRIVATE kelm kokkoscore gtest)
        target_include_directories(${test} PRIVATE
            ${PROJECT_SOURCE_DIR}/include
            ${PROJECT_SOURCE_DIR}/src
            ${CMAKE_CURRENT_SOURCE_DIR}
        )
        target_compile_definitions(${test} PRIVATE
            "KELM_DIAG_BINARY_PATH=\"${KELM_DIAG_BINARY_PATH}\""
        )
        add_test(NAME ${test} COMMAND ${test})
    endif()
endforeach()

# ── Plant hydraulics replay: ELM with use_hydrstress ──
# KELM_PHS_DIAG_BINARY_PATHS: '|'-separated recordings with phs_in/par/out and
# phssink_in records. Defaults to the subsets in tests/data.
if(NOT DEFINED KELM_PHS_DIAG_BINARY_PATHS)
    set(KELM_PHS_DIAG_BINARY_PATHS "${PROJECT_SOURCE_DIR}/tests/data/phs_ref_brazil.bin|${PROJECT_SOURCE_DIR}/tests/data/phs_ref_synth.bin")
endif()
add_executable(test_phs_val test_phs_val.cpp)
target_link_libraries(test_phs_val PRIVATE kelm kokkoscore gtest)
target_compile_definitions(test_phs_val PRIVATE
    "KELM_PHS_DIAG_BINARY_PATHS=\"${KELM_PHS_DIAG_BINARY_PATHS}\"")
add_test(NAME test_phs_val COMMAND test_phs_val)

# ── Urban twin replays (plan Stage 6.7): the urban twin's own binary ──
# KELM_URBAN_DIAG_BINARY_PATH: brazil_urban100 or nhcell_urban, recorded by
# the instrumented ELM (urbanalb_in/out). Unset -> the test skips.
if(KELM_URBAN_DIAG_BINARY_PATH)
    message(STATUS "Urban validation tests enabled: ${KELM_URBAN_DIAG_BINARY_PATH}")
endif()
foreach(test test_urbanalb_val)
    if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/${test}.cpp")
        add_executable(${test} ${test}.cpp)
        target_link_libraries(${test} PRIVATE kelm kokkoscore gtest)
        target_include_directories(${test} PRIVATE
            ${PROJECT_SOURCE_DIR}/include
            ${PROJECT_SOURCE_DIR}/src
            ${CMAKE_CURRENT_SOURCE_DIR}
        )
        target_compile_definitions(${test} PRIVATE
            "KELM_URBAN_DIAG_BINARY_PATH=\"${KELM_URBAN_DIAG_BINARY_PATH}\""
        )
        add_test(NAME ${test} COMMAND ${test})
    endif()
endforeach()

# ── SNICAR validation (separate reference binary + optics fixture) ──
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/test_snicar_val.cpp")
    add_executable(test_snicar_val test_snicar_val.cpp)
    target_link_libraries(test_snicar_val PRIVATE kelm kokkoscore gtest)
    target_include_directories(test_snicar_val PRIVATE
        ${PROJECT_SOURCE_DIR}/include
        ${PROJECT_SOURCE_DIR}/src
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    target_compile_definitions(test_snicar_val PRIVATE
        "KELM_SNICAR_DIAG_BINARY_PATH=\"${KELM_SNICAR_DIAG_BINARY_PATH}\""
        "KELM_SNICAR_OPTICS_PATH=\"${KELM_SNICAR_OPTICS_PATH}\""
    )
    add_test(NAME test_snicar_val COMMAND test_snicar_val)
endif()

# ── SNICAR with aerosol (ordinary reference binary + both optics fixtures) ──
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/test_snicar_aer_val.cpp")
    add_executable(test_snicar_aer_val test_snicar_aer_val.cpp)
    target_link_libraries(test_snicar_aer_val PRIVATE kelm kokkoscore gtest)
    target_include_directories(test_snicar_aer_val PRIVATE
        ${PROJECT_SOURCE_DIR}/include
        ${PROJECT_SOURCE_DIR}/src
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    target_compile_definitions(test_snicar_aer_val PRIVATE
        "KELM_SNICAR_AER_DIAG_BINARY_PATH=\"${KELM_SNICAR_AER_DIAG_BINARY_PATH}\""
        "KELM_SNICAR_AER_FINETOP_DIAG_BINARY_PATH=\"${KELM_SNICAR_AER_FINETOP_DIAG_BINARY_PATH}\""
        "KELM_SNICAR_OPTICS_PATH=\"${KELM_SNICAR_OPTICS_PATH}\""
        "KELM_SNICAR_AEROSOL_OPTICS_PATH=\"${KELM_SNICAR_AEROSOL_OPTICS_PATH}\""
    )
    add_test(NAME test_snicar_aer_val COMMAND test_snicar_aer_val)
    # Exit 77 = reference data missing: report Skipped, never Passed. (Not
    # SKIP_REGULAR_EXPRESSION: a match overrides the exit code, so a run with
    # some cases skipped and others failing would be reported as Skipped.)
    set_tests_properties(test_snicar_aer_val PROPERTIES SKIP_RETURN_CODE 77)
endif()

# ── Snow grain aging (ordinary reference binary + aging fixture) ──
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/test_snowage_val.cpp")
    add_executable(test_snowage_val test_snowage_val.cpp)
    target_link_libraries(test_snowage_val PRIVATE kelm kokkoscore gtest)
    target_include_directories(test_snowage_val PRIVATE
        ${PROJECT_SOURCE_DIR}/include
        ${PROJECT_SOURCE_DIR}/src
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    target_compile_definitions(test_snowage_val PRIVATE
        "KELM_DIAG_BINARY_PATH=\"${KELM_DIAG_BINARY_PATH}\""
        "KELM_SNICAR_AGING_PATH=\"${KELM_SNICAR_AGING_PATH}\""
    )
    add_test(NAME test_snowage_val COMMAND test_snowage_val)
endif()

# ── WaterTable / Drainage (needs the post-2026-09-03 soilhydro records) ──
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/test_soilhydro_val.cpp")
    add_executable(test_soilhydro_val test_soilhydro_val.cpp)
    target_link_libraries(test_soilhydro_val PRIVATE kelm kokkoscore gtest)
    target_include_directories(test_soilhydro_val PRIVATE
        ${PROJECT_SOURCE_DIR}/include
        ${PROJECT_SOURCE_DIR}/src
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    target_compile_definitions(test_soilhydro_val PRIVATE
        "KELM_SOILHYDRO_DIAG_BINARY_PATH=\"${KELM_SOILHYDRO_DIAG_BINARY_PATH}\""
    )
    add_test(NAME test_soilhydro_val COMMAND test_soilhydro_val)
endif()

# ── Integration driver (standalone MPI executable, not a gtest) ──
add_executable(integration_driver integration_driver.cpp)
target_link_libraries(integration_driver
    PRIVATE
    kelm
    Kokkos::kokkos
    MPI::MPI_C
    MPI::MPI_CXX
)
target_include_directories(integration_driver
    PRIVATE
    ${PROJECT_SOURCE_DIR}/include
    ${PROJECT_SOURCE_DIR}/src
)
set_source_files_properties(integration_driver.cpp PROPERTIES LANGUAGE CXX)

# ── Lake validation tests (use a separate binary with lake columns) ──
set(LAKE_VAL_TESTS
    test_lakeflux_val
    test_laketemp_val
    test_lakehydro_val
)

foreach(test ${LAKE_VAL_TESTS})
    if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/${test}.cpp")
        add_executable(${test} ${test}.cpp)
        target_link_libraries(${test} PRIVATE kelm kokkoscore gtest)
        target_include_directories(${test} PRIVATE
            ${PROJECT_SOURCE_DIR}/include
            ${PROJECT_SOURCE_DIR}/src
            ${CMAKE_CURRENT_SOURCE_DIR}
        )
        target_compile_definitions(${test} PRIVATE
            "KELM_LAKE_DIAG_BINARY_PATH=\"${KELM_LAKE_DIAG_BINARY_PATH}\""
        )
        add_test(NAME ${test} COMMAND ${test})
    endif()
endforeach()

# ── Dust (DUSTMod): DustEmission and DustDryDep replayed on every surface ──
# KELM_DUST_DIAG_BINARY_PATHS: '|'-separated dust_in/dust_out binaries. The
# default is the two in-repo cuts: glc4 (natural, glacier, lake and urban
# patches; scheme 1) and glc_gla20 January with dust_emis_scheme = 2. Point
# it at the full recordings (plans/2026_12_02_dust_development_plan.md) to
# widen the sweep.
set(KELM_DUST_DIAG_BINARY_PATHS
    "${PROJECT_SOURCE_DIR}/tests/data/dust_ref_glc4.bin|${PROJECT_SOURCE_DIR}/tests/data/dust_ref_gla20_s2.bin"
    CACHE STRING "'|'-separated elm_diagnostics binaries with dust_in/dust_out records")
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/test_dust_val.cpp")
    add_executable(test_dust_val test_dust_val.cpp)
    target_link_libraries(test_dust_val PRIVATE kelm kokkoscore gtest)
    target_include_directories(test_dust_val PRIVATE
        ${PROJECT_SOURCE_DIR}/include
        ${PROJECT_SOURCE_DIR}/src
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    target_compile_definitions(test_dust_val PRIVATE
        "KELM_DUST_DIAG_BINARY_PATHS=\"${KELM_DUST_DIAG_BINARY_PATHS}\""
    )
    add_test(NAME test_dust_val COMMAND test_dust_val)
    set_tests_properties(test_dust_val PROPERTIES SKIP_RETURN_CODE 77)
endif()

# ── BGC (kELM BGC plan, B4): kernel groups replayed between ElmBgcDiagMod's
# boundary records (bgc_sN). KELM_BGC_DIAG_BINARY_PATHS: '|'-separated
# recordings, by default the in-repo cuts (tools/cut_bgc_binary.py) of the
# run-2 windows (tests/data/README.md): AD cold start, years 11, 21 and 41,
# the normal-mode exit and normal year 61.
set(KELM_BGC_DIAG_BINARY_PATHS
    "${PROJECT_SOURCE_DIR}/tests/data/bgc_ref_ad_cold.bin|${PROJECT_SOURCE_DIR}/tests/data/bgc_ref_ad_y11_jul.bin|${PROJECT_SOURCE_DIR}/tests/data/bgc_ref_ad_y21_jan.bin|${PROJECT_SOURCE_DIR}/tests/data/bgc_ref_ad_y41_jan.bin|${PROJECT_SOURCE_DIR}/tests/data/bgc_ref_nrm_exit.bin|${PROJECT_SOURCE_DIR}/tests/data/bgc_ref_nrm_y61_jan.bin"
    CACHE STRING "'|'-separated ELM BGC boundary recordings")
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/test_bgc_val.cpp")
    add_executable(test_bgc_val test_bgc_val.cpp)
    target_link_libraries(test_bgc_val PRIVATE kelm kokkoscore gtest)
    target_include_directories(test_bgc_val PRIVATE
        ${PROJECT_SOURCE_DIR}/include
        ${PROJECT_SOURCE_DIR}/src
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    target_compile_definitions(test_bgc_val PRIVATE
        "KELM_BGC_DIAG_BINARY_PATHS=\"${KELM_BGC_DIAG_BINARY_PATHS}\""
        "KELM_SPINUP_EXIT_REF=\"${PROJECT_SOURCE_DIR}/tests/data/spinup_exit_ad50.bin\""
    )
    add_test(NAME test_bgc_val COMMAND test_bgc_val)
    set_tests_properties(test_bgc_val PROPERTIES SKIP_RETURN_CODE 77)
endif()
# B7a: CanopyFluxes with the CN Photosynthesis, end to end, on one BGC
# recording (the second in KELM_BGC_DIAG_BINARY_PATHS: AD year 11, July),
# grading the converged psn/lmr BGC reads.
string(REPLACE "|" ";" _kelm_bgc_list "${KELM_BGC_DIAG_BINARY_PATHS}")
list(LENGTH _kelm_bgc_list _kelm_bgc_n)
if(_kelm_bgc_n GREATER 1 AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/test_canflx_val.cpp")
    list(GET _kelm_bgc_list 1 _kelm_canflx_bgc)
    add_executable(test_canflx_bgc_val test_canflx_val.cpp)
    target_link_libraries(test_canflx_bgc_val PRIVATE kelm kokkoscore gtest)
    target_include_directories(test_canflx_bgc_val PRIVATE
        ${PROJECT_SOURCE_DIR}/include
        ${PROJECT_SOURCE_DIR}/src
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    target_compile_definitions(test_canflx_bgc_val PRIVATE
        "KELM_DIAG_BINARY_PATH=\"${_kelm_canflx_bgc}\""
        KELM_CANFLX_BGC
    )
    add_test(NAME test_canflx_bgc_val COMMAND test_canflx_bgc_val)
endif()
# B5: the photosynthesis replay also runs its CN branch on the BGC recordings.
if(TARGET test_photosyn_val)
    target_compile_definitions(test_photosyn_val PRIVATE
        "KELM_BGC_DIAG_BINARY_PATHS=\"${KELM_BGC_DIAG_BINARY_PATHS}\""
    )
endif()
