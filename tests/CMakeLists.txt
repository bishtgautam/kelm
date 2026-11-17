# Test configuration for kELM
cmake_minimum_required(VERSION 3.16)

# Google Test is included with Kokkos
include_directories(${PROJECT_SOURCE_DIR}/externals/kokkos/tpls/gtest)

# ── Reference binaries for the validation and integration tests ──
# The natural/urban reference defaults to the subset shipped in tests/data
# (2x1 Brazil, timesteps 0,1,10,50,100,200; see tests/data/README.md), so a
# fresh clone compares kELM against ELM without any setup. Point
# KELM_DIAG_BINARY_PATH at a full recording for a longer check, or set it to
# "" to skip those tests.
set(KELM_DIAG_BINARY_PATH
    "${PROJECT_SOURCE_DIR}/tests/data/elm_diag_2x1_brazil.bin" CACHE FILEPATH
    "Path to elm_diagnostics.bin for data-driven validation tests")

# A path that is set but wrong would make every test that reads it skip, and
# CTest reports a skipped googletest as Passed. Stop here instead.
foreach(_kelm_var KELM_DIAG_BINARY_PATH KELM_LAKE_DIAG_BINARY_PATH
                  KELM_URBAN_DIAG_BINARY_PATH KELM_SNICAR_DIAG_BINARY_PATH
                  KELM_SOILHYDRO_DIAG_BINARY_PATH)
    if(${_kelm_var} AND NOT EXISTS "${${_kelm_var}}")
        message(FATAL_ERROR "${_kelm_var}=${${_kelm_var}} does not exist. "
                "Fix the path, or set it to \"\" to skip the tests that use it.")
    endif()
endforeach()

# Add unit tests subdirectory
add_subdirectory(unit)

# Add data-driven validation tests subdirectory
add_subdirectory(validation)

# Add integration tests subdirectory
add_subdirectory(integration)
