# Integration test: chains all physics kernels in ELM driver order.
# Requires elm_diagnostics.bin from a 2x1_brazil case run.
#
# Usage:
#   cmake .. -DKELM_DIAG_BINARY_PATH=/path/to/elm_diagnostics.bin

if(NOT DEFINED KELM_DIAG_BINARY_PATH)
    set(KELM_DIAG_BINARY_PATH "" CACHE FILEPATH
        "Path to elm_diagnostics.bin for integration tests")
endif()

include_directories(${PROJECT_SOURCE_DIR}/include)
include_directories(${PROJECT_SOURCE_DIR}/src)
include_directories(${PROJECT_SOURCE_DIR}/externals/kokkos/tpls/gtest/gtest)

# Reuse ValidationFixture from the validation tests directory
include_directories(${PROJECT_SOURCE_DIR}/tests/validation)

# ── Lake integration test (consolidated into test_integration) ──
# LakeIntegrationTest class is compiled into test_integration alongside
# IntegrationTest.  Both KELM_DIAG_BINARY_PATH and KELM_LAKE_DIAG_BINARY_PATH
# are required (may point to different binaries).

if(NOT DEFINED KELM_LAKE_DIAG_BINARY_PATH)
    set(KELM_LAKE_DIAG_BINARY_PATH "" CACHE FILEPATH
        "Path to lake elm_diagnostics.bin for lake integration tests")
endif()

add_executable(test_integration test_integration.cpp)
target_link_libraries(test_integration PRIVATE kelm kokkoscore gtest)
target_include_directories(test_integration PRIVATE
    ${PROJECT_SOURCE_DIR}/include
    ${PROJECT_SOURCE_DIR}/src
    ${PROJECT_SOURCE_DIR}/tests/validation
)
target_compile_definitions(test_integration PRIVATE
    "KELM_DIAG_BINARY_PATH=\"${KELM_DIAG_BINARY_PATH}\""
    "KELM_LAKE_DIAG_BINARY_PATH=\"${KELM_LAKE_DIAG_BINARY_PATH}\""
)
add_test(NAME test_integration COMMAND test_integration)

# ── Fortran integration test ──
# Validates nat/urban and lake physics in Fortran against the diagnostic binary.
# Supports both KELM_DIAG_BINARY_PATH (nat/urban) and KELM_LAKE_DIAG_BINARY_PATH (lake).
add_executable(test_integration_f test_integration_f.F90)
# Some macro-expanded lines exceed gfortran's 132-column free-form limit.
target_compile_options(test_integration_f PRIVATE
    $<$<Fortran_COMPILER_ID:GNU>:-ffree-line-length-none>)
target_link_libraries(test_integration_f
    PRIVATE
    kelm_diagreader_c
    kelm_fortran
    kelm
    Kokkos::kokkos
    MPI::MPI_Fortran
    MPI::MPI_CXX
)
target_include_directories(test_integration_f
    PRIVATE
    ${PROJECT_BINARY_DIR}/mod
    ${PROJECT_SOURCE_DIR}/include/finclude
)
if(KELM_DIAG_BINARY_PATH)
    add_test(NAME test_integration_f
             COMMAND test_integration_f ${KELM_DIAG_BINARY_PATH})
endif()
if(KELM_LAKE_DIAG_BINARY_PATH)
    add_test(NAME test_lake_integration_f
             COMMAND test_integration_f ${KELM_LAKE_DIAG_BINARY_PATH})
endif()
