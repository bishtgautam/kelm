# Integration test: chains all physics kernels in ELM driver order.
# Requires elm_diagnostics.bin from a 2x1_brazil case run.
#
# Usage:
#   cmake .. -DELMXX_DIAG_BINARY_PATH=/path/to/elm_diagnostics.bin

if(NOT DEFINED ELMXX_DIAG_BINARY_PATH)
    set(ELMXX_DIAG_BINARY_PATH "" CACHE FILEPATH
        "Path to elm_diagnostics.bin for integration tests")
endif()

include_directories(${CMAKE_SOURCE_DIR}/include)
include_directories(${CMAKE_SOURCE_DIR}/include/private)
include_directories(${CMAKE_SOURCE_DIR}/externals/kokkos/tpls/gtest/gtest)

# Reuse ValidationFixture from the validation tests directory
include_directories(${CMAKE_SOURCE_DIR}/tests/validation)

add_executable(test_integration test_integration.cpp)
target_link_libraries(test_integration PRIVATE elmxx kokkoscore gtest)
target_include_directories(test_integration PRIVATE
    ${CMAKE_SOURCE_DIR}/include
    ${CMAKE_SOURCE_DIR}/include/private
    ${CMAKE_SOURCE_DIR}/tests/validation
)
target_compile_definitions(test_integration PRIVATE
    "ELMXX_DIAG_BINARY_PATH=\"${ELMXX_DIAG_BINARY_PATH}\""
)
add_test(NAME test_integration COMMAND test_integration)

# ── Lake integration test ──
# Chains LakeFluxes → LakeTemperature → LakeHydrology using the lake binary.
# Requires elm_diagnostics.bin from a brazil_with_lakes case run.

if(NOT DEFINED ELMXX_LAKE_DIAG_BINARY_PATH)
    set(ELMXX_LAKE_DIAG_BINARY_PATH "" CACHE FILEPATH
        "Path to lake elm_diagnostics.bin for lake integration tests")
endif()

add_executable(test_lake_integration test_lake_integration.cpp)
target_link_libraries(test_lake_integration PRIVATE elmxx kokkoscore gtest)
target_include_directories(test_lake_integration PRIVATE
    ${CMAKE_SOURCE_DIR}/include
    ${CMAKE_SOURCE_DIR}/include/private
    ${CMAKE_SOURCE_DIR}/tests/validation
)
target_compile_definitions(test_lake_integration PRIVATE
    "ELMXX_LAKE_DIAG_BINARY_PATH=\"${ELMXX_LAKE_DIAG_BINARY_PATH}\""
)
add_test(NAME test_lake_integration COMMAND test_lake_integration)

# ── Fortran integration test ──
# Validates nat/urban and lake physics in Fortran against the diagnostic binary.
# Supports both ELMXX_DIAG_BINARY_PATH (nat/urban) and ELMXX_LAKE_DIAG_BINARY_PATH (lake).
add_executable(test_integration_f test_integration_f.F90)
target_link_libraries(test_integration_f
    PRIVATE
    elmxx_diagreader_c
    elmxx_fortran
    elmxx
    Kokkos::kokkos
    MPI::MPI_Fortran
    MPI::MPI_CXX
)
target_include_directories(test_integration_f
    PRIVATE
    ${CMAKE_BINARY_DIR}/mod
    ${CMAKE_SOURCE_DIR}/include/finclude
)
if(ELMXX_DIAG_BINARY_PATH)
    add_test(NAME test_integration_f
             COMMAND test_integration_f ${ELMXX_DIAG_BINARY_PATH})
endif()
if(ELMXX_LAKE_DIAG_BINARY_PATH)
    add_test(NAME test_lake_integration_f
             COMMAND test_integration_f ${ELMXX_LAKE_DIAG_BINARY_PATH})
endif()
