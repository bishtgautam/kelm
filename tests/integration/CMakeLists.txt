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
