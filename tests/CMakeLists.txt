# Test configuration for ELMxx
cmake_minimum_required(VERSION 3.16)

# Google Test is included with Kokkos
include_directories(${PROJECT_SOURCE_DIR}/externals/kokkos/tpls/gtest)

# Add unit tests subdirectory
add_subdirectory(unit)

# Add data-driven validation tests subdirectory
add_subdirectory(validation)

# Add integration tests subdirectory
add_subdirectory(integration)
