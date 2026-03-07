# Unit tests
include_directories(${CMAKE_SOURCE_DIR}/include)
include_directories(${CMAKE_SOURCE_DIR}/externals/kokkos/tpls/gtest/gtest)

# Find threading library for gtest
find_package(Threads REQUIRED)

# Build gtest from source (included with Kokkos)
add_library(gtest STATIC
    ${CMAKE_SOURCE_DIR}/externals/kokkos/tpls/gtest/gtest/gtest-all.cc
)
target_include_directories(gtest PUBLIC
    ${CMAKE_SOURCE_DIR}/externals/kokkos/tpls/gtest
)
target_link_libraries(gtest PUBLIC
    Threads::Threads
)

# Test executable for basic create/destroy
add_executable(test_elmxx_basic
    test_create_destroy.cpp
)

target_link_libraries(test_elmxx_basic
    elmxx
    kokkoscore
    gtest
)

# Register the test with CTest
add_test(NAME ELMxxBasicTests COMMAND test_elmxx_basic)
