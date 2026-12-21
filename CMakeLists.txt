cmake_minimum_required(VERSION 3.16 FATAL_ERROR)
project(kELM LANGUAGES CXX C Fortran)

# Set C++ standard
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Prevent CMake from adding SDK include paths that conflict with compiler's
# standard library on macOS when using non-Apple compilers.
#
# This must NOT be done for AppleClang. Clearing the implicit-include list stops
# CMake recognising the SDK's usr/include as implicit, so anything that adds it
# as an include directory (Kokkos's libdl TPL check finds dlfcn.h there) leaks
# through as an explicit -isystem. That places the C headers ahead of libc++'s
# and every <cstdio>/<cstddef>/<cctype> include then fails with "tried including
# <stdio.h> but didn't find libc++'s <stdio.h> header". AppleClang already
# resolves the SDK correctly on its own.
if(APPLE AND NOT CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang")
    set(CMAKE_CXX_IMPLICIT_INCLUDE_DIRECTORIES "")
    set(CMAKE_C_IMPLICIT_INCLUDE_DIRECTORIES "")

    # macOS SDK 26 headers (mach/port.h) define
    #     xnu_static_assert_struct_size(...) -> _Static_assert(...)
    # and mach/message.h uses it at file scope. _Static_assert is C11; clang
    # accepts it in C++ as an extension, GCC's C++ frontend does not, so any C++
    # translation unit that reaches a mach header fails to parse. In this project
    # that is googletest (gtest-all.cc includes mach/mach_init.h for timing),
    # which otherwise makes the whole test suite unbuildable with Homebrew GCC.
    #
    # static_assert(expr, msg) is the exact C++ spelling of the same construct,
    # so the mapping is faithful. C is untouched -- _Static_assert is standard
    # there and redefining it would be wrong.
    if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
        add_compile_definitions(
            $<$<COMPILE_LANGUAGE:CXX>:_Static_assert=static_assert>)
    endif()
endif()

# Options for Kokkos backends
option(ENABLE_CUDA "Enable CUDA backend" OFF)
option(ENABLE_HIP "Enable HIP backend" OFF)
option(ENABLE_SYCL "Enable SYCL backend" OFF)
option(ENABLE_OPENMP "Enable OpenMP backend" ON)
option(ENABLE_SERIAL "Enable Serial backend" ON)
option(SINGLE_PRECISION "Use single precision" OFF)
option(LAYOUT_RIGHT "Use LayoutRight" OFF)
option(LAYOUT_LEFT "Use LayoutLeft" ON)

# Find MPI
find_package(MPI REQUIRED)

# ---------------------------------------------------------------------------
# Kokkos: either provided by a parent build (E3SM, via EKAT) or built here
# from the bundled submodule for standalone use.
#
# KELM_STANDALONE gates everything that only makes sense outside E3SM: the
# bundled Kokkos, the example drivers, and the test suite (whose googletest
# lives inside the Kokkos submodule at externals/kokkos/tpls/gtest and is
# therefore unavailable when Kokkos comes from elsewhere).
#
# kELM's bundled Kokkos and EKAT's are the same E3SM-Project/kokkos fork at
# version 4.5.1, two commits apart, so either satisfies kELM identically.
# ---------------------------------------------------------------------------
if (TARGET Kokkos::kokkos)
    set(KELM_STANDALONE FALSE)
    message(STATUS "kELM: using Kokkos provided by the parent build")
else()
    set(KELM_STANDALONE TRUE)
    message(STATUS "kELM: building bundled Kokkos from externals/kokkos")

    set(Kokkos_ENABLE_SERIAL ${ENABLE_SERIAL} CACHE BOOL "Enable Serial backend")
    set(Kokkos_ENABLE_OPENMP ${ENABLE_OPENMP} CACHE BOOL "Enable OpenMP backend")
    set(Kokkos_ENABLE_CUDA ${ENABLE_CUDA} CACHE BOOL "Enable CUDA backend")
    set(Kokkos_ENABLE_HIP ${ENABLE_HIP} CACHE BOOL "Enable HIP backend")
    set(Kokkos_ENABLE_SYCL ${ENABLE_SYCL} CACHE BOOL "Enable SYCL backend")

    add_subdirectory(externals/kokkos)
endif()

# Include directories
include_directories(${PROJECT_SOURCE_DIR}/include)
if (KELM_STANDALONE)
    # When Kokkos is provided by the parent build, the Kokkos::kokkos target
    # carries its own usage requirements and this path does not exist.
    include_directories(${PROJECT_SOURCE_DIR}/externals/kokkos/core/src)
endif()

# Add compile definitions based on options
if(ENABLE_CUDA)
    add_compile_definitions(ENABLE_CUDA)
endif()
if(ENABLE_HIP)
    add_compile_definitions(ENABLE_HIP)
endif()
if(ENABLE_SYCL)
    add_compile_definitions(ENABLE_SYCL)
endif()
if(ENABLE_OPENMP)
    add_compile_definitions(ENABLE_OPENMP)
endif()
if(ENABLE_SERIAL)
    add_compile_definitions(ENABLE_SERIAL)
endif()
if(SINGLE_PRECISION)
    add_compile_definitions(SINGLE_PRECISION)
endif()

# Round as ELM does: no fused multiply-add. Clang contracts a + b*c into one
# FMA by default (-ffp-contract=on), even at -O0, while gfortran contracts
# nothing at -O0 -- the optimization E3SM's gnu macros give ELM. One rounding
# instead of two moves `cgrnds + htvp*cgrndl` by an ULP, enough to put t_grnd
# on the other side of tfrz and flip SoilFluxes' frost/dew branch.
option(KELM_FP_CONTRACT_OFF "Compile kELM C++ with -ffp-contract=off" ON)
if(KELM_FP_CONTRACT_OFF AND CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
    add_compile_options($<$<COMPILE_LANGUAGE:CXX>:-ffp-contract=off>)
endif()
if(LAYOUT_RIGHT)
    add_compile_definitions(LAYOUT_RIGHT)
elseif(LAYOUT_LEFT)
    add_compile_definitions(LAYOUT_LEFT)
endif()

# Add src subdirectory to build libkelm.a
add_subdirectory(src)

# Example drivers and the test suite are standalone-only: E3SM needs just
# libkelm.a, and the tests depend on googletest vendored inside the Kokkos
# submodule (externals/kokkos/tpls/gtest).
if (KELM_STANDALONE)
    # Add driver subdirectory
    add_subdirectory(driver)

    # Add tests (optional, controlled by BUILD_TESTING)
    option(BUILD_TESTING "Build tests" ON)
    if(BUILD_TESTING)
        enable_testing()
        # The diag-path cache variables were ELMXX_* before the rename to
        # kELM. An unrecognized name is silently ignored and the data-driven
        # tests then skip and report Passed, so forward an old -DELMXX_* value
        # to its KELM_* name (unless that is set) and say so.
        foreach(_kelm_suffix DIAG_BINARY_PATH LAKE_DIAG_BINARY_PATH
                             SNICAR_DIAG_BINARY_PATH SOILHYDRO_DIAG_BINARY_PATH)
            if(ELMXX_${_kelm_suffix})
                if(NOT KELM_${_kelm_suffix})
                    set(KELM_${_kelm_suffix} "${ELMXX_${_kelm_suffix}}"
                        CACHE FILEPATH "" FORCE)
                endif()
                message(WARNING "ELMXX_${_kelm_suffix} is deprecated; use "
                        "KELM_${_kelm_suffix}. Using "
                        "KELM_${_kelm_suffix}=${KELM_${_kelm_suffix}}")
            endif()
        endforeach()
        add_subdirectory(tests)
    endif()
endif()
