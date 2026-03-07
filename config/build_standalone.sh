#!/usr/bin/env bash
# Build ELMxx in standalone mode (OpenMP + Serial backends).
# Usage:  ./config/build_standalone.sh [build_dir]
#
# Prerequisites: cmake >= 3.16, C++17 compiler, MPI, Fortran compiler

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SOURCE_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
BUILD_DIR="${1:-${SOURCE_DIR}/build}"

echo "=== ELMxx standalone build ==="
echo "Source : ${SOURCE_DIR}"
echo "Build  : ${BUILD_DIR}"

mkdir -p "${BUILD_DIR}"
cd "${BUILD_DIR}"

# On macOS, use Homebrew GCC for OpenMP support.
# Adjust compiler paths for your system, or omit for Linux with system GCC.
CMAKE_EXTRA_ARGS=""
if [[ "$(uname)" == "Darwin" ]]; then
    # Find latest Homebrew GCC
    GCC_VER=$(ls /opt/homebrew/bin/g++-* 2>/dev/null | grep -oE '[0-9]+$' | sort -n | tail -1)
    if [[ -n "${GCC_VER}" ]]; then
        CMAKE_EXTRA_ARGS="-DCMAKE_C_COMPILER=gcc-${GCC_VER} -DCMAKE_CXX_COMPILER=g++-${GCC_VER} -DCMAKE_Fortran_COMPILER=gfortran"
    fi
fi

cmake "${SOURCE_DIR}" \
    ${CMAKE_EXTRA_ARGS} \
    -DENABLE_OPENMP=ON \
    -DENABLE_SERIAL=ON \
    -DENABLE_CUDA=OFF \
    -DENABLE_HIP=OFF \
    -DLAYOUT_LEFT=ON \
    -DLAYOUT_RIGHT=OFF \
    -DSINGLE_PRECISION=OFF \
    -DBUILD_TESTING=ON

echo ""
echo "=== Running make ==="
make -j$(sysctl -n hw.ncpu 2>/dev/null || nproc)

echo ""
echo "=== Running tests ==="
ctest --output-on-failure

echo ""
echo "=== Build complete ==="
