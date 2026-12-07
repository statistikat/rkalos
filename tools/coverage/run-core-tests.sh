#!/usr/bin/env bash
# Called by covr with the OpenMP mode used to compile its instrumented objects.
set -eu
build=$(mktemp -d)
trap 'rm -rf "$build"' EXIT
# R can prepend system libraries to the loader path. Use the same LAPACKE
# provider for the standalone test processes that CMake selected at link time.
if [[ $(uname -s) == Linux ]]; then
  export LD_LIBRARY_PATH="$KALOS_OPENBLAS_ROOT/lib:$KALOS_OPENBLAS_ROOT/lib64${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
fi
cmake -S "$RKALOS_SOURCE/tools/coverage" -B "$build" \
  -DKALOS_SOURCE="$KALOS_SOURCE" -DRKALOS_SOURCE="$RKALOS_SOURCE" \
  -DOpenBLAS_ROOT="$KALOS_OPENBLAS_ROOT" -DKALOS_OPENMP="${1:-ON}" -DCMAKE_BUILD_TYPE=Release
cmake --build "$build" --parallel "${CMAKE_BUILD_PARALLEL_LEVEL:-2}"
ctest --test-dir "$build" --output-on-failure --no-tests=error
# covr scans src/ for gcov data. Stage the inline filter counters alongside
# the core objects. The verifier source lives in the external Kalos checkout.
profile="$build/core/CMakeFiles/test_seats_linear_filters.dir/tests/test_seats_linear_filters.cpp"
cp "$profile.gcno" "$profile.gcda" "$RKALOS_SOURCE/src/"
