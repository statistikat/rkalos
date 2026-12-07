#!/usr/bin/env bash
# Called during covr::package_coverage, while its instrumented objects exist.
set -eu
build=$(mktemp -d)
trap 'rm -rf "$build"' EXIT
cmake -S "$RKALOS_SOURCE/tools/coverage" -B "$build" \
  -DKALOS_SOURCE="$KALOS_SOURCE" -DRKALOS_SOURCE="$RKALOS_SOURCE" \
  -DOpenBLAS_ROOT="$KALOS_OPENBLAS_ROOT" -DCMAKE_BUILD_TYPE=Release
cmake --build "$build" --parallel "${CMAKE_BUILD_PARALLEL_LEVEL:-2}"
ctest --test-dir "$build" --output-on-failure --no-tests=error
# covr scans src/ for gcov data. Stage the inline filter counters alongside
# the core objects. The verifier source lives in the external Kalos checkout.
profile="$build/core/CMakeFiles/test_seats_linear_filters.dir/tests/test_seats_linear_filters.cpp"
cp "$profile.gcno" "$profile.gcda" "$RKALOS_SOURCE/src/"
