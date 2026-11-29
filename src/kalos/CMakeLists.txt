cmake_minimum_required(VERSION 3.20)
project(kalos VERSION 0.1.0 LANGUAGES CXX)
option(KALOS_OPENMP "Enable owned OpenMP regions when available" ON)
option(KALOS_BUILD_TESTS "Build standalone tests" ON)
option(KALOS_SANITIZERS "Enable address and undefined behavior sanitizers" OFF)
list(PREPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
find_package(KalosOpenBLAS REQUIRED)
# Stationary-initialization solver seam (M10 adoption of the M9 SLICOT track):
# the vendored SB03MD closure in vendor/slicot/ is a real core capability for
# state order >= 8 (gate in src/state_space.cpp). This option is a BUILD-TIME
# exclusion, not a runtime fallback: with -DKALOS_WITH_SLICOT=OFF the library
# builds with no Fortran component at all and stationary_initialization keeps
# the pivoted-QR route for every state order. The default is ON wherever the
# mixed gfortran ABI is qualified (the GNU/Clang families); the MSVC C++
# toolchain defaults to OFF because linking gfortran objects through the COFF
# mixed ABI is unqualified (tmp_opencode/m9-perf/seam/SEAM-QUALIFICATION-2026-11-25.md §8).
if(MSVC)
  set(KALOS_SLICOT_DEFAULT OFF)
else()
  set(KALOS_SLICOT_DEFAULT ON)
endif()
option(KALOS_WITH_SLICOT "Build the vendored SLICOT SB03MD closure (stationary initialization for state order >= 8; requires a Fortran compiler)" ${KALOS_SLICOT_DEFAULT})
# A committed binding snapshot supplies its own exact revision header.
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/include/kalos/revision.hpp")
  file(READ "${CMAKE_CURRENT_SOURCE_DIR}/include/kalos/revision.hpp" KALOS_REVISION_HEADER)
else()
  if(NOT KALOS_REVISION)
    execute_process(COMMAND git rev-parse HEAD WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
      OUTPUT_VARIABLE KALOS_REVISION OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  endif()
  if(NOT KALOS_REVISION)
    set(KALOS_REVISION "unrecorded-source-archive")
  endif()
  set(KALOS_REVISION_HEADER "#define KALOS_CORE_REVISION \"${KALOS_REVISION}\"\n")
endif()
file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/generated/kalos")
file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/generated/kalos/revision.hpp" "${KALOS_REVISION_HEADER}")
add_library(kalos STATIC
  src/combined_seasonality.cpp
  src/arma_diagnostics.cpp
  src/arma_identification.cpp
  src/arma_information.cpp
  src/arma_objective.cpp
  src/arma_optimizer.cpp
  src/arma_parameters.cpp
  src/arma_refinement.cpp
  src/arma_residuals.cpp
  src/arima_forecasts.cpp
  src/calendar_generation.cpp
  src/decompose_ucarima.cpp
  src/differencing_decision.cpp
  src/diffuse_state_space.cpp
  src/estimation_control.cpp
  src/fdlibm.cpp
  src/final_estimator.cpp
  src/final_information.cpp
  src/finite_state_factor.cpp
  src/forecast_arma_information.cpp
  src/forecast_information.cpp
  src/hannan_rissanen.cpp
  src/hostlineage.cpp
  src/hostlineage_tables.cpp
  src/information.cpp
  src/initial_arma_identification.cpp
  src/interpolation_arma_information.cpp
  src/interpolation_information.cpp
  src/joint_regression_information.cpp
  src/linear_algebra.cpp
  src/numerics.cpp
  src/optimizer.cpp
  src/outlier_scan_engine.cpp
  src/outlier_scoring.cpp
  src/prediction_arma_information.cpp
  src/preparation.cpp
  src/prediction_moments.cpp
  src/regression_likelihood.cpp
  src/regression_variable_tests.cpp
  src/residual_information.cpp
  src/residual_trading_days_tests.cpp
  src/sarima_forecast_uncertainty.cpp
  src/sarima_stabilization.cpp
  src/seats_extract_wk.cpp
  src/sparse_history.cpp
  src/special_functions.cpp
  src/ssq_levmar.cpp
  src/ssq_deviances.cpp
  src/state_space.cpp
  src/tramo_calendar_f_test.cpp
  src/tramo_arma_selection.cpp
  src/tramo_seasonal_f_test.cpp
  src/tramo_differencing_battery.cpp
  src/tramo_differencing_decision.cpp
  src/tramo_final_estimation.cpp
  src/tramo_fit.cpp
  src/tramo_kernel_rounds.cpp
  src/tramo_model_builder.cpp
  src/tramo_outlier_scan.cpp
  src/tramo_outlier_rounds.cpp
  src/tramo_regression_tests.cpp
  src/tramo_seasonal_spectrum.cpp
  src/tramo_seats_bridge.cpp
  src/tramo_seats_model_validator.cpp
  src/tramo_tr0.cpp
  src/tramo_tr1_forecast.cpp
  src/tramo_tr3_forecast.cpp
  src/tramo_seats_pipeline.cpp
  src/tramo_transform_decision.cpp
  src/transformation_decision.cpp
  src/transforms.cpp
  src/vector_jacobian.cpp
  src/x11_b_pass.cpp
  src/x11_c_pass.cpp
  src/x11_d_pass.cpp
  src/x11_filters.cpp
  src/x11_initial.cpp
  src/x11_mean_endpoints.cpp
  src/x11_msr.cpp
  src/x11_msr_selection.cpp
  src/x11_mstats.cpp
  src/x11_musgrave.cpp
  src/x11_normalization.cpp
  src/x11_selection_pass.cpp
  src/x11_seasonal_endpoints.cpp
  src/x11_seasonal_plan.cpp
  src/x11_seasonal_processing.cpp
  src/x11_replacement.cpp
  src/x11_sigma.cpp
  src/x11_trend_selection.cpp
  src/x13_allocation.cpp
  src/x13_automatic.cpp
  src/x13_estimated_calendar.cpp
  src/x13_fit.cpp
  backends/openblas.cpp)
add_library(kalos::kalos ALIAS kalos)
set_target_properties(kalos PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_compile_features(kalos PUBLIC cxx_std_17)
# The qualified JVM numerics are unfused IEEE: a*b+c must round twice.
# GCC/Clang contract by default whenever the target exposes FMA (arm64
# baseline, x86-64-v3/amd64v3 distro defaults), which flips last bits in
# the fdlibm Horner kernels and every dot product on those machines.
# Keep the semantic pinned, independent of the build machine's ISA.
# PUBLIC: the inline kernels in the shipped headers (x11_pinned.hpp,
# parallel.hpp, ...) compile in consumer translation units too.
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
  target_compile_options(kalos PUBLIC -ffp-contract=off)
elseif(MSVC)
  # MSVC /fp:precise (the default) never contracts; make the intent explicit.
  target_compile_options(kalos PUBLIC /fp:precise)
endif()
target_include_directories(kalos PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/generated>
  $<INSTALL_INTERFACE:include>)
target_link_libraries(kalos PUBLIC Kalos::OpenBLAS)
if(KALOS_WITH_SLICOT)
  # Vendored SLICOT SB03MD closure: vendor/slicot/UPSTREAM.md carries the
  # provenance (5eeb845d, BSD-3-Clause), the closure derivation, and the
  # external-symbol argument (every BLAS/LAPACK reference exists in the pinned
  # provider). The subset builds from source, so the final link resolves its
  # BLAS/LAPACK against the same Kalos::OpenBLAS provider as the C++ lane —
  # no external SLICOT library and no second BLAS in the build.
  if(MSVC)
    message(FATAL_ERROR "KALOS_WITH_SLICOT=ON requires a GNU/Clang C++ toolchain (the gfortran COFF mixed ABI is unqualified); configure with -DKALOS_WITH_SLICOT=OFF")
  endif()
  enable_language(Fortran)
  target_sources(kalos PRIVATE
    vendor/slicot/MB01RD.f
    vendor/slicot/SB03MD.f
    vendor/slicot/SB03MV.f
    vendor/slicot/SB03MW.f
    vendor/slicot/SB03MX.f
    vendor/slicot/SB03MY.f
    vendor/slicot/SB04PX.f
    vendor/slicot/select.f)
  # Numerics parity: -ffp-contract=off (PUBLIC above) applies to the Fortran
  # lane too; gfortran would contract by default, matching the C++ rationale.
  # Warning discipline: the vendored files stay byte-identical to upstream, so
  # the five legacy patterns that the core's -Wall -Wextra -Wpedantic lane flags
  # (real/complex literal comparisons, historic DO-loop subscripts, the
  # impure-function notes of -Wfunction-elimination, optimizer-spurious
  # maybe-uninitialized, and SLICOT uniform-interface unused dummy arguments)
  # are suppressed per source file — nothing else is silenced. Verified
  # warning-clean at -O3 and -O0 with exactly this flag set.
  set_source_files_properties(
    vendor/slicot/MB01RD.f vendor/slicot/SB03MD.f vendor/slicot/SB03MV.f
    vendor/slicot/SB03MW.f vendor/slicot/SB03MX.f vendor/slicot/SB03MY.f
    vendor/slicot/SB04PX.f vendor/slicot/select.f
    PROPERTIES COMPILE_OPTIONS
    "-Wno-compare-reals;-Wno-do-subscript;-Wno-function-elimination;-Wno-maybe-uninitialized;-Wno-unused-dummy-argument")
  # The seam is internal to the core (the public StationaryInitialization
  # layout is unchanged), so the define is PRIVATE: library TUs only.
  target_compile_definitions(kalos PRIVATE KALOS_WITH_SLICOT)
  # Final consumer links (tests, bindings) need the gfortran runtime with the
  # vendored objects: GPL-3 with the GCC Runtime Library Exception,
  # distributable in linked binaries (see vendor/slicot/UPSTREAM.md).
  target_link_libraries(kalos PUBLIC ${CMAKE_Fortran_IMPLICIT_LINK_LIBRARIES})
  message(STATUS "KALOS_WITH_SLICOT=ON: stationary initialization uses the vendored SLICOT SB03MD closure for state order >= 8")
else()
  message(STATUS "KALOS_WITH_SLICOT=OFF: stationary initialization uses the pivoted-QR route for all state orders (no Fortran component in the build)")
endif()
set(KALOS_WITH_OPENMP OFF)
if(KALOS_OPENMP)
  find_package(OpenMP COMPONENTS CXX)
  if(OpenMP_CXX_FOUND)
    include(CheckCXXSourceRuns)
    set(CMAKE_REQUIRED_LIBRARIES Kalos::OpenBLAS OpenMP::OpenMP_CXX)
    set(_kalos_probe_signature "${KalosOpenBLAS_LIBRARY};${OpenMP_CXX_FLAGS};${OpenMP_CXX_LIBRARIES}")
    if(NOT "${_kalos_probe_signature}" STREQUAL "${KALOS_OPENMP_PROBE_SIGNATURE}")
      unset(KALOS_OPENMP_RUNTIME_OK CACHE)
      set(KALOS_OPENMP_PROBE_SIGNATURE "${_kalos_probe_signature}" CACHE INTERNAL "OpenMP provider probe inputs" FORCE)
    endif()
    if(NOT CMAKE_CROSSCOMPILING)
      check_cxx_source_runs("#include <cblas.h>
#include <omp.h>
int main() {
  if (!openblas_get_config()) return 1;
  int count = 0;
  #pragma omp parallel num_threads(2) reduction(+:count)
  count += 1;
  return count < 1;
}" KALOS_OPENMP_RUNTIME_OK)
    endif()
    unset(CMAKE_REQUIRED_LIBRARIES)
    if(KALOS_OPENMP_RUNTIME_OK)
      target_link_libraries(kalos PUBLIC OpenMP::OpenMP_CXX)
      set(KALOS_WITH_OPENMP ON)
    else()
      message(WARNING "OpenMP/provider runtime probe failed or was not run; using serial Kalos. Select one compatible runtime (for example OpenMP_omp_LIBRARY), or provide KALOS_OPENMP_RUNTIME_OK for a qualified cross toolchain.")
    endif()
  else()
    message(STATUS "OpenMP unavailable: using serial execution")
  endif()
endif()
if(MSVC)
  target_compile_options(kalos PRIVATE /W4)
else()
  target_compile_options(kalos PRIVATE -Wall -Wextra -Wpedantic)
endif()
if(KALOS_SANITIZERS)
  if(MSVC)
    message(FATAL_ERROR "KALOS_SANITIZERS requires a Clang or GCC toolchain")
  endif()
  target_compile_options(kalos PUBLIC -fsanitize=address,undefined -fno-omit-frame-pointer)
  target_link_options(kalos PUBLIC -fsanitize=address,undefined)
endif()
if(KALOS_BUILD_TESTS)
  enable_testing()
  foreach(test_name IN ITEMS
    test_arma_diagnostics
    test_combined_seasonality
    test_adjusted_seasonality
    test_arma_identification
    test_arma_information
    test_arma_objective
    test_arma_optimizer
    test_arma_parameters
    test_arma_refinement
    test_arma_residuals
    test_arima_forecasts
    test_calendar_generation
    test_decompose_ucarima
    test_differencing_decision
    test_diffuse_k0_goldens
    test_diffuse_state_space
    test_estimation_control
    test_estimation_failure_likelihood
    test_final_estimator
    test_final_information
    test_forecast_arma_information
    test_forecast_information
    test_hannan_rissanen
    test_information
    test_initial_arma_identification
    test_interpolation_arma_information
    test_interpolation_information
    test_joint_regression_information
    test_legacy_arma_residuals
    test_linear_algebra
    test_numerics
    test_optimizer
    test_outlier_scoring
    test_parallel
    test_preparation
    test_prediction_moments
    test_regression_information
    test_regression_likelihood
    test_regression_variable_tests
    test_residual_information
    test_residual_trading_days
    test_seats_extract_wk
    test_seats_linear_filters
    test_special_functions
    test_ssq_fixed_seam
    test_state_space
    test_tramo_arma
    test_tramo_differencing
    test_tramo_differencing_battery
    test_tramo_final_estimation
    test_tramo_fit
    test_tramo_selected_model
    test_tramo_kernel_rounds
    test_tramo_model_builder
    test_tramo_outlier_scan
    test_tramo_calendar_f_test
    test_tramo_calendar_effect
    test_tramo_regression_tests
    test_tramo_seats_bridge
    test_tramo_seats_rsa0
    test_tramo_seats_automatic
    test_tramo_seats_model
    test_tramo_transform_decision
    test_transformation_decision
    test_transforms
    test_vector_jacobian
    test_x11_b_pass
    test_x11_c_pass
    test_x11_d_pass
    test_x11_filters
    test_x11_initial
    test_x11_log_additive
    test_x11_mean_endpoints
    test_x11_msr
    test_x11_msr_selection
    test_x11_multiplicative
    test_x11_musgrave
    test_x11_normalization
    test_x11_pseudo_additive
    test_x11_selection_pass
    test_x13_estimated_calendar
    test_x13_estimated_selection
    test_x11_seasonal_endpoints
    test_x11_seasonal_plan
    test_x11_seasonal_processing
    test_x11_replacement
    test_x11_sigma
    test_x11_trend_selection
    test_x13_allocation
    test_x13_estimated_templates
    test_x13_automatic
    test_x13_automatic_td
    test_x13_automatic_easter
    test_x13_automatic_ef
    test_x13_fit)
    add_executable(${test_name} tests/${test_name}.cpp)
    target_link_libraries(${test_name} PRIVATE kalos::kalos)
    # These inherited harnesses use assert; keep assertions in Release builds.
    if(MSVC)
      target_compile_options(${test_name} PRIVATE /UNDEBUG)
    else()
      target_compile_options(${test_name} PRIVATE -UNDEBUG)
    endif()
    if(test_name STREQUAL "test_x13_fit")
      target_compile_definitions(test_x13_fit PRIVATE
        KALOS_PSEUDO_FIXED="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/x13-nonlog-pseudo/fixed-x86_64.txt")
    endif()
    if(APPLE AND NOT KALOS_WITH_SLICOT AND test_name MATCHES
        "^test_(diffuse_k0_goldens|estimation_control|x13_automatic_td|x13_automatic_easter)$")
      target_compile_definitions(${test_name} PRIVATE KALOS_TEST_APPLE_QR)
    endif()
    if(test_name STREQUAL "test_diffuse_k0_goldens")
      target_compile_definitions(test_diffuse_k0_goldens PRIVATE
        KALOS_K0_GOLDEN_DIR="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/k0-structural-goldens"
        KALOS_K0_CORPUS="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/diffuse-steady-state-probe")
    endif()
    if(test_name STREQUAL "test_tramo_outlier_scan")
      target_compile_definitions(${test_name} PRIVATE
        KALOS_CALENDAR_OUTLIERS_PANEL="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-calendar-ftest/calendar-outliers.txt")
    endif()
    if(test_name STREQUAL "test_tramo_differencing_battery")
      target_compile_definitions(${test_name} PRIVATE
        KALOS_SEASONAL_PEAKS="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-differencing-battery/monthly-spectral-peaks.txt"
        KALOS_SEASONAL_F_PANEL="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-differencing-battery/seasonal-f.txt")
    endif()
    if(test_name STREQUAL "test_arma_diagnostics")
      target_compile_definitions(${test_name} PRIVATE
        KALOS_TRAMO_DIAGNOSTIC_DIR="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-seats-bridge")
    endif()
    if(test_name STREQUAL "test_seats_extract_wk")
      target_compile_definitions(${test_name} PRIVATE
        KALOS_SPECTRUM_COS="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-seats-bridge/spectrum-cos-x86_64.txt")
    endif()
    if(test_name STREQUAL "test_adjusted_seasonality")
      target_compile_definitions(${test_name} PRIVATE
        KALOS_ADJUSTED_INPUTS="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/x13-refusal-jvm-profiles"
        KALOS_ADJUSTED_SEASONALITY_PANEL="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/adjusted-seasonality/public-x86_64.txt")
    endif()
    if(test_name STREQUAL "test_residual_trading_days")
      target_compile_definitions(${test_name} PRIVATE
        KALOS_RESIDUAL_TRADING_DAYS_PANEL="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/residual-trading-days/public-x86_64.txt")
    endif()
    if(test_name STREQUAL "test_combined_seasonality")
      target_compile_definitions(${test_name} PRIVATE
        KALOS_COMBINED_RSA2C="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/combined-seasonality/stock-rsa2c-x86_64.txt"
        KALOS_COMBINED_STOCK="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/combined-seasonality/stock-x86_64.txt"
        KALOS_COMBINED_X13_INPUTS="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/x13-refusal-jvm-profiles"
        KALOS_COMBINED_SI_INPUTS="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-seats-bridge"
        KALOS_COMBINED_SI_FIXED="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/combined-seasonality/fixed-x13-x86_64.txt"
        KALOS_COMBINED_SI_PANEL="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/combined-seasonality/public-x86_64.txt")
    endif()
    if(test_name STREQUAL "test_tramo_selected_model")
      add_test(NAME test_tramo_trfull_reference COMMAND ${test_name}
        "${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-seats-bridge/rsafull-reference-x86_64.txt")
      add_test(NAME test_tramo_seats_rsafull COMMAND ${test_name} automatic)
      add_test(NAME test_tramo_rsafull_late_calendar COMMAND ${test_name} automatic
        "${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-seats-bridge/rsafull-late-calendar-x86_64.txt")
      set_tests_properties(test_tramo_trfull_reference test_tramo_seats_rsafull test_tramo_rsafull_late_calendar PROPERTIES ENVIRONMENT
        "KALOS_NUM_THREADS=2;OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
      target_compile_definitions(${test_name} PRIVATE
        KALOS_SELECTED_FORECAST_PANEL="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-seats-bridge/rsafull-forecast-errors-x86_64.txt"
        KALOS_LATE_FORECAST_PANEL="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-seats-bridge/rsafull-late-forecast-errors-x86_64.txt"
        KALOS_LATE_WK_PANEL="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-seats-bridge/rsafull-late-wk-x86_64.txt"
        KALOS_SELECTED_WK_PANEL="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-seats-bridge/rsafull-calendar-wk-x86_64.txt"
        KALOS_SELECTED_CALENDAR_PANEL="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-seats-bridge/rsafull-x86_64.txt")
    endif()
    if(test_name STREQUAL "test_tramo_seats_automatic")
      target_compile_definitions(${test_name} PRIVATE
        KALOS_AUTOMATIC_ORACLES="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-seats-bridge")
    endif()
    if(test_name STREQUAL "test_tramo_seats_rsa0")
      target_compile_definitions(${test_name} PRIVATE
        KALOS_RSA0_FACTS="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-seats-bridge/rsa0-x86_64.txt"
        KALOS_RSA0_ERRORS="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-seats-bridge/rsa0-forecast-errors-x86_64.txt"
        KALOS_RSA0_RESIDUALS="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-seats-bridge/rsa0-residuals-x86_64.txt")
    endif()
    if(test_name STREQUAL "test_estimation_control")
      target_compile_definitions(${test_name} PRIVATE
        KALOS_LM_FIXED_BLOCK_DIR="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/lm-fixed-block")
    endif()
    if(test_name STREQUAL "test_x13_estimated_calendar")
      add_test(NAME test_x13_rsa2c_scale COMMAND ${test_name}
        "${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/x13-estimated-templates/rsa2c-scale-x86_64.txt")
      target_compile_definitions(${test_name} PRIVATE
        KALOS_ESTIMATED_CALENDAR_PANEL="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/x13-estimated-templates/rsa2c-calendar-x86_64.txt")
    endif()
    if(test_name STREQUAL "test_x13_estimated_selection")
      target_compile_definitions(${test_name} PRIVATE
        KALOS_ESTIMATED_TEMPLATE_PANELS="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/x13-estimated-templates")
    endif()
    if(test_name STREQUAL "test_tramo_calendar_effect")
      target_compile_definitions(${test_name} PRIVATE
        KALOS_CALENDAR_EFFECT_DIR="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-seats-bridge")
    endif()
    if(test_name STREQUAL "test_tramo_calendar_f_test")
      target_compile_definitions(${test_name} PRIVATE
        KALOS_CALENDAR_F_TEST_PANEL="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-calendar-ftest/panel.txt"
        KALOS_FULL_CALENDAR_PANEL="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-calendar-ftest/full.txt"
        KALOS_RESIDUAL_TD_PANEL="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-calendar-ftest/residual-td.txt"
        KALOS_TD_CONTROLLER_OUTLIERS="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-calendar-ftest/td-controller-outliers.txt"
        KALOS_TD_CONTROLLER_PANEL="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-calendar-ftest/td-controller.txt")
    endif()
    if(test_name STREQUAL "test_tramo_seats_bridge")
      target_compile_definitions(${test_name} PRIVATE
        KALOS_BRIDGE_FACTS="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-seats-bridge/bridge.txt"
        KALOS_MERGE_FACTS="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-seats-bridge/merge.txt"
        KALOS_MERGE_X64="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-seats-bridge/merge-x86_64.txt")
    endif()
    if(test_name STREQUAL "test_x13_estimated_templates")
      target_compile_definitions(${test_name} PRIVATE
        KALOS_X13_TEMPLATE_INPUTS="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/x13-refusal-jvm-profiles"
        KALOS_X13_DIAGNOSTIC_PANEL="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/x13-estimated-templates/diagnostics-x86_64.txt"
        KALOS_X13_TEMPLATE_PANEL="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/x13-estimated-templates/templates-x86_64.txt")
    endif()
    add_test(NAME ${test_name} COMMAND ${test_name})
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT
      "KALOS_NUM_THREADS=2;OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")
    if(test_name STREQUAL "test_x13_automatic")
      # One full automatic search with outlier detection on the probe corpus
      # shape runs ~250 s (suite wall time ~5 min single-process); the
      # sanitizer lane multiplies this several-fold.
      set_tests_properties(${test_name} PROPERTIES TIMEOUT 3600)
    endif()
    if(test_name STREQUAL "test_x13_automatic_td")
      # 21-I stage 1: nine full ATD battery replays (96-156 monthly
      # observations each, full automatic search per case); generous for the
      # sanitizer lane.
      set_tests_properties(${test_name} PROPERTIES TIMEOUT 3600)
    endif()
    if(test_name STREQUAL "test_x13_automatic_easter")
      # 21-I stage 2: nine full battery replays with the ATD + easter machines
      # live (the three tdeff searches cost 50-90 s each single-threaded), plus
      # one extra battery run for the gate check; generous for the sanitizer
      # lane.
      set_tests_properties(${test_name} PROPERTIES TIMEOUT 5400)
    endif()
    if(test_name STREQUAL "test_x13_automatic_ef")
      # 21-I stage-3 prerequisite: eight full automatic fits (the two tdeff
      # searches cost 50-90 s each single-threaded) replayed against the
      # double-captured y_ef battery; generous for the sanitizer lane.
      target_compile_definitions(${test_name} PRIVATE
        KALOS_X13_EF_JVM_PANEL="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/x13-automatic-ef-calendar/ef-calendar-x86_64.txt"
        KALOS_X13_EF_NATIVE_PANEL="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/x13-automatic-ef-calendar/ef-calendar-native.txt"
        KALOS_TD1_CORPORA="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/calendar-detection/drivers/td1-corpora.txt")
      set_tests_properties(${test_name} PROPERTIES TIMEOUT 5400)
    endif()
    if(test_name STREQUAL "test_tramo_regression_tests")
      target_compile_definitions(${test_name} PRIVATE
        KALOS_FAST_CALENDAR_PANEL="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/tramo-calendar-ftest/fast-calendar.txt")
      # 23-E golden replay over the double-captured tramo-regression-tests
      # corpus (ModelStatistics rows, both tstats arms, the refStats gate and
      # the two regression-test machines); generous for the sanitizer lane.
      set_tests_properties(${test_name} PROPERTIES TIMEOUT 3600)
    endif()
    if(test_name STREQUAL "test_tramo_kernel_rounds")
      # 23-F.3 golden replay over the double-captured tramo-kernel-rounds
      # corpus (the ami() round-driver seam, 34 monthly cases + the
      # quarterly D11 refusal); generous for the sanitizer lane.
      set_tests_properties(${test_name} PROPERTIES TIMEOUT 3600)
    endif()
    if(test_name STREQUAL "test_tramo_fit")
      # 23-F.4 golden replay over the triple-captured tramo-fit corpus
      # (the automatic-fit assembly: live 23-A/23-B mirrors, the F.3
      # driver, live 23-C/23-D seam re-runs, the D9 covariance); the
      # planted-outlier cases replay full estimation histories natively -
      # generous for the sanitizer lane.
      set_tests_properties(${test_name} PROPERTIES TIMEOUT 3600)
    endif()
  endforeach()
  if(NOT KALOS_WITH_SLICOT)
    target_compile_definitions(test_state_space PRIVATE KALOS_TEST_QR_INITIALIZATION)
  endif()
  # 21-H.3 end-to-end JVM oracle: the driver's decision chain and landing
  # surfaces against the pinned automatic captures
  # (validation/evidence/native/x13-automatic/). The corpus is qualified
  # decision-bit exact on ALL 13 cases (airline-init fix, 21-H.3); landing
  # quantities carry the measured tier bands of the contract qualification
  # section, docs/contracts/x13-automatic-pipeline-contract.md. The
  # detection-on cases run the ODM cascade through both kernel passes, so
  # the full sweep is slow but far inside the timeout.
  add_executable(test_x13_automatic_oracle tests/test_x13_automatic_oracle.cpp)
  target_link_libraries(test_x13_automatic_oracle PRIVATE kalos::kalos)
  target_compile_definitions(test_x13_automatic_oracle PRIVATE
    KALOS_AUTOMATIC_SI="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/combined-seasonality/automatic-x13-x86_64.txt"
    KALOS_PSEUDO_AUTO="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/x13-nonlog-pseudo/automatic-x86_64.txt")
  add_test(NAME test_x13_automatic_oracle
           COMMAND test_x13_automatic_oracle)
  set_tests_properties(test_x13_automatic_oracle PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    ENVIRONMENT "KALOS_NUM_THREADS=2;OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1"
    TIMEOUT 3600)
  # 21-H.4 non-zero-horizon acceptance: the initialStep forecast route (the
  # ExactArimaForecasts stack over the preadjusted series) against the pinned
  # horizon captures (validation/evidence/native/x13-horizon/). Decisions and
  # the adjusted series a1 are bit claims; the extension-riding tables carry
  # the measured bands (docs/contracts/arima-forecasts-contract.md).
  add_executable(test_x13_automatic_horizon tests/test_x13_automatic_horizon.cpp)
  target_link_libraries(test_x13_automatic_horizon PRIVATE kalos::kalos)
  add_test(NAME test_x13_automatic_horizon
           COMMAND test_x13_automatic_horizon)
  set_tests_properties(test_x13_automatic_horizon PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    ENVIRONMENT "KALOS_NUM_THREADS=2;OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1"
    TIMEOUT 3600)
  # M7 (item 27 cutover gap): the nine-case double-JVM automatic X-13 public
  # residual diagnostics oracle (residual series, residuals.ser,
  # residuals.lb with the ARMA-count degrees of freedom and
  # residuals.doornikhansen, all bit claims) over the automatic route's
  # final-model likelihood surface. The three stock RSA3 blocks reuse the
  # x13-refusal-jvm-profiles CSVs.
  add_executable(test_x13_automatic_diagnostics tests/test_x13_automatic_diagnostics.cpp)
  target_link_libraries(test_x13_automatic_diagnostics PRIVATE kalos::kalos)
  target_compile_definitions(test_x13_automatic_diagnostics PRIVATE
    KALOS_X13_AUTOMATIC_DIAGNOSTICS="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/x13-automatic-diagnostics/public-x86_64.txt"
    KALOS_X13_TEMPLATE_INPUTS="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/x13-refusal-jvm-profiles")
  add_test(NAME test_x13_automatic_diagnostics
           COMMAND test_x13_automatic_diagnostics)
  set_tests_properties(test_x13_automatic_diagnostics PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    ENVIRONMENT "KALOS_NUM_THREADS=2;OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1"
    TIMEOUT 3600)
  # P4 (X-11 diagnostic battery): the twelve-case double-JVM M-statistics
  # oracle (m1..m11 through the pinned getM clamp, q, qm2 and the two
  # MDiagnostics grades; m4 and the M6 preset invariant are bit claims, the
  # rest a justified 5e-12/1e-11 tolerance tier) over kalos::x13_mstats,
  # replaying the three stock RSA3 template fits and the nine stock
  # estimated-template fits on the x13-refusal-jvm-profiles calendars.
  add_executable(test_x11_mstats tests/test_x11_mstats.cpp)
  target_link_libraries(test_x11_mstats PRIVATE kalos::kalos)
  target_compile_definitions(test_x11_mstats PRIVATE
    KALOS_X11_MSTATS_PANEL="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/x11-mstats/battery-x86_64.txt"
    KALOS_X13_TEMPLATE_INPUTS="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/x13-refusal-jvm-profiles")
  add_test(NAME test_x11_mstats
           COMMAND test_x11_mstats)
  set_tests_properties(test_x11_mstats PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    ENVIRONMENT "KALOS_NUM_THREADS=2;OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1"
    TIMEOUT 3600)
  # M14 (slice P5, i_f half): the thirteen-case double-JVM public X-13
  # irregular-forecast oracle — the model-free X13Extractor placeholder (1.0
  # under the JVM multiplicative predicate, +0.0 otherwise) on the finals
  # D12a domain — replayed word-exact through kalos::x13_automatic_irregular_
  # forecast over the automatic and estimated-template lanes, with the
  # zero-horizon D12a-empty arm and the non-available-fit guard. The d12a
  # rows are domain claims only (the measured content drift is quoted in the
  # test header).
  add_executable(test_x13_automatic_iforecast tests/test_x13_automatic_iforecast.cpp)
  target_link_libraries(test_x13_automatic_iforecast PRIVATE kalos::kalos)
  target_compile_definitions(test_x13_automatic_iforecast PRIVATE
    KALOS_X13_IFORECAST_PANEL="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/x13-automatic-iforecast/iforecast-x86_64.txt"
    KALOS_X13_TEMPLATE_INPUTS="${CMAKE_CURRENT_SOURCE_DIR}/validation/evidence/native/x13-refusal-jvm-profiles")
  add_test(NAME test_x13_automatic_iforecast
           COMMAND test_x13_automatic_iforecast)
  set_tests_properties(test_x13_automatic_iforecast PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    ENVIRONMENT "KALOS_NUM_THREADS=2;OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1"
    TIMEOUT 3600)
endif()
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
install(TARGETS kalos EXPORT kalosTargets ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(FILES ${CMAKE_CURRENT_BINARY_DIR}/generated/kalos/revision.hpp DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/kalos)
install(EXPORT kalosTargets NAMESPACE kalos:: DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/kalos)
configure_package_config_file(cmake/kalosConfig.cmake.in
  ${CMAKE_CURRENT_BINARY_DIR}/kalosConfig.cmake
  INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/kalos)
write_basic_package_version_file(${CMAKE_CURRENT_BINARY_DIR}/kalosConfigVersion.cmake
  VERSION ${PROJECT_VERSION} COMPATIBILITY SameMajorVersion)
install(FILES ${CMAKE_CURRENT_BINARY_DIR}/kalosConfig.cmake
  ${CMAKE_CURRENT_BINARY_DIR}/kalosConfigVersion.cmake cmake/FindKalosOpenBLAS.cmake
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/kalos)
install(FILES LICENSE.md DESTINATION ${CMAKE_INSTALL_DATADIR}/kalos)
