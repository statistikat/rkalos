cmake_minimum_required(VERSION 3.20)
project(rkalos_coverage LANGUAGES CXX)
enable_testing()

# Reuse the locked core's test definitions, fixtures and provider settings.
# Link them to the instrumented objects produced by R CMD INSTALL so covr
# collects both suites' hits from the same package source files.
add_subdirectory("${KALOS_SOURCE}" core)
target_include_directories(kalos BEFORE PUBLIC "$<BUILD_INTERFACE:${RKALOS_SOURCE}/src/kalos/include>")
get_target_property(core_sources kalos SOURCES)
set(core_objects "")
foreach(source IN LISTS core_sources)
  string(REGEX REPLACE "\\.cpp$" ".o" object "${source}")
  if(source MATCHES "^src/(decompose_ucarima|tramo_outlier_scan)\\.cpp$")
    # Standalone replay entry points omitted from the R library.
    list(APPEND core_objects "${RKALOS_SOURCE}/src/kalos/${source}")
  else()
    list(APPEND core_objects "${RKALOS_SOURCE}/src/kalos/${object}")
  endif()
endforeach()
set_target_properties(kalos PROPERTIES SOURCES "${core_objects}" LINKER_LANGUAGE CXX)
target_link_options(kalos INTERFACE --coverage)

# Match covr's -O0 core when computing the bitwise QR reference. Under
# directed rounding, GCC can round the optimized reference differently.
target_compile_options(test_ssq_reflector PRIVATE -O0)

# This suite calls header-only SEATS filters directly. Its translation unit
# owns those counters, even though the implementations are package headers.
target_compile_options(test_seats_linear_filters PRIVATE -O0 --coverage)

add_executable(test_math_kernels test_math_kernels.cpp)
target_link_libraries(test_math_kernels PRIVATE kalos::kalos)
add_test(NAME test_math_kernels COMMAND test_math_kernels)

# These standalone verifiers replay the full captured corpora for model
# selection and estimation, including candidates the end-to-end fits discard.
foreach(seam IN ITEMS arma_refinement differencing_decision estimation_control
    final_information initial_arma_identification outlier_scoring regression_variable_tests)
  set(verifier "verify_${seam}")
  add_executable(${verifier} "${KALOS_SOURCE}/tools/${verifier}.cpp")
  target_link_libraries(${verifier} PRIVATE kalos::kalos)
  add_test(NAME ${verifier} COMMAND ${verifier} WORKING_DIRECTORY "${KALOS_SOURCE}")
endforeach()

add_executable(test_deviances_workspace test_deviances_workspace.cpp)
target_link_libraries(test_deviances_workspace PRIVATE kalos::kalos)
add_test(NAME test_deviances_workspace COMMAND test_deviances_workspace)
