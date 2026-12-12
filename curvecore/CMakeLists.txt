# curvecore — the curve model, its kinds, editing, evaluation and file format.
# No graphics: it uses only the framework's geometry kernel (af_geom).

add_library(curvecore STATIC
  src/evaluator.cc
  src/io.cc
  src/model.cc
  src/pbasis.cc)
target_include_directories(curvecore PUBLIC include)
target_link_libraries(curvecore PUBLIC af_geom)
af_enable_warnings(curvecore)
if(NOT MSVC)
  # No fused multiply-add, so that all platforms compute the same numbers.
  target_compile_options(curvecore PRIVATE -ffp-contract=off)
endif()

if(NOT AC_BUILD_TESTS)
  return()
endif()

# The tests run under node in the browser build (ctest uses
# CMAKE_CROSSCOMPILING_EMULATOR); NODERAWFS gives them the host's files.
add_executable(curvecore_tests
  tests/main.cc
  tests/test_basis.cc
  tests/test_evaluator.cc
  tests/test_io.cc
  tests/test_model.cc)
target_link_libraries(curvecore_tests PRIVATE curvecore doctest::doctest)
af_enable_warnings(curvecore_tests)
target_compile_definitions(curvecore_tests PRIVATE CURVE_DATA_DIR="${PROJECT_SOURCE_DIR}/data")
if(EMSCRIPTEN)
  target_link_options(curvecore_tests PRIVATE -sNODERAWFS=1 -sALLOW_MEMORY_GROWTH -sSTACK_SIZE=4MB)
endif()
add_test(NAME curvecore COMMAND curvecore_tests)
