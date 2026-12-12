# applet-curves — free-form curves in the plane (and in space): Bezier,
# B-spline, NURBS, proximity and interpolating curves, with their blending
# functions and knots.
#
# Targets
#   curvecore         the curve model, its kinds, evaluation and file format
#                     (no graphics; see curvecore/include/curve/)
#   curvecore_tests   unit tests, run by ctest                 (curvecore/tests)
#   applet-curves     the applet                               (src/)
#
# Build:  cmake --preset native && cmake --build --preset native && ctest --preset native
#         (and the same with `web` after `source extern/applet-framework/tools/env.sh`)

cmake_minimum_required(VERSION 3.24)
project(applet-curves VERSION 0.1.0 LANGUAGES C CXX)

option(AC_BUILD_TESTS "Build curvecore's unit tests" ON)

# The framework is a git submodule; point AF_FRAMEWORK_DIR elsewhere to build
# against a local checkout while developing both together.
set(AF_FRAMEWORK_DIR "${PROJECT_SOURCE_DIR}/extern/applet-framework" CACHE PATH
    "applet-framework source directory")
if(NOT EXISTS "${AF_FRAMEWORK_DIR}/CMakeLists.txt")
  message(FATAL_ERROR "applet-framework not found; run: git submodule update --init")
endif()
set(AF_BUILD_TESTS OFF CACHE BOOL "" FORCE)      # the framework tests itself in its own CI
set(AF_FETCH_DOCTEST ${AC_BUILD_TESTS} CACHE BOOL "" FORCE)   # ... but curvecore's tests need doctest
set(AF_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)

# The framework defines Eigen3::Eigen, doctest, af_flags, af_geom, af and
# af_add_applet().
add_subdirectory("${AF_FRAMEWORK_DIR}" applet-framework)

if(AC_BUILD_TESTS)
  enable_testing()
endif()
add_subdirectory(curvecore)

af_add_applet(applet-curves
  TITLE "Curves"
  SOURCES src/main.cc src/display.cc src/interface.cc src/commands.cc
  DATA data
  LIBS curvecore)
