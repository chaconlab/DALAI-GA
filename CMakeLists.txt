cmake_minimum_required(VERSION 3.16)
# Ignore compiler/linker flags inherited from the shell (e.g. an active conda
# environment exports CFLAGS/LDFLAGS with -march=nocona, -rpath ..., etc.).
# project() reads them during compiler detection, so this must come first.
# Set -DDALAI_USE_ENV_FLAGS=ON to keep them.
option(DALAI_USE_ENV_FLAGS "Honour CFLAGS/CPPFLAGS/LDFLAGS from the environment" OFF)
if(NOT DALAI_USE_ENV_FLAGS)
  foreach(_v CFLAGS CXXFLAGS CPPFLAGS LDFLAGS)
    unset(ENV{${_v}})
  endforeach()
endif()

# ---------------------------------------------------------------------------
# Flavors
#   DALAI_INTEL : OFF (default) = use the C compiler CMake finds (gcc, ...),
#                 ON = use Intel oneAPI icx
#
# Examples:
#   cmake -B build-gcc                       && cmake --build build-gcc -j
#   cmake -B build-intel -DDALAI_INTEL=ON    && cmake --build build-intel -j
#   cmake -B /tmp/b -DDALAI_BIN_DIR=/tmp/b/bin   (verification builds: keep bin/ clean)
# ---------------------------------------------------------------------------
option(DALAI_INTEL "Build with the Intel compiler (icx)" OFF)

# The compiler must be chosen before project(): CMake freezes CMAKE_C_COMPILER
# when the project is declared.
if(DALAI_INTEL AND NOT CMAKE_C_COMPILER)
  find_program(_ICX icx)
  if(NOT _ICX)
    message(FATAL_ERROR "DALAI_INTEL=ON needs the Intel oneAPI C compiler 'icx', which was "
                        "not found in PATH. Source the oneAPI environment first "
                        "('source /opt/intel/oneapi/setvars.sh'), or point at it with "
                        "-DCMAKE_C_COMPILER=<path-to-icx>, or drop -DDALAI_INTEL=ON.")
  endif()
  set(CMAKE_C_COMPILER ${_ICX})
endif()

project(DALAI_GA VERSION 3.0 LANGUAGES C)

# Catch -DDALAI_INTEL=ON combined with a non-Intel compiler (e.g. an inherited
# CMAKE_C_COMPILER or CC in the environment).
if(DALAI_INTEL AND NOT CMAKE_C_COMPILER_ID MATCHES "Intel")
  message(FATAL_ERROR "DALAI_INTEL=ON but the selected C compiler is "
                      "'${CMAKE_C_COMPILER}' (id '${CMAKE_C_COMPILER_ID}'), not Intel. "
                      "Use -DCMAKE_C_COMPILER=<path-to-icx> or drop -DDALAI_INTEL=ON.")
endif()

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

set(DALAI_BIN_DIR ${CMAKE_SOURCE_DIR}/bin CACHE PATH "Where the executable is written")
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${DALAI_BIN_DIR})

# No CMAKE_C_STANDARD on purpose: a strict -std=c99/c11 hides M_PI in glibc's
# <math.h>, and the code then falls back to M_PI=3.141592, which changes every
# result. The compiler's default (gnu) dialect keeps the exact value.

# Optimisation is given here only, not through CMAKE_C_FLAGS_RELEASE (whose
# -DNDEBUG/-O3 would otherwise be appended). -O0 and -O2 gcc builds give
# byte-identical golden output (tests/golden).
set(CMAKE_C_FLAGS_RELEASE "")
if(DALAI_INTEL)
  # icx defaults to -fp-model=fast, which reorders floating-point arithmetic;
  # precise keeps the IEEE semantics the gcc build has.
  set(DALAI_OPT -O2 -g -fp-model=precise)
  set(_toolchain intel)
else()
  set(DALAI_OPT -O2 -g -Wall)
  set(_toolchain gcc)
endif()

add_executable(dalai_ga
  src/main.c
  src/engine.c
  src/params.c
  src/lattice.c
  src/mask.c
  src/saxs.c
  src/operators.c
  src/population.c
  src/output.c)
target_include_directories(dalai_ga PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_compile_options(dalai_ga PRIVATE ${DALAI_OPT})
target_link_libraries(dalai_ga PRIVATE m)
set_target_properties(dalai_ga PROPERTIES OUTPUT_NAME dalai_ga_${_toolchain})

# Golden-output regression test: ctest --test-dir <build>
enable_testing()
add_test(NAME golden
         COMMAND ${CMAKE_SOURCE_DIR}/tests/golden/check.sh $<TARGET_FILE:dalai_ga>
                 ${CMAKE_BINARY_DIR}/golden)

# Regression tests for ISSUES.md (tests/unit). The test program stays in the
# build tree, never in DALAI_BIN_DIR.
add_executable(test_issues
  tests/unit/test_issues.c
  src/params.c src/lattice.c src/mask.c src/saxs.c
  src/operators.c src/population.c src/output.c)
target_include_directories(test_issues PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_compile_options(test_issues PRIVATE ${DALAI_OPT})
target_link_libraries(test_issues PRIVATE m)
set_target_properties(test_issues PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})
foreach(t parent_copy remove_dupl_parent mask_centre rf_once crossover_scored flipflop_draws)
  file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/unit/${t})
  add_test(NAME ${t} COMMAND test_issues ${t}
           WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/unit/${t})
endforeach()
foreach(t display_parity exit_status ini_any_order ini_missing_key ini_bad_value
          int_bad_line pdb_bad_line seed)
  add_test(NAME ${t}
           COMMAND ${CMAKE_SOURCE_DIR}/tests/unit/cli.sh $<TARGET_FILE:dalai_ga> ${t}
                   ${CMAKE_BINARY_DIR}/cli)
endforeach()
