# 3.14 required by the CLI11 subproject (command-line parsing, see below)
cmake_minimum_required(VERSION 3.14)

project(TROLL VERSION 4.1.0 LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
MESSAGE(STATUS "CXX compiler ${CMAKE_CXX_COMPILER}")

# --- Build target ---

# GSL package
find_package(GSL REQUIRED)
if(NOT ${GSL_FOUND})
    MESSAGE(FATAL_ERROR "The GSL library was not found")
endif()
MESSAGE(STATUS "GSL found, version ${GSL_VERSION} in ${GSL_INCLUDE_DIRS}")

# --- Command-line parsing: CLI11 (https://github.com/CLIUtils/CLI11) ---
# Header-only C++ library, fetched at configure time (needs git and network on
# the first configure, then cached in the build dir). Version pinned for
# reproducibility: v2.7.2.
include(FetchContent)
FetchContent_Declare(cli11
    GIT_REPOSITORY https://github.com/CLIUtils/CLI11.git
#   TAG v2.7.2 == COMMIT cbd58a3
    GIT_TAG cbd58a3
    GIT_SHALLOW TRUE
)
FetchContent_MakeAvailable(cli11)
if(cli11_POPULATED) # TRUE once CLI11 is downloaded and built (see _deps/cli11-src / _deps/cli11-build)
    message(STATUS "CLI11 ready: sources in ${cli11_SOURCE_DIR}, build in ${cli11_BINARY_DIR}")
endif()


add_executable(${PROJECT_NAME}
    src/troll.cpp
    src/species.cpp
    src/field.cpp
    src/tree.cpp
    src/lookup_tables.cpp
    src/input.cpp
    src/memory.cpp
    src/output.cpp
    src/simulation.cpp
    src/internal/lookup_tables_cache.cpp
    src/internal/param_registry.cpp
)

# Include directories
target_include_directories(${PROJECT_NAME} PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/include  # Public headers
    ${CMAKE_CURRENT_SOURCE_DIR}/include/internal  # Internal headers
)

# Version exposed to the code: used e.g. to namespace the LUT cache per build
target_compile_definitions(${PROJECT_NAME} PRIVATE TROLL_VERSION="${PROJECT_VERSION}")

target_compile_options(${PROJECT_NAME} PRIVATE -O3 -Wall)

# Compiler warnings. -Wall is always on; these options make warnings fatal (used in CI) or add stricter ones.
# Usage: cmake -S . -B build -DTROLL_WARNINGS_AS_ERRORS=ON
option(TROLL_WARNINGS_AS_ERRORS "Treat compiler warnings as errors" OFF)
if(TROLL_WARNINGS_AS_ERRORS)
    target_compile_options(${PROJECT_NAME} PRIVATE -Werror)
endif()
option(TROLL_EXTRA_WARNINGS "Enable stricter, advisory warnings (-Wextra -Wshadow -Wconversion)" OFF)
if(TROLL_EXTRA_WARNINGS)
    target_compile_options(${PROJECT_NAME} PRIVATE -Wextra -Wshadow -Wconversion)
endif()
target_link_libraries(${PROJECT_NAME} PRIVATE GSL::gsl GSL::gslcblas CLI11::CLI11)

# Optional: build with AddressSanitizer and UndefinedBehaviorSanitizer to detect memory errors and leaks
# (slow; for testing only). Usage: cmake -S . -B build-asan -DTROLL_SANITIZE=ON
option(TROLL_SANITIZE "Build with address and undefined-behaviour sanitizers" OFF)
if(TROLL_SANITIZE)
    target_compile_options(${PROJECT_NAME} PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer -g)
    target_link_libraries(${PROJECT_NAME} PRIVATE -fsanitize=address,undefined)
endif()

# --- Regression tests (see sanity/README.md) ---
# make check            example + stand, bitwise against sanity/golden, then the LUT cache test (the CI test)
# make check-example    example from bare ground, 100 days, bitwise
# make check-stand      established 1 ha stand, 365 days, bitwise
# make check-lut        LUT cache: bit-identical cache wherever TROLL_CACHE_DIR points, input invalidation
# make check-tolerance  both cases, stand-level files, rtol 1e-4 / atol 1e-6 (macOS, other compilers)
# make golden           regenerate sanity/golden from this build (only in PRs that change results on purpose)
set(TROLL_CHECK ${CMAKE_SOURCE_DIR}/sanity/check.sh --troll $<TARGET_FILE:${PROJECT_NAME}>)
set(TROLL_BUILD_INFO "${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}, ${CMAKE_BUILD_TYPE}")
foreach(c example stand)
    add_custom_target(check-${c}
        COMMAND ${TROLL_CHECK} --case ${c}
        DEPENDS ${PROJECT_NAME} USES_TERMINAL
        COMMENT "Regression test, case ${c} (bitwise)")
endforeach()
add_custom_target(check-lut
    COMMAND ${CMAKE_SOURCE_DIR}/sanity/lutcache.sh --troll $<TARGET_FILE:${PROJECT_NAME}>
    DEPENDS ${PROJECT_NAME} USES_TERMINAL
    COMMENT "LUT cache test (bit-identical caches, input invalidation)")
add_custom_target(check
    COMMAND ${TROLL_CHECK} --case example
    COMMAND ${TROLL_CHECK} --case stand
    COMMAND ${CMAKE_SOURCE_DIR}/sanity/lutcache.sh --troll $<TARGET_FILE:${PROJECT_NAME}>
    DEPENDS ${PROJECT_NAME} USES_TERMINAL
    COMMENT "Regression tests (bitwise) + LUT cache test")
add_custom_target(check-tolerance
    COMMAND ${TROLL_CHECK} --case example --mode tolerance
    COMMAND ${TROLL_CHECK} --case stand --mode tolerance
    DEPENDS ${PROJECT_NAME} USES_TERMINAL
    COMMENT "Regression tests (tolerance on stand-level outputs)")
add_custom_target(golden
    COMMAND ${TROLL_CHECK} --case example --update-golden --build-info "${TROLL_BUILD_INFO}"
    COMMAND ${TROLL_CHECK} --case stand --update-golden --build-info "${TROLL_BUILD_INFO}"
    DEPENDS ${PROJECT_NAME} USES_TERMINAL
    COMMENT "Regenerating the regression references in sanity/golden")
# kept for existing habits: 'make test' runs the CI test
add_custom_target(test DEPENDS check)

# --- Clean target ---
set_property(DIRECTORY APPEND PROPERTY
    ADDITIONAL_CLEAN_FILES
        "${CMAKE_BINARY_DIR}/sanity_runs"
)

# --- API documentation (Doxygen) ---
# make docs        HTML documentation in <build>/docs/html (open index.html)
# make docs-check  regenerate it, report coverage, fail on documentation errors
find_package(Doxygen QUIET)
if(DOXYGEN_FOUND)
    find_package(Python3 COMPONENTS Interpreter QUIET)
    set(TROLL_DOCS_DIR ${CMAKE_BINARY_DIR}/docs)
    configure_file(${CMAKE_SOURCE_DIR}/docs/Doxyfile.in ${CMAKE_BINARY_DIR}/Doxyfile @ONLY)
    add_custom_target(docs
        COMMAND ${CMAKE_COMMAND} -E remove_directory ${TROLL_DOCS_DIR}
        COMMAND ${CMAKE_COMMAND} -E make_directory ${TROLL_DOCS_DIR}
        COMMAND ${DOXYGEN_EXECUTABLE} ${CMAKE_BINARY_DIR}/Doxyfile
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        COMMENT "Generating API documentation in ${TROLL_DOCS_DIR}/html" VERBATIM)
    if(Python3_Interpreter_FOUND)
        add_custom_target(docs-check
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/docs/doc_coverage.py ${TROLL_DOCS_DIR}
            DEPENDS docs
            COMMENT "Documentation coverage and error check" USES_TERMINAL VERBATIM)
    endif()
else()
    message(STATUS "Doxygen not found: 'make docs' and 'make docs-check' unavailable")
endif()

