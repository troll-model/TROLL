cmake_minimum_required(VERSION 3.10.0)

project(TROLL VERSION 4.1.0 LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
MESSAGE(STATUS "CXX compiler ${CMAKE_CXX_COMPILER}")

# --- Build target ---
# Find GSL package
find_package(GSL REQUIRED)
if(NOT ${GSL_FOUND})
    MESSAGE(FATAL_ERROR "The GSL library was not found")
endif()
MESSAGE(STATUS "GSL found")
MESSAGE(STATUS "   - version ${GSL_VERSION}")
MESSAGE(STATUS "   - included files located in ${GSL_INCLUDE_DIRS}")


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
target_link_libraries(${PROJECT_NAME} PRIVATE GSL::gsl GSL::gslcblas)

# Optional: build with AddressSanitizer and UndefinedBehaviorSanitizer to detect memory errors and leaks
# (slow; for testing only). Usage: cmake -S . -B build-asan -DTROLL_SANITIZE=ON
option(TROLL_SANITIZE "Build with address and undefined-behaviour sanitizers" OFF)
if(TROLL_SANITIZE)
    target_compile_options(${PROJECT_NAME} PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer -g)
    target_link_libraries(${PROJECT_NAME} PRIVATE -fsanitize=address,undefined)
endif()

# --- Test target ---
# check.sh $1 = nombre de pas de temps, défaut 20 dans le script
foreach(n 10 100 1000 10000)
    add_custom_target(sanity${n}
        COMMAND ${CMAKE_SOURCE_DIR}/sanity/check.sh ${n}
        COMMENT "Running sanity check — ${n} iterations (bit-by-bit comparison)"
        DEPENDS ${PROJECT_NAME}
    )
endforeach()

# Make 'test' depend on 'sanity' with 100 iterations (and any other tests in the future)
add_custom_target(test DEPENDS sanity100)

# --- Clean target ---
set_property(DIRECTORY APPEND PROPERTY
    ADDITIONAL_CLEAN_FILES
        "${CMAKE_BINARY_DIR}/base_results"
        "${CMAKE_BINARY_DIR}/test_runs"
)

