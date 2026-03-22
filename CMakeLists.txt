cmake_minimum_required(VERSION 3.20)
project(crest_cfd LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_compile_options(-Wall -Wextra -Wpedantic -march=native)

find_package(OpenMP REQUIRED)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)

function(configure_target target)
  target_include_directories(${target} PRIVATE
    ${PROJECT_SOURCE_DIR}/include
    ${PROJECT_SOURCE_DIR}/src
  )
  target_link_libraries(${target} PRIVATE OpenMP::OpenMP_CXX)
endfunction()

add_executable(crest_cfd src/main.cpp)
configure_target(crest_cfd)

# Tests
add_executable(tests tests/tests.cpp)
configure_target(tests)
target_include_directories(tests PRIVATE ${PROJECT_SOURCE_DIR}/tests)
target_compile_options(tests PRIVATE -g -O0)
target_compile_definitions(tests PRIVATE)
enable_testing()
add_test(NAME tests COMMAND tests)

# Benchmarks
set(BENCHMARKS
  cavity_flow
  kelvin_helmholtz
  taylor_green
  atmospheric_flow
  couette
  rayleigh_benard
)

foreach(bench IN LISTS BENCHMARKS)
  add_executable(${bench} benchmarks/${bench}.cpp)
  configure_target(${bench})
endforeach()