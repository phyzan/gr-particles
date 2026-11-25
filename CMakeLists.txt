cmake_minimum_required(VERSION 3.24)

# GCC, unless a C++ compiler is given (-DCMAKE_CXX_COMPILER=...). Must be set before project()
if(NOT DEFINED CMAKE_CXX_COMPILER AND NOT DEFINED ENV{CXX})
    find_program(GR_PARTICLES_GXX NAMES g++ REQUIRED)
    set(CMAKE_CXX_COMPILER ${GR_PARTICLES_GXX})
endif()

project(gr-particles LANGUAGES CXX)

if(NOT CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    message(FATAL_ERROR "gr-particles is compiled with GCC, but the C++ compiler is ${CMAKE_CXX_COMPILER_ID} (${CMAKE_CXX_COMPILER})")
endif()

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Header-only dependencies: odecraft also brings in ndspan, xdiff and lazex
add_subdirectory(external/odecraft)
add_subdirectory(external/diffeo)

file(GLOB_RECURSE GR_PARTICLES_HEADERS CONFIGURE_DEPENDS src/*.hpp)

add_library(gr-particles INTERFACE)
target_sources(gr-particles INTERFACE FILE_SET HEADERS BASE_DIRS src FILES ${GR_PARTICLES_HEADERS})
target_link_libraries(gr-particles INTERFACE odecraft::odecraft diffeo::diffeo)

# Adds gr-particles_verify_interface_header_sets, which compiles each header on its own. It is
# not built by default, but its sources give compile_commands.json an entry for every header.
set_target_properties(gr-particles PROPERTIES VERIFY_INTERFACE_HEADER_SETS ON)

# ----------- Executable ---------------
# With the flags odecraft compiles odecraft::crafted with, under GCC. DEBUG is odecraft's option

add_executable(gr-particles-run src/io/main.cpp)
target_link_libraries(gr-particles-run PRIVATE gr-particles)
target_compile_options(gr-particles-run PRIVATE
    -fopenmp-simd
    -Wall -Wextra -Wpedantic -Wshadow -Wno-sign-conversion -Wno-unused-parameter
)

if(DEBUG OR CMAKE_BUILD_TYPE STREQUAL "Debug")
    target_compile_options(gr-particles-run PRIVATE -O0 -g3 -UNDEBUG)
else()
    target_compile_options(gr-particles-run PRIVATE
        -O3 -flto=auto -funroll-loops -DNDEBUG -g0 -fno-math-errno -fno-trapping-math
        -finline-functions -finline-limit=10000
    )
    target_link_options(gr-particles-run PRIVATE -flto=auto)
endif()
