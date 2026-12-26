cmake_minimum_required(VERSION 3.24)

# GCC, unless a C++ compiler is given (-DCMAKE_CXX_COMPILER=...). Must be set before project()
if(NOT DEFINED CMAKE_CXX_COMPILER AND NOT DEFINED ENV{CXX})
    find_program(GR_PARTICLES_GXX NAMES g++ REQUIRED)
    set(CMAKE_CXX_COMPILER ${GR_PARTICLES_GXX})
endif()

project(gr-particles LANGUAGES CXX)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Header-only dependencies: odecraft also brings in ndspan, xdiff and lazex
add_subdirectory(external/odecraft)
add_subdirectory(external/diffeo)
add_subdirectory(external/tome) # brings in tomlplusplus

file(GLOB_RECURSE GR_PARTICLES_HEADERS CONFIGURE_DEPENDS src/*.hpp)

set(GR_PARTICLES_SOURCES
    src/interp/fields.cpp
    src/interp/interpolator.cpp
    src/interp/em_interp.cpp
    src/interp/BhacInterp.cpp
    src/input/init.cpp
    src/output/output.cpp
)

# Independent of the build type, so they combine with any of them
option(GR_PARTICLES_ASSERTS "Keep assert() enabled in optimized builds" OFF)
option(GR_PARTICLES_SANITIZE "Build with AddressSanitizer and UndefinedBehaviorSanitizer" OFF)

# With the flags odecraft compiles odecraft::crafted with. DEBUG is odecraft's option
function(gr_particles_compile_flags target)
    target_compile_options(${target} PRIVATE
        -fopenmp-simd
        -Wall -Wextra -Wpedantic -Wshadow -Wno-sign-conversion -Wno-unused-parameter
    )

    if(DEBUG OR CMAKE_BUILD_TYPE STREQUAL "Debug")
        target_compile_options(${target} PRIVATE -O0 -g3 -UNDEBUG)
    else()
        # GCC's -flto=auto links in parallel; Clang takes plain -flto
        set(GR_PARTICLES_LTO $<IF:$<CXX_COMPILER_ID:GNU>,-flto=auto,-flto>)
        target_compile_options(${target} PRIVATE
            -O3 ${GR_PARTICLES_LTO} -funroll-loops -DNDEBUG -g0 -fno-math-errno -fno-trapping-math
        )
        target_link_options(${target} PRIVATE ${GR_PARTICLES_LTO})
        if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
            target_compile_options(${target} PRIVATE -finline-functions -finline-limit=10000)
        endif()
    endif()

    # Comes after the -DNDEBUG above (and the build type's own), and the last -D/-U wins
    if(GR_PARTICLES_ASSERTS)
        target_compile_options(${target} PRIVATE -UNDEBUG)
    endif()

    # -g after the -g0 of optimized builds, for readable sanitizer stack traces
    if(GR_PARTICLES_SANITIZE)
        target_compile_options(${target} PRIVATE
            -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=undefined -g
        )
        target_link_options(${target} PRIVATE -fsanitize=address,undefined)
    endif()
endfunction()

# An object library: its objects are linked straight into the executable, so LTO sees
# all of them (a static archive of GCC LTO objects would need gcc-ar)
add_library(gr-particles OBJECT ${GR_PARTICLES_SOURCES})
target_sources(gr-particles PUBLIC FILE_SET HEADERS BASE_DIRS src FILES ${GR_PARTICLES_HEADERS})
target_link_libraries(gr-particles PUBLIC odecraft::odecraft diffeo::diffeo tome)
gr_particles_compile_flags(gr-particles)

# Adds gr-particles_verify_interface_header_sets, which compiles each header on its own. It is
# not built by default, but its sources give compile_commands.json an entry for every header.
set_target_properties(gr-particles PROPERTIES VERIFY_INTERFACE_HEADER_SETS ON)

# ----------- Executable ---------------

add_executable(gr-particles-run src/main.cpp)
target_link_libraries(gr-particles-run PRIVATE gr-particles)
gr_particles_compile_flags(gr-particles-run)
