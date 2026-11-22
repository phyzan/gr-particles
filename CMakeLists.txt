cmake_minimum_required(VERSION 3.24)
project(gr-particles LANGUAGES CXX)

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
