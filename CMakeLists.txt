cmake_minimum_required(VERSION 3.22)
project(musicAudioCreator VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
# Lets clangd (via `clangd-ready ensure`) see the real compile flags.
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
# The renderer is also linked into a shared host (Matrix_Player).
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

# The GPU path (double-single, phase 4) was REMOVED (msg 90, docs/21 point 3): it gave other bits than the faithful references.
# Record copy in archivo_retirado/gpu_doble_simple/. A future GPU path must give the same bits (certified rounding) to come back.

# TWO PATHS SEPARATED BY A WALL (author's msgs 107-109, docs/25).
#  - nava_preciso: everything an export (`nava exportar` = `nava renderizar --con-precision`) is made of: the faithful references,
#    certified rounding, the .brava, the community, the DSD loop, the WAV/DSF writers and the shared definition of the music.
#  - nava_sin_precision: the fast preview (`nava renderizar --sin-precision`): Sampler, renderer, the 53-bit synthesis evaluation and
#    the C adapter Matrix_Player plays from. It may use nava_preciso (parser, definition); NEVER the other way round.
# The wall is checked by the linker: nava_muro is a SHARED copy of nava_preciso's objects linked with -Wl,--no-undefined and nothing
# else, so if any precise file ever calls code of the preview path, that symbol stays undefined and the build stops.
set(NAVA_PRECISO_SOURCES
    src/version.cc src/rational.cc src/parser.cc src/wav.cc src/precision.cc src/dsd.cc src/synthesis.cc src/synthesis_dd.cc
    src/reference.cc src/reference_pcm.cc src/sha256.cc src/fmath.cc src/brava.cc src/comunidad.cc src/export.cc
    # digital instruments (docs/26): each one in its own folder, the precise side here (inside the wall)
    src/instrumento.cc
    instrumentos/organo/organo_formato.cc instrumentos/organo/preciso/organo_preciso.cc
    instrumentos/piano/piano_formato.cc instrumentos/piano/preciso/piano_preciso.cc
    instrumentos/viola/viola_formato.cc instrumentos/viola/preciso/viola_preciso.cc
    instrumentos/sinte/sinte_formato.cc instrumentos/sinte/preciso/sinte_preciso.cc)
set(NAVA_SIN_PRECISION_SOURCES
    src/sin_precision/synthesis_rapida.cc src/sin_precision/sampler.cc src/sin_precision/render.cc src/sin_precision/nava_c.cc
    src/sin_precision/instrumento_rapido.cc
    instrumentos/organo/sin_precision/organo_rapido.cc instrumentos/piano/sin_precision/piano_rapido.cc
    instrumentos/viola/sin_precision/viola_rapida.cc instrumentos/sinte/sin_precision/sinte_rapido.cc)
find_package(Threads REQUIRED)

add_library(nava_preciso_obj OBJECT ${NAVA_PRECISO_SOURCES})
target_include_directories(nava_preciso_obj PUBLIC include ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_options(nava_preciso_obj PRIVATE -Wall -Wextra -Wpedantic -ffp-contract=off)

add_library(nava_preciso STATIC $<TARGET_OBJECTS:nava_preciso_obj>)
target_include_directories(nava_preciso PUBLIC include ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(nava_preciso PUBLIC Threads::Threads)

add_library(nava_muro SHARED $<TARGET_OBJECTS:nava_preciso_obj>)
target_link_libraries(nava_muro PRIVATE Threads::Threads)
target_link_options(nava_muro PRIVATE -Wl,--no-undefined)

add_library(nava_sin_precision STATIC ${NAVA_SIN_PRECISION_SOURCES})
target_include_directories(nava_sin_precision PUBLIC include ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_options(nava_sin_precision PRIVATE -Wall -Wextra -Wpedantic -ffp-contract=off)
target_link_libraries(nava_sin_precision PUBLIC nava_preciso)

# `nava`: both, for Matrix_Player (AE_NAVA_DIR) and the tool. The wall is built with it, so no build skips the check.
add_library(nava INTERFACE)
target_link_libraries(nava INTERFACE nava_sin_precision nava_preciso)
add_dependencies(nava_sin_precision nava_muro)

# When used as a subdirectory (Matrix_Player's audio_engine, AE_NAVA_DIR), only
# the library is built: no tool, no tests, no `check` target.
if(NOT PROJECT_IS_TOP_LEVEL)
    return()
endif()

add_executable(nava_tool tools/nava/main.cc)
set_target_properties(nava_tool PROPERTIES OUTPUT_NAME nava)
target_link_libraries(nava_tool PRIVATE nava)

# Tests, examples and benchmarks live in the sibling repository test_MusicAudioCreator (its CMakeLists builds this one).
