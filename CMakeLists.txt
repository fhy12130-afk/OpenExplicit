cmake_minimum_required(VERSION 3.24)
project(OpenExplicit VERSION 0.9.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
enable_testing()
set(OPENEXPLICIT_TEST_TIMEOUT 180 CACHE STRING "Per-test timeout in seconds (raise for sanitizer builds)")

include(CheckLanguage)
option(OPENEXPLICIT_ENABLE_CUDA "Probe for and enable the CUDA backend" ON)
if(DEFINED FHY_ENABLE_CUDA)
    set(OPENEXPLICIT_ENABLE_CUDA "${FHY_ENABLE_CUDA}")
endif()

if(OPENEXPLICIT_ENABLE_CUDA)
    if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
        set(CMAKE_CUDA_ARCHITECTURES native)
    endif()
    check_language(CUDA)
    if(WIN32 AND NOT CMAKE_CUDA_COMPILER AND DEFINED CACHE{CMAKE_CUDA_ARCHITECTURES})
        message(STATUS "OpenExplicit: CUDA compiler not detected; falling back to CPU-only build (set OPENEXPLICIT_ENABLE_CUDA=OFF to silence).")
    endif()
endif()

add_library(fhy_cpu src/cpu/explicit_hex8_cpu.cpp src/cpu/structural_cpu.cpp)
target_include_directories(fhy_cpu PUBLIC src)
find_package(Threads REQUIRED)
target_link_libraries(fhy_cpu PUBLIC Threads::Threads)

if(OPENEXPLICIT_ENABLE_CUDA AND CMAKE_CUDA_COMPILER)
    enable_language(CUDA)
    set(CMAKE_CUDA_STANDARD 17)
    set(CMAKE_CUDA_STANDARD_REQUIRED ON)
    add_executable(cuda_check check.cu)
    add_test(NAME cuda_smoke COMMAND cuda_check)

    add_library(fhy_gpu src/gpu/explicit_hex8_gpu.cu src/gpu/structural_gpu.cu)
    target_include_directories(fhy_gpu PUBLIC src)
    target_compile_definitions(fhy_gpu PUBLIC FHY_HAS_CUDA=1)
    if(CMAKE_CUDA_COMPILER_ID STREQUAL "NVIDIA")
        target_compile_options(fhy_gpu PRIVATE --fmad=false --expt-relaxed-constexpr)
    endif()
else()
    message(STATUS "OpenExplicit: building CPU backend only (no CUDA required)")
endif()

add_executable(openexplicit apps/fhy_gpufem_bench.cpp)
add_executable(fhy_gpufem_bench apps/fhy_gpufem_bench.cpp)
set(fhy_tests test_hex8_unit test_m1_bar_5k test_m2_j2_restart test_m3a_concrete
              test_m3b_beam_cbis test_m3c_contact_controls test_m3d_rc_column test_m4_io_threads
              test_m5_frontend_multimat_rigid_tet test_m6_dynamic_blast
              test_m7_shells_cables_discrete test_m8_contact_3d
              test_m9_vtu_databases_dynain)
foreach(test IN LISTS fhy_tests)
    add_executable(${test} tests/${test}.cpp)
    add_test(NAME ${test} COMMAND ${test})
    set_tests_properties(${test} PROPERTIES TIMEOUT "${OPENEXPLICIT_TEST_TIMEOUT}")
endforeach()

target_compile_definitions(test_m9_vtu_databases_dynain PRIVATE
    M9_IMPACT_DECK="${CMAKE_CURRENT_SOURCE_DIR}/examples/m9_impact.k")
target_compile_definitions(test_m7_shells_cables_discrete PRIVATE
    M7_SDOF_DECK="${CMAKE_CURRENT_SOURCE_DIR}/examples/m7_sdof.k"
    M7_MIXED_DECK="${CMAKE_CURRENT_SOURCE_DIR}/examples/m7_mixed.k")
target_compile_definitions(test_m6_dynamic_blast PRIVATE
    M6_PANEL_DECK="${CMAKE_CURRENT_SOURCE_DIR}/examples/m6_rc_panel.k")

# When Python is available, also exercise the user-facing deck generator.
# The library, CLI and inline parser fixtures build without an interpreter.
find_package(Python3 QUIET COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    set(generator "${CMAKE_CURRENT_SOURCE_DIR}/tools/gen_m3d_rc_column_deck.py")
    foreach(preset IN ITEMS intact pre_damaged crater)
        set(deck "${CMAKE_CURRENT_BINARY_DIR}/m4_${preset}.k")
        add_custom_command(OUTPUT "${deck}"
            COMMAND Python3::Interpreter "${generator}" --preset "${preset}" --out "${deck}"
            DEPENDS "${generator}" VERBATIM)
        target_sources(test_m4_io_threads PRIVATE "${deck}")
    endforeach()
    target_compile_definitions(test_m4_io_threads PRIVATE FHY_TEST_DECK_DIR="${CMAKE_CURRENT_BINARY_DIR}")
endif()

foreach(target IN ITEMS fhy_cpu openexplicit fhy_gpufem_bench ${fhy_tests})
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4 /EHsc /fp:precise)
    else()
        target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic -ffp-contract=off)
    endif()
endforeach()

foreach(target IN ITEMS openexplicit fhy_gpufem_bench ${fhy_tests})
    target_link_libraries(${target} PRIVATE fhy_cpu)
    if(TARGET fhy_gpu)
        target_link_libraries(${target} PRIVATE fhy_gpu)
    endif()
endforeach()
