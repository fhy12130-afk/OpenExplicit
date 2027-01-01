cmake_minimum_required(VERSION 3.24)
project(OpenExplicit VERSION 3.0.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
enable_testing()
option(FHY_WARNINGS_AS_ERRORS "Treat compiler warnings as errors" OFF)
if(FHY_WARNINGS_AS_ERRORS)
    set(CMAKE_COMPILE_WARNING_AS_ERROR ON)
endif()
set(OPENEXPLICIT_TEST_TIMEOUT 180 CACHE STRING "Per-test timeout in seconds (raise for sanitizer builds)")

include(CheckLanguage)
option(OPENEXPLICIT_ENABLE_METAL "Enable Apple Silicon Metal GPU backend on macOS" ON)
option(OPENEXPLICIT_ENABLE_CUDA "Probe for and enable the CUDA backend" ON)
option(OPENEXPLICIT_DYNAMIC_CUDA_PLUGIN "Load CUDA from an optional sibling plugin in the CLI" OFF)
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

add_library(fhy_cpu src/cpu/explicit_hex8_cpu.cpp src/cpu/structural_cpu.cpp src/implicit/unified_solver.cpp)
target_include_directories(fhy_cpu PUBLIC src)
find_package(Threads REQUIRED)
target_link_libraries(fhy_cpu PUBLIC Threads::Threads)

if(OPENEXPLICIT_ENABLE_CUDA AND CMAKE_CUDA_COMPILER)
    enable_language(CUDA)
    set(CMAKE_CUDA_STANDARD 17)
    set(CMAKE_CUDA_STANDARD_REQUIRED ON)
    add_executable(cuda_check check.cu)
    add_test(NAME cuda_smoke COMMAND cuda_check)

    add_library(fhy_gpu src/gpu/explicit_hex8_gpu.cu src/gpu/structural_gpu.cu src/gpu/implicit_gpu.cu)
    target_link_libraries(fhy_gpu PUBLIC fhy_cpu)
    target_include_directories(fhy_gpu PUBLIC src)
    target_compile_definitions(fhy_gpu PUBLIC FHY_HAS_CUDA=1)
    if(CMAKE_CUDA_COMPILER_ID STREQUAL "NVIDIA")
        target_compile_options(fhy_gpu PRIVATE --fmad=false --expt-relaxed-constexpr $<$<CXX_COMPILER_ID:MSVC>:-Xcompiler=/bigobj>)
    endif()
    if(OPENEXPLICIT_DYNAMIC_CUDA_PLUGIN)
        set_target_properties(fhy_cpu fhy_gpu PROPERTIES POSITION_INDEPENDENT_CODE ON)
        add_library(openexplicit_cuda SHARED src/gpu/cuda_plugin.cu)
        target_compile_definitions(openexplicit_cuda PRIVATE FHY_EXPORT_CUDA_PLUGIN=1)
        target_link_libraries(openexplicit_cuda PRIVATE fhy_gpu)
        # Distribute a self-contained plugin. Only the system NVIDIA driver is required.
        set_target_properties(openexplicit_cuda PROPERTIES CUDA_RUNTIME_LIBRARY Static)
        if(CMAKE_CUDA_COMPILER_ID STREQUAL "NVIDIA")
            target_compile_options(openexplicit_cuda PRIVATE --fmad=false --expt-relaxed-constexpr $<$<CXX_COMPILER_ID:MSVC>:-Xcompiler=/bigobj>)
        endif()
    else()
        target_sources(fhy_gpu PRIVATE src/gpu/cuda_plugin.cu)
    endif()
else()
    message(STATUS "OpenExplicit: CUDA backend disabled or unavailable")
endif()

add_library(fhy_cuda_loader STATIC src/gpu/cuda_plugin_loader.cpp)
target_include_directories(fhy_cuda_loader PUBLIC src)
target_link_libraries(fhy_cuda_loader PRIVATE ${CMAKE_DL_LIBS})
if(OPENEXPLICIT_DYNAMIC_CUDA_PLUGIN)
    # Even a host without nvcc can build the portable, driverless executable.
    target_compile_definitions(fhy_cuda_loader PUBLIC FHY_DYNAMIC_CUDA_PLUGIN=1)
    if(TARGET openexplicit_cuda)
        add_dependencies(fhy_cuda_loader openexplicit_cuda)
        target_compile_definitions(fhy_cuda_loader PUBLIC FHY_BUNDLED_CUDA_PLUGIN=1)
    endif()
elseif(TARGET fhy_gpu)
    target_link_libraries(fhy_cuda_loader PUBLIC fhy_gpu)
endif()

add_executable(openexplicit apps/fhy_gpufem_bench.cpp)
add_executable(fhy_gpufem_bench apps/fhy_gpufem_bench.cpp)
if(MSVC)
    # Keep paths passed from Tauri and serialized back to UTF-8 JSON intact.
    target_sources(openexplicit PRIVATE apps/utf8.manifest)
    target_sources(fhy_gpufem_bench PRIVATE apps/utf8.manifest)
endif()
set(fhy_tests test_hex8_unit test_m1_bar_5k test_m2_j2_restart test_m3a_concrete
              test_m3b_beam_cbis test_m3c_contact_controls test_m3d_rc_column test_m4_io_threads
              test_m5_frontend_multimat_rigid_tet test_m6_dynamic_blast
              test_m7_shells_cables_discrete test_m8_contact_3d
              test_m9_vtu_databases_dynain test_m10_v1_validation test_m11_lsdyna_io_restart
              test_m12_implicit_modal_state test_m13_eos_jc_geotech
              test_m14_hyper_foam_composite test_m15_multiphysics test_m16_hardware_plugin
              test_m18_abaqus_gmsh_quality test_m19_riks_subcycling_audit test_m21_metal_v2_r12
              test_m22_abaqus_seismic_gpu_subcycle)
if(APPLE AND OPENEXPLICIT_ENABLE_METAL)
    enable_language(OBJCXX)
    add_library(fhy_metal STATIC src/gpu/metal_backend.mm)
    set_target_properties(fhy_metal PROPERTIES OBJCXX_STANDARD 17 OBJCXX_STANDARD_REQUIRED ON
        OBJCXX_EXTENSIONS OFF)
    target_compile_options(fhy_metal PRIVATE -fobjc-arc -Wall -Wextra -Wpedantic -ffp-contract=off)
    target_link_libraries(fhy_metal PUBLIC fhy_cpu PRIVATE "-framework Metal" "-framework Foundation")
    target_compile_definitions(fhy_metal PUBLIC FHY_HAS_METAL=1)
    list(APPEND fhy_tests test_m17_metal_gpu)
endif()

foreach(test IN LISTS fhy_tests)
    add_executable(${test} tests/${test}.cpp)
    add_test(NAME ${test} COMMAND ${test})
    set_tests_properties(${test} PROPERTIES TIMEOUT "${OPENEXPLICIT_TEST_TIMEOUT}")
endforeach()

if(TARGET fhy_metal)
    foreach(target IN ITEMS openexplicit fhy_gpufem_bench test_m17_metal_gpu test_m21_metal_v2_r12)
        target_link_libraries(${target} PRIVATE fhy_metal)
    endforeach()
    add_dependencies(test_m17_metal_gpu openexplicit)
    include(tests/m17_shader_host.cmake)
    target_compile_definitions(test_m21_metal_v2_r12 PRIVATE FHY_ENABLE_METAL=1)
    target_include_directories(test_m21_metal_v2_r12 PRIVATE "${CMAKE_CURRENT_BINARY_DIR}")
    target_compile_definitions(test_m17_metal_gpu PRIVATE
        M17_CLI="$<TARGET_FILE:openexplicit>" M17_EXAMPLES="${CMAKE_CURRENT_SOURCE_DIR}/examples")
    set_tests_properties(test_m17_metal_gpu PROPERTIES TIMEOUT 1500)
endif()

add_dependencies(test_m22_abaqus_seismic_gpu_subcycle openexplicit)
target_compile_definitions(test_m22_abaqus_seismic_gpu_subcycle PRIVATE
    M22_CLI="$<TARGET_FILE:openexplicit>" M22_EXAMPLES="${CMAKE_CURRENT_SOURCE_DIR}/examples")
if(TARGET fhy_gpu)
    target_compile_definitions(test_m22_abaqus_seismic_gpu_subcycle PRIVATE FHY_ENABLE_CUDA=1)
endif()
add_dependencies(test_m21_metal_v2_r12 openexplicit)
target_compile_definitions(test_m21_metal_v2_r12 PRIVATE
    M21_CLI="$<TARGET_FILE:openexplicit>" M21_EXAMPLES="${CMAKE_CURRENT_SOURCE_DIR}/examples"
    M21_REFS="${CMAKE_CURRENT_SOURCE_DIR}/tests/data/r12_m13_m15_refs.json")
set_tests_properties(test_m21_metal_v2_r12 PROPERTIES TIMEOUT 1500)
add_dependencies(test_m19_riks_subcycling_audit openexplicit)
target_compile_definitions(test_m19_riks_subcycling_audit PRIVATE
    M19_EXAMPLES="${CMAKE_CURRENT_SOURCE_DIR}/examples")
add_dependencies(test_m18_abaqus_gmsh_quality openexplicit)
target_compile_definitions(test_m18_abaqus_gmsh_quality PRIVATE
    M18_CLI="$<TARGET_FILE:openexplicit>" M18_EXAMPLES="${CMAKE_CURRENT_SOURCE_DIR}/examples")
add_dependencies(test_m16_hardware_plugin openexplicit)
target_compile_definitions(test_m16_hardware_plugin PRIVATE
    M16_CLI="$<TARGET_FILE:openexplicit>" M16_EXAMPLES="${CMAKE_CURRENT_SOURCE_DIR}/examples")
target_compile_definitions(test_m15_multiphysics PRIVATE
    M15_EXAMPLES="${CMAKE_CURRENT_SOURCE_DIR}/examples")
target_compile_definitions(test_m14_hyper_foam_composite PRIVATE
    M14_EXAMPLES="${CMAKE_CURRENT_SOURCE_DIR}/examples")
target_compile_definitions(test_m13_eos_jc_geotech PRIVATE
    M13_EXAMPLES="${CMAKE_CURRENT_SOURCE_DIR}/examples")
target_compile_definitions(test_m12_implicit_modal_state PRIVATE
    M12_EXAMPLES="${CMAKE_CURRENT_SOURCE_DIR}/examples")

set(M11_REF_DIR "/tmp/oe_m11_r12_ref" CACHE PATH "Optional local R12 reference outputs")
target_compile_definitions(test_m11_lsdyna_io_restart PRIVATE
    M11_REF_DIR="${M11_REF_DIR}" M11_IMPACT_DECK="${CMAKE_CURRENT_SOURCE_DIR}/examples/m9_impact.k")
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
    if(Python3_VERSION VERSION_GREATER_EQUAL 3.9)
        add_test(NAME test_m20_pyopenexplicit
            COMMAND Python3::Interpreter "${CMAKE_CURRENT_SOURCE_DIR}/python/tests/test_pyopenexplicit.py" -v)
        set_tests_properties(test_m20_pyopenexplicit PROPERTIES
            ENVIRONMENT "OPENEXPLICIT_BIN=$<TARGET_FILE:openexplicit>;PYTHONPATH=${CMAKE_CURRENT_SOURCE_DIR}/python"
            TIMEOUT "${OPENEXPLICIT_TEST_TIMEOUT}")
    endif()
    target_compile_definitions(test_m16_hardware_plugin PRIVATE M16_PYTHON="$<TARGET_FILE:Python3::Interpreter>")
    set(generator "${CMAKE_CURRENT_SOURCE_DIR}/tools/gen_m3d_rc_column_deck.py")
    foreach(preset IN ITEMS intact pre_damaged crater)
        set(deck "${CMAKE_CURRENT_BINARY_DIR}/m4_${preset}.k")
        add_custom_command(OUTPUT "${deck}"
            COMMAND Python3::Interpreter "${generator}" --preset "${preset}" --out "${deck}"
            DEPENDS "${generator}" VERBATIM)
        target_sources(test_m4_io_threads PRIVATE "${deck}")
    endforeach()
    target_compile_definitions(test_m4_io_threads PRIVATE FHY_TEST_DECK_DIR="${CMAKE_CURRENT_BINARY_DIR}")

    set(matrix_dir "${CMAKE_CURRENT_BINARY_DIR}/v1_matrix")
    set(matrix_generator "${CMAKE_CURRENT_SOURCE_DIR}/tools/gen_v1_validation_matrix.py")
    set(matrix_decks
        case01_elastic_wave_nrb.k case02_j2_cyclic_bar.k case03_tet13_cantilever.k
        case04_rigid_3d_gyro.k case05_conwep_hemispherical_slab.k case06_cscm_rc_blast_column.k
        case07_rc_column_crater_pushdown.k case08_prestressed_box_girder.k case09_rc_beam_drop_hammer.k
        case10_steel_tube_crush_dynain.k case11_isolated_portal_frame.k case12_eroding_projectile_slab.k)
    list(TRANSFORM matrix_decks PREPEND "${matrix_dir}/")
    add_custom_command(OUTPUT ${matrix_decks}
        COMMAND Python3::Interpreter "${matrix_generator}" --out-dir "${matrix_dir}"
        DEPENDS "${matrix_generator}" "${generator}"
        COMMENT "Generating 12 OpenExplicit v1.0 R12 validation decks" VERBATIM)
    target_sources(test_m10_v1_validation PRIVATE ${matrix_decks})
    add_custom_command(OUTPUT "${matrix_dir}/case09_z8.k"
        COMMAND Python3::Interpreter "${matrix_generator}" --out-dir "${matrix_dir}" --case09-z8
        DEPENDS "${matrix_generator}" "${generator}" VERBATIM)
    target_sources(test_m19_riks_subcycling_audit PRIVATE "${matrix_dir}/case09_z8.k")
    add_dependencies(test_m19_riks_subcycling_audit test_m10_v1_validation)
    target_compile_definitions(test_m19_riks_subcycling_audit PRIVATE FHY_V1_MATRIX_DIR="${matrix_dir}")
    target_compile_definitions(test_m10_v1_validation PRIVATE FHY_V1_MATRIX_DIR="${matrix_dir}")
endif()

foreach(target IN ITEMS fhy_cpu fhy_cuda_loader openexplicit fhy_gpufem_bench ${fhy_tests})
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4 /EHsc /fp:precise /bigobj)
    else()
        target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic -ffp-contract=off)
    endif()
endforeach()

foreach(target IN ITEMS openexplicit fhy_gpufem_bench ${fhy_tests})
    target_link_libraries(${target} PRIVATE fhy_cpu)
    if(target STREQUAL "openexplicit" OR target STREQUAL "fhy_gpufem_bench" OR target STREQUAL "test_m16_hardware_plugin")
        target_link_libraries(${target} PRIVATE fhy_cuda_loader)
    elseif(TARGET fhy_gpu)
        target_link_libraries(${target} PRIVATE fhy_gpu)
    endif()
endforeach()
