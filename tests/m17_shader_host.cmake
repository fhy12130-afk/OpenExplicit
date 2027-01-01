# Test-only compilation of the embedded shader arithmetic with AppleClang.
# The production backend uses Metal's compiler and needs no offline toolchain.
function(openexplicit_extract_m17_shader component)
    set(header "${CMAKE_CURRENT_FUNCTION_LIST_DIR}/../src/gpu/metal_${component}.hpp")
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${header}")
    file(READ "${header}" source)
    string(FIND "${source}" [=[R"MSL(]=] start)
    string(FIND "${source}" [=[)MSL"]=] stop)
    if(start LESS 0 OR stop LESS_EQUAL start)
        message(FATAL_ERROR "Missing embedded MSL source in ${header}")
    endif()
    math(EXPR start "${start}+6")
    math(EXPR length "${stop}-${start}")
    string(SUBSTRING "${source}" ${start} ${length} shader)
    # Drop only the Metal resource-binding and grid-index attributes.
    string(REGEX REPLACE [=[\[\[(buffer\([0-9]+\)|thread_position_in_grid)\]\]]=] "" shader "${shader}")
    file(CONFIGURE OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/m17_${component}.inc" CONTENT "${shader}" @ONLY)
endfunction()

openexplicit_extract_m17_shader(materials)
openexplicit_extract_m17_shader(kernels)
openexplicit_extract_m17_shader(loads)
target_include_directories(test_m17_metal_gpu PRIVATE "${CMAKE_CURRENT_BINARY_DIR}")
