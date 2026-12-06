#  Boundary/corner rule alignment tests, performance gate and difference tool.
#

include_directories("${OPENSUBDIV_INCLUDE_DIR}")

find_package(Threads)

# The test and diff tool cross-validate against the real Far/Sdc implementation,
# so link the same object libraries that make up osdCPU (the boundaryalign module
# itself is also bundled into the osd CPU libraries).
set(BOUNDARY_ALIGN_BRIDGE_OBJECTS
    $<TARGET_OBJECTS:boundaryalign_obj>
    $<TARGET_OBJECTS:sdc_obj>
    $<TARGET_OBJECTS:vtr_obj>
    $<TARGET_OBJECTS:far_obj>
)

set(BOUNDARY_ALIGN_LIBS )
if(Threads_FOUND)
    list(APPEND BOUNDARY_ALIGN_LIBS Threads::Threads)
endif()

# ---------------------------------------------------------------------------
# Functional regression: table structure, rule numerics, four boundary cases,
# seam consistency and OpenSubdiv cross-validation.
#
osd_add_executable(boundary_align_test "regression"
    boundary_align_test.cpp
    ${BOUNDARY_ALIGN_BRIDGE_OBJECTS}
)
target_link_libraries(boundary_align_test ${BOUNDARY_ALIGN_LIBS})
install(TARGETS boundary_align_test DESTINATION "${CMAKE_BINDIR_BASE}")
add_test(NAME boundary_align_test
         COMMAND ${EXECUTABLE_OUTPUT_PATH}/boundary_align_test)
set_tests_properties(boundary_align_test PROPERTIES TIMEOUT 180)

# ---------------------------------------------------------------------------
# Performance gate: 1,000,000 control points, one evaluation <= 3 s.
#
osd_add_executable(boundary_perf "regression"
    boundary_perf.cpp
    $<TARGET_OBJECTS:boundaryalign_obj>
)
target_link_libraries(boundary_perf ${BOUNDARY_ALIGN_LIBS})
install(TARGETS boundary_perf DESTINATION "${CMAKE_BINDIR_BASE}")
add_test(NAME boundary_perf
         COMMAND ${EXECUTABLE_OUTPUT_PATH}/boundary_perf)
set_tests_properties(boundary_perf PROPERTIES TIMEOUT 180)

# ---------------------------------------------------------------------------
# CLI difference comparison tool over the mandated boundary scenarios.
#
osd_add_executable(osd_boundary_diff "regression"
    boundary_diff_tool.cpp
    ${BOUNDARY_ALIGN_BRIDGE_OBJECTS}
)
target_link_libraries(osd_boundary_diff ${BOUNDARY_ALIGN_LIBS})
install(TARGETS osd_boundary_diff DESTINATION "${CMAKE_BINDIR_BASE}")
add_test(NAME osd_boundary_diff
         COMMAND ${EXECUTABLE_OUTPUT_PATH}/osd_boundary_diff)
set_tests_properties(osd_boundary_diff PROPERTIES TIMEOUT 180)
