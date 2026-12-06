#-------------------------------------------------------------------------------
set(PUBLIC_HEADER_FILES
    boundaryAlign.h
)

set(PRIVATE_HEADER_FILES )

#-------------------------------------------------------------------------------
set(SOURCE_FILES
    boundaryTable.cpp
    boundaryEvaluator.cpp
    boundaryDiff.cpp
)

set(DOXY_HEADER_FILES ${PUBLIC_HEADER_FILES})

include_directories("${CMAKE_CURRENT_BINARY_DIR}")

if (NOT NO_LIB)
    add_library(boundaryalign_obj
        OBJECT
            ${SOURCE_FILES}
            ${PRIVATE_HEADER_FILES}
            ${PUBLIC_HEADER_FILES}
    )

    set_target_properties(boundaryalign_obj
        PROPERTIES
            FOLDER "opensubdiv"
    )

    target_compile_features(boundaryalign_obj PUBLIC cxx_std_17)
endif()

#-------------------------------------------------------------------------------
osd_add_doxy_headers( "${DOXY_HEADER_FILES}" )

install(
    FILES
        ${PUBLIC_HEADER_FILES}
    DESTINATION
        "${CMAKE_INCDIR_BASE}/boundaryalign"
    PERMISSIONS
        OWNER_READ
        GROUP_READ
        WORLD_READ )
