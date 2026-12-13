# [L1] phasotron_io — sources, formats and writers.
#
# Header-only until the first reader lands: for now it holds the Source interface that the
# planner and the runtime are written against.

add_library(phasotron_io INTERFACE)
add_library(phasotron::io ALIAS phasotron_io)

target_include_directories(phasotron_io INTERFACE
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

target_link_libraries(phasotron_io INTERFACE phasotron::core)
