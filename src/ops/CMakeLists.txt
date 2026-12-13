# [L3] phasotron_ops — the Node interface and the processing nodes.
#
# Header-only until the first real node lands: for now it holds the Node contract, the node
# registry, and the parameter helpers that every node is written against.

add_library(phasotron_ops INTERFACE)
add_library(phasotron::ops ALIAS phasotron_ops)

target_include_directories(phasotron_ops INTERFACE
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

target_link_libraries(phasotron_ops INTERFACE phasotron::core)
