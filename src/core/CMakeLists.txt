# [L0] phasotron_core — data model, signals, errors, and spdlog logging.

set(PHASOTRON_CORE_SOURCES
    buffer.cpp
    log.cpp
    observation.cpp
    signal.cpp
    time.cpp
)

if(NOT PHASOTRON_SPDLOG_SYSTEM)
    list(APPEND PHASOTRON_CORE_SOURCES $<TARGET_OBJECTS:phasotron_spdlog_objs>)
endif()

add_library(phasotron_core ${PHASOTRON_CORE_SOURCES})
add_library(phasotron::core ALIAS phasotron_core)

target_include_directories(phasotron_core
    PUBLIC
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

target_link_libraries(phasotron_core
    PUBLIC
        Threads::Threads
    PRIVATE
        phasotron_warnings
        phasotron_internal_logging
)
if(PHASOTRON_SPDLOG_SYSTEM)
    target_link_libraries(phasotron_core PRIVATE spdlog::spdlog)
endif()

set_target_properties(phasotron_core PROPERTIES
    VERSION ${PROJECT_VERSION}
    SOVERSION ${PROJECT_VERSION_MAJOR}
    EXPORT_NAME core
)
