# [L4] phasotron_pipeline — Flow (what to run), Planner (how to run it) and Runtime (running it).

set(PHASOTRON_PIPELINE_SOURCES
    flow.cpp
    parallel_runtime.cpp
    plan.cpp
    runtime.cpp
)

add_library(phasotron_pipeline ${PHASOTRON_PIPELINE_SOURCES})
add_library(phasotron::pipeline ALIAS phasotron_pipeline)

target_link_libraries(phasotron_pipeline
    PUBLIC
        phasotron::io
        phasotron::ops
    PRIVATE
        phasotron_warnings
)

set_target_properties(phasotron_pipeline PROPERTIES
    VERSION ${PROJECT_VERSION}
    SOVERSION ${PROJECT_VERSION_MAJOR}
    EXPORT_NAME pipeline
)
