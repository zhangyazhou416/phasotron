# [L2] phasotron_predict — pulse phase as a function of time: the predictor interface, TEMPO
# polyco files, and the phase model a fold is driven by.

set(PHASOTRON_PREDICT_SOURCES
    phase_model.cpp
    polyco.cpp
    t2predictor.cpp
)

add_library(phasotron_predict ${PHASOTRON_PREDICT_SOURCES})
add_library(phasotron::predict ALIAS phasotron_predict)

target_include_directories(phasotron_predict
    PUBLIC
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

target_link_libraries(phasotron_predict
    PUBLIC
        phasotron::core
    PRIVATE
        phasotron_warnings
)

set_target_properties(phasotron_predict PROPERTIES
    VERSION ${PROJECT_VERSION}
    SOVERSION ${PROJECT_VERSION_MAJOR}
    EXPORT_NAME predict
)
