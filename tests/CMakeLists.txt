add_executable(test_log unit/test_log.cpp)
target_include_directories(test_log PRIVATE ${PROJECT_SOURCE_DIR}/tests/unit)
target_link_libraries(test_log PRIVATE
    phasotron::core
    phasotron_warnings
    phasotron_internal_logging
)
add_test(NAME log_smoke COMMAND test_log)

add_executable(test_time unit/test_time.cpp)
target_include_directories(test_time PRIVATE ${PROJECT_SOURCE_DIR}/tests/unit)
target_link_libraries(test_time PRIVATE
    phasotron::core
    phasotron_warnings
)
add_test(NAME time_model COMMAND test_time)

add_executable(test_predict unit/test_predict.cpp)
target_include_directories(test_predict PRIVATE ${PROJECT_SOURCE_DIR}/tests/unit)
target_link_libraries(test_predict PRIVATE
    phasotron::predict
    phasotron_warnings
)
add_test(NAME predict COMMAND test_predict)

add_executable(test_fft unit/test_fft.cpp)
target_include_directories(test_fft PRIVATE ${PROJECT_SOURCE_DIR}/tests/unit ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(test_fft PRIVATE
    phasotron::ops
    phasotron_warnings
    phasotron_internal_fft
)
add_test(NAME fft COMMAND test_fft)

add_executable(test_convolve unit/test_convolve.cpp)
target_include_directories(test_convolve PRIVATE ${PROJECT_SOURCE_DIR}/tests/unit ${CFITSIO_INCLUDE_DIR})
target_compile_definitions(test_convolve PRIVATE
    PHASOTRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data"
)
target_link_libraries(test_convolve PRIVATE
    phasotron::pipeline
    phasotron_warnings
    ${CFITSIO_LIBRARY}
)
add_test(NAME convolve COMMAND test_convolve)

add_executable(test_filterbank unit/test_filterbank.cpp)
target_include_directories(test_filterbank PRIVATE ${PROJECT_SOURCE_DIR}/tests/unit ${CFITSIO_INCLUDE_DIR})
target_compile_definitions(test_filterbank PRIVATE
    PHASOTRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data"
)
target_link_libraries(test_filterbank PRIVATE
    phasotron::pipeline
    phasotron_warnings
    ${CFITSIO_LIBRARY}
)
add_test(NAME filterbank COMMAND test_filterbank)

add_executable(test_dada unit/test_dada.cpp)
target_include_directories(test_dada PRIVATE ${PROJECT_SOURCE_DIR}/tests/unit ${CFITSIO_INCLUDE_DIR})
target_link_libraries(test_dada PRIVATE
    phasotron::pipeline
    phasotron_warnings
    ${CFITSIO_LIBRARY}
)
add_test(NAME dada COMMAND test_dada)

add_executable(test_psrfits unit/test_psrfits.cpp)
target_include_directories(test_psrfits PRIVATE ${PROJECT_SOURCE_DIR}/tests/unit ${CFITSIO_INCLUDE_DIR})
target_compile_definitions(test_psrfits PRIVATE
    PHASOTRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data"
)
target_link_libraries(test_psrfits PRIVATE
    phasotron::io
    phasotron_warnings
    ${CFITSIO_LIBRARY}
)
add_test(NAME psrfits_search COMMAND test_psrfits)

add_executable(test_nodes unit/test_nodes.cpp)
target_include_directories(test_nodes PRIVATE ${PROJECT_SOURCE_DIR}/tests/unit ${CFITSIO_INCLUDE_DIR})
target_compile_definitions(test_nodes PRIVATE
    PHASOTRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data"
)
target_link_libraries(test_nodes PRIVATE
    phasotron::pipeline
    phasotron_warnings
    ${CFITSIO_LIBRARY}
)
add_test(NAME nodes COMMAND test_nodes)

add_executable(test_sample_delay unit/test_sample_delay.cpp)
target_include_directories(test_sample_delay PRIVATE ${PROJECT_SOURCE_DIR}/tests/unit)
target_link_libraries(test_sample_delay PRIVATE
    phasotron::ops
    phasotron_warnings
)
add_test(NAME sample_delay COMMAND test_sample_delay)

add_executable(test_fold unit/test_fold.cpp)
target_include_directories(test_fold PRIVATE ${PROJECT_SOURCE_DIR}/tests/unit ${CFITSIO_INCLUDE_DIR})
target_compile_definitions(test_fold PRIVATE
    PHASOTRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data"
)
target_link_libraries(test_fold PRIVATE
    phasotron::pipeline
    phasotron_warnings
    ${CFITSIO_LIBRARY}
)
add_test(NAME fold COMMAND test_fold)

add_executable(test_write unit/test_write.cpp)
target_include_directories(test_write PRIVATE ${PROJECT_SOURCE_DIR}/tests/unit ${CFITSIO_INCLUDE_DIR})
target_compile_definitions(test_write PRIVATE
    PHASOTRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data"
)
target_link_libraries(test_write PRIVATE
    phasotron::pipeline
    phasotron_warnings
    ${CFITSIO_LIBRARY}
)
add_test(NAME write COMMAND test_write)

add_executable(test_flow unit/test_flow.cpp)
target_include_directories(test_flow PRIVATE ${PROJECT_SOURCE_DIR}/tests/unit)
target_link_libraries(test_flow PRIVATE
    phasotron::pipeline
    phasotron_warnings
)
add_test(NAME flow_model COMMAND test_flow)

add_executable(test_flow_parse unit/test_flow_parse.cpp)
target_include_directories(test_flow_parse PRIVATE ${PROJECT_SOURCE_DIR}/tests/unit)
target_link_libraries(test_flow_parse PRIVATE
    phasotron::pipeline
    phasotron_warnings
)
add_test(NAME flow_parse COMMAND test_flow_parse)

add_executable(test_sigproc unit/test_sigproc.cpp)
target_include_directories(test_sigproc PRIVATE ${PROJECT_SOURCE_DIR}/tests/unit)
target_link_libraries(test_sigproc PRIVATE
    phasotron::io
    phasotron_warnings
)
add_test(NAME sigproc COMMAND test_sigproc)

add_executable(test_t2predict unit/test_t2predict.cpp)
target_include_directories(test_t2predict PRIVATE ${PROJECT_SOURCE_DIR}/tests/unit)
target_link_libraries(test_t2predict PRIVATE
    phasotron::predict
    phasotron_warnings
)
add_test(NAME t2predict COMMAND test_t2predict)
