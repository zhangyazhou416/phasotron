add_executable(test_log unit/test_log.cpp)
target_link_libraries(test_log PRIVATE
    phasotron::core
    phasotron_warnings
    phasotron_internal_logging
)
add_test(NAME log_smoke COMMAND test_log)
