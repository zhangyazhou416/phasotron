# Command-line tools. Each is a thin front end: it turns its options into a Flow and runs it.
add_executable(psrfold psrfold.cpp)
target_link_libraries(psrfold PRIVATE
    phasotron::pipeline
    phasotron_warnings
)
install(TARGETS psrfold RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}" COMPONENT runtime)
