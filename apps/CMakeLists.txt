# Command-line tools. Each is a thin front end: it turns its options into a Flow and runs it.
add_executable(psrfold psrfold.cpp)
target_compile_definitions(psrfold PRIVATE PHASOTRON_VERSION_STR="${PROJECT_VERSION}")
target_link_libraries(psrfold PRIVATE
    phasotron::pipeline
    phasotron_cli11
    phasotron_warnings
)
install(TARGETS psrfold RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}" COMPONENT runtime)

add_executable(psrfil psrfil.cpp)
target_compile_definitions(psrfil PRIVATE PHASOTRON_VERSION_STR="${PROJECT_VERSION}")
target_link_libraries(psrfil PRIVATE
    phasotron::pipeline
    phasotron_cli11
    phasotron_warnings
)
install(TARGETS psrfil RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}" COMPONENT runtime)
