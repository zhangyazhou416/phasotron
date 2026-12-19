# [L1] phasotron_io — where data enters and leaves: the Source interface, the PSRFITS
# search-mode reader, the DADA file reader and the PSRFITS archive writer. CFITSIO is an
# implementation detail and is not linked publicly.

set(PHASOTRON_IO_SOURCES
    ascii_header.cpp
    dada_file.cpp
    file_source.cpp
    fits.cpp
    psrfits_archive.cpp
    psrfits_search.cpp
    sigproc_file.cpp
    sigproc_writer.cpp
)

add_library(phasotron_io ${PHASOTRON_IO_SOURCES})
add_library(phasotron::io ALIAS phasotron_io)

target_include_directories(phasotron_io
    PUBLIC
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
    PRIVATE
        ${CFITSIO_INCLUDE_DIR}
        ${PROJECT_SOURCE_DIR}/src
)

target_link_libraries(phasotron_io
    PUBLIC
        phasotron::core
    PRIVATE
        phasotron_warnings
        ${CFITSIO_LIBRARY}
)

set_target_properties(phasotron_io PROPERTIES
    VERSION ${PROJECT_VERSION}
    SOVERSION ${PROJECT_VERSION_MAJOR}
    EXPORT_NAME io
)
