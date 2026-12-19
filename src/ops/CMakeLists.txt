# [L3] phasotron_ops — the Node interface and the processing nodes. The write node uses the
# archive writer of the I/O layer; nothing else here needs to know about files.

set(PHASOTRON_OPS_SOURCES
    convolve.cpp
    detect.cpp
    fft.cpp
    filterbank.cpp
    fold.cpp
    registry.cpp
    response.cpp
    sample_delay.cpp
    unpack.cpp
    write.cpp
    write_sigproc.cpp
)

add_library(phasotron_ops ${PHASOTRON_OPS_SOURCES})
add_library(phasotron::ops ALIAS phasotron_ops)

target_include_directories(phasotron_ops
    PUBLIC
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
    PRIVATE
        ${PROJECT_SOURCE_DIR}/src
)

target_link_libraries(phasotron_ops
    PUBLIC
        phasotron::core
        phasotron::predict
    PRIVATE
        phasotron::io
        phasotron_warnings
        phasotron_internal_fft
)

# The kernels do their arithmetic in float32 one operation at a time, as dspsr does. Without this
# a compiler with FMA available (-march=native) would fuse products with the following addition,
# and the results would change by a rounding and differ from one machine to the next.
target_compile_options(phasotron_ops PRIVATE
    $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-ffp-contract=off>
)

set_target_properties(phasotron_ops PROPERTIES
    VERSION ${PROJECT_VERSION}
    SOVERSION ${PROJECT_VERSION_MAJOR}
    EXPORT_NAME ops
)
