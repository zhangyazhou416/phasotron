# Offline-first dependency wiring.
#
# Covers the L0 logging backend (spdlog), CFITSIO for the L1 I/O layer, and the FFT for the L3
# operations that go between time and frequency. Catch2 is added in the phase where it lands.

include_guard(GLOBAL)

set(PHASOTRON_THIRD_PARTY_DIR "${CMAKE_CURRENT_SOURCE_DIR}/third_party")

# ---------------------------------------------------------------------------
# spdlog (internal logging backend)
#   Default: compile the offline third_party/spdlog once into an OBJECT
#   library embedded in phasotron_core, so the installed core library has no
#   external spdlog link dependency and never conflicts with a system spdlog.
# ---------------------------------------------------------------------------
set(PHASOTRON_SPDLOG_SYSTEM FALSE)

if(PHASOTRON_USE_SYSTEM_DEPS OR
   NOT EXISTS "${PHASOTRON_THIRD_PARTY_DIR}/spdlog/include/spdlog/spdlog.h")

    find_package(spdlog REQUIRED)
    set(PHASOTRON_SPDLOG_SYSTEM TRUE)

    add_library(phasotron_internal_logging INTERFACE)
    target_link_libraries(phasotron_internal_logging INTERFACE spdlog::spdlog)
    target_include_directories(phasotron_internal_logging INTERFACE
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>
    )
    message(STATUS "Phasotron: using system spdlog")

else()

    add_library(phasotron_spdlog_objs OBJECT
        "${PHASOTRON_THIRD_PARTY_DIR}/spdlog/src/spdlog.cpp"
        "${PHASOTRON_THIRD_PARTY_DIR}/spdlog/src/stdout_sinks.cpp"
        "${PHASOTRON_THIRD_PARTY_DIR}/spdlog/src/color_sinks.cpp"
        "${PHASOTRON_THIRD_PARTY_DIR}/spdlog/src/file_sinks.cpp"
        "${PHASOTRON_THIRD_PARTY_DIR}/spdlog/src/async.cpp"
        "${PHASOTRON_THIRD_PARTY_DIR}/spdlog/src/cfg.cpp"
        "${PHASOTRON_THIRD_PARTY_DIR}/spdlog/src/bundled_fmtlib_format.cpp"
    )
    target_compile_definitions(phasotron_spdlog_objs PUBLIC SPDLOG_COMPILED_LIB)
    target_include_directories(phasotron_spdlog_objs SYSTEM PUBLIC
        $<BUILD_INTERFACE:${PHASOTRON_THIRD_PARTY_DIR}/spdlog/include>
    )
    set_target_properties(phasotron_spdlog_objs PROPERTIES POSITION_INDEPENDENT_CODE ON)

    add_library(phasotron_internal_logging INTERFACE)
    target_compile_definitions(phasotron_internal_logging INTERFACE SPDLOG_COMPILED_LIB)
    target_include_directories(phasotron_internal_logging SYSTEM INTERFACE
        $<BUILD_INTERFACE:${PHASOTRON_THIRD_PARTY_DIR}/spdlog/include>
    )
    target_include_directories(phasotron_internal_logging INTERFACE
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>
    )
    message(STATUS "Phasotron: using offline vendored spdlog (third_party/spdlog)")

endif()

# ---------------------------------------------------------------------------
# CFITSIO (PSRFITS input and output)
#   The only system-level dependency; used by phasotron_io.
# ---------------------------------------------------------------------------
find_path(CFITSIO_INCLUDE_DIR fitsio.h)
find_library(CFITSIO_LIBRARY NAMES cfitsio)

if(NOT CFITSIO_INCLUDE_DIR OR NOT CFITSIO_LIBRARY)
    message(FATAL_ERROR
        "Phasotron needs CFITSIO (fitsio.h and libcfitsio). Install it, or point "
        "CFITSIO_INCLUDE_DIR and CFITSIO_LIBRARY at it.")
endif()

message(STATUS "Phasotron: CFITSIO include: ${CFITSIO_INCLUDE_DIR}")
message(STATUS "Phasotron: CFITSIO library: ${CFITSIO_LIBRARY}")

# ---------------------------------------------------------------------------
# CLI11 (command-line parsing for apps; header-only, BSD-3)
# ---------------------------------------------------------------------------
if(NOT EXISTS "${PHASOTRON_THIRD_PARTY_DIR}/cli11/include/CLI/CLI.hpp")
    message(FATAL_ERROR
        "Phasotron bundles CLI11 in third_party/cli11; restore it from the Phasar tree or fetch it.")
endif()
add_library(phasotron_cli11 INTERFACE)
target_include_directories(phasotron_cli11 SYSTEM INTERFACE
    $<BUILD_INTERFACE:${PHASOTRON_THIRD_PARTY_DIR}/cli11/include>
)
message(STATUS "Phasotron: using offline vendored CLI11 (third_party/cli11)")

# ---------------------------------------------------------------------------
# FFT (the convolution and the filterbank in the L3 operations layer)
#   Default: the header-only PocketFFT in third_party/, included by src/ops/fft.cpp alone and
#   compiled without its threading, because Phasotron runs jobs in parallel, not the inside of
#   a transform. With PHASOTRON_WITH_FFTW3 the system FFTW3f computes the transforms instead.
# ---------------------------------------------------------------------------
add_library(phasotron_internal_fft INTERFACE)

if(PHASOTRON_WITH_FFTW3)

    find_path(FFTW3_INCLUDE_DIR fftw3.h)
    find_library(FFTW3F_LIBRARY NAMES fftw3f)
    if(NOT FFTW3_INCLUDE_DIR OR NOT FFTW3F_LIBRARY)
        message(FATAL_ERROR
            "PHASOTRON_WITH_FFTW3 needs FFTW3 (fftw3.h and libfftw3f). Install it, or point "
            "FFTW3_INCLUDE_DIR and FFTW3F_LIBRARY at it.")
    endif()
    target_include_directories(phasotron_internal_fft SYSTEM INTERFACE "${FFTW3_INCLUDE_DIR}")
    target_link_libraries(phasotron_internal_fft INTERFACE "${FFTW3F_LIBRARY}")
    target_compile_definitions(phasotron_internal_fft INTERFACE PHASOTRON_HAVE_FFTW3=1)
    message(STATUS "Phasotron: FFT backend FFTW3f (${FFTW3F_LIBRARY})")

else()

    if(NOT EXISTS "${PHASOTRON_THIRD_PARTY_DIR}/pocketfft/pocketfft_hdronly.h")
        message(FATAL_ERROR
            "Phasotron bundles PocketFFT in third_party/pocketfft, where pocketfft_hdronly.h is "
            "missing; restore it, see third_party/pocketfft/README.md, or set PHASOTRON_WITH_FFTW3.")
    endif()
    target_include_directories(phasotron_internal_fft SYSTEM INTERFACE
        "${PHASOTRON_THIRD_PARTY_DIR}/pocketfft")
    target_compile_definitions(phasotron_internal_fft INTERFACE POCKETFFT_NO_MULTITHREADING)
    message(STATUS "Phasotron: FFT backend PocketFFT (third_party/pocketfft)")

endif()
