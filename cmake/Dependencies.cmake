# Offline-first dependency wiring.
#
# Covers the L0 logging backend (spdlog) and CFITSIO for the L1 I/O layer. PocketFFT and Catch2
# are added in the phases where their layers land.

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
