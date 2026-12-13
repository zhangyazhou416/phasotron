cmake_minimum_required(VERSION 3.18)

project(phasotron
    VERSION 0.1.0
    DESCRIPTION "Modern C++17 pulsar baseband processing engine"
    LANGUAGES C CXX
)

# ---------------------------------------------------------------------------
# Global build settings
# ---------------------------------------------------------------------------
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

include(GNUInstallDirs)
include(CTest)

# ---------------------------------------------------------------------------
# Project options
# ---------------------------------------------------------------------------
option(BUILD_SHARED_LIBS              "Build shared libraries instead of static libraries" OFF)
option(PHASOTRON_USE_SYSTEM_DEPS      "Prefer system libraries over vendored third_party/" OFF)
option(PHASOTRON_BUILD_TESTS          "Build unit and regression tests" ON)
option(PHASOTRON_ENABLE_SANITIZERS    "Enable ASan + UBSan (GCC/Clang)" OFF)
# Reserved for later phases:
option(PHASOTRON_WITH_OPENMP          "Enable OpenMP parallelization if available" ON)
option(PHASOTRON_WITH_FFTW3           "Use FFTW3f backend instead of bundled PocketFFT" OFF)
option(PHASOTRON_ENABLE_PSRDADA       "Enable real-time DADA input via PSRDADA" OFF)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
include(CompilerOptions)
include(Dependencies)

find_package(Threads REQUIRED)

# ---------------------------------------------------------------------------
# Targets
# ---------------------------------------------------------------------------
add_subdirectory(src)
add_subdirectory(apps)

if(PHASOTRON_BUILD_TESTS)
    add_subdirectory(tests)
endif()

# ---------------------------------------------------------------------------
# Public headers and installation
# ---------------------------------------------------------------------------
install(DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/include/phasotron"
    DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}"
    COMPONENT dev
)

install(TARGETS phasotron_core phasotron_predict phasotron_io phasotron_ops phasotron_pipeline
    ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}" COMPONENT dev
    LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}" COMPONENT runtime
    RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}" COMPONENT runtime
)
