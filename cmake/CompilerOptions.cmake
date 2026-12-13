# Compiler flags and sanitizers for Phasotron targets only (never third_party).

include_guard(GLOBAL)

add_library(phasotron_warnings INTERFACE)
target_compile_options(phasotron_warnings INTERFACE
    $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:
        -Wall
        -Wextra
        -Wpedantic
        -Wshadow
        -Wnon-virtual-dtor
        -Wcast-align
        -Woverloaded-virtual
    >
)

if(PHASOTRON_ENABLE_SANITIZERS)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
        target_compile_options(phasotron_warnings INTERFACE
            -fsanitize=address,undefined
            -fno-omit-frame-pointer
            -fno-optimize-sibling-calls
        )
        target_link_options(phasotron_warnings INTERFACE
            -fsanitize=address,undefined
        )
    else()
        message(WARNING "PHASOTRON_ENABLE_SANITIZERS is only supported on GCC/Clang")
    endif()
endif()

# Trace logs are stripped at compile time in Release builds for zero hot-path overhead.
target_compile_definitions(phasotron_warnings INTERFACE
    $<$<CONFIG:Release>:SPDLOG_ACTIVE_LEVEL=SPDLOG_LEVEL_DEBUG>
    $<$<NOT:$<CONFIG:Release>>:SPDLOG_ACTIVE_LEVEL=SPDLOG_LEVEL_TRACE>
)

# Cross-platform RPATH so an installed library finds vendored dependencies.
function(phasotron_configure_rpath)
    set(CMAKE_MACOSX_RPATH ON PARENT_SCOPE)
    set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE PARENT_SCOPE)
    if(APPLE)
        set(CMAKE_INSTALL_RPATH "@loader_path/../${CMAKE_INSTALL_LIBDIR}" PARENT_SCOPE)
    elseif(UNIX)
        set(CMAKE_INSTALL_RPATH "\$ORIGIN/../${CMAKE_INSTALL_LIBDIR}" PARENT_SCOPE)
    endif()
endfunction()
