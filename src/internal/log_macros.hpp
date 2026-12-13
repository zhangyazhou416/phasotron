#pragma once

/// Internal, source-tree-only logging & error macros for Phasotron.
///
/// Design (ported from Phasar, which mirrors the logging ergonomics of the
/// Uranus project):
///
///  1. Every log line carries a `[file:function@line] ` prefix so the exact
///     call site is visible in the message text itself.
///  2. `PHASOTRON_THROW(code, ...)` is the one-stop failure primitive: it logs
///     the message once at error level (with the location prefix) and then
///     throws `phasotron::Error` carrying the *same* message. Never use it for
///     recoverable conditions — use PHASOTRON_LOG_WARN for those.
///  3. Levels are compile-time guarded: `should_log()` is checked before any
///     formatting work, so disabled log statements are near-free.
///
/// This header is deliberately NOT installed: it pulls in spdlog, and public
/// Phasotron headers must stay dependency-free. Library and CLI sources
/// include it through the BUILD_INTERFACE `src/` include path.

#include <chrono>
#include <cstring>
#include <memory>
#include <string>
#include <string_view>

#include <spdlog/fmt/fmt.h>
#include <spdlog/spdlog.h>

#include "phasotron/core/error.hpp"
#include "phasotron/core/log.hpp"

#define PHASOTRON_FILENAME (strrchr(__FILE__, '/') ? strrchr(__FILE__, '/') + 1 : __FILE__)

namespace phasotron::log::detail {

/// Fetch (or lazily create) the named spdlog logger owned by Phasotron's private registry.
std::shared_ptr<spdlog::logger> get_logger(std::string_view module);

/// Prepend the "[file:function@line] " location tag to a formatted message.
std::string augment_location(const char* file, const char* function, int line);

/// Simple RAII timer for uniform operation timing logs.
class ScopedTimer {
public:
    explicit ScopedTimer(std::string module, std::string label)
        : module_(std::move(module)),
          label_(std::move(label)),
          start_(std::chrono::steady_clock::now()) {}

    double elapsed_ms() const noexcept {
        const auto now = std::chrono::steady_clock::now();
        return std::chrono::duration<double, std::milli>(now - start_).count();
    }

    ~ScopedTimer() {
        if (!dismissed_) {
            auto logger = get_logger(module_);
            SPDLOG_LOGGER_DEBUG(logger, "{} completed ({:.2f} ms)", label_, elapsed_ms());
        }
    }

    void dismiss() noexcept { dismissed_ = true; }

private:
    std::string                           module_;
    std::string                           label_;
    std::chrono::steady_clock::time_point start_;
    bool                                  dismissed_ = false;
};

} // namespace phasotron::log::detail

// ---------------------------------------------------------------------------
// Level-guarded, location-augmented log macros.
//
// Usage:  PHASOTRON_LOG_INFO("io.psrfits", "Loaded {}: shape=({},{},{},{})",
//                            path, nsub, npol, nchan, nbin);
//
// The should_log() guard runs before fmt::format so disabled statements pay
// only a registry lookup; trace/debug statements in hot loops stay cheap.
// ---------------------------------------------------------------------------
#define PHASOTRON_LOG_TRACE(module, ...)                                              \
    do {                                                                              \
        if (::phasotron::log::should_log(module, ::phasotron::log::Level::Trace)) {   \
            ::phasotron::log::write(module, ::phasotron::log::Level::Trace,           \
                ::phasotron::log::detail::augment_location(PHASOTRON_FILENAME,        \
                                                            __FUNCTION__, __LINE__)   \
                    + fmt::format(__VA_ARGS__));                                      \
        }                                                                             \
    } while (0)

#define PHASOTRON_LOG_DEBUG(module, ...)                                              \
    do {                                                                              \
        if (::phasotron::log::should_log(module, ::phasotron::log::Level::Debug)) {   \
            ::phasotron::log::write(module, ::phasotron::log::Level::Debug,           \
                ::phasotron::log::detail::augment_location(PHASOTRON_FILENAME,        \
                                                            __FUNCTION__, __LINE__)   \
                    + fmt::format(__VA_ARGS__));                                      \
        }                                                                             \
    } while (0)

#define PHASOTRON_LOG_INFO(module, ...)                                               \
    do {                                                                              \
        if (::phasotron::log::should_log(module, ::phasotron::log::Level::Info)) {    \
            ::phasotron::log::write(module, ::phasotron::log::Level::Info,            \
                ::phasotron::log::detail::augment_location(PHASOTRON_FILENAME,        \
                                                            __FUNCTION__, __LINE__)   \
                    + fmt::format(__VA_ARGS__));                                      \
        }                                                                             \
    } while (0)

#define PHASOTRON_LOG_WARN(module, ...)                                               \
    do {                                                                              \
        if (::phasotron::log::should_log(module, ::phasotron::log::Level::Warn)) {    \
            ::phasotron::log::write(module, ::phasotron::log::Level::Warn,            \
                ::phasotron::log::detail::augment_location(PHASOTRON_FILENAME,        \
                                                            __FUNCTION__, __LINE__)   \
                    + fmt::format(__VA_ARGS__));                                      \
        }                                                                             \
    } while (0)

#define PHASOTRON_LOG_ERROR(module, ...)                                              \
    do {                                                                              \
        if (::phasotron::log::should_log(module, ::phasotron::log::Level::Error)) {   \
            ::phasotron::log::write(module, ::phasotron::log::Level::Error,           \
                ::phasotron::log::detail::augment_location(PHASOTRON_FILENAME,        \
                                                            __FUNCTION__, __LINE__)   \
                    + fmt::format(__VA_ARGS__));                                      \
        }                                                                             \
    } while (0)

#define PHASOTRON_LOG_CRITICAL(module, ...)                                           \
    do {                                                                              \
        if (::phasotron::log::should_log(module, ::phasotron::log::Level::Critical)) {\
            ::phasotron::log::write(module, ::phasotron::log::Level::Critical,        \
                ::phasotron::log::detail::augment_location(PHASOTRON_FILENAME,        \
                                                            __FUNCTION__, __LINE__)   \
                    + fmt::format(__VA_ARGS__));                                      \
        }                                                                             \
    } while (0)

// ---------------------------------------------------------------------------
// PHASOTRON_THROW — the unified "log once, throw once" failure primitive.
//
// Logs the message at error level on the "error" module logger (with the
// [file:function@line] location tag) and throws phasotron::Error carrying the
// identical message. The CLI top level therefore never re-logs an Error.
//
// Usage:  PHASOTRON_THROW(FitsError, "cannot read column {}: {}", name, status);
// ---------------------------------------------------------------------------
#define PHASOTRON_THROW(error_code, ...)                                              \
    do {                                                                              \
        const std::string phasotron_throw_message =                                   \
            ::phasotron::log::detail::augment_location(PHASOTRON_FILENAME,            \
                                                        __FUNCTION__, __LINE__)       \
            + fmt::format(__VA_ARGS__);                                               \
        ::phasotron::log::write("error", ::phasotron::log::Level::Error,              \
                                phasotron_throw_message);                             \
        throw ::phasotron::Error(::phasotron::ErrorCode::error_code,                  \
                                 phasotron_throw_message);                            \
    } while (0)
