// Smoke tests for the ported Phasar logging system.
//
// This intentionally avoids Catch2 for now; the logging layer is the first
// thing to land and must be buildable/testable before the rest of the tree.
// When Catch2 is vendored in Phase 0, these checks move into a TEST_CASE.

#include <cstdio>
#include <string>

#include "internal/log_macros.hpp"
#include "phasotron/core/error.hpp"
#include "phasotron/core/log.hpp"

namespace {

int failures = 0;

#define CHECK(condition)                                                       \
    do {                                                                       \
        if (!(condition)) {                                                    \
            std::fprintf(stderr, "CHECK failed at %s:%d: %s\n", __FILE__,      \
                         __LINE__, #condition);                                \
            ++failures;                                                        \
        }                                                                      \
    } while (0)

} // namespace

int main() {
    using phasotron::Error;
    using phasotron::ErrorCode;
    using phasotron::log::Level;

    // Level parsing is case-insensitive and tolerates surrounding whitespace.
    CHECK(phasotron::log::parse_level("WARN") == Level::Warn);
    CHECK(phasotron::log::parse_level(" warning ") == Level::Warn);
    CHECK(phasotron::log::parse_level("err") == Level::Error);
    CHECK(phasotron::log::parse_level("fatal") == Level::Critical);
    CHECK(!phasotron::log::parse_level("bogus").has_value());

    CHECK(phasotron::log::to_string(Level::Trace) == "trace");
    CHECK(phasotron::log::to_string(Level::Critical) == "critical");

    // Default library level is Warn; module overrides win.
    phasotron::log::Config config;
    config.default_level = Level::Warn;
    config.color = false;
    phasotron::log::init(config);
    CHECK(phasotron::log::should_log("core", Level::Warn));
    CHECK(phasotron::log::should_log("core", Level::Error));
    CHECK(!phasotron::log::should_log("core", Level::Info));

    phasotron::log::set_module_level("core", Level::Debug);
    CHECK(phasotron::log::should_log("core", Level::Debug));
    CHECK(!phasotron::log::should_log("core", Level::Trace));

    // Multi-module spec: "module:level,level" forms.
    phasotron::log::configure_levels("core:off, io:info");
    CHECK(!phasotron::log::should_log("core", Level::Error));
    CHECK(phasotron::log::should_log("io", Level::Info));

    // Malformed spec throws the unified Error type.
    config.default_level = Level::Off;
    phasotron::log::init(config);
    bool threw = false;
    try {
        phasotron::log::configure_levels("bogus:level");
    } catch (const Error& error) {
        threw = (error.code() == ErrorCode::InvalidArgument);
    }
    CHECK(threw);

    // Macros compile and run through the public write path.
    config.default_level = Level::Trace;
    phasotron::log::init(config);
    PHASOTRON_LOG_INFO("test", "value={}", 42);
    PHASOTRON_LOG_DEBUG("test", "debug message");
    PHASOTRON_LOG_WARN("test", "warning message");
    phasotron::log::flush();

    if (failures != 0) {
        std::fprintf(stderr, "%d check(s) failed\n", failures);
        return 1;
    }
    std::printf("log smoke test passed\n");
    return 0;
}
