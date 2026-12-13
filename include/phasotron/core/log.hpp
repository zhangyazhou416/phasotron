#pragma once

#include <optional>
#include <string>
#include <string_view>

namespace phasotron::log {

enum class Level {
    Trace,
    Debug,
    Info,
    Warn,
    Error,
    Critical,
    Off,
};

struct Config {
    Level       default_level = Level::Warn; // Library default stays quiet; CLI sets Info.
    bool        color         = true;
    std::string log_file;                    // Optional rotating file sink path.
    std::string pattern       = "[%Y-%m-%d %H:%M:%S.%e] [%^%l%$] [%n] %v";
};

/// Initialize or reconfigure Phasotron's logging sinks (always writes to stderr, never stdout).
/// Thread-safe and idempotent.
void init(const Config& cfg = {});

/// Set the default log level across all Phasotron module loggers.
void set_level(Level level);

/// Override the log level for a single module (e.g. "io.psrfits", "ops", "core").
void set_module_level(std::string_view module, Level level);

/// Parse a spec string such as "debug" or "io.psrfits:debug,ops:warn" and apply it.
/// Throws phasotron::Error(InvalidArgument) on malformed input.
void configure_levels(std::string_view spec);

/// Parse a level name (case-insensitive: trace/debug/info/warn/warning/error/
/// critical/fatal/off).
std::optional<Level> parse_level(std::string_view text) noexcept;

std::string_view to_string(Level level) noexcept;

/// Whether a message at `level` would currently be emitted on `module`.
/// Used by the PHASOTRON_LOG_* macros to skip formatting for disabled levels.
bool should_log(std::string_view module, Level level);

/// Emit a pre-formatted log line through a named module logger.
void write(std::string_view module, Level level, std::string_view message);

/// Flush all active sinks.
void flush();

} // namespace phasotron::log
