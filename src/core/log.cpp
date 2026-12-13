#include "phasotron/core/log.hpp"

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <mutex>
#include <unordered_map>
#include <vector>

#include <spdlog/sinks/rotating_file_sink.h>
#include <spdlog/sinks/stdout_color_sinks.h>
#include <spdlog/sinks/stdout_sinks.h>
#include <spdlog/spdlog.h>

#include "internal/log_macros.hpp"
#include "phasotron/core/error.hpp"

namespace phasotron::log {

namespace {

spdlog::level::level_enum to_spdlog(Level lvl) noexcept {
    switch (lvl) {
        case Level::Trace:    return spdlog::level::trace;
        case Level::Debug:    return spdlog::level::debug;
        case Level::Info:     return spdlog::level::info;
        case Level::Warn:     return spdlog::level::warn;
        case Level::Error:    return spdlog::level::err;
        case Level::Critical: return spdlog::level::critical;
        case Level::Off:      return spdlog::level::off;
    }
    return spdlog::level::warn;
}

std::string trim_copy(std::string_view sv) {
    std::size_t start = 0;
    while (start < sv.size() && std::isspace(static_cast<unsigned char>(sv[start])) != 0) {
        ++start;
    }
    std::size_t end = sv.size();
    while (end > start && std::isspace(static_cast<unsigned char>(sv[end - 1])) != 0) {
        --end;
    }
    return std::string(sv.substr(start, end - start));
}

struct Registry {
    std::mutex                                                       mtx;
    bool                                                             initialized = false;
    Config                                                           config;
    std::vector<spdlog::sink_ptr>                                    sinks;
    std::unordered_map<std::string, Level>                           module_levels;
    std::unordered_map<std::string, std::shared_ptr<spdlog::logger>> loggers;

    void build_sinks_locked() {
        sinks.clear();
        if (config.color) {
            auto sink = std::make_shared<spdlog::sinks::stderr_color_sink_mt>();
            sink->set_pattern(config.pattern);
            sinks.push_back(std::move(sink));
        } else {
            auto sink = std::make_shared<spdlog::sinks::stderr_sink_mt>();
            sink->set_pattern(config.pattern);
            sinks.push_back(std::move(sink));
        }

        if (!config.log_file.empty()) {
            constexpr std::size_t kMaxFileBytes = 10 * 1024 * 1024; // 10 MiB
            constexpr std::size_t kMaxFiles     = 3;
            auto file_sink = std::make_shared<spdlog::sinks::rotating_file_sink_mt>(
                config.log_file, kMaxFileBytes, kMaxFiles);
            file_sink->set_pattern(config.pattern);
            sinks.push_back(std::move(file_sink));
        }
    }

    Level effective_level_locked(const std::string& module) const {
        auto it = module_levels.find(module);
        return (it != module_levels.end()) ? it->second : config.default_level;
    }

    void apply_to_existing_loggers_locked() {
        for (auto& kv : loggers) {
            kv.second->sinks() = sinks;
            kv.second->set_pattern(config.pattern);
            kv.second->set_level(to_spdlog(effective_level_locked(kv.first)));
        }
    }

    void ensure_initialized_locked() {
        if (initialized) {
            return;
        }
        initialized = true;
        build_sinks_locked();

        if (const char* env_spec = std::getenv("PHASOTRON_LOG_LEVEL");
            env_spec != nullptr && env_spec[0] != '\0') {
            if (auto lvl = parse_level(env_spec)) {
                config.default_level = *lvl;
            }
        }
    }

    std::shared_ptr<spdlog::logger> get_or_create_locked(std::string_view module) {
        ensure_initialized_locked();
        std::string key(module);
        auto it = loggers.find(key);
        if (it != loggers.end()) {
            return it->second;
        }
        auto logger = std::make_shared<spdlog::logger>(key, sinks.begin(), sinks.end());
        logger->set_pattern(config.pattern);
        logger->set_level(to_spdlog(effective_level_locked(key)));
        logger->flush_on(spdlog::level::critical);
        loggers.emplace(std::move(key), logger);
        return logger;
    }
};

Registry& registry() {
    static Registry instance;
    return instance;
}

} // namespace

namespace detail {

std::shared_ptr<spdlog::logger> get_logger(std::string_view module) {
    auto& reg = registry();
    std::lock_guard<std::mutex> lock(reg.mtx);
    return reg.get_or_create_locked(module);
}

std::string augment_location(const char* file, const char* function, int line) {
    // "[source_file:function@line] " — the tag leads the message text so the
    // exact call site is visible in every sink (stderr, file, JSON pipes).
    char buffer[64];
    std::snprintf(buffer, sizeof(buffer), "@%d] ", line);
    return std::string("[") + file + ":" + function + buffer;
}

} // namespace detail

bool should_log(std::string_view module, Level level) {
    auto& reg = registry();
    std::lock_guard<std::mutex> lock(reg.mtx);
    reg.ensure_initialized_locked();
    if (reg.config.default_level == Level::Off) {
        // A module-specific override can still re-enable output.
        auto it = reg.module_levels.find(std::string(module));
        return (it != reg.module_levels.end() && it->second != Level::Off);
    }
    return static_cast<int>(level) >= static_cast<int>(reg.effective_level_locked(std::string(module)));
}

void init(const Config& cfg) {
    auto& reg = registry();
    std::lock_guard<std::mutex> lock(reg.mtx);
    reg.config      = cfg;
    reg.initialized = true;
    reg.module_levels.clear();
    reg.build_sinks_locked();
    reg.apply_to_existing_loggers_locked();
}

void set_level(Level level) {
    auto& reg = registry();
    std::lock_guard<std::mutex> lock(reg.mtx);
    reg.ensure_initialized_locked();
    reg.config.default_level = level;
    reg.apply_to_existing_loggers_locked();
}

void set_module_level(std::string_view module, Level level) {
    auto& reg = registry();
    std::lock_guard<std::mutex> lock(reg.mtx);
    reg.ensure_initialized_locked();
    std::string key(module);
    reg.module_levels[key] = level;
    auto it = reg.loggers.find(key);
    if (it != reg.loggers.end()) {
        it->second->set_level(to_spdlog(level));
    }
}

void configure_levels(std::string_view spec) {
    std::size_t pos = 0;
    while (pos <= spec.size()) {
        const std::size_t comma = spec.find(',', pos);
        const std::string_view token =
            (comma == std::string_view::npos) ? spec.substr(pos) : spec.substr(pos, comma - pos);
        const std::string trimmed = trim_copy(token);

        if (!trimmed.empty()) {
            const std::size_t colon = trimmed.find(':');
            if (colon == std::string::npos) {
                auto lvl = parse_level(trimmed);
                if (!lvl) {
                    PHASOTRON_THROW(InvalidArgument,
                                    "Invalid log level '{}' (levels: trace, debug, info, "
                                    "warn, error, critical, off)",
                                    trimmed);
                }
                set_level(*lvl);
            } else {
                const std::string mod = trim_copy(std::string_view(trimmed).substr(0, colon));
                const std::string val = trim_copy(std::string_view(trimmed).substr(colon + 1));
                auto lvl = parse_level(val);
                if (mod.empty() || !lvl) {
                    PHASOTRON_THROW(InvalidArgument,
                                    "Invalid module log spec '{}' (expected 'module:level')",
                                    trimmed);
                }
                set_module_level(mod, *lvl);
            }
        }

        if (comma == std::string_view::npos) {
            break;
        }
        pos = comma + 1;
    }
}

std::optional<Level> parse_level(std::string_view text) noexcept {
    std::string lower;
    lower.reserve(text.size());
    for (char c : text) {
        if (std::isspace(static_cast<unsigned char>(c)) == 0) {
            lower.push_back(static_cast<char>(std::tolower(static_cast<unsigned char>(c))));
        }
    }
    if (lower == "trace")                        return Level::Trace;
    if (lower == "debug")                        return Level::Debug;
    if (lower == "info")                         return Level::Info;
    if (lower == "warn" || lower == "warning")   return Level::Warn;
    if (lower == "error" || lower == "err")      return Level::Error;
    if (lower == "critical" || lower == "fatal") return Level::Critical;
    if (lower == "off" || lower == "none")       return Level::Off;
    return std::nullopt;
}

std::string_view to_string(Level level) noexcept {
    switch (level) {
        case Level::Trace:    return "trace";
        case Level::Debug:    return "debug";
        case Level::Info:     return "info";
        case Level::Warn:     return "warn";
        case Level::Error:    return "error";
        case Level::Critical: return "critical";
        case Level::Off:      return "off";
    }
    return "warn";
}

void write(std::string_view module, Level level, std::string_view message) {
    if (level == Level::Off) {
        return;
    }
    auto logger = detail::get_logger(module);
    logger->log(to_spdlog(level), "{}", message);
}

void flush() {
    auto& reg = registry();
    std::lock_guard<std::mutex> lock(reg.mtx);
    for (auto& kv : reg.loggers) {
        kv.second->flush();
    }
}

} // namespace phasotron::log
