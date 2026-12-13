#pragma once

#include <stdexcept>
#include <string>
#include <string_view>

namespace phasotron {

enum class ErrorCode {
    InvalidArgument,
    OutOfRange,
    FileNotFound,
    UnsupportedFormat,
    IoError,
    FitsError,
    InvalidState,
    NumericalError,
    NotImplemented,
};

inline std::string_view to_string(ErrorCode code) noexcept {
    switch (code) {
        case ErrorCode::InvalidArgument:   return "InvalidArgument";
        case ErrorCode::OutOfRange:        return "OutOfRange";
        case ErrorCode::FileNotFound:      return "FileNotFound";
        case ErrorCode::UnsupportedFormat: return "UnsupportedFormat";
        case ErrorCode::IoError:           return "IoError";
        case ErrorCode::FitsError:         return "FitsError";
        case ErrorCode::InvalidState:      return "InvalidState";
        case ErrorCode::NumericalError:    return "NumericalError";
        case ErrorCode::NotImplemented:    return "NotImplemented";
    }
    return "Unknown";
}

class Error : public std::runtime_error {
public:
    Error(ErrorCode code, const std::string& message)
        : std::runtime_error(message), code_(code) {}

    ErrorCode code() const noexcept { return code_; }

private:
    ErrorCode code_;
};

} // namespace phasotron
