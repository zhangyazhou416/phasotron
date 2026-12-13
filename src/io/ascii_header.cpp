#include "internal/ascii_header.hpp"

#include "phasotron/core/error.hpp"

#include <cerrno>
#include <cstdlib>
#include <cstring>

namespace phasotron::io::internal {

namespace {

//! The smallest header block there is; HDR_SIZE says when there is more.
constexpr std::uint64_t kHeaderBlock = 4096;

Error bad_header(const std::string& path, const std::string& why) {
    return Error(ErrorCode::UnsupportedFormat, "dada: " + path + ": " + why);
}

bool is_blank(char c) noexcept {
    return c == ' ' || c == '\t';
}

//! The whole number at the start of `value`, or `fallback` when there is none or it does not fit.
long long whole_number(const std::string& value, long long fallback) {
    char* end = nullptr;
    errno = 0;
    const long long number = std::strtoll(value.c_str(), &end, 10);
    return end == value.c_str() || errno == ERANGE ? fallback : number;
}

} // namespace

AsciiHeader AsciiHeader::read(std::FILE* file, const std::string& path) {
    // The first block says how large the header is, and it may take more than that one block.
    std::string block(static_cast<std::size_t>(kHeaderBlock), '\0');
    for (;;) {
        if (std::fread(&block[0], 1, block.size(), file) != block.size()) {
            throw bad_header(path, "the file ends inside a header block of " + std::to_string(block.size()) +
                                      " bytes");
        }
        AsciiHeader header;
        header.lines_.assign(block.c_str(), std::strlen(block.c_str()));
        std::string claimed;
        char* end = nullptr;
        const bool found = header.get("HDR_SIZE", claimed);
        const unsigned long long size = std::strtoull(claimed.c_str(), &end, 10);
        if (!found || claimed.empty() || end != claimed.c_str() + claimed.size() || size == 0) {
            throw bad_header(path, "HDR_SIZE is '" + claimed + "'");
        }
        if (size > block.size()) {
            block.assign(static_cast<std::size_t>(size), '\0');
            if (std::fseek(file, 0, SEEK_SET) != 0) {
                throw Error(ErrorCode::IoError, "dada: " + path + ": cannot go back to the start of the header");
            }
            continue;
        }
        if (size != block.size() &&
            std::fseek(file, static_cast<long>(size) - static_cast<long>(block.size()), SEEK_CUR) != 0) {
            throw Error(ErrorCode::IoError, "dada: " + path + ": cannot step over the header");
        }
        header.size_ = size;
        return header;
    }
}

bool AsciiHeader::get(std::string_view key, std::string& value) const {
    std::size_t at = 0;
    while (at < lines_.size()) {
        std::size_t end = lines_.find('\n', at);
        if (end == std::string::npos) {
            end = lines_.size();
        }
        const std::string_view line(lines_.data() + at, end - at);
        at = end + 1;
        if (line.size() < key.size() + 1 || line.compare(0, key.size(), key) != 0 ||
            !is_blank(line[key.size()])) {
            continue;
        }
        std::size_t first = key.size();
        while (first < line.size() && is_blank(line[first])) {
            ++first;
        }
        std::size_t last = line.size();
        while (last > first && (is_blank(line[last - 1]) || line[last - 1] == '\r')) {
            --last;
        }
        value.assign(line.substr(first, last - first));
        return true;
    }
    return false;
}

double AsciiHeader::real(std::string_view key, double fallback) const {
    std::string value;
    if (!get(key, value)) {
        return fallback;
    }
    char* end = nullptr;
    const double number = std::strtod(value.c_str(), &end);
    return end == value.c_str() ? fallback : number;
}

long long AsciiHeader::integer(std::string_view key, long long fallback) const {
    std::string value;
    return get(key, value) ? whole_number(value, fallback) : fallback;
}

long long AsciiHeader::integer(std::string_view key, std::string_view alias, long long fallback) const {
    std::string value;
    if (!get(key, value) && !get(alias, value)) {
        return fallback;
    }
    return whole_number(value, fallback);
}

std::string AsciiHeader::text(std::string_view key, const std::string& fallback) const {
    std::string value;
    return get(key, value) ? value : fallback;
}

} // namespace phasotron::io::internal
