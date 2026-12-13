// The ASCII header block with which a DADA file or ring buffer begins: lines of "KEY value",
// the rest of the block filled with nulls. The sources that read one share this.
#pragma once

#include <cstdint>
#include <cstdio>
#include <string>
#include <string_view>

namespace phasotron::io::internal {

class AsciiHeader {
public:
    //! The header block at the start of `file`, which is left positioned on the first byte after
    //! it. Its size is HDR_SIZE, 4096 bytes at least. Throws UnsupportedFormat for a file too
    //! short for a header block or without HDR_SIZE, the way dspsr refuses one.
    static AsciiHeader read(std::FILE* file, const std::string& path);

    //! The value of `key` with the blanks around it removed; false when no line gives it.
    bool get(std::string_view key, std::string& value) const;

    //! The value of `key` as a number, or `fallback` when the line is missing or says nothing
    //! that parses.
    double real(std::string_view key, double fallback) const;
    long long integer(std::string_view key, long long fallback) const;
    //! The value of `key` as a whole number, or of `alias` when `key` is not there.
    long long integer(std::string_view key, std::string_view alias, long long fallback) const;
    std::string text(std::string_view key, const std::string& fallback) const;

    //! Bytes the block takes: HDR_SIZE.
    std::uint64_t size() const noexcept { return size_; }

private:
    std::string lines_;   // Up to the first null, which ends the text of the header.
    std::uint64_t size_ = 0;
};

} // namespace phasotron::io::internal
