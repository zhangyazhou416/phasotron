#pragma once

#include "phasotron/io/source.hpp"

#include <cstdint>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

namespace phasotron::io {

//! A SIGPROC filterbank file as a Source.
//!
//! The file begins with a binary header: an int32 "HEADER_START" marker, then key-value pairs
//! (each a length-prefixed string), then "HEADER_END".  The data follow directly, one sample
//! per (channel, polarization) in time-major order, with `nbits` to a value.
//!
//! The source emits samples as they are stored ([time][chan][pol]) and attaches the float value
//! of each raw one, worked out as dspsr's generic unpackers do.
class SigProcSource : public Source {
public:
    //! Whether the file begins with the SIGPROC binary header marker.
    static bool probe(const std::string& path);

    //! Read the header of `path`.  Throws UnsupportedFormat for anything but a SIGPROC file.
    explicit SigProcSource(const std::string& path);
    ~SigProcSource() override;

    const SignalType& info() const noexcept override { return type_; }
    const Observation& observation() const noexcept override { return observation_; }
    SourceCaps caps() const noexcept override;
    std::uint64_t total_samples() const noexcept override { return total_samples_; }

    bool read(std::uint64_t sample, std::uint64_t count, Signal& out) override;

private:
    void read_header();

    std::string path_;
    std::FILE* file_ = nullptr;
    SignalType type_;
    Observation observation_;
    std::uint64_t header_bytes_ = 0;
    std::uint64_t bits_per_sample_ = 0;
    std::uint64_t total_samples_ = 0;
    std::vector<float> levels_;
    RawPacking packing_;
    std::vector<unsigned char> bytes_;
};

} // namespace phasotron::io