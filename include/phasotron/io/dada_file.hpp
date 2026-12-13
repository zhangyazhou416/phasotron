#pragma once

#include "phasotron/io/source.hpp"

#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

namespace phasotron::io {

//! A DADA file as a Source: a block of ASCII header, then the samples as they go round a ring
//! buffer. A ring buffer hands out the same bytes, so what reads a file reads a ring.
//!
//! It emits the samples as they are stored, [time][chan][pol][dim], and attaches to them the
//! float value of each raw one, worked out as dspsr's generic unpackers do. What may be in the
//! file is limited to what a flow can take: 4- or 8-bit samples of one real (NDIM 1) or one
//! complex (NDIM 2) value per polarization, or of powers (STATE Intensity, PP, QQ, PPQQ or
//! Stokes, with NDIM 1). The header is read as dspsr reads it (its ASCIIObservation). One file
//! handle serves one thread at a time; a parallel runtime opens one per worker.
class DadaFileSource : public Source {
public:
    //! Whether the file begins with a DADA header: one that gives its size, a version and an
    //! instrument.
    static bool probe(const std::string& path);

    //! Read the header of `path`. Throws UnsupportedFormat for anything but a DADA file, and
    //! NotImplemented for what is in one but cannot be processed yet.
    explicit DadaFileSource(const std::string& path);
    ~DadaFileSource() override;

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
    std::vector<float> levels_;            // The float value of each of the 2^nbit raw values.
    RawPacking packing_;
    std::vector<unsigned char> bytes_;     // Memory of the window read last.
};

} // namespace phasotron::io
