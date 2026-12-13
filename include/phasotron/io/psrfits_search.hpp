#pragma once

#include "phasotron/io/source.hpp"

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace phasotron::io {

class FitsFile;

//! A PSRFITS file in SEARCH mode as a Source.
//!
//! It emits the packed samples of the SUBINT table as they are stored, in time, channel,
//! polarization order, with the digitizer scale and offset of every row attached (RawPacking).
//! One file handle serves one thread at a time; a parallel runtime opens one per worker.
class PsrfitsSearchSource : public Source {
public:
    //! Whether the file is PSRFITS data in SEARCH mode.
    static bool probe(const std::string& path);

    //! Read the headers of `path`. Throws UnsupportedFormat for anything but PSRFITS SEARCH
    //! data, and NotImplemented for sample widths that are not supported yet.
    explicit PsrfitsSearchSource(const std::string& path);
    ~PsrfitsSearchSource() override;

    const SignalType& info() const noexcept override { return type_; }
    const Observation& observation() const noexcept override { return observation_; }
    SourceCaps caps() const noexcept override;
    std::uint64_t total_samples() const noexcept override { return total_samples_; }

    bool read(std::uint64_t sample, std::uint64_t count, Signal& out) override;

private:
    void read_header();

    std::unique_ptr<FitsFile> file_;
    SignalType type_;
    Observation observation_;
    std::uint64_t samples_per_row_ = 0;   // NSBLK
    std::uint64_t total_samples_ = 0;
    std::uint64_t bits_per_sample_ = 0;
    int data_column_ = 0;
    int scale_column_ = 0;                 // Zero when the file has no DAT_SCL / DAT_OFFS.
    int offset_column_ = 0;

    // Memory of the window read last; it backs the Signal handed out until the next read.
    std::vector<unsigned char> bytes_;
    std::vector<float> scales_;
    std::vector<float> offsets_;
    std::vector<std::uint64_t> row_counts_;
    RawPacking packing_;
};

} // namespace phasotron::io
