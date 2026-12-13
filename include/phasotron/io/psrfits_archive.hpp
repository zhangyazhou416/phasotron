#pragma once

#include "phasotron/core/signal.hpp"

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace phasotron::io {

namespace internal {
struct FitsWriter;
}

//! A PSRFITS file in FOLD mode under construction: a primary header, a HISTORY table with one
//! row, and a SUBINT table with one row per folded sub-integration.
//!
//! The headers are written from the first sub-integration, so the rows are written as they are
//! produced. The samples of each sub-integration are the sums of a fold; every profile is divided
//! by its hit counts and stored either as 16-bit values with a scale and an offset per profile,
//! exactly as PSRCHIVE stores them, or as float32.
//!
//! The file is written under a temporary name and moved into place by close(), which the
//! destructor also calls; a file that already exists is never replaced unless `overwrite` is set.
class PsrfitsArchiveWriter {
public:
    struct Options {
        std::string command;             // What produced the file, written to PROC_CMD.
        std::string scale = "FluxDen";   // Units of the profiles, written to SCALE.
        bool float32 = false;            // float32 profiles instead of 16-bit ones.
        bool overwrite = false;          // Replace a file that already exists.
    };

    //! Throws IoError when the file exists and `overwrite` is not set.
    explicit PsrfitsArchiveWriter(std::string path);
    PsrfitsArchiveWriter(std::string path, Options options);
    ~PsrfitsArchiveWriter();

    PsrfitsArchiveWriter(const PsrfitsArchiveWriter&) = delete;
    PsrfitsArchiveWriter& operator=(const PsrfitsArchiveWriter&) = delete;

    //! Append `subint` as the next row: a Folded signal with float32 samples in FPT order, whose
    //! metadata carries its hit counts. The first call also writes the headers; later
    //! sub-integrations must have the same shape as the first. Throws InvalidArgument for
    //! anything else, and FitsError or IoError when the file cannot be written.
    void write(const Signal& subint);

    //! Complete the file: write the number of sub-integrations and move it into place. Nothing
    //! is written after this and a second call does nothing. A file that could not be completed
    //! is left under its temporary name; error() then says why.
    void close() noexcept;

    const std::string& path() const noexcept { return path_; }
    long subints() const noexcept { return rows_; }

    //! Why the file could not be completed, or empty.
    const std::string& error() const noexcept { return error_; }

private:
    void write_headers(const Signal& first);
    void write_row(const Signal& subint);

    std::string path_;
    Options options_;
    std::unique_ptr<internal::FitsWriter> file_;
    // Fixed by the first sub-integration.
    SignalType type_;
    Observation observation_;
    int nbin_ = 0;
    Mjd archive_start_;
    std::vector<double> frequencies_;
    long rows_ = 0;
    bool closed_ = false;
    std::string error_;
    // Storage of the row being written.
    std::vector<float> amps_;       // [pol][chan][bin]: the profiles.
    std::vector<float> weights_;    // [chan]
    std::vector<float> offsets_;    // [pol][chan]
    std::vector<float> scales_;     // [pol][chan]
    std::vector<std::int16_t> packed_;
};

} // namespace phasotron::io
