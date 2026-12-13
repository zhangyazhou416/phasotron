#pragma once

#include "phasotron/ops/node.hpp"

#include <memory>
#include <string>

namespace phasotron {

namespace io {
class PsrfitsArchiveWriter;
}

//! Writes the sub-integrations it is handed to a PSRFITS archive: the end of a flow that folds.
//!
//! The archive is opened at the first sub-integration and completed at finish(), from which point
//! it has its final name; until then it is being written under that name with ".tmp" added. A
//! sub-integration holding less than `minimum_seconds` of data is left out, which drops an
//! incomplete one at the end of the data, as dspsr's -Lmin does.
class WriteArchive : public SinkNode {
public:
    struct Options {
        std::string path;                // The archive to write.
        std::string command;             // What produced it, written to PROC_CMD.
        bool float32 = false;            // float32 profiles instead of 16-bit ones.
        bool overwrite = false;          // Replace a file that already exists.
        double minimum_seconds = 0.0;    // Sub-integrations shorter than this are left out.
    };

    //! Throws InvalidArgument without a path or with a negative `minimum_seconds`, and IoError
    //! when the file exists and `overwrite` is not set: before anything is processed.
    explicit WriteArchive(Options options, std::string id = "write");

    Contract contract(const SignalType& in, Observation& meta) const override;
    void take(const Signal& result) override;
    void finish() override;

    //! Sub-integrations written so far.
    long written() const noexcept { return written_; }

private:
    Options options_;
    std::string id_;
    std::unique_ptr<io::PsrfitsArchiveWriter> file_;
    long written_ = 0;
};

} // namespace phasotron
