#include "phasotron/ops/write.hpp"

#include "phasotron/io/psrfits_archive.hpp"

#include <cstdio>
#include <utility>

namespace phasotron {

namespace {

//! Whether there is a file at `path`.
bool exists(const std::string& path) {
    std::FILE* probe = std::fopen(path.c_str(), "rb");
    if (probe == nullptr) {
        return false;
    }
    std::fclose(probe);
    return true;
}

} // namespace

WriteArchive::WriteArchive(Options options, std::string id)
    : options_(std::move(options)), id_(std::move(id)) {
    if (options_.path.empty()) {
        throw Error(ErrorCode::InvalidArgument, id_ + ": no file to write to (file)");
    }
    if (options_.minimum_seconds < 0.0) {
        throw Error(ErrorCode::InvalidArgument, id_ + ": Lmin must not be negative, got " +
                                                   std::to_string(options_.minimum_seconds));
    }
    if (!options_.overwrite && exists(options_.path)) {
        throw Error(ErrorCode::IoError, id_ + ": cannot write '" + options_.path +
                                           "': the file exists; give overwrite to replace it");
    }
}

Contract WriteArchive::contract(const SignalType& in, Observation& /*meta*/) const {
    if (in.domain != Domain::Folded) {
        throw TypeMismatch(Domain::Folded, in, id_);
    }
    Contract contract;
    contract.out = in;
    return contract;
}

void WriteArchive::take(const Signal& result) {
    if (result.folded != nullptr && result.folded->duration < options_.minimum_seconds) {
        return;
    }
    if (file_ == nullptr) {
        io::PsrfitsArchiveWriter::Options options;
        options.command = options_.command;
        options.float32 = options_.float32;
        options.overwrite = true;   // Whether it may replace a file was settled when the node was made.
        file_ = std::unique_ptr<io::PsrfitsArchiveWriter>(
            new io::PsrfitsArchiveWriter(options_.path, options));
    }
    file_->write(result);
    ++written_;
}

void WriteArchive::finish() {
    if (file_ == nullptr) {
        return;
    }
    file_->close();
    if (!file_->error().empty()) {
        throw Error(ErrorCode::IoError, id_ + ": " + file_->error());
    }
}

} // namespace phasotron
