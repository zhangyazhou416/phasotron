#pragma once

#include "phasotron/core/observation.hpp"
#include "phasotron/core/signal.hpp"

#include <cstdint>
#include <cstdio>
#include <string>

namespace phasotron::io {

//! Writes a SIGPROC filterbank file: a binary header of ASCII key-value pairs prefixed by their
//! length, followed by the samples in TFP order.  The format matches the one xaopipe_opfb and
//! dspsr's digifil produce.
class SigProcWriter {
public:
    //! Open `path` for writing.  Throws IoError when the file cannot be opened.
    explicit SigProcWriter(const std::string& path);
    ~SigProcWriter();

    SigProcWriter(const SigProcWriter&) = delete;
    SigProcWriter& operator=(const SigProcWriter&) = delete;

    //! Write the canonical SIGPROC header describing `type` and `obs`.  `cmd` is written
    //! to the rawdatafile field.
    void write_header(const SignalType& type, const Observation& obs, const std::string& cmd = {});

    //! Write `bytes` of raw sample data.
    void write_data(const void* data, std::uint64_t bytes);

private:
    int write_string(const char* str);
    int write_int(const char* name, int value);
    int write_double(const char* name, double value);

    std::FILE* file_ = nullptr;
    std::string path_;
};

} // namespace phasotron::io