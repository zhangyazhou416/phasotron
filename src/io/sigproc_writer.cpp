// SIGPROC filterbank writer in the format xaopipe_opfb and dspsr's digifil produce.
// Every key and most values are length-prefixed ASCII strings; numeric values are stored as
// int32 or double immediately after their key string.

#include "phasotron/io/sigproc_writer.hpp"

#include "phasotron/core/error.hpp"

#include <cmath>
#include <cstring>
#include <stdexcept>

namespace phasotron::io {

SigProcWriter::SigProcWriter(const std::string& path) : path_(path) {
    file_ = std::fopen(path.c_str(), "wb");
    if (file_ == nullptr) {
        throw Error(ErrorCode::IoError, "sigproc: cannot open '" + path + "' for writing");
    }
}

SigProcWriter::~SigProcWriter() {
    if (file_ != nullptr) std::fclose(file_);
}

int SigProcWriter::write_string(const char* str) {
    const int len = static_cast<int>(std::strlen(str));
    std::fwrite(&len, sizeof(int), 1, file_);
    std::fwrite(str, sizeof(char), static_cast<std::size_t>(len), file_);
    return len + static_cast<int>(sizeof(int));
}

int SigProcWriter::write_int(const char* name, int value) {
    int n = write_string(name);
    std::fwrite(&value, sizeof(int), 1, file_);
    return n + static_cast<int>(sizeof(int));
}

int SigProcWriter::write_double(const char* name, double value) {
    int n = write_string(name);
    std::fwrite(&value, sizeof(double), 1, file_);
    return n + static_cast<int>(sizeof(double));
}

void SigProcWriter::write_header(const SignalType& type, const Observation& obs,
                                  const std::string& cmd) {
    const int nchan = type.nchan;
    const int npol = type.npol;
    const int nbits = type.nbit;

    int n = 0;
    n += write_string("HEADER_START");

    // Telescope and machine as numeric ids (xaopipe_opfb / sigproc convention).
    const int telescope_id =
        obs.telescope == "Parkes"    ? 4
        : obs.telescope == "GBT"     ? 6
        : obs.telescope == "FAST"    ? 64
        : obs.telescope == "MeerKAT" ? 65
        : obs.telescope == "Arecibo" ? 1
        : obs.telescope == "Effelsberg" ? 8
        : 0;
    const int machine_id = 6;   // SCAMP

    n += write_int("machine_id", machine_id);
    n += write_int("telescope_id", telescope_id);

    // RA / Dec in radians.
    const double ra_rad  = obs.right_ascension_deg * (M_PI / 180.0);
    const double dec_rad = obs.declination_deg * (M_PI / 180.0);
    n += write_double("src_raj", ra_rad);
    n += write_double("src_dej", dec_rad);
    n += write_double("az_start", 0.0);
    n += write_double("za_start", 0.0);

    n += write_int("data_type", 1);  // filterbank

    // fch1 = highest frequency (first channel); foff = channel width, negative when
    // the band descends.
    const double chan_width = obs.bandwidth_mhz / static_cast<double>(nchan);
    const double fch1 =
        obs.centre_frequency_mhz + obs.bandwidth_mhz * 0.5 - chan_width * 0.5;
    n += write_double("fch1", fch1);
    n += write_double("foff", chan_width);
    n += write_int("nchans", nchan);
    n += write_int("nbeams", 1);
    n += write_int("ibeam", 1);
    n += write_int("nbits", nbits);

    // MJD as a double (days).
    const Mjd& t = obs.start_time;
    const double mjd_days =
        static_cast<double>(t.day) +
        (static_cast<double>(t.sec) + t.frac) / 86400.0;
    n += write_double("tstart", mjd_days);
    n += write_double("tsamp", 1.0 / obs.rate_hz);
    n += write_int("nifs", npol);
    n += write_int("barycentric", 0);
    n += write_int("pulsarcentric", 0);

    // String keys: the value is another length-prefixed string (xaopipe convention).
    n += write_string("source_name");
    n += write_string(obs.source.empty() ? "Unknown" : obs.source.c_str());
    n += write_string("rawdatafile");
    n += write_string(cmd.empty() ? "psrfil" : cmd.c_str());

    n += write_string("HEADER_END");
    static_cast<void>(n);
}

void SigProcWriter::write_data(const void* data, std::uint64_t bytes) {
    if (std::fwrite(data, 1, static_cast<std::size_t>(bytes), file_) !=
        static_cast<std::size_t>(bytes)) {
        throw Error(ErrorCode::IoError, "sigproc: " + path_ + ": write failed");
    }
}

} // namespace phasotron::io