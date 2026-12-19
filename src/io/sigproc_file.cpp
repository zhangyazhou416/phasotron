#include "phasotron/io/sigproc_file.hpp"

#include "phasotron/core/error.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <vector>

namespace phasotron::io {

namespace {

Error unsupported(const std::string& path, const std::string& why) {
    return Error(ErrorCode::UnsupportedFormat, "sigproc: " + path + ": " + why);
}

//! Read a length-prefixed string from a SIGPROC binary header.  The first four bytes give the
//! character count; the string follows without a terminator.  Returns false at EOF.
bool read_string(std::FILE* file, std::string& out, int& bytes_read) {
    std::int32_t length = 0;
    if (std::fread(&length, sizeof(length), 1, file) != 1) {
        return false;
    }
    bytes_read = static_cast<int>(sizeof(length));
    if (length < 1 || length > 256) {
        return false; // Corrupt or not a SIGPROC header.
    }
    out.resize(static_cast<std::size_t>(length));
    if (std::fread(&out[0], 1, static_cast<std::size_t>(length), file) != static_cast<std::size_t>(length)) {
        return false;
    }
    bytes_read += length;
    return true;
}

//! Read an int32 value following a keyword in the SIGPROC header.
bool read_int(std::FILE* file, std::int32_t& value) {
    return std::fread(&value, sizeof(value), 1, file) == 1;
}

//! Read a double value following a keyword in the SIGPROC header.
bool read_double(std::FILE* file, double& value) {
    return std::fread(&value, sizeof(value), 1, file) == 1;
}

//! The float value of each of the 2^nbit raw values, as dspsr's generic unpackers give them:
//! the levels are evenly spaced and centred on zero, scaled to give unit variance for noise
//! digitized at the optimal spacing (Jenet & Anderson 1998).
double optimal_spacing(int nbit) {
    static const double s[] = {0.0, 0.0, 0.9674, 0.5605, 0.3188, 0.1789, 0.09925, 0.05445, 0.02957};
    if (nbit < 9) return s[nbit];
    const double slope = (std::log(s[8]) - std::log(s[2])) / 6.0;
    return std::exp(std::log(s[2]) + static_cast<double>(nbit - 2) * slope);
}

std::vector<float> generic_levels(int nbit, bool twos_complement) {
    const unsigned count = 1u << nbit;
    const double spacing = optimal_spacing(nbit);
    const double step = 1.0 / static_cast<double>(count);
    const double centre = static_cast<double>(count - 1) / 2.0;
    std::vector<float> levels(count);
    // Evenly-spaced values centred on zero, as dspsr's BitTable does.
    double variance = 0.0, below = 0.0;
    for (unsigned i = 0; i < count / 2; ++i) {
        const double output = step * (static_cast<double>(i) - centre);
        const double threshold = spacing * static_cast<double>(static_cast<int>(i) + 1 - static_cast<int>(count / 2));
        const double next = 0.5 * (1.0 + std::erf(threshold * 0.70710678118654752440));
        variance += output * output * (next - below);
        below = next;
    }
    const double scale = 1.0 / std::sqrt(2.0 * variance);
    for (unsigned i = 0; i < count; ++i) {
        const unsigned idx = twos_complement ? (i + count / 2) % count : i;
        levels[i] = static_cast<float>(step * (static_cast<double>(idx) - centre) * scale);
    }
    return levels;
}

//! Telescope name for the numeric telescope_id stored in some SIGPROC files.
const char* telescope_name(int id) {
    switch (id) {
        case 0: return "Fake";
        case 1: return "Arecibo";
        case 2: return "Ooty";
        case 3: return "Nancay";
        case 4: return "Parkes";
        case 5: return "Jodrell";
        case 6: return "GBT";
        case 7: return "GMRT";
        case 8: return "Effelsberg";
        case 9: return "ATA";
        case 10: return "BPSR";
        case 11: return "COBALT";
        case 64: return "FAST";
        case 65: return "MeerKAT";
        default: return "";
    }
}

//! Approximate machine name from telescope_id and machine_id, as dspsr does.
std::string machine_name(int telescope, int machine) {
    if (telescope == 10) return "BPSR";
    if (telescope == 6 && machine == 11) return "COBALT";
    if (machine == 83) return "ROACH";
    if (machine == 6) return "SCAMP";
    return "Filterbank";
}

} // namespace

bool SigProcSource::probe(const std::string& path) {
    std::FILE* file = std::fopen(path.c_str(), "rb");
    if (file == nullptr) return false;
    std::string marker;
    int bytes = 0;
    const bool ok = read_string(file, marker, bytes);
    std::fclose(file);
    return ok && marker == "HEADER_START";
}

SigProcSource::SigProcSource(const std::string& path) : path_(path) {
    std::FILE* file = std::fopen(path.c_str(), "rb");
    if (file == nullptr) {
        throw Error(ErrorCode::IoError, "sigproc: cannot open '" + path + "'");
    }
    try {
        file_ = file;
        read_header();
    } catch (...) {
        std::fclose(file);
        file_ = nullptr;
        throw;
    }
}

SigProcSource::~SigProcSource() {
    if (file_ != nullptr) std::fclose(file_);
}

void SigProcSource::read_header() {
    std::string key;
    int bytes = 0;

    // First string must be HEADER_START.
    if (!read_string(file_, key, bytes) || key != "HEADER_START") {
        throw unsupported(path_, "not a SIGPROC file (no HEADER_START)");
    }
    header_bytes_ = static_cast<std::uint64_t>(bytes);

    // Header fields.
    std::int32_t nchans_i = 0, nbits_i = 0, nifs_i = 1, machine_id = 0, telescope_id = 0;
    std::int32_t isign = 1;
    double tstart_d = 0.0, tsamp_d = 0.0, fch1_d = 0.0, foff_d = 0.0;
    double src_raj = 0.0, src_dej = 0.0;
    std::string source_name;
    bool expecting_source = false;
    bool expecting_rawdata = false;
    int channel_index = 0;
    std::vector<double> frequency_table;

    while (read_string(file_, key, bytes)) {
        header_bytes_ += static_cast<std::uint64_t>(bytes);
        if (key == "HEADER_END") break;

        if (key == "source_name") {
            expecting_source = true;
        } else if (key == "rawdatafile") {
            expecting_rawdata = true;
        } else if (key == "FREQUENCY_START") {
            channel_index = 0;
        } else if (key == "FREQUENCY_END") {
            // end of frequency table
        } else if (key == "fchannel") {
            double f = 0.0;
            read_double(file_, f);
            if (static_cast<std::size_t>(channel_index) >= frequency_table.size()) {
                frequency_table.resize(static_cast<std::size_t>(channel_index) + 1);
            }
            frequency_table[static_cast<std::size_t>(channel_index)] = f;
            ++channel_index;
        } else if (key == "tstart") {
            read_double(file_, tstart_d);
        } else if (key == "tsamp") {
            read_double(file_, tsamp_d);
        } else if (key == "fch1") {
            read_double(file_, fch1_d);
        } else if (key == "foff") {
            read_double(file_, foff_d);
        } else if (key == "nchans") {
            read_int(file_, nchans_i);
        } else if (key == "nbits") {
            read_int(file_, nbits_i);
        } else if (key == "nifs") {
            read_int(file_, nifs_i);
        } else if (key == "machine_id") {
            read_int(file_, machine_id);
        } else if (key == "telescope_id") {
            read_int(file_, telescope_id);
        } else if (key == "signed") {
            read_int(file_, isign);
        } else if (key == "src_raj") {
            read_double(file_, src_raj);
        } else if (key == "src_dej") {
            read_double(file_, src_dej);
        } else if (key == "az_start") {
            double dummy = 0;
            read_double(file_, dummy);
        } else if (key == "za_start") {
            double dummy = 0;
            read_double(file_, dummy);
        } else if (key == "data_type") {
            std::int32_t dummy = 0;
            read_int(file_, dummy);
        } else if (key == "nbeams") {
            std::int32_t dummy = 0;
            read_int(file_, dummy);
        } else if (key == "ibeam") {
            std::int32_t dummy = 0;
            read_int(file_, dummy);
        } else if (key == "barycentric") {
            std::int32_t dummy = 0;
            read_int(file_, dummy);
        } else if (key == "pulsarcentric") {
            std::int32_t dummy = 0;
            read_int(file_, dummy);
        } else if (key == "nbins") {
            std::int32_t dummy = 0;
            read_int(file_, dummy);
        } else if (key == "nsamples") {
            std::int32_t dummy = 0;
            read_int(file_, dummy);
        } else if (key == "npuls") {
            std::int32_t dummy = 0;
            read_int(file_, dummy);
        } else if (key == "refdm") {
            double dummy = 0;
            read_double(file_, dummy);
        } else if (key == "period") {
            double dummy = 0;
            read_double(file_, dummy);
        } else if (expecting_source) {
            source_name = key;
            expecting_source = false;
        } else if (expecting_rawdata) {
            expecting_rawdata = false;
        }
        // Other unknown keys with no trailing value are silently skipped.
    }

    if (nchans_i < 1) throw unsupported(path_, "nchans missing or invalid");
    if (nbits_i < 1 || nbits_i > 32) throw unsupported(path_, "nbits " + std::to_string(nbits_i) + " not supported");
    if (nifs_i < 1 || nifs_i > 4) throw unsupported(path_, "nifs " + std::to_string(nifs_i) + " not supported");
    if (!(tsamp_d > 0.0)) throw unsupported(path_, "tsamp missing");

    Observation& obs = observation_;
    obs.source = source_name.empty() ? "Unknown" : source_name;
    obs.telescope = telescope_name(telescope_id);
    obs.backend = machine_name(telescope_id, machine_id);
    obs.state = SignalState::Intensity; // SIGPROC data is always detected (filterbank).
    obs.centre_frequency_mhz = fch1_d + 0.5 * (foff_d * static_cast<double>(nchans_i - 1));
    obs.bandwidth_mhz = foff_d * static_cast<double>(nchans_i);
    obs.rate_hz = 1.0 / tsamp_d;
    // tstart is MJD in days as a double.  Split into integer days and fraction.
    const std::int64_t day = static_cast<std::int64_t>(tstart_d);
    double frac = tstart_d - static_cast<double>(day);
    if (frac < 0.0) { frac += 1.0; /* adjust for floor toward -inf */ }
    const double total_sec = frac * 86400.0;
    const std::int32_t sec = static_cast<std::int32_t>(total_sec);
    obs.start_time = Mjd(day, sec, total_sec - static_cast<double>(sec));

    if (src_raj != 0.0 || src_dej != 0.0) {
        obs.right_ascension_deg = src_raj * (180.0 / M_PI);
        obs.declination_deg = src_dej * (180.0 / M_PI);
    }

    // Record per-channel frequencies.
    if (!frequency_table.empty() && static_cast<int>(frequency_table.size()) == nchans_i) {
        obs.frequencies_mhz = frequency_table;
    }

    type_ = SignalType{};
    type_.domain = Domain::Raw;
    type_.dtype = DType::Packed;
    type_.layout = TimeLayout::TFP;
    type_.nbit = nbits_i;
    type_.nchan = nchans_i;
    type_.npol = nifs_i;
    type_.ndim = 1;

    bits_per_sample_ = static_cast<std::uint64_t>(nchans_i) * static_cast<std::uint64_t>(nifs_i) *
                       static_cast<std::uint64_t>(nbits_i);

    // Data follows the header. File size gives the total number of samples.
    if (std::fseek(file_, 0, SEEK_END) != 0) {
        throw Error(ErrorCode::IoError, "sigproc: " + path_ + ": cannot seek to end");
    }
    const long long file_bytes = ftello(file_);
    const long long data_bytes = file_bytes - static_cast<long long>(header_bytes_);
    total_samples_ = data_bytes > 0 ? static_cast<std::uint64_t>(data_bytes) * 8 / bits_per_sample_ : 0;

    // Build the level table for the unpacker.
    levels_ = generic_levels(nbits_i, isign > 0);
    packing_ = RawPacking{};
    packing_.order = RawOrder::ChanPol;
    packing_.levels = levels_.data();
    // 8-bit and 16-bit SIGPROC data is unsigned unless signed=1.
    if (nbits_i == 8 || nbits_i == 16) {
        packing_.is_signed = isign > 0;
    }
    // Two-channel data from dspsr has an offset for the second polarization.
    // We handle this in the levels table, not here.
}

SourceCaps SigProcSource::caps() const noexcept {
    SourceCaps caps;
    caps.seekable = true;
    caps.resolution = bits_per_sample_ % 8 == 0 ? 1 : 8 / gcd(bits_per_sample_, 8);
    return caps;
}

bool SigProcSource::read(std::uint64_t sample, std::uint64_t count, Signal& out) {
    if (sample >= total_samples_) return false;
    count = std::min(count, total_samples_ - sample);
    const std::uint64_t resolution = caps().resolution;
    if (sample % resolution != 0 || count % resolution != 0) {
        throw Error(ErrorCode::InvalidArgument, "sigproc: " + path_ + ": samples [" + std::to_string(sample) +
                                                    ", " + std::to_string(sample + count) + ") not aligned to bytes");
    }

    const std::uint64_t first_bit = sample * bits_per_sample_;
    const std::size_t byte_count = static_cast<std::size_t>(count * bits_per_sample_ / 8);
    bytes_.resize(byte_count);
    const std::int64_t offset = static_cast<std::int64_t>(header_bytes_ + first_bit / 8);
    if (std::fseek(file_, static_cast<long>(offset), SEEK_SET) != 0 ||
        std::fread(bytes_.data(), 1, byte_count, file_) != byte_count) {
        throw Error(ErrorCode::IoError,
                    "sigproc: " + path_ + ": cannot read samples [" + std::to_string(sample) + ", " +
                        std::to_string(sample + count) + ")");
    }

    out.type = type_;
    out.observation = &observation_;
    out.window = Window{sample, sample + count};
    out.epoch = observation_.start_time.add_seconds(static_cast<double>(sample) / observation_.rate_hz);
    out.history = 0;
    out.data = BufferRef{bytes_.data(), static_cast<std::uint64_t>(byte_count), Space::Host};
    out.weights = BufferRef{};
    packing_.rows = 0;
    out.raw = &packing_;
    return true;
}

} // namespace phasotron::io