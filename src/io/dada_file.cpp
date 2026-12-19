#include "phasotron/io/dada_file.hpp"

#include "phasotron/core/error.hpp"

#include "internal/angles.hpp"
#include "internal/ascii_header.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>

namespace phasotron::io {

namespace {

Error unsupported(const std::string& path, const std::string& why) {
    return Error(ErrorCode::UnsupportedFormat, "dada: " + path + ": " + why);
}

Error not_yet(const std::string& path, const std::string& what) {
    return Error(ErrorCode::NotImplemented, "dada: " + path + ": " + what + " are not supported yet");
}

//! The size of the file, whatever its size.
std::int64_t file_size(std::FILE* file) {
#ifdef _WIN32
    return _ftelli64(file);
#else
    return static_cast<std::int64_t>(ftello(file));
#endif
}

//! Move the file to `offset` from its start; false when it cannot go there.
bool seek_to(std::FILE* file, std::int64_t offset) {
#ifdef _WIN32
    return _fseeki64(file, offset, SEEK_SET) == 0;
#else
    return fseeko(file, static_cast<off_t>(offset), SEEK_SET) == 0;
#endif
}

//! The polarization state a header names, as dspsr's Signal::string2State reads it.
SignalState state_named(const std::string& name) {
    struct Named {
        const char* name;
        SignalState state;
    };
    const Named names[] = {Named{"Nyquist", SignalState::Nyquist},
                           Named{"Analytic", SignalState::Analytic},
                           Named{"Intensity", SignalState::Intensity},
                           Named{"PPQQ", SignalState::PPQQ},
                           Named{"PP", SignalState::PP},
                           Named{"QQ", SignalState::QQ},
                           Named{"Stokes", SignalState::Stokes},
                           Named{"NthPower", SignalState::NthPower},
                           Named{"Coherence", SignalState::Coherence}};
    for (const Named& named : names) {
        if (name == named.name) {
            return named.state;
        }
    }
    throw Error(ErrorCode::UnsupportedFormat, "STATE is '" + name + "'");
}

//! How far apart the thresholds of an n-bit digitizer are, in units of the noise: table 3 of
//! Jenet & Anderson (1998), and a line through it in a logarithmic plot beyond.
double optimal_spacing(int nbit) {
    static const double spacing[] = {0.0, 0.0, 0.9674, 0.5605, 0.3188, 0.1789, 0.09925, 0.05445, 0.02957};
    if (nbit < 9) {
        return spacing[nbit];
    }
    const double slope = (std::log(spacing[8]) - std::log(spacing[2])) / 6.0;
    return std::exp(std::log(spacing[2]) + static_cast<double>(nbit - 2) * slope);
}

//! The float value of each of the 2^nbit raw values, as dspsr's generic unpackers give it
//! (BitTable::generate_unique_values): the levels are evenly spaced and centred on zero, and
//! scaled so that noise digitized with the optimal spacing comes out with unit variance.
std::vector<float> generic_levels(int nbit, bool twos_complement) {
    const unsigned count = 1u << nbit;
    const unsigned middle = count / 2;
    const double spacing = optimal_spacing(nbit);
    const double step = 1.0 / static_cast<double>(count);
    const double centre = static_cast<double>(count - 1) / 2.0;
    std::vector<float> levels(count);
    std::vector<float> rounded(count);   // Each level as dspsr first rounds it to a float.
    double variance = 0.0;
    double below = 0.0;   // The probability of a value below the last threshold passed.
    for (unsigned i = 0; i < count; ++i) {
        rounded[i] = static_cast<float>((static_cast<double>(i) - centre) * step);
    }
    for (unsigned i = 0; i < middle; ++i) {
        const double output = (static_cast<double>(i) - centre) * step;
        const double threshold = static_cast<double>(static_cast<int>(i) + 1 - static_cast<int>(middle)) * spacing;
        const double next = 0.5 * (1.0 + std::erf(threshold * 0.70710678118654752440));
        variance += output * output * (next - below);
        below = next;
    }
    const double scale = 1.0 / std::sqrt(2.0 * variance);
    for (unsigned i = 0; i < count; ++i) {
        // Two's complement counts its raw values from the lowest level; offset binary from zero.
        levels[i] = static_cast<float>(static_cast<double>(rounded[twos_complement ? (i + middle) % count : i]) * scale);
    }
    return levels;
}

//! The keys dspsr requires of a header, besides those that make it a DADA one.
const char* const kRequired[] = {"TELESCOPE", "SOURCE", "FREQ", "BW", "NPOL", "NBIT", "TSAMP", "UTC_START",
                                 "OBS_OFFSET"};

} // namespace

bool DadaFileSource::probe(const std::string& path) {
    std::FILE* file = std::fopen(path.c_str(), "rb");
    if (file == nullptr) {
        return false;
    }
    try {
        const internal::AsciiHeader header = internal::AsciiHeader::read(file, path);
        std::string value;
        const bool valid = header.get("HDR_VERSION", value) && !value.empty() && header.get("INSTRUMENT", value) &&
                           !value.empty();
        std::fclose(file);
        return valid;
    } catch (const Error&) {
        std::fclose(file);
        return false;
    }
}

DadaFileSource::DadaFileSource(const std::string& path) : path_(path) {
    std::FILE* file = std::fopen(path.c_str(), "rb");
    if (file == nullptr) {
        throw Error(ErrorCode::IoError, "dada: cannot open '" + path + "'");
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

DadaFileSource::~DadaFileSource() {
    if (file_ != nullptr) {
        std::fclose(file_);
    }
}

void DadaFileSource::read_header() {
    const internal::AsciiHeader header = internal::AsciiHeader::read(file_, path_);
    std::string value;
    for (const char* key : {"HDR_VERSION", "INSTRUMENT"}) {
        if (!header.get(key, value) || value.empty()) {
            throw unsupported(path_, std::string(key) + " is not defined");
        }
    }
    for (const char* key : kRequired) {
        if (!header.get(key, value) || value.empty()) {
            throw unsupported(path_, std::string(key) + " is not defined");
        }
    }

    Observation& observation = observation_;
    observation.telescope = header.text("TELESCOPE", "");
    observation.receiver = header.text("RECEIVER", "");
    observation.backend = header.text("INSTRUMENT", "");
    observation.source = header.text("SOURCE", "");
    observation.right_ascension_deg = internal::angle_degrees(header.text("RA", header.text("RAJ", "")), true);
    observation.declination_deg = internal::angle_degrees(header.text("DEC", header.text("DECJ", "")), false);
    const std::string basis = header.text("BASIS", "");
    if (!basis.empty()) {
        if (basis.rfind("Circ", 0) == 0) {
            observation.basis = Basis::Circular;
        } else if (basis.rfind("Lin", 0) == 0) {
            observation.basis = Basis::Linear;
        } else {
            throw unsupported(path_, "BASIS is '" + basis + "'");
        }
    }

    // The recording starts at UTC_START, to the picosecond; the data of this file begin so many
    // samples into it as OBS_OFFSET bytes hold. "TBD" is the header's way of saying that the
    // start time is not known yet, and dspsr leaves it at MJD 0 until it is.
    const std::string utc = header.text("UTC_START", "");
    Mjd recording_start;
    if (utc != "TBD") {
        DateTime date;
        const int written = std::sscanf(utc.c_str(), "%d-%d-%d-%d:%d:%lf", &date.year, &date.month, &date.day,
                                        &date.hour, &date.minute, &date.second);
        if (written != 6) {
            throw unsupported(path_, "UTC_START is '" + utc + "'");
        }
        // dspsr reads the picoseconds from PICOSECONDS. The DADA convention spells the key
        // PICSECONDS; a file written that way keeps them here instead of starting a moment early.
        const long long picoseconds = header.integer("PICOSECONDS", "PICSECONDS", 0);
        recording_start = Mjd::from_datetime(date).add_seconds(static_cast<double>(picoseconds) / 1e12);
    }

    const long long nchan = header.integer("NCHAN", 1);
    const long long npol = header.integer("NPOL", 1);
    const long long nbit = header.integer("NBIT", 2);
    const long long ndim = header.integer("NDIM", 1);
    const double microseconds = header.real("TSAMP", 0.0);
    if (nchan < 1 || npol < 1 || ndim < 1 || !(microseconds > 0.0)) {
        throw unsupported(path_, "NCHAN, NPOL, NDIM and TSAMP must be positive");
    }
    // The count of dimensions says what a value is; the state may say what the values form.
    SignalState state = SignalState::Nyquist;
    if (ndim == 2) {
        state = SignalState::Analytic;
    } else if (ndim != 1) {
        state = SignalState::Coherence;
    }
    if (header.get("STATE", value)) {
        state = state_named(value);
    }

    if (state == SignalState::Coherence) {
        throw not_yet(path_, "coherency products");
    }
    if (nbit != 4 && nbit != 8) {
        throw not_yet(path_, std::to_string(nbit) + "-bit samples");
    }
    const bool voltages = !is_detected(state);
    const long long polarizations = state == SignalState::PPQQ ? 2 : state == SignalState::Stokes ? 4 : 1;
    if (voltages ? (npol > 2 || (ndim == 2) != (state == SignalState::Analytic))
                 : (ndim != 1 || npol != polarizations)) {
        throw unsupported(path_, "STATE " + to_string(state) + " does not go with NPOL " + std::to_string(npol) +
                                    " and NDIM " + std::to_string(ndim));
    }
    const std::uint64_t values = static_cast<std::uint64_t>(nchan) * static_cast<std::uint64_t>(npol) *
                                 static_cast<std::uint64_t>(ndim);
    // A sample need not fill whole bytes: reads are made in multiples of the resolution, which
    // lands a byte boundary every so many samples.
    bits_per_sample_ = values * static_cast<std::uint64_t>(nbit);
    // How a raw value is to be read: the header's BINARY_ENCODING names it, and when the header
    // gives none of the BINARY_* keys, the generic unpackers read two's complement. A header
    // that gives another one of those keys but no encoding leaves it unknown, and the level
    // table is then built as if the values counted up from zero.
    bool twos_complement;
    std::string encoding;
    if (header.get("BINARY_ENCODING", encoding)) {
        if (encoding != "TwosComplement" && encoding != "OffsetBinary" && encoding != "SignMagnitude" &&
            encoding != "Unknown") {
            throw unsupported(path_, "BINARY_ENCODING is '" + encoding + "'");
        }
        twos_complement = encoding == "TwosComplement";
    } else if (header.get("BINARY_PACKING", encoding) || header.get("BINARY_BIT_ORDER", encoding) ||
               header.get("BINARY_BYTE_ORDER", encoding)) {
        twos_complement = false;
    } else {
        twos_complement = true;
    }
    if (header.get("BINARY_BIT_ORDER", encoding) && encoding == "LSBFirst") {
        throw not_yet(path_, "values stored least significant bit first");
    }
    if (header.get("BINARY_PACKING", encoding) && encoding == "Serial") {
        throw not_yet(path_, "values packed one to a byte");
    }

    // The data are what is left of the file after its header; a part of a sample at the end is
    // not data.
    if (std::fseek(file_, 0, SEEK_END) != 0) {
        throw Error(ErrorCode::IoError, "dada: " + path_ + ": cannot find the end of the file");
    }
    const std::int64_t bytes = file_size(file_) - static_cast<std::int64_t>(header.size());
    header_bytes_ = header.size();
    total_samples_ = bytes > 0 ? static_cast<std::uint64_t>(bytes) * 8 / bits_per_sample_ : 0;
    const std::uint64_t offset = static_cast<std::uint64_t>(std::max<long long>(0, header.integer("OBS_OFFSET", 0)));
    observation.rate_hz = 1e6 / microseconds;
    observation.state = state;
    observation.centre_frequency_mhz = header.real("FREQ", 0.0);
    observation.bandwidth_mhz = header.real("BW", 0.0);
    observation.start_time = recording_start.add_seconds(
        static_cast<double>(offset * 8 / bits_per_sample_) / observation.rate_hz);

    type_ = SignalType{};
    type_.domain = Domain::Raw;
    type_.dtype = DType::Packed;
    type_.layout = TimeLayout::TFP;
    type_.nbit = static_cast<int>(nbit);
    type_.nchan = static_cast<int>(nchan);
    type_.npol = static_cast<int>(npol);
    type_.ndim = static_cast<int>(ndim);

    // Values lie in the order of a TFP sample, polarization by polarization within a channel and
    // the real part before the imaginary one; their levels are those of dspsr's generic table.
    // CASPSR is different: its data come in blocks of 4 consecutive samples of one polarization
    // followed by 4 of the other, as CASPSRUnpacker reads them.
    packing_ = RawPacking{};
    const std::string instrument = observation.backend;
    if (instrument == "CASPSR" && nbit == 8 && npol == 2 && ndim == 1) {
        packing_.order = RawOrder::PolBlock;
        packing_.is_signed = true;   // CASPSR stores two's complement 8-bit.
    } else {
        packing_.order = RawOrder::ChanPol;
    }
    levels_ = generic_levels(static_cast<int>(nbit), twos_complement);
    packing_.levels = levels_.data();
}

SourceCaps DadaFileSource::caps() const noexcept {
    SourceCaps caps;
    caps.seekable = true;
    caps.resolution = bits_per_sample_ % 8 == 0 ? 1 : 8 / gcd(bits_per_sample_, 8);
    return caps;
}

bool DadaFileSource::read(std::uint64_t sample, std::uint64_t count, Signal& out) {
    if (sample >= total_samples_) {
        return false;
    }
    count = std::min(count, total_samples_ - sample);
    const std::uint64_t resolution = caps().resolution;
    if (sample % resolution != 0 || count % resolution != 0) {
        throw Error(ErrorCode::InvalidArgument, "dada: " + path_ + ": samples [" + std::to_string(sample) + ", " +
                                                    std::to_string(sample + count) + ") do not line up with bytes");
    }
    // Offsets are worked out in bits first: a sample of fewer than eight bits has no byte size.
    const std::uint64_t first_bit = sample * bits_per_sample_;
    bytes_.resize(static_cast<std::size_t>(count * bits_per_sample_ / 8));
    if (!seek_to(file_, static_cast<std::int64_t>(header_bytes_ + first_bit / 8)) ||
        std::fread(bytes_.data(), 1, bytes_.size(), file_) != bytes_.size()) {
        throw Error(ErrorCode::IoError, "dada: " + path_ + ": cannot read samples [" + std::to_string(sample) +
                                            ", " + std::to_string(sample + count) + ")");
    }

    out.type = type_;
    out.observation = &observation_;
    out.window = Window{sample, sample + count};
    out.epoch = observation_.start_time.add_seconds(static_cast<double>(sample) / observation_.rate_hz);
    out.history = 0;
    out.data = BufferRef{bytes_.data(), static_cast<std::uint64_t>(bytes_.size()), Space::Host};
    out.weights = BufferRef{};
    packing_.rows = 0;
    out.raw = &packing_;
    return true;
}

} // namespace phasotron::io
