#include "phasotron/io/psrfits_search.hpp"

#include "phasotron/core/error.hpp"
#include "phasotron/io/fits.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <utility>

namespace phasotron::io {

namespace {

//! "[+-]dd:mm:ss.sss" in degrees, or "hh:mm:ss.sss" in degrees of right ascension. Anything
//! that does not parse, such as the placeholder "UNSET", counts as zero.
double angle_degrees(const std::string& text, bool is_time) {
    double sign = 1.0;
    std::size_t at = 0;
    if (!text.empty() && (text[0] == '+' || text[0] == '-')) {
        sign = text[0] == '-' ? -1.0 : 1.0;
        at = 1;
    }
    double parts[3] = {0.0, 0.0, 0.0};
    for (int part = 0; part < 3 && at < text.size(); ++part) {
        const char* start = text.c_str() + at;
        char* end = nullptr;
        parts[part] = std::strtod(start, &end);
        if (end == start) {
            return 0.0;
        }
        at += static_cast<std::size_t>(end - start);
        if (at < text.size() && text[at] == ':') {
            ++at;
        }
    }
    return sign * (parts[0] + parts[1] / 60.0 + parts[2] / 3600.0) * (is_time ? 15.0 : 1.0);
}

//! The polarization state PSRFITS names in POL_TYPE.
SignalState state_of(const std::string& pol_type, int npol) {
    if (pol_type == "XXYY" || pol_type == "LLRR" || pol_type == "AABB") {
        return SignalState::PPQQ;
    }
    if (pol_type == "STOKE") {
        return SignalState::Stokes;
    }
    if (pol_type == "XXYYCRCI" || pol_type == "LLRRCRCI" || pol_type == "AABBCRCI") {
        return SignalState::Coherence;
    }
    if (pol_type == "INTEN" || pol_type == "AA+BB") {
        return SignalState::Intensity;
    }
    if (pol_type == "XRXIYRYI" || pol_type == "LRLIRRRI" || pol_type == "ARAIBRBI") {
        return SignalState::Analytic;
    }
    if (pol_type == "XY" || pol_type == "LR" || pol_type == "AB") {
        return SignalState::Nyquist;
    }
    // Without a known POL_TYPE the count of polarizations says what the samples hold.
    if (npol == 1) {
        return SignalState::Intensity;
    }
    return npol == 2 ? SignalState::PPQQ : SignalState::Stokes;
}

//! The error for a file that is not what this source reads.
Error unsupported(const std::string& path, const std::string& why) {
    return Error(ErrorCode::UnsupportedFormat, "psrfits: " + path + ": " + why);
}

} // namespace

bool PsrfitsSearchSource::probe(const std::string& path) {
    try {
        FitsFile fits = FitsFile::open(path);
        return fits.text("FITSTYPE", "") == "PSRFITS" && fits.text("OBS_MODE", "") == "SEARCH";
    } catch (const Error&) {
        return false;
    }
}

PsrfitsSearchSource::PsrfitsSearchSource(const std::string& path) {
    file_ = std::make_unique<FitsFile>(FitsFile::open(path));
    read_header();
}

// Defined here, where the file handle is a complete type.
PsrfitsSearchSource::~PsrfitsSearchSource() = default;

void PsrfitsSearchSource::read_header() {
    FitsFile& fits = *file_;
    const std::string& path = fits.path();

    const std::string kind = fits.text("FITSTYPE", "");
    if (kind != "PSRFITS") {
        throw unsupported(path, "FITSTYPE is '" + kind + "', not PSRFITS");
    }
    const std::string mode = fits.text("OBS_MODE", "");
    if (mode != "SEARCH") {
        throw unsupported(path, "OBS_MODE is '" + mode + "'; only SEARCH-mode files are read");
    }

    Observation& observation = observation_;
    observation.telescope = fits.text("TELESCOP", "");
    observation.receiver = fits.text("FRONTEND", "");
    observation.backend = fits.text("BACKEND", "");
    observation.source = fits.text("SRC_NAME", "");
    observation.right_ascension_deg = angle_degrees(fits.text("RA", ""), true);
    observation.declination_deg = angle_degrees(fits.text("DEC", ""), false);
    observation.basis = fits.text("FD_POLN", "LIN") == "CIRC" ? Basis::Circular : Basis::Linear;
    observation.feed_hand = static_cast<int>(fits.integer("FD_HAND", 1));
    observation.feed_angle_deg = fits.real("FD_SANG", 45.0);
    observation.feed_xy_phase_deg = fits.real("FD_XYPH", 0.0);
    // dspsr builds the start time from these three keywords, one part each.
    observation.start_time = Mjd(fits.integer("STT_IMJD"), static_cast<std::int32_t>(fits.integer("STT_SMJD")),
                                 fits.real("STT_OFFS"));

    fits.move_to("SUBINT");
    const long long nchan = fits.integer("NCHAN");
    const long long npol = fits.integer("NPOL");
    const long long nbit = fits.integer("NBITS");
    const long long nbin = fits.integer("NBIN");
    const long long samples_per_row = fits.integer("NSBLK");
    const double seconds_per_sample = fits.real("TBIN");
    const double bandwidth = fits.real("CHAN_BW", 0.0) * static_cast<double>(nchan);
    const double dispersion = fits.real("DM", 0.0);
    const std::string pol_type = fits.text("POL_TYPE", "");

    if (nchan < 1 || npol < 1 || samples_per_row < 1 || !(seconds_per_sample > 0.0)) {
        throw unsupported(path, "NCHAN, NPOL, NSBLK and TBIN must be positive");
    }
    if (nbin != 1) {
        throw unsupported(path,
                          "NBIN is " + std::to_string(nbin) + ": folded sub-integrations are not search-mode data");
    }
    if (nbit == 32) {
        throw Error(ErrorCode::NotImplemented, "psrfits: " + path + ": 32-bit samples are not supported yet");
    }
    if (nbit != 1 && nbit != 2 && nbit != 4 && nbit != 8 && nbit != 16) {
        throw unsupported(path, "NBITS is " + std::to_string(nbit));
    }

    data_column_ = fits.column("DATA");
    scale_column_ = fits.column("DAT_SCL");
    offset_column_ = fits.column("DAT_OFFS");
    if (data_column_ == 0) {
        throw unsupported(path, "the SUBINT table has no DATA column");
    }

    bits_per_sample_ = static_cast<std::uint64_t>(nchan) * static_cast<std::uint64_t>(npol) *
                       static_cast<std::uint64_t>(nbit);
    samples_per_row_ = static_cast<std::uint64_t>(samples_per_row);
    if ((bits_per_sample_ * samples_per_row_) % 8 != 0) {
        throw unsupported(path, "a row of " + std::to_string(bits_per_sample_) + "-bit samples is not a whole " +
                                    "number of bytes");
    }
    const std::uint64_t bytes_per_row = bits_per_sample_ * samples_per_row_ / 8;
    if (fits.column_bytes(data_column_) != static_cast<long>(bytes_per_row)) {
        throw unsupported(path, "each DATA entry is " + std::to_string(fits.column_bytes(data_column_)) +
                                    " bytes, but NSBLK x NCHAN x NPOL x NBITS/8 is " +
                                    std::to_string(bytes_per_row));
    }
    // Fewer than eight bits per value: the values of each polarization start on a new byte, so
    // they fill whole bytes only when a row of channels is a whole number of bytes.
    if (nbit < 8 && nchan % (8 / nbit) != 0) {
        throw unsupported(path, std::to_string(nchan) + " channels of " + std::to_string(nbit) +
                                    " bits do not fill a whole number of bytes");
    }
    const long long polchan = nchan * npol;
    if ((scale_column_ == 0) != (offset_column_ == 0) ||
        (scale_column_ != 0 && fits.column_bytes(scale_column_) != 4 * polchan)) {
        throw unsupported(path, "DAT_SCL and DAT_OFFS must either both be absent or hold NCHAN x NPOL floats");
    }
    const long rows = fits.rows();
    total_samples_ = samples_per_row_ * static_cast<std::uint64_t>(rows);

    type_ = SignalType{};
    type_.domain = Domain::Raw;
    type_.dtype = DType::Packed;
    type_.layout = TimeLayout::TFP;
    type_.nbit = static_cast<int>(nbit);
    type_.nchan = static_cast<int>(nchan);
    type_.npol = static_cast<int>(npol);
    type_.ndim = 1;

    observation.rate_hz = 1.0 / seconds_per_sample;
    observation.state = state_of(pol_type, type_.npol);
    if (type_.npol == 1 && observation.state != SignalState::Intensity) {
        observation.state = SignalState::Intensity;
    }
    observation.bandwidth_mhz = bandwidth != 0.0 ? bandwidth : fits.real("OBSBW", 0.0);
    // A negative DM is the format's way of saying that none was applied.
    observation.dispersion_measure = dispersion >= 0.0 ? dispersion : 0.0;
    observation.rotation_measure = fits.real("RM", 0.0);

    // The channels' frequencies come from the first row; with no DAT_FREQ they are spread
    // evenly over the band.
    const int frequency_column = fits.column("DAT_FREQ");
    if (frequency_column != 0) {
        observation.frequencies_mhz.resize(static_cast<std::size_t>(nchan));
        fits.read_doubles(frequency_column, 1, static_cast<long>(nchan), observation.frequencies_mhz.data());
    }
    double centre = 0.0;
    for (const double frequency : observation.frequencies_mhz) {
        centre += frequency;
    }
    observation.centre_frequency_mhz =
        observation.frequencies_mhz.empty() ? fits.real("OBSFREQ", 0.0) : centre / static_cast<double>(nchan);

    // PSRFITS stores the values of a sample polarization by polarization, channel fastest, and
    // this is how dspsr reads them; its digitizer writes them the same way, whatever the width.
    packing_ = RawPacking{};
    packing_.order = RawOrder::PolChan;
    packing_.big_endian = nbit > 8;  // Multi-byte FITS values are stored most significant byte first.
    packing_.is_signed = fits.integer("SIGNINT", 0) != 0 || nbit == 16;
    packing_.zero_offset = std::fabs(fits.real("ZERO_OFF", 0.0));
}

SourceCaps PsrfitsSearchSource::caps() const noexcept {
    SourceCaps caps;
    caps.seekable = true;
    // A byte boundary falls every so many samples; a read may not start or end inside a byte.
    caps.resolution = bits_per_sample_ % 8 == 0 ? 1 : 8 / gcd(bits_per_sample_, 8);
    return caps;
}

bool PsrfitsSearchSource::read(std::uint64_t sample, std::uint64_t count, Signal& out) {
    if (sample >= total_samples_) {
        return false;
    }
    count = std::min(count, total_samples_ - sample);
    const std::uint64_t resolution = caps().resolution;
    if (sample % resolution != 0 || count % resolution != 0) {
        throw Error(ErrorCode::InvalidArgument,
                    "psrfits: " + file_->path() + ": samples [" + std::to_string(sample) + ", " +
                        std::to_string(sample + count) + ") do not line up with bytes");
    }

    // Read every row the window touches in one go; the window then cuts across that block.
    const std::uint64_t first_row = sample / samples_per_row_;
    const std::uint64_t last_row = (sample + count - 1) / samples_per_row_;
    const std::size_t rows = static_cast<std::size_t>(last_row - first_row + 1);
    const std::uint64_t bits_per_row = bits_per_sample_ * samples_per_row_;
    bytes_.resize(static_cast<std::size_t>(bits_per_row / 8) * rows);
    file_->read_bytes(data_column_, static_cast<long>(first_row) + 1, 1, static_cast<long>(bytes_.size()),
                      bytes_.data());

    row_counts_.resize(rows);
    for (std::size_t row = 0; row < rows; ++row) {
        const std::uint64_t row_begin = (first_row + row) * samples_per_row_;
        const std::uint64_t row_end = row_begin + samples_per_row_;
        row_counts_[row] = std::min(row_end, sample + count) - std::max(row_begin, sample);
    }
    const int polchan = type_.nchan * type_.npol;
    if (scale_column_ != 0) {
        scales_.resize(static_cast<std::size_t>(polchan) * rows);
        offsets_.resize(scales_.size());
        file_->read_floats(scale_column_, static_cast<long>(first_row) + 1, static_cast<long>(scales_.size()),
                           scales_.data());
        file_->read_floats(offset_column_, static_cast<long>(first_row) + 1, static_cast<long>(offsets_.size()),
                           offsets_.data());
    }

    out.type = type_;
    out.observation = &observation_;
    out.window = Window{sample, sample + count};
    out.epoch = observation_.start_time.add_seconds(static_cast<double>(sample) / observation_.rate_hz);
    out.history = 0;
    // Offsets are worked out in bits first: a sample of fewer than eight bits has no byte size.
    const std::uint64_t first_bit = (sample - first_row * samples_per_row_) * bits_per_sample_;
    out.data = BufferRef{bytes_.data() + static_cast<std::size_t>(first_bit / 8),
                         static_cast<std::size_t>(count * bits_per_sample_ / 8), Space::Host};
    out.weights = BufferRef{};
    packing_.row_counts = row_counts_.data();
    packing_.rows = rows;
    packing_.scales = scale_column_ != 0 ? scales_.data() : nullptr;
    packing_.offsets = scale_column_ != 0 ? offsets_.data() : nullptr;
    out.raw = &packing_;
    return true;
}

} // namespace phasotron::io
