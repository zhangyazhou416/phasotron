// SampleDelay node: removes inter-channel dispersion delays, dspsr's -K.
//
// The delay per channel is:  tau = DM / kDisp * (1/freq^2 - 1/fref^2)
// where kDisp = 2.41e-4 s MHz^2 / pc cm^-3, the cold-plasma dispersion constant dspsr uses.
// Every delay is rounded to the nearest integer sample; the most delayed channel stays put
// and the others are shifted towards it so that all shifts are non-negative.

#include "phasotron/ops/sample_delay.hpp"

#include <algorithm>
#include <cmath>

namespace phasotron {

namespace {
//! The cold-plasma dispersion constant dspsr uses (Dedispersion::dm_dispersion).
constexpr double kDispersionConstant = 2.41e-4;  // s / MHz^2 * pc / cm^3
} // namespace

SampleDelay::SampleDelay(double dm, std::string id)
    : dm_(dm), id_(std::move(id)) {
    if (dm_ <= 0.0) {
        throw Error(ErrorCode::InvalidArgument,
                    id_ + ": dispersion measure must be positive, got " + std::to_string(dm_));
    }
}

Contract SampleDelay::contract(const SignalType& in, Observation& meta) const {
    require_float(in, id_);
    if (in.layout != TimeLayout::FPT) {
        throw TypeMismatch(Domain::Detected, in, id_);
    }

    // --- compute per-channel delays exactly as dspsr does ---
    const double rate_hz = meta.rate_hz * static_cast<double>(in.rate.p) /
                           static_cast<double>(in.rate.q);
    const int nchan = in.nchan;
    const double centre_mhz = meta.centre_frequency_mhz;
    const double bw = meta.bandwidth_mhz;

    // Reference frequency: the band centre.
    const double ref_mhz = centre_mhz;
    // Frequency of each channel, from the first to the last.
    // If frequencies are stored explicitly use them; otherwise space them evenly.
    std::vector<double> chan_freqs(static_cast<std::size_t>(nchan));
    if (!meta.frequencies_mhz.empty() &&
        static_cast<int>(meta.frequencies_mhz.size()) == nchan) {
        for (int c = 0; c < nchan; ++c)
            chan_freqs[static_cast<std::size_t>(c)] = meta.frequencies_mhz[static_cast<std::size_t>(c)];
    } else {
        const double chan_width = bw / static_cast<double>(nchan);
        const double first = centre_mhz - bw * 0.5 + chan_width * 0.5;
        for (int c = 0; c < nchan; ++c)
            chan_freqs[static_cast<std::size_t>(c)] = first + chan_width * static_cast<double>(c);
    }

    // Dispersive delay in seconds per channel, relative to the reference.
    shifts_.resize(static_cast<std::size_t>(nchan));
    std::int64_t max_delay = 0;
    for (int c = 0; c < nchan; ++c) {
        const double f = chan_freqs[static_cast<std::size_t>(c)];
        // tau[s] = DM / kDisp * (1/f^2 - 1/fref^2)
        // Positive: lower frequency → signal arrives later → need to shift forward.
        const double tau_s =
            dm_ / kDispersionConstant * (1.0 / (f * f) - 1.0 / (ref_mhz * ref_mhz));
        const double sample_delay = tau_s * rate_hz;
        // Round to nearest integer as dspsr does.
        const std::int64_t delay = static_cast<std::int64_t>(std::llround(sample_delay));
        shifts_[static_cast<std::size_t>(c)] = delay;
        if (delay > max_delay) max_delay = delay;
    }

    // Make all shifts non-negative: the most delayed channel stays at offset 0.
    for (int c = 0; c < nchan; ++c) {
        shifts_[static_cast<std::size_t>(c)] = max_delay - shifts_[static_cast<std::size_t>(c)];
    }

    total_delay_ = static_cast<std::uint64_t>(max_delay);
    rate_ = rate_hz;
    nchan_ = nchan;
    npol_ = in.npol;
    ndim_ = in.ndim;

    // The output has the same type but is delayed by total_delay samples.
    Contract c;
    c.out = in;
    c.lookback = 0;
    c.ratio = Rational{1, 1};
    c.delay = total_delay_ > 0 ? static_cast<double>(total_delay_) / rate_hz : 0.0;
    c.alignment = 1;
    c.min_window = total_delay_ + 1;
    c.weights = WeightRule::PassThrough;
    return c;
}

std::uint64_t SampleDelay::outputs_of(const Contract&, std::uint64_t inputs) const {
    if (inputs <= total_delay_) return 0;
    return inputs - total_delay_;
}

void SampleDelay::process(const Signal& in, Signal& out) {
    const std::uint64_t count = in.window.size();
    if (count <= total_delay_) {
        // Not enough input — no output.  The runtime skips this window.
        out.window = Window{in.window.begin, in.window.begin};
        return;
    }
    const std::uint64_t out_count = count - total_delay_;

    // Copy samples with per-channel shifts.
    for (int ichan = 0; ichan < nchan_; ++ichan) {
        const std::int64_t shift = shifts_[static_cast<std::size_t>(ichan)];
        for (int ipol = 0; ipol < npol_; ++ipol) {
            for (std::uint64_t i = 0; i < out_count; ++i) {
                for (int dim = 0; dim < ndim_; ++dim) {
                    out.sample(static_cast<std::int64_t>(i), ichan, ipol)[dim] =
                        in.sample(static_cast<std::int64_t>(i + static_cast<std::uint64_t>(shift)),
                                  ichan, ipol)[dim];
                }
            }
        }
    }
}

} // namespace phasotron