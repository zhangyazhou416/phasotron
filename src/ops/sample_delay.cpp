// SampleDelay node: removes inter-channel dispersion delays, dspsr's -K.
//
// dspsr (Dedispersion::SampleDelay) defines the delay of a channel as
//   tau = DM / kDisp * (1/fref^2 - 1/freq^2)
// where kDisp = 2.41e-4 s MHz^2 / pc cm^-3, the cold-plasma dispersion constant dspsr uses.
// Higher frequencies have a positive tau, lower ones a negative tau.  Every delay is rounded
// to the nearest integer sample (floor(x+0.5), as dspsr does).  The channel with the largest
// tau stays at offset 0 and the others are shifted forward by max_tau - tau, i.e. their
// samples are read from later in the input so that pulses arriving later at low frequencies
// are brought back into line with the high-frequency ones.  The output is shorter by the
// largest shift, and its start time is moved by dspsr's zero_delay (the delay at the span
// centre subtracted from the largest delay), so that the time axis is referenced to the
// band centre rather than to the highest-frequency channel.

#include "phasotron/ops/sample_delay.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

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

    // Dispersive delay in samples per channel, exactly as dspsr's
    // DedispersionSampleDelay computes it.  The delays can be negative, so keep them signed
    // until both the maximum and minimum are known.
    const double dispersion = dm_ / kDispersionConstant;
    const auto rounded_delay = [rate_hz](double time_delay_seconds) {
        const double sample_delay = time_delay_seconds * rate_hz;
        return static_cast<std::int64_t>(std::floor(sample_delay + 0.5));
    };
    std::vector<std::int64_t> delays(static_cast<std::size_t>(nchan));
    std::int64_t max_delay = std::numeric_limits<std::int64_t>::min();
    std::int64_t min_delay = std::numeric_limits<std::int64_t>::max();
    for (int c = 0; c < nchan; ++c) {
        const double f = chan_freqs[static_cast<std::size_t>(c)];
        const double tau_s = dispersion * (1.0 / (ref_mhz * ref_mhz) - 1.0 / (f * f));
        const std::int64_t delay = rounded_delay(tau_s);
        delays[static_cast<std::size_t>(c)] = delay;
        max_delay = std::max(max_delay, delay);
        min_delay = std::min(min_delay, delay);
    }

    // Streaming form: output sample j of channel c reads input sample j - lookback_c.  Using a
    // non-negative lookback keeps the node causal, so the runtime's history buffer supplies
    // earlier samples at job boundaries (and zeros with weight 0 before the stream starts).
    // lookback_c = delay_c - min_delay: the highest-frequency channel (largest delay) has the
    // largest lookback and the lowest-frequency channel reads the current sample.
    total_delay_ = static_cast<std::uint64_t>(max_delay - min_delay);
    shifts_.resize(static_cast<std::size_t>(nchan));
    for (int c = 0; c < nchan; ++c) {
        shifts_[static_cast<std::size_t>(c)] =
            delays[static_cast<std::size_t>(c)] - min_delay;
    }

    // dspsr's zero_delay: the delay at the centre of the channel span, subtracted from the
    // largest delay.  dspsr moves its output start time by zero_delay with the output index
    // shifted forward by total_delay samples; the net epoch shift of our streaming output is
    // zero_delay - total_delay samples.
    const double span_centre_mhz =
        0.5 * (chan_freqs.front() + chan_freqs.back());
    const std::int64_t span_centre_delay =
        rounded_delay(dispersion * (1.0 / (ref_mhz * ref_mhz) -
                                    1.0 / (span_centre_mhz * span_centre_mhz)));
    const std::int64_t zero_delay = std::max<std::int64_t>(0, max_delay - span_centre_delay);
    const double epoch_shift = static_cast<double>(zero_delay) - static_cast<double>(total_delay_);

    rate_ = rate_hz;
    nchan_ = nchan;
    npol_ = in.npol;
    ndim_ = in.ndim;

    Contract c;
    c.out = in;
    // Earlier samples are needed for the channels whose dispersive delay is larger.
    c.lookback = total_delay_;
    c.ratio = Rational{1, 1};
    // runtime computes output_epoch = feed.epoch - contract.delay; we want
    // feed.epoch + epoch_shift/rate.
    c.delay = -epoch_shift / rate_hz;
    c.alignment = 1;
    c.min_window = total_delay_ + 1;
    c.weights = WeightRule::Recompute;
    return c;
}

void SampleDelay::process(const Signal& in, Signal& out) {
    const std::uint64_t count = in.window.size();
    for (int ichan = 0; ichan < nchan_; ++ichan) {
        const std::int64_t back = shifts_[static_cast<std::size_t>(ichan)];
        for (int ipol = 0; ipol < npol_; ++ipol) {
            float* dst = out.sample(0, ichan, ipol);
            const float* src = in.sample(-back, ichan, ipol);
            const std::int64_t out_stride = static_cast<std::int64_t>(out.sample_stride());
            std::uint16_t* wdst = out.weights.empty() ? nullptr : out.weight(0, ichan, ipol);
            const std::uint16_t* wsrc =
                (!out.weights.empty() && !in.weights.empty()) ? in.weight(-back, ichan, ipol) : nullptr;
            for (std::uint64_t i = 0; i < count; ++i) {
                float* o = dst + static_cast<std::int64_t>(i) * out_stride;
                const float* s = src + static_cast<std::int64_t>(i) * out_stride;
                for (int dim = 0; dim < ndim_; ++dim) {
                    o[dim] = s[dim];
                }
                if (wdst != nullptr) {
                    wdst[i] = wsrc != nullptr ? wsrc[i] : 1;
                }
            }
        }
    }
}

} // namespace phasotron