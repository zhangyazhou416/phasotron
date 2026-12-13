#include "phasotron/ops/response.hpp"

#include "phasotron/core/error.hpp"

#include <algorithm>
#include <cmath>
#include <string>

namespace phasotron {

namespace {

constexpr double kPi = 3.14159265358979323846;

//! dspsr's Dedispersion::dm_dispersion: the dispersive delay of a frequency in MHz is the
//! dispersion measure over this, over the frequency squared, in seconds.
constexpr double kDmDispersion = 2.41e-4;

//! dspsr makes the impulse response this much longer than the smearing, to keep the wrap-around
//! of the cyclical convolution out of what it keeps (PlasmaResponse::smearing_buffer).
constexpr double kSmearingMargin = 0.1;

//! dspsr lets a response spread over at most this many samples, shared out over its channels
//! (PlasmaResponse::smearing_samples_threshold).
constexpr double kSmearingLimit = 16.0 * 1024 * 1024;

} // namespace

void Dedispersion::build(const Observation& /*input*/, const Channel& channel, std::uint64_t nfft,
                         std::complex<double>* values) const {
    // The phase of an offset f from a channel centred on c is coefficient * f^2 / (c + f). The
    // sign of the bandwidth says which way the band runs, and the coefficient holds the dispersive
    // delay constant in microseconds times megahertz squared.
    const double sign = channel.width_mhz / std::fabs(channel.width_mhz);
    const double centre = channel.centre_mhz;
    const double delay_constant = 1e6 * dispersion_measure_ / kDmDispersion;
    const double coefficient = -sign * 2.0 * kPi * delay_constant / (centre * centre);
    const double bin_width = channel.width_mhz / static_cast<double>(nfft);
    const std::int64_t bins = static_cast<std::int64_t>(nfft);
    for (std::int64_t k = 0; k < bins; ++k) {
        // How far the bin is from the centre of the channel: the first bin is the centre of a
        // channel that is centred, and an edge of one that is not.
        const double offset = channel.centred
                                  ? static_cast<double>(k < bins / 2 ? k : k - bins) * bin_width
                                  : (static_cast<double>(k) - 0.5 * static_cast<double>(bins)) * bin_width;
        values[k] *= std::polar(1.0, coefficient * offset * offset / (centre + offset));
    }
}

Impulse Dedispersion::impulse(const Observation& input, int nchan, double rate_hz) const {
    // The delay falls with frequency, so the lowest channel is the one smeared the widest. What
    // arrives after its centre has to be taken from later input, what arrives before it from
    // earlier input; the response reaches as far as the larger half of the channel's smearing on
    // either side, and a tenth more.
    double lowest = input.frequency_mhz(0, nchan);
    for (int chan = 1; chan < nchan; ++chan) {
        lowest = std::min(lowest, input.frequency_mhz(chan, nchan));
    }
    const double half_width = 0.5 * std::fabs(input.bandwidth_mhz) / static_cast<double>(nchan);
    const double seconds = std::fabs(dispersion_measure_) / kDmDispersion;
    const auto delay = [seconds](double frequency_mhz) { return seconds / (frequency_mhz * frequency_mhz); };
    const auto samples = [rate_hz](double smear) {
        return std::ceil((1.0 + kSmearingMargin) * smear * rate_hz);
    };
    Impulse spread;
    spread.before = static_cast<std::uint64_t>(samples(delay(lowest - half_width) - delay(lowest)));
    spread.after = static_cast<std::uint64_t>(samples(delay(lowest) - delay(lowest + half_width)));

    const double limit = kSmearingLimit / static_cast<double>(nchan);
    if (spread.before > limit || spread.after > limit) {
        throw Error(ErrorCode::InvalidArgument,
                    "a dispersion measure of " + std::to_string(dispersion_measure_) +
                        " pc/cm^3 smears the lowest channel over more than " + std::to_string(static_cast<long long>(limit)) +
                        " samples at " + std::to_string(static_cast<long long>(rate_hz)) + " Hz");
    }
    return spread;
}

void Dedispersion::rewrite(Observation& meta) const {
    meta.dispersion_measure = dispersion_measure_;
}

} // namespace phasotron
