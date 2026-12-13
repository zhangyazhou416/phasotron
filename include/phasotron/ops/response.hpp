#pragma once

#include "phasotron/core/observation.hpp"

#include <complex>
#include <cstdint>

namespace phasotron {

//! How far the impulse response of a convolution reaches around the time it is referred to, in
//! samples of the signal: `after` of them follow that time and draw on input from before it,
//! `before` of them precede it and draw on input from later on. dspsr calls them impulse_pos and
//! impulse_neg.
struct Impulse {
    std::uint64_t before = 0;
    std::uint64_t after = 0;

    std::uint64_t total() const noexcept { return before + after; }
};

//! One channel of the signal a response acts on.
struct Channel {
    int index = 0;            // Counted from the first channel of the signal.
    double centre_mhz = 0.0;
    double width_mhz = 0.0;   // Signed like the bandwidth of the observation: negative when the band runs the other way.
    //! Whether the spectrum of the channel is centred on its frequency, as it is when the channel
    //! is dual sideband (a whole band, or a channel of a filterbank with one FFT bin to a channel),
    //! or runs from one edge of the channel to the other, as it is when the channel is cut out of
    //! a longer transform.
    bool centred = true;
};

//! What a convolution multiplies the spectrum of a signal by, channel by channel. Several of them
//! in one convolution are the product of their factors.
class Response {
public:
    virtual ~Response() = default;

    //! Multiply the factors of `channel` into the `nfft` values of `values`. The value at index k
    //! belongs to the frequency k * channel.width_mhz / nfft from the centre of the channel, counted
    //! negative from k = nfft / 2 on, when the channel is centred: the order in which the FFT of a
    //! complex signal comes out. Otherwise it belongs to the frequency (k - nfft / 2) times as much
    //! from the centre, which is from the one edge of the channel to the other.
    virtual void build(const Observation& input, const Channel& channel, std::uint64_t nfft,
                       std::complex<double>* values) const = 0;

    //! How far the impulse response spreads over the band of `input`, of `nchan` channels, at
    //! `rate_hz` samples a second.
    virtual Impulse impulse(const Observation& input, int nchan, double rate_hz) const = 0;

    //! The one length of FFT the response is defined for; 0 when any length will do.
    virtual std::uint64_t nfft() const noexcept { return 0; }

    //! What the response changes in the description of the data, such as the measure it removes.
    virtual void rewrite(Observation& meta) const { static_cast<void>(meta); }
};

//! Phase-coherent dedispersion. Within a channel every frequency is shifted in time by the
//! difference between its dispersive delay and that of the channel centre, so that the channel
//! comes out as it arrived at its centre frequency. The phase is the one dspsr computes
//! (Dedispersion::build_compute), constant included, so that the two dedisperse alike.
class Dedispersion : public Response {
public:
    explicit Dedispersion(double dispersion_measure) : dispersion_measure_(dispersion_measure) {}

    void build(const Observation& input, const Channel& channel, std::uint64_t nfft,
               std::complex<double>* values) const override;
    Impulse impulse(const Observation& input, int nchan, double rate_hz) const override;
    void rewrite(Observation& meta) const override;

    double dispersion_measure() const noexcept { return dispersion_measure_; }

private:
    double dispersion_measure_;
};

} // namespace phasotron
