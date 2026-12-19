#pragma once

#include "phasotron/ops/node.hpp"
#include "phasotron/core/observation.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace phasotron {

//! Removes inter-channel dispersion delays by shifting each channel in time so that the
//! dispersed pulse aligns across the band — dspsr's -K.
//!
//! For each channel the dispersive delay is worked out from the dispersion measure and the
//! channel's centre frequency, relative to the band centre, rounded to the nearest sample
//! exactly as dspsr does (floor(x + 0.5)).  The node is causal: output sample j of a channel
//! reads input sample j - lookback, with the lookback of each channel fixed by its delay
//! relative to the least-delayed channel.  The output therefore has the same length as the
//! input, carries the last `total_delay` samples of lookback history, and its epoch is
//! shifted to the band-centre reference frame.
//!
//! Only FPT float32 input is taken.  The formula is exactly dspsr's (SampleDelay built on
//! Dedispersion::SampleDelay) so the two agree to the sample.
class SampleDelay : public Node {
public:
    //! `dm` in pc/cm^3.
    explicit SampleDelay(double dm, std::string id = "sample_delay");

    Contract contract(const SignalType& in, Observation& meta) const override;
    void process(const Signal& in, Signal& out) override;

private:
    double dm_;
    std::string id_;

    // Set by contract(), read by process().
    mutable std::vector<std::int64_t> shifts_;  // per-channel causal lookback (>= 0)
    mutable std::uint64_t total_delay_ = 0;     // largest lookback
    mutable double rate_ = 0.0;
    mutable int nchan_ = 0;
    mutable int npol_ = 0;
    mutable int ndim_ = 0;
};

} // namespace phasotron