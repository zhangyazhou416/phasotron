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
//! channel's centre frequency, relative to the band centre.  Every channel is then shifted
//! forward by a non-negative number of samples so that the most delayed one keeps its place
//! and the others are moved towards it.  The output lags the input by the total delay and
//! has that many fewer samples.
//!
//! Only FPT float32 input is taken.  The formula is exactly dspsr's (SampleDelay built on
//! Dedispersion::SampleDelay) so the two agree to the sample.
class SampleDelay : public Node {
public:
    //! `dm` in pc/cm^3.
    explicit SampleDelay(double dm, std::string id = "sample_delay");

    Contract contract(const SignalType& in, Observation& meta) const override;
    void process(const Signal& in, Signal& out) override;
    std::uint64_t outputs_of(const Contract& contract, std::uint64_t inputs) const override;

private:
    double dm_;
    std::string id_;

    // Set by contract(), read by process().
    mutable std::vector<std::int64_t> shifts_;  // per-channel sample shift (non-negative)
    mutable std::uint64_t total_delay_ = 0;
    mutable double rate_ = 0.0;
    mutable int nchan_ = 0;
    mutable int npol_ = 0;
    mutable int ndim_ = 0;
};

} // namespace phasotron