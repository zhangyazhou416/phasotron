#pragma once

#include "phasotron/ops/node.hpp"
#include "phasotron/ops/response.hpp"

#include <memory>
#include <string>
#include <vector>

namespace phasotron {

//! Convolves complex voltages with the impulse responses of one or more responses, which is the
//! same as multiplying their spectra by the responses: overlap-save in the frequency domain.
//!
//! The signal is cut into segments of `nfft` samples that begin at fixed places in the stream,
//! `step = nfft - before - after` samples apart, and each segment yields the `step` outputs that
//! cover the middle of it, the first `before` and the last `after` being polluted by the
//! wrap-around of the segment. The segment of a block of outputs starts one step before the block,
//! or as many more as it takes for the impulse response to fit in as many steps: it then ends no
//! later than the block does in the input. So an output is the convolution at an earlier time,
//! and nothing ahead of it is needed; by how much the signal is delayed is what contract() says.
//! The value of an output depends only on where its
//! segment lies in the stream, which is why every window has to start on a multiple of `step`:
//! then the result is the same whatever the job span is, and the segments are the ones dspsr cuts.
//!
//! An output is valid only when its whole segment lies in the stream and every sample of it is
//! valid, since the FFT mixes them all: the outputs of the first segment are not, for the stream
//! has no history, nor those of a segment that reaches past the end of the stream. The end of the
//! stream gets no output for as many samples as the signal is delayed.
//!
//! Unless a length is given, `nfft` is the one that costs the least on a long stream for the part
//! of each segment that has to be thrown away, by dspsr's rule.
class Convolve : public Node {
public:
    //! `nfft` 0 leaves the length to the responses.
    Convolve(std::vector<std::shared_ptr<const Response>> responses, std::uint64_t nfft, std::string id);

    Contract contract(const SignalType& in, Observation& meta) const override;
    void process(const Signal& in, Signal& out) override;

private:
    std::vector<std::shared_ptr<const Response>> responses_;
    std::uint64_t nfft_requested_;
    std::string id_;

    // Set by contract(), where the input is first known, and read by process().
    mutable Impulse impulse_;
    mutable std::uint64_t nfft_ = 0;
    mutable std::vector<float> kernel_;   // nfft complex values per channel, value fastest
};

} // namespace phasotron
