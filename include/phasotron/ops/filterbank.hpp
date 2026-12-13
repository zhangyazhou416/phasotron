#pragma once

#include "phasotron/ops/node.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace phasotron {

//! Splits each channel of complex voltages into channels of its own: the filterbank of dspsr's -F.
//!
//! The signal of an input channel is cut into blocks of `nfft` samples that begin at fixed places
//! in the stream, and the FFT of a block gives one sample of each of the `nfft` channels that the
//! input channel becomes. The channels are as wide as the new sampling rate, which is the old one
//! divided by nfft, and every window has to start on a multiple of nfft, as the blocks do. An
//! output sample is the FFT of its block scaled by 1/sqrt(nfft), which keeps the power: what a
//! channel holds is the power of the input in its band. It is stamped at the start of its block.
//!
//! FFT bin b is the part of the block at b/nfft cycles per sample above the centre of the input
//! channel up to b = nfft/2 - 1, and below it from b = nfft/2 on. So the channels leave in the
//! order of the frequencies along the band: output channel s holds bin (s + nfft/2) mod nfft,
//! with nfft/2 counted up when it is odd, and channel 0 is at the edge the band starts at. dspsr's
//! archives are in this order too; its own stream has the bins in the order of the FFT, and the
//! swap is made when the archive is written. The output says which frequency every channel is at,
//! for the first one sits at the edge of the band, not half a channel width in as evenly spaced
//! channels do.
//!
//! The outputs of a block are valid when the block lies in the stream and all of its samples are
//! valid. The stream ends with an incomplete block whose outputs are not, so nothing is made of
//! its samples.
//!
//! A taper is a window the samples of each block are multiplied by before the FFT. It keeps the
//! frequencies of a channel from leaking into the next ones, at the price of resolution.
//!
//! Only complex voltages are taken, and one FFT bin goes to a channel. A frequency resolution of
//! more bins, and a response multiplied into the FFT of the block (dspsr's -F N:D), are not made
//! yet.
class Filterbank : public Node {
public:
    //! `taper` names a window: hanning, welch, bartlett or top_hat; "none" for no window.
    explicit Filterbank(int nchan, std::string taper, std::string id);

    Contract contract(const SignalType& in, Observation& meta) const override;
    void process(const Signal& in, Signal& out) override;

private:
    int nchan_;
    std::string taper_;
    std::string id_;

    // Set by contract(), where the input is first known, and read by process().
    mutable std::uint64_t nfft_ = 0;     // Samples in a block: the channels each input channel becomes.
    mutable std::vector<float> window_;  // Empty when there is no window.
};

} // namespace phasotron
