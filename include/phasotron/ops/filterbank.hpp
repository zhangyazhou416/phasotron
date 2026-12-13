#pragma once

#include "phasotron/ops/node.hpp"
#include "phasotron/ops/response.hpp"

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace phasotron {

//! Splits each channel of complex voltages into channels of its own: the filterbank of dspsr's -F.
//!
//! The signal of an input channel is cut into blocks at fixed places in the stream, and the FFT of
//! a block gives samples of the channels that the input channel becomes. With one FFT bin to a
//! channel, the block is `split` samples long, `split` being the number of channels each input
//! channel becomes, and gives one sample of each. The channels are as wide as the new sampling
//! rate, which is the old one divided by split, and every window has to start on a multiple of
//! the block, as the blocks do. An output sample is the FFT of its block scaled by 1/sqrt(split),
//! which keeps the power: what a channel holds is the power of the input in its band. It is
//! stamped at the start of its block.
//!
//! FFT bin b is the part of the block at b/split cycles per sample above the centre of the input
//! channel up to b = split/2 - 1, and below it from b = split/2 on. So the channels leave in the
//! order of the frequencies along the band: output channel s holds bin (s + split/2) mod split,
//! with split/2 counted up when it is odd, and channel 0 is at the edge the band starts at. dspsr's
//! archives are in this order too; its own stream has the bins in the order of the FFT, and the
//! swap is made when the archive is written. The output says which frequency every channel is at,
//! for the first one sits at the edge of the band, not half a channel width in as evenly spaced
//! channels do.
//!
//! With responses, each channel's part of the spectrum of the block is multiplied by them and
//! turned back into a signal of `nfft` samples before anything is kept: dspsr's -F N:D. It is not
//! the same as a filterbank with a convolution before or after it: there each channel has one bin
//! to itself or the response is referred to the centre of the whole band. There are `nfft` bins to
//! a channel then and the
//! block is split * nfft samples long. The response of a channel spreads over `before` and `after`
//! samples around the time it refers to, so a block of nfft - before - after outputs is cut from
//! a segment that reaches beyond it, and the blocks of outputs follow one another split * (nfft -
//! before - after) input samples apart. Of the nfft samples a channel's bins turn back into, the
//! first `after` are left out and the rest kept. The segment starts a step of split * (nfft -
//! before - after) samples before its block, or as many steps further back as it takes for the
//! impulse response to fit in as many: the segment then ends no later than the block does in the
//! input. Both transforms are scaled by the square
//! root of the reciprocal of their length, which keeps the power as well. The response of a
//! channel is evaluated over its width, from its one edge to the other, and in the order of the
//! frequencies along the band.
//!
//! The outputs of a block are valid when the segment it is cut from lies in the stream and all of
//! its samples are valid. So the stream ends with an incomplete block whose outputs are not, and
//! nothing is made of its samples, and where there is a response the outputs at the start of the
//! stream are not valid either, for their segments reach before it. A window holds a whole number
//! of blocks of outputs where it holds their inputs, down to the last block of a stream.
//!
//! A taper is a window the samples of each block are multiplied by before the FFT. It keeps the
//! frequencies of a channel from leaking into the next ones, at the price of resolution.
//!
//! Only complex voltages are taken. A frequency resolution of more bins without a response is made
//! by the node but not by psrfold yet, as dspsr's labels of that case do not match its data.
class Filterbank : public Node {
public:
    //! `taper` names a window: hanning, welch, bartlett or top_hat; "none" for no window.
    explicit Filterbank(int nchan, std::string taper, std::string id);

    //! The same with `responses` multiplied into the FFT of each block, and `nfft` bins to a
    //! channel: 0 leaves one bin to a channel without a response, and leaves it to the responses
    //! with one.
    Filterbank(int nchan, std::vector<std::shared_ptr<const Response>> responses, std::string taper,
               std::uint64_t nfft, std::string id);

    Contract contract(const SignalType& in, Observation& meta) const override;
    void process(const Signal& in, Signal& out) override;
    std::uint64_t outputs_of(const Contract& contract, std::uint64_t inputs) const override;

private:
    int nchan_;
    std::vector<std::shared_ptr<const Response>> responses_;
    std::string taper_;
    std::uint64_t nfft_requested_;
    std::string id_;

    // Set by contract(), where the input is first known, and read by process().
    mutable std::uint64_t nfft_ = 0;     // FFT bins to a channel: the outputs each channel gets from a block.
    mutable Impulse impulse_;            // How far the responses spread, in samples of a channel.
    mutable std::vector<float> kernel_;  // Factors of each output channel and bin; empty without responses.
    mutable std::vector<float> window_;  // The window of a block; empty when there is none.
};

} // namespace phasotron
