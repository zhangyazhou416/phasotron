// The lengths of FFT that cost the least by dspsr's rules when a long stream is convolved in the
// frequency domain. Shared by the convolution and the filterbank.
#pragma once

#include <cmath>
#include <cstdint>

namespace phasotron::detail {

//! The longest FFT that is asked for.
constexpr std::uint64_t kMaxFft = 1u << 28;

//! The power of two that costs the least per sample of a long stream when `discarded` samples of
//! every transformed segment are thrown away: n log n over the n - discarded that are kept. dspsr's
//! rule (optimize_fft.c): start with the shortest one that leaves a sample of each segment, and
//! double for as long as the cost does not go up.
inline std::uint64_t optimal_length(std::uint64_t discarded) {
    std::uint64_t length = 1;
    while (length <= discarded) {
        length *= 2;
    }
    double best = static_cast<double>(length) * std::log(static_cast<double>(length)) /
                  static_cast<double>(length - discarded);
    for (std::uint64_t n = 2 * length; n <= kMaxFft; n *= 2) {
        const double cost =
            static_cast<double>(n) * std::log(static_cast<double>(n)) / static_cast<double>(n - discarded);
        if (cost > best) {
            break;
        }
        length = n;
        best = cost;
    }
    return length;
}

//! How many steps before its block of outputs the segment of the block starts when the impulse
//! response spreads over `discarded` samples: the least number of steps that hold them. The
//! segment is `step + discarded` long, so it then ends no later than the block does in the input,
//! and no output needs input from later than its own place. Nothing spread, nothing to step back.
inline std::uint64_t segments_back(std::uint64_t step, std::uint64_t discarded) {
    return (discarded + step - 1) / step;
}

//! The power of two that costs the least per output sample of a long stream when the convolution
//! is made inside a filterbank that splits every segment into `channels` channels: one FFT of
//! channels x length samples and `channels` of `length` samples go into each segment, and
//! `discarded` samples of every channel are thrown away. dspsr's rule for that case
//! (OptimalFFT::get_nfft with simultaneous set): the length doubles only for as long as the cost
//! goes down, so that of two equal costs the shorter is kept.
inline std::uint64_t optimal_resolution(std::uint64_t channels, std::uint64_t discarded) {
    std::uint64_t length = 1;
    while (length <= discarded) {
        length *= 2;
    }
    const auto cost = [channels, discarded](std::uint64_t n) {
        const double count = static_cast<double>(n);
        const double whole = static_cast<double>(channels) * count;
        const double kept = static_cast<double>(n - discarded) * static_cast<double>(channels);
        return (whole * std::log(whole) + static_cast<double>(channels) * count * std::log(count)) / kept;
    };
    double best = cost(length);
    const std::uint64_t longest = kMaxFft / channels;
    for (std::uint64_t n = 2 * length; n <= longest; n *= 2) {
        const double next = cost(n);
        // Costs that differ only in their last bits are the same cost.
        if (!(next < best * (1.0 - 1e-9))) {
            break;
        }
        length = n;
        best = next;
    }
    return length;
}

} // namespace phasotron::detail
