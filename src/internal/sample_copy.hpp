// Copying complex samples between a plane of a signal and a run of adjacent ones, whichever time
// layout the signal has, and multiplying a spectrum by factors. Shared by the nodes of the
// convolution family.
#pragma once

#include <cstdint>
#include <cstring>

namespace phasotron::detail {

//! Copy `count` complex samples that lie `stride` floats apart onto `count` adjacent ones.
inline void gather(const float* from, std::int64_t stride, float* to, std::int64_t count) {
    if (stride == 2) {
        std::memcpy(to, from, static_cast<std::size_t>(2 * count) * sizeof(float));
        return;
    }
    for (std::int64_t i = 0; i < count; ++i, from += stride, to += 2) {
        to[0] = from[0];
        to[1] = from[1];
    }
}

//! gather() the other way round.
inline void scatter(const float* from, float* to, std::int64_t stride, std::int64_t count) {
    if (stride == 2) {
        std::memcpy(to, from, static_cast<std::size_t>(2 * count) * sizeof(float));
        return;
    }
    for (std::int64_t i = 0; i < count; ++i, from += 2, to += stride) {
        to[0] = from[0];
        to[1] = from[1];
    }
}

//! Multiply the `nfft` complex values of `values` by those of `factors`, all interleaved floats.
inline void multiply(float* values, const float* factors, std::int64_t nfft) {
    for (std::int64_t k = 0; k < 2 * nfft; k += 2) {
        const float re = values[k];
        const float im = values[k + 1];
        values[k] = re * factors[k] - im * factors[k + 1];
        values[k + 1] = re * factors[k + 1] + im * factors[k];
    }
}

} // namespace phasotron::detail
