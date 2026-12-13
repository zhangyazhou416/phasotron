// Copying complex samples between a plane of a signal and a run of adjacent ones, whichever time
// layout the signal has. Shared by the nodes of the convolution family.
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

} // namespace phasotron::detail
