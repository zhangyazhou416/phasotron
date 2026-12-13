#pragma once

#include "phasotron/core/error.hpp"

#include <cstdint>
#include <string>

namespace phasotron {

//! Where a buffer lives.
enum class Space : std::uint8_t { Host, Device };

//! Which kind of data a port carries.
enum class Domain : std::uint8_t { Raw, Baseband, Detected, Folded };

//! Sample storage. Raw data is described by nbit plus its encoding; everything else is float32.
enum class DType : std::uint8_t { Packed, Float32 };

//! Time-domain sample ordering: [pol][chan][time] or [time][chan][pol].
enum class TimeLayout : std::uint8_t { FPT, TFP };

//! p/q, always in lowest terms with q > 0.
struct Rational {
    std::uint64_t p = 1;
    std::uint64_t q = 1;
};

constexpr std::uint64_t gcd(std::uint64_t a, std::uint64_t b) {
    while (b != 0) {
        const std::uint64_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

//! Reduce p/q to lowest terms. A zero denominator is a programming error.
constexpr Rational make_rational(std::uint64_t p, std::uint64_t q) {
    if (q == 0) {
        throw Error(ErrorCode::InvalidArgument, "rational with zero denominator");
    }
    const std::uint64_t g = gcd(p, q);
    return Rational{p / g, q / g};
}

constexpr bool operator==(Rational a, Rational b) {
    return a.p == b.p && a.q == b.q;
}

constexpr bool operator!=(Rational a, Rational b) {
    return !(a == b);
}

//! Product, cross-cancelled first so that rates stay small.
inline Rational operator*(Rational a, Rational b) {
    const std::uint64_t g1 = gcd(a.p, b.q);
    const std::uint64_t g2 = gcd(b.p, a.q);
    return Rational{a.p / g1 * (b.p / g2), a.q / g2 * (b.q / g1)};
}

//! The static type of a signal: what the planner checks and what window geometry needs.
struct SignalType {
    Domain domain = Domain::Raw;
    DType dtype = DType::Packed;
    TimeLayout layout = TimeLayout::FPT;
    int nbit = 8;             // Packed only.
    int nchan = 1;
    int npol = 1;
    int ndim = 1;
    Rational rate{1, 1};      // Samples per source sample.

    //! Number of (polarization, channel) planes, the unit in which FPT data and weights are stored.
    std::uint64_t planes() const noexcept {
        return static_cast<std::uint64_t>(npol) * static_cast<std::uint64_t>(nchan);
    }
};

constexpr bool operator==(const SignalType& a, const SignalType& b) {
    return a.domain == b.domain && a.dtype == b.dtype && a.layout == b.layout && a.nbit == b.nbit &&
           a.nchan == b.nchan && a.npol == b.npol && a.ndim == b.ndim && a.rate == b.rate;
}

constexpr bool operator!=(const SignalType& a, const SignalType& b) {
    return !(a == b);
}

std::string to_string(Domain domain);
std::string to_string(TimeLayout layout);
std::string to_string(Rational rate);
//! For example "Baseband/FPT[1024,2,2]": channels, polarizations, dimensions.
std::string to_string(const SignalType& type);

//! The valid region of a signal, in absolute sample indices at the signal's own rate.
struct Window {
    std::uint64_t begin = 0;  // Absolute index of the first valid sample.
    std::uint64_t end = 0;    // One past the absolute index of the last valid sample.

    std::uint64_t size() const noexcept { return end - begin; }
};

//! Non-owning view of a contiguous block of memory.
struct BufferRef {
    void* data = nullptr;
    std::uint64_t bytes = 0;
    Space space = Space::Host;

    bool empty() const noexcept { return data == nullptr; }
};

//! One window of data handed to a node.
//!
//! Time-domain data is float32. `sample(i)` addresses time sample `i`, counted from the first
//! valid sample, in the layout given by `type`; FPT planes are `plane_stride` elements apart.
//! Weights are one uint16 per sample per (pol, chan) plane, always stored as planes of
//! `weight_stride` entries, with 0 meaning invalid.
//!
//! `history` slots precede the valid region in memory and `sample(i)` accepts i down to
//! `-history`. Before the start of the stream those slots hold zeros with weight 0.
struct Signal {
    SignalType type;
    Window window;
    std::uint64_t history = 0;
    BufferRef data;
    BufferRef weights;          // Empty when the signal carries no weights.
    std::uint64_t plane_stride = 0;
    std::uint64_t weight_stride = 0;

    float* sample(std::int64_t i, int chan = 0, int pol = 0) const noexcept {
        const std::uint64_t at = history + static_cast<std::uint64_t>(i);
        const std::uint64_t chan_u = static_cast<std::uint64_t>(chan);
        const std::uint64_t pol_u = static_cast<std::uint64_t>(pol);
        const std::uint64_t ndim = static_cast<std::uint64_t>(type.ndim);
        float* base = static_cast<float*>(data.data);
        if (type.layout == TimeLayout::FPT) {
            return base + (pol_u * static_cast<std::uint64_t>(type.nchan) + chan_u) * plane_stride +
                   at * ndim;
        }
        return base + (at * static_cast<std::uint64_t>(type.nchan) + chan_u) *
                          static_cast<std::uint64_t>(type.npol) * ndim +
               pol_u * ndim;
    }

    std::uint16_t* weight(std::int64_t i, int chan = 0, int pol = 0) const noexcept {
        const std::uint64_t at = history + static_cast<std::uint64_t>(i);
        return static_cast<std::uint16_t*>(weights.data) +
               (static_cast<std::uint64_t>(pol) * static_cast<std::uint64_t>(type.nchan) +
                static_cast<std::uint64_t>(chan)) *
                   weight_stride +
               at;
    }
};

} // namespace phasotron
