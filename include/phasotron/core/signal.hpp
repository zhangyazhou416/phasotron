#pragma once

#include "phasotron/core/error.hpp"
#include "phasotron/core/observation.hpp"
#include "phasotron/core/time.hpp"

#include <cstddef>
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

//! Order of the values inside one sample of time-major Raw data.
enum class RawOrder : std::uint8_t {
    ChanPol,  // [time][chan][pol]: polarization varies fastest, as in float32 TFP data.
    PolChan,  // [time][pol][chan]: channel varies fastest, as PSRFITS stores search-mode data.
    PolBlock, // [pol-block]: CASPSR-style: 4 consecutive samples of pol 0, then 4 of pol 1.
};

//! How the bytes of a Raw signal encode their samples, packed most significant bits first. A packing
//! describes the one window it is attached to.
struct RawPacking {
    bool big_endian = false;              // Multi-byte values are stored most significant byte first.
    bool is_signed = false;               // Values of 8 bits or more are two's complement.
    double zero_offset = 0.0;             // Raw value at the zero level.
    //! The float value of each of the 2^nbit raw values, in place of is_signed and zero_offset;
    //! null when the values are worked out from these two.
    const float* levels = nullptr;
    RawOrder order = RawOrder::ChanPol;   // Order of the values of one TFP sample; unused for FPT.
    //! Digitizer scale and offset per row of samples, in the order of the rows (PSRFITS DAT_SCL
    //! and DAT_OFFS). The row counts sum to the window; null when the format has none.
    const std::uint64_t* row_counts = nullptr;
    std::size_t rows = 0;
    const float* scales = nullptr;        // npol * nchan values per row.
    const float* offsets = nullptr;       // npol * nchan values per row.
};

//! What a Folded signal holds beyond its samples: one sub-integration of folded profiles. The
//! samples of the signal are the phase bins, one period of integrated data.
struct FoldMeta {
    int nbin = 0;                          // Phase bins in the period: the samples of the signal.
    const std::uint32_t* hits = nullptr;   // Samples folded into each bin of each (pol, chan) plane; set on
                                           // the metadata of a Folded signal only.
    Mjd start_time;                        // Time at which the first sample of the sub-integration starts.
    std::uint64_t samples = 0;             // Samples of the sub-integration, valid or not; dspsr's ndat_total.
    double duration = 0.0;                 // Seconds of valid samples folded; dspsr's integration_length.
    Mjd epoch;                             // The middle of the time the valid samples cover, moved back to the
                                           // start of bin zero.
    double period = 0.0;                   // The folding period at the middle of the integration, in seconds.
    double reference_phase = 0.0;          // Pulse phase at which bin zero starts, in turns.
    Mjd archive_start;                     // Where an archive that begins with this sub-integration starts:
                                           // `start_time`, moved back to a start of pulse phase zero when
                                           // folding with a predictor, as dspsr's Archiver does.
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
//!
//! `epoch` is the time at which the first valid sample starts, and `observation` describes the
//! observation the samples belong to; `raw` says how to read the bytes of a Raw signal, and
//! `folded` what a Folded signal holds. On the slow stream, where each signal is one
//! sub-integration, the valid region is the whole signal and nothing is carried between calls.
struct Signal {
    SignalType type;
    Window window;
    std::uint64_t history = 0;
    Mjd epoch;
    const Observation* observation = nullptr;
    const RawPacking* raw = nullptr;    // Raw signals only.
    const FoldMeta* folded = nullptr;   // Folded signals only.
    BufferRef data;
    BufferRef weights;          // Empty when the signal carries no weights.
    std::uint64_t plane_stride = 0;
    std::uint64_t weight_stride = 0;

    //! Samples per second on this signal: the rate of the observation scaled by `type.rate`.
    double sample_rate_hz() const noexcept {
        if (observation == nullptr) {
            return 0.0;
        }
        return observation->rate_hz * static_cast<double>(type.rate.p) /
               static_cast<double>(type.rate.q);
    }

    //! Time at which sample `i` starts, counted from the first valid sample.
    Mjd time_of(std::int64_t i) const noexcept {
        return epoch.add_seconds(static_cast<double>(i) / sample_rate_hz());
    }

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

    //! Floats between the first components of consecutive samples of one (chan, pol): ndim, or the
    //! whole frame when the layout is TFP.
    std::uint64_t sample_stride() const noexcept {
        if (type.layout == TimeLayout::FPT) {
            return static_cast<std::uint64_t>(type.ndim);
        }
        return type.planes() * static_cast<std::uint64_t>(type.ndim);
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
