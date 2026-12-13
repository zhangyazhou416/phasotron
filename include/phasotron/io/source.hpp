#pragma once

#include "phasotron/core/signal.hpp"

#include <cstdint>

namespace phasotron {

//! What a source can do. The scheduler picks the reading strategy from these and nothing else.
struct SourceCaps {
    bool seekable = false;          // Any thread may read any range (files).
    bool sequential_only = false;   // One thread must read in order (ring buffers).
    std::uint64_t resolution = 1;   // Smallest readable number of samples.
};

//! Where data enters a flow. Files and ring buffers produce Raw; synthetic sources may emit
//! float32 directly and skip unpacking. Whatever it emits runs through exactly the same nodes.
class Source {
public:
    virtual ~Source() = default;

    //! Type of the produced signal. Its rate is 1 by definition of "source sample".
    virtual const SignalType& info() const = 0;

    //! The observation the samples belong to.
    virtual const Observation& observation() const = 0;

    virtual SourceCaps caps() const = 0;

    //! 0 when the length is not known ahead of time (streaming).
    virtual std::uint64_t total_samples() const = 0;

    //! Read [sample, sample + count) into `out`, whose data and weights stay valid until the
    //! next call. Sources that can only be read in order check that themselves.
    //! Returns false at end of data.
    virtual bool read(std::uint64_t sample, std::uint64_t count, Signal& out) = 0;
};

} // namespace phasotron
