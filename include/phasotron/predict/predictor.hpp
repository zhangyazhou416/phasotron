#pragma once

#include "phasotron/core/error.hpp"
#include "phasotron/core/time.hpp"
#include "phasotron/predict/phase.hpp"

#include <string>

namespace phasotron {

//! The rotation of a pulsar as a function of time.
class PhasePredictor {
public:
    virtual ~PhasePredictor() = default;

    //! Absolute pulse phase at `time`. Throws OutOfRange when the model does not reach that far.
    virtual Phase phase(const Mjd& time) const = 0;

    //! Spin frequency in Hz at `time`. Throws OutOfRange when the model does not reach that far.
    virtual long double frequency(const Mjd& time) const = 0;

    //! Whether the model is valid at `time`; no function of this class extrapolates.
    virtual bool covers(const Mjd& time) const = 0;

    //! The moment at which phase `p` occurs. Rotation only ever advances, so it is unique.
    virtual Mjd iphase(const Phase& p) const = 0;

    //! Name of the format the model came in, such as "polyco".
    virtual std::string format() const = 0;
};

} // namespace phasotron
