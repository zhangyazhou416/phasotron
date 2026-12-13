#pragma once

#include "phasotron/pipeline/plan.hpp"

namespace phasotron {

//! The conversions dspsr performs without being asked: packed data are unpacked, and voltages
//! are detected before a node that needs powers. With these registered, the planner inserts
//! `unpack` and `detect` wherever a flow leaves them out.
inline void register_default_converters(Planner& planner) {
    planner.add_converter(Domain::Raw, Domain::Baseband, "unpack");
    planner.add_converter(Domain::Raw, Domain::Detected, "unpack");
    planner.add_converter(Domain::Baseband, Domain::Detected, "detect");
}

} // namespace phasotron
