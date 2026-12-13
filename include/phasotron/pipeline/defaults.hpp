#pragma once

#include "phasotron/pipeline/plan.hpp"

namespace phasotron {

//! The conversions dspsr performs without being asked: packed data are unpacked, voltages are
//! detected before a node that needs powers, and powers are folded before a sink that writes
//! profiles. With these registered, the planner inserts `unpack`, `detect` and `fold` wherever a
//! flow leaves them out.
inline void register_default_converters(Planner& planner) {
    planner.add_converter(Domain::Raw, Domain::Baseband, "unpack");
    planner.add_converter(Domain::Raw, Domain::Detected, "unpack");
    planner.add_converter(Domain::Raw, Domain::Folded, "unpack");
    planner.add_converter(Domain::Baseband, Domain::Detected, "detect");
    planner.add_converter(Domain::Detected, Domain::Folded, "fold");
}

} // namespace phasotron
