#pragma once

#include "phasotron/ops/node.hpp"

namespace phasotron {

//! Register the nodes that ship with Phasotron: unpack, detect.
//!
//! Parameters as written on the command line:
//!   unpack(layout=auto|fpt|tfp, scloffs=0|1)
//!   detect(mode=stokes|intensity|ppqq|pp|qq|power|coherence)
void register_builtin_nodes(NodeRegistry& registry);

} // namespace phasotron
