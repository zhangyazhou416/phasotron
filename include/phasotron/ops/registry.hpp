#pragma once

#include "phasotron/ops/node.hpp"

namespace phasotron {

//! Register the nodes that ship with Phasotron: unpack, detect, fold.
//!
//! Parameters as written on the command line:
//!   unpack(layout=auto|fpt|tfp, scloffs=0|1)
//!   detect(mode=stokes|intensity|ppqq|pp|qq|power|coherence)
//!   fold(nbin, period | polyco, [epoch], [phase], subint | turns, [subint_epoch])
void register_builtin_nodes(NodeRegistry& registry);

} // namespace phasotron
