#pragma once

#include "phasotron/ops/node.hpp"

namespace phasotron {

//! Register the nodes that ship with Phasotron: unpack, detect, dedisperse, fold, write.
//!
//! Parameters as written on the command line:
//!   unpack(layout=auto|fpt|tfp, scloffs=0|1)
//!   detect(mode=coherence|intensity|ppqq|pp|qq|power|stokes)
//!   dedisperse(dm, [nfft])                dm in pc/cm^3; nfft leaves the FFT length to the node
//!   fold(nbin, period | polyco, [epoch], [phase], subint | turns, [subint_epoch])
//!   write(file, [command], [float32=0|1], [overwrite=0|1], [Lmin])
void register_builtin_nodes(NodeRegistry& registry);

} // namespace phasotron
