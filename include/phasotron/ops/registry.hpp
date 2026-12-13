#pragma once

#include "phasotron/ops/node.hpp"

namespace phasotron {

//! Register the nodes that ship with Phasotron: unpack, detect, dedisperse, filterbank, fold, write.
//!
//! Parameters as written on the command line:
//!   unpack(layout=auto|fpt|tfp, scloffs=0|1)
//!   detect(mode=coherence|intensity|ppqq|pp|qq|power|stokes)
//!   dedisperse(dm, [nfft])                dm in pc/cm^3; nfft leaves the FFT length to the node
//!   filterbank(n, [taper], [nfft], [dm])  n output channels, a multiple of those of the input;
//!                                          taper none|top_hat|hanning|welch|bartlett windows each
//!                                          block; with dm the dedispersion is made inside the FFT
//!                                          of the filterbank, over nfft bins to a channel
//!   fold(nbin, period | polyco, [epoch], [phase], subint | turns, [subint_epoch])
//!   write(file, [command], [float32=0|1], [overwrite=0|1], [Lmin])
void register_builtin_nodes(NodeRegistry& registry);

} // namespace phasotron
