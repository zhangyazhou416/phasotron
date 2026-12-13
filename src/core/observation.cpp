#include "phasotron/core/observation.hpp"

namespace phasotron {

std::string to_string(SignalState state) {
    switch (state) {
        case SignalState::Nyquist:    return "Nyquist";
        case SignalState::Analytic:   return "Analytic";
        case SignalState::Intensity:  return "Intensity";
        case SignalState::PPQQ:       return "PPQQ";
        case SignalState::PP:         return "PP";
        case SignalState::QQ:         return "QQ";
        case SignalState::Coherence:  return "Coherence";
        case SignalState::Stokes:     return "Stokes";
        case SignalState::NthPower:   return "NthPower";
    }
    return "Unknown";
}

std::string to_string(Basis basis) {
    return basis == Basis::Linear ? "Linear" : "Circular";
}

double Observation::frequency_mhz(int chan, int nchan) const {
    if (!frequencies_mhz.empty()) {
        return frequencies_mhz[static_cast<std::size_t>(chan)];
    }
    // The first channel sits at the edge of the band, half a channel width in.
    return centre_frequency_mhz +
           (static_cast<double>(chan) - (static_cast<double>(nchan) - 1.0) / 2.0) *
               (bandwidth_mhz / static_cast<double>(nchan));
}

} // namespace phasotron
