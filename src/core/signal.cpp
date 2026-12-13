#include "phasotron/core/signal.hpp"

namespace phasotron {

std::string to_string(Domain domain) {
    switch (domain) {
        case Domain::Raw:      return "Raw";
        case Domain::Baseband: return "Baseband";
        case Domain::Detected: return "Detected";
        case Domain::Folded:   return "Folded";
    }
    return "Unknown";
}

std::string to_string(TimeLayout layout) {
    return layout == TimeLayout::FPT ? "FPT" : "TFP";
}

std::string to_string(Rational rate) {
    return rate.q == 1 ? std::to_string(rate.p) : std::to_string(rate.p) + "/" + std::to_string(rate.q);
}

std::string to_string(const SignalType& type) {
    if (type.domain == Domain::Raw) {
        return to_string(type.domain) + "[" + std::to_string(type.nbit) + "bit," +
               std::to_string(type.nchan) + "," + std::to_string(type.npol) + "," +
               std::to_string(type.ndim) + "]";
    }
    return to_string(type.domain) + "/" + to_string(type.layout) + "[" + std::to_string(type.nchan) +
           "," + std::to_string(type.npol) + "," + std::to_string(type.ndim) + "]";
}

} // namespace phasotron
