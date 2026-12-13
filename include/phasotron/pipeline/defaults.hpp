#pragma once

#include "phasotron/pipeline/plan.hpp"

#include <iomanip>
#include <sstream>
#include <string>

namespace phasotron {
namespace detail {

//! A number as a parameter takes it: as few digits as bring the number back, in plain notation.
inline std::string number(double value) {
    for (int decimals = 0; decimals <= 17; ++decimals) {
        std::ostringstream text;
        text << std::fixed << std::setprecision(decimals) << value;
        std::string made = text.str();
        if (std::stod(made) == value) {
            const std::size_t point = made.find('.');
            if (point != std::string::npos) {
                // No digit is lost by taking zeros off the end, nor the point with them.
                made.erase(made.find_last_not_of('0') + 1);
                if (made.back() == '.') {
                    made.pop_back();
                }
            }
            return made;
        }
    }
    // Too small or too large for seventeen decimals, which no measure is.
    std::ostringstream text;
    text << std::setprecision(17) << value;
    return text.str();
}

} // namespace detail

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

//! The fusions dspsr makes without being asked: two dedispersions in a row are one with the sum
//! of their measures. A dedispersion next to a filterbank is left where it is. The three places
//! dspsr puts it are three different operations, not one that could be moved for speed: in front,
//! it is referred to the centre of the whole band; after a filterbank of one bin to a channel, it
//! works on what that lets through from the other channels; inside the filterbank, each channel
//! has the bins to itself. That last one is a filterbank that says so itself, -F N:D.
inline void register_default_fusions(Planner& planner) {
    planner.add_fusion("dedisperse", "dedisperse", [](Params& downstream, const Params& upstream) {
        // The phases of two dedispersions add up to the phase of one with the sum of their
        // measures. The length of FFT they ask for has to be left open by one of them, or agreed
        // on.
        if (downstream.count("nfft") != 0 && upstream.count("nfft") != 0 &&
            downstream.at("nfft") != upstream.at("nfft")) {
            return false;
        }
        const double sum = std::stod(downstream.at("dm")) + std::stod(upstream.at("dm"));
        // Nothing would be left to do, which no node says.
        if (sum == 0.0) {
            return false;
        }
        downstream["dm"] = detail::number(sum);
        if (upstream.count("nfft") != 0) {
            downstream["nfft"] = upstream.at("nfft");
        }
        return true;
    });
}

} // namespace phasotron
