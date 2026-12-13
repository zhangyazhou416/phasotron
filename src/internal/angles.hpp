// Reading the coordinates of a source from a header, shared by the file sources.
#pragma once

#include <cstdlib>
#include <string>

namespace phasotron::io::internal {

//! "[+-]dd:mm:ss.sss" in degrees, or "hh:mm:ss.sss" in degrees of right ascension. Anything
//! that does not parse, such as the placeholder "UNSET", counts as zero.
inline double angle_degrees(const std::string& text, bool is_time) {
    double sign = 1.0;
    std::size_t at = 0;
    if (!text.empty() && (text[0] == '+' || text[0] == '-')) {
        sign = text[0] == '-' ? -1.0 : 1.0;
        at = 1;
    }
    double parts[3] = {0.0, 0.0, 0.0};
    for (int part = 0; part < 3 && at < text.size(); ++part) {
        const char* start = text.c_str() + at;
        char* end = nullptr;
        parts[part] = std::strtod(start, &end);
        if (end == start) {
            return 0.0;
        }
        at += static_cast<std::size_t>(end - start);
        if (at < text.size() && text[at] == ':') {
            ++at;
        }
    }
    return sign * (parts[0] + parts[1] / 60.0 + parts[2] / 3600.0) * (is_time ? 15.0 : 1.0);
}

} // namespace phasotron::io::internal
