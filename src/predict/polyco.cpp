#include "phasotron/predict/polyco.hpp"

#include "phasotron/core/error.hpp"

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <sstream>
#include <utility>
#include <vector>

namespace phasotron {

namespace {

//! Newton's method of PolynomialSet::iphase stops this close to the root, in seconds.
constexpr double kInversionPrecision = 1.0e-10;
constexpr int kMaxInversionSteps = 10000;

//! The blank-separated fields of one line.
std::vector<std::string> fields(const std::string& line) {
    std::istringstream stream(line);
    std::vector<std::string> items;
    std::string item;
    while (stream >> item) {
        items.push_back(item);
    }
    return items;
}

[[noreturn]] void fail(std::size_t set, const std::string& what, const std::string& line) {
    throw Error(ErrorCode::InvalidArgument,
                "polyco: set " + std::to_string(set) + ": " + what + " in '" + line + "'");
}

//! A field as a number. The error names the field, the set and the line it came from.
double number(const std::string& field, const char* what, std::size_t set, const std::string& line) {
    std::size_t used = 0;
    double value = 0.0;
    try {
        value = std::stod(field, &used);
    } catch (const std::exception&) {
        fail(set, std::string(what) + " is not a number", line);
    }
    if (used != field.size()) {
        fail(set, std::string(what) + " is not a number", line);
    }
    return value;
}

//! "58000.1234" as the first line of a set writes it: a whole day, then the fraction of the day.
Mjd reference_mjd(const std::string& field, std::size_t set, const std::string& line) {
    const std::size_t point = field.find('.');
    const std::string whole = point == std::string::npos ? field : field.substr(0, point);
    std::size_t used = 0;
    long long day = 0;
    try {
        day = std::stoll(whole, &used);
    } catch (const std::exception&) {
        fail(set, "reference MJD is not a number", line);
    }
    if (used != whole.size()) {
        fail(set, "reference MJD is not a number", line);
    }
    const double fraction =
        point == std::string::npos ? 0.0 : std::strtod(field.c_str() + point, nullptr);
    // The fraction of the day becomes seconds, split the way the epoch itself is split.
    const double seconds = fraction * 86400.0;
    const std::int64_t whole_seconds = static_cast<std::int64_t>(seconds);
    return Mjd(day, static_cast<std::int32_t>(whole_seconds), seconds - static_cast<double>(whole_seconds));
}

//! One set read from the front of `lines`, which are consumed as they are used.
PolynomialSet read_set(std::vector<std::string>& lines, std::size_t index) {
    if (lines.size() < 2) {
        fail(index, "header is incomplete", lines.empty() ? "" : lines.front());
    }
    const std::string first = lines[0];
    const std::string second = lines[1];
    lines.erase(lines.begin(), lines.begin() + 2);

    PolynomialSet set;

    // Line 1: the name fills the first ten columns; the rest is blank separated.
    const std::vector<std::string> head = fields(first.substr(10));
    if (head.size() < 4) {
        fail(index, "expected date, time, reference MJD and DM", first);
    }
    set.pulsar = first.substr(0, 10);
    const std::size_t name_end = set.pulsar.find_last_not_of(' ');
    set.pulsar = name_end == std::string::npos ? "" : set.pulsar.substr(0, name_end + 1);
    set.date = head[0];
    set.utc = head[1];
    set.reference_time = reference_mjd(head[2], index, first);
    set.dispersion_measure = static_cast<float>(number(head[3], "DM", index, first));
    // TEMPO 11 adds the Doppler shift and the log of the fit residual.
    if (head.size() >= 6) {
        set.doppler_shift = number(head[4], "Doppler shift", index, first);
        set.log_rms_residual = number(head[5], "log RMS residual", index, first);
    }

    // Line 2: reference phase, reference frequency, telescope, span, coefficients, frequency.
    const std::vector<std::string> row = fields(second);
    if (row.size() < 5) {
        fail(index, "expected reference phase, frequency, telescope, span and coefficient count",
             second);
    }
    const std::size_t point = row[0].find('.');
    const std::string turns = point == std::string::npos ? row[0] : row[0].substr(0, point);
    std::size_t used = 0;
    long long whole_turns = 0;
    try {
        whole_turns = std::stoll(turns, &used);
    } catch (const std::exception&) {
        fail(index, "reference phase is not a number", second);
    }
    if (used != turns.size()) {
        fail(index, "reference phase is not a number", second);
    }
    const double fraction =
        point == std::string::npos ? 0.0 : std::strtod(row[0].c_str() + point, nullptr);
    // TEMPO writes the sign of a phase into its integer part alone; the fraction follows it.
    set.reference_phase = Phase(whole_turns, whole_turns > 0 ? fraction : -fraction);
    set.reference_frequency_hz = number(row[1], "reference frequency", index, second);
    const std::string& site = row[2];
    if (site.size() == 1) {
        set.telescope = site[0];
    } else {
        // A numeric observatory code is mapped onto a letter ten codes up the alphabet.
        const long code = std::strtol(site.c_str(), nullptr, 10);
        set.telescope = static_cast<char>('a' + code - 10);
    }
    set.span_minutes = number(row[3], "span", index, second);
    const double count = number(row[4], "coefficient count", index, second);
    if (count < 1 || count != std::floor(count) || count > 1000) {
        fail(index, "coefficient count is not a small positive integer", second);
    }
    set.frequency_mhz = row.size() > 5 ? number(row[5], "frequency", index, second) : 0.0;
    // The two orbit columns are always written; the set describes a binary only when they say so.
    set.binary = row.size() >= 8 && (number(row[6], "binary phase", index, second) != 0.0 ||
                                  number(row[7], "binary frequency", index, second) != 0.0);
    if (set.binary) {
        set.binary_phase = number(row[6], "binary phase", index, second);
        set.binary_frequency = number(row[7], "binary frequency", index, second);
    }

    const std::size_t coefficients = static_cast<std::size_t>(count);
    if (set.reference_frequency_hz == 0.0 || set.span_minutes <= 0.0) {
        fail(index, "reference frequency and span must be non-zero", second);
    }
    // The coefficients follow three to a line; reading them one field at a time also copes
    // with files that wrap them differently. TEMPO writes exponents with a D.
    std::size_t read = 0;
    while (read < coefficients) {
        if (lines.empty()) {
            fail(index, "expected " + std::to_string(coefficients) + " coefficients", second);
        }
        const std::string line = lines.front();
        lines.erase(lines.begin());
        for (const std::string& item : fields(line)) {
            if (read == coefficients) {
                fail(index, "more coefficients than the " + std::to_string(coefficients) + " announced", line);
            }
            std::string fortran = item;
            const std::size_t d = fortran.find_first_of("Dd");
            if (d != std::string::npos) {
                fortran[d] = 'e';
            }
            set.coefficients.push_back(number(fortran, "coefficient", index, line));
            ++read;
        }
    }
    return set;
}

} // namespace

Mjd PolynomialSet::start_time() const noexcept {
    return reference_time.add_seconds(-(span_minutes * (1.0 + kFlexibility) * 60.0 / 2.0));
}

Mjd PolynomialSet::end_time() const noexcept {
    return reference_time.add_seconds(span_minutes * (1.0 + kFlexibility) * 60.0 / 2.0);
}

bool PolynomialSet::covers(const Mjd& time) const noexcept {
    return time > start_time() && time < end_time();
}

Phase PolynomialSet::phase(const Mjd& time) const noexcept {
    const long double minutes = (time - reference_time).in_minutes();
    // Each term is rounded to a double and added into the phase as whole turns plus fraction, so
    // the leading terms never smear the digits of the last ones.
    Phase result(0.0);
    long double power = 1.0L;
    for (const double coefficient : coefficients) {
        result += static_cast<double>(coefficient * power);
        power *= minutes;
    }
    result += static_cast<double>(minutes * reference_frequency_hz * 60.0);
    return reference_phase + result;
}

long double PolynomialSet::frequency(const Mjd& time) const noexcept {
    const long double minutes = (time - reference_time).in_minutes();
    long double rate = 0.0L;
    long double power = 1.0L;
    for (std::size_t order = 1; order < coefficients.size(); ++order) {
        rate += static_cast<long double>(order) * coefficients[order] * power;
        power *= minutes;
    }
    rate /= 60.0L;  // Turns per minute become turns per second.
    rate += reference_frequency_hz;
    return rate;
}

Mjd PolynomialSet::iphase(const Phase& p) const {
    // The straight line through the reference epoch is already within a turn or so.
    Mjd guess =
        reference_time + to_interval(p - reference_phase, static_cast<double>(reference_frequency_hz));
    for (int step = 0; step < kMaxInversionSteps; ++step) {
        const Mjd correction = to_interval(phase(guess) - p, static_cast<double>(frequency(guess)));
        guess = guess - correction;
        const double seconds = correction.in_seconds();
        if (std::fabs(seconds) < kInversionPrecision) {
            return guess;
        }
        if (!std::isfinite(seconds)) {
            break;
        }
    }
    throw Error(ErrorCode::NumericalError, "polyco: no time found for phase " + std::to_string(p.in_turns()));
}

Polyco Polyco::parse(std::string text) {
    std::vector<std::string> lines;
    std::istringstream stream(text);
    std::string line;
    while (std::getline(stream, line)) {
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        lines.push_back(line);
    }
    // Blank lines are skipped wherever they are; a set starts at the next non-blank line.
    std::vector<std::string> content;
    for (const std::string& entry : lines) {
        if (!fields(entry).empty()) {
            content.push_back(entry);
        }
    }

    Polyco polyco;
    polyco.text_ = std::move(text);
    while (!content.empty()) {
        polyco.sets_.push_back(read_set(content, polyco.sets_.size()));
    }
    if (polyco.sets_.empty()) {
        throw Error(ErrorCode::InvalidArgument, "polyco: no polynomial sets found");
    }
    return polyco;
}

Polyco Polyco::load(const std::string& path) {
    std::ifstream file(path, std::ios::binary);
    if (!file) {
        throw Error(ErrorCode::FileNotFound, "polyco: cannot open '" + path + "'");
    }
    std::ostringstream text;
    text << file.rdbuf();
    if (file.bad()) {
        throw Error(ErrorCode::IoError, "polyco: cannot read '" + path + "'");
    }
    try {
        return parse(text.str());
    } catch (const Error& error) {
        throw Error(error.code(), std::string(error.what()) + " (" + path + ")");
    }
}

const PolynomialSet& Polyco::covering(const Mjd& time) const {
    if (sets_.empty()) {
        throw Error(ErrorCode::InvalidState, "polyco: no polynomial sets");
    }
    const PolynomialSet& set = sets_[nearest(time)];
    if (!set.covers(time)) {
        throw Error(ErrorCode::OutOfRange,
                    "polyco: no set covers MJD " + time.to_string(13) + "; the closest spans MJD " +
                        set.start_time().to_string(13) + " to " + set.end_time().to_string(13));
    }
    return set;
}

bool Polyco::covers(const Mjd& time) const noexcept {
    return !sets_.empty() && sets_[nearest(time)].covers(time);
}

std::size_t Polyco::nearest(const Mjd& time) const noexcept {
    std::size_t nearest = 0;
    double distance = std::numeric_limits<double>::max();
    for (std::size_t i = 0; i < sets_.size(); ++i) {
        const double to_set = std::fabs((sets_[i].reference_time - time).in_minutes());
        if (to_set < distance) {
            nearest = i;
            distance = to_set;
        }
    }
    return nearest;
}

Mjd Polyco::iphase(const Phase& p) const {
    if (sets_.empty()) {
        throw Error(ErrorCode::InvalidState, "polyco: no polynomial sets");
    }
    // The set whose reference phase is nearest starts the search from the best place.
    std::size_t nearest = 0;
    double distance = std::numeric_limits<double>::max();
    for (std::size_t i = 0; i < sets_.size(); ++i) {
        const double to_set = std::fabs((sets_[i].reference_phase - p).in_turns());
        if (to_set < distance) {
            nearest = i;
            distance = to_set;
        }
    }
    return sets_[nearest].iphase(p);
}

} // namespace phasotron
