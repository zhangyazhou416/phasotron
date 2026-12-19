// T2Predictor: Tempo2 ChebyModelSet (T2PREDICT) phase predictor.
//
// The format is plain text:
//   ChebyModelSet <N> segments
//   ChebyModel BEGIN
//     PSRNAME  <name>
//     SITENAME <site>
//     TIME_RANGE  <start> <end>
//     FREQ_RANGE  <f_start_mhz> <f_end_mhz>
//     DISPERSION_CONSTANT  <K>
//     NCOEFF_TIME  <nt>
//     NCOEFF_FREQ  <nf>
//     COEFFS  <c00> <c01> ... <c0,nf-1>
//     <continuation lines if they wrap>
//     COEFFS  <c10> <c11> ... <c1,nf-1>
//     ...
//   ChebyModel END
//
// The evaluation follows the tempo2 cheby2d prescription exactly, matching
// Phasar's Chebyshev2DPredictor.

#include "phasotron/predict/t2predictor.hpp"

#include "phasotron/core/error.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace phasotron {

namespace {

//! Lower-cased leading word of a line, used for keyword matching.
std::string keyword_of(const std::string& line) {
    std::istringstream stream(line);
    std::string token;
    stream >> token;
    std::string lowered;
    lowered.reserve(token.size());
    for (char c : token) {
        lowered.push_back(static_cast<char>(std::tolower(static_cast<unsigned char>(c))));
    }
    return lowered;
}

//! Whitespace-separated tokens of a line.
std::vector<std::string> split(const std::string& text) {
    std::istringstream stream(text);
    std::vector<std::string> tokens;
    std::string token;
    while (stream >> token) tokens.push_back(token);
    return tokens;
}

//! Evaluate T_i(u) for i = 0..count-1 using the forward recurrence.
void eval_chebyshev(double u, std::size_t count, std::vector<double>& basis) {
    basis.resize(count);
    if (count == 0) return;
    basis[0] = 1.0;
    if (count == 1) return;
    basis[1] = u;
    for (std::size_t k = 2; k < count; ++k)
        basis[k] = 2.0 * u * basis[k - 1] - basis[k - 2];
}

//! Evaluate dT_i/du for i = 0..count-1, given T_i(u).
void eval_chebyshev_deriv(double u, const std::vector<double>& basis,
                          std::vector<double>& deriv) {
    const std::size_t count = basis.size();
    deriv.resize(count);
    if (count == 0) return;
    deriv[0] = 0.0;
    if (count == 1) return;
    deriv[1] = 1.0;
    for (std::size_t k = 2; k < count; ++k)
        deriv[k] = 2.0 * u * deriv[k - 1] + 2.0 * basis[k - 1] - deriv[k - 2];
}

} // namespace

// Parse a T2PREDICT text file (Tempo2 ChebyModelSet format).
//
// The grammar is line-oriented:
//   ChebyModelSet <N> segments        ← header, count ignored
//   ChebyModel BEGIN                   ← starts one segment
//     PSRNAME  <name>
//     SITENAME <site>
//     TIME_RANGE  <mjd_start>  <mjd_end>
//     FREQ_RANGE  <f_start_mhz>  <f_end_mhz>
//     DISPERSION_CONSTANT  <K>        ← turns * MHz^2
//     NCOEFF_TIME  <nt>
//     NCOEFF_FREQ  <nf>
//     COEFFS  <c00> <c01> ... <c0,nf-1>  ← one row per time index
//     ...                                ← continuation lines allowed
//     COEFFS  <c10> <c11> ... <c1,nf-1>
//     ...
//   ChebyModel END
//
// Coefficients are stored in column-major order: coeffs[ifreq * ncoeff_time + itime],
// matching the tempo2 cheby2d memory layout.
T2Predictor T2Predictor::parse(std::string text) {
    T2Predictor result;
    result.text_ = text;  // Keep a copy of the raw text for PSRFITS provenance.

    std::istringstream stream(text);
    std::vector<ChebyshevSegment> segments;
    bool inside = false;                  // true between ChebyModel BEGIN and END
    ChebyshevSegment current;             // the segment being assembled
    std::vector<double> row;              // values of the current COEFFS row
    bool reading_coeffs = false;          // true while collecting a wrapped COEFFS row
    std::size_t rows_done = 0;            // completed rows (== itime index)

    auto flush_row = [&]() {
        if (current.ncoeff_freq == 0 || row.size() < current.ncoeff_freq) return;
        if (current.coeffs.empty())
            current.coeffs.assign(current.ncoeff_time * current.ncoeff_freq, 0.0);
        if (rows_done >= current.ncoeff_time) {
            throw Error(ErrorCode::InvalidArgument,
                        "T2PREDICT: more COEFFS rows than NCOEFF_TIME");
        }
        const std::size_t itime = rows_done;
        for (std::size_t ifreq = 0; ifreq < current.ncoeff_freq; ++ifreq)
            current.coeffs[ifreq * current.ncoeff_time + itime] = row[ifreq];
        ++rows_done;
        row.clear();
        reading_coeffs = false;
    };

    std::string line;
    while (std::getline(stream, line)) {
        const std::string kw = keyword_of(line);
        if (kw.empty()) continue;
        const auto tokens = split(line);

        if (kw == "chebymodelset") continue;
        if (kw == "chebymodel" && tokens.size() >= 2) {
            std::string action;
            for (char c : tokens[1])
                action.push_back(static_cast<char>(std::tolower(static_cast<unsigned char>(c))));
            if (action == "begin") {
                inside = true;
                current = ChebyshevSegment{};
                row.clear();
                reading_coeffs = false;
                rows_done = 0;
            } else if (action == "end") {
                if (!inside)
                    throw Error(ErrorCode::InvalidArgument,
                                "T2PREDICT: ChebyModel END without BEGIN");
                flush_row();
                segments.push_back(std::move(current));
                current = ChebyshevSegment{};
                inside = false;
            }
            continue;
        }
        if (!inside) continue;

        // Continuation of a wrapped COEFFS row.
        if (reading_coeffs && kw != "coeffs") {
            for (const auto& t : tokens)
                row.push_back(std::stod(t));
            flush_row();
            continue;
        }

        if (kw == "psrname" && tokens.size() >= 2) {
            current.pulsar_name = tokens[1];
        } else if (kw == "sitename" && tokens.size() >= 2) {
            current.site_name = tokens[1];
        } else if (kw == "time_range" && tokens.size() >= 3) {
            current.mjd_start = std::stod(tokens[1]);
            current.mjd_end = std::stod(tokens[2]);
        } else if (kw == "freq_range" && tokens.size() >= 3) {
            current.freq_start_mhz = std::stod(tokens[1]);
            current.freq_end_mhz = std::stod(tokens[2]);
        } else if (kw == "dispersion_constant" && tokens.size() >= 2) {
            current.dispersion_constant = std::stod(tokens[1]);
        } else if (kw == "ncoeff_time" && tokens.size() >= 2) {
            current.ncoeff_time = static_cast<std::size_t>(std::stoull(tokens[1]));
        } else if (kw == "ncoeff_freq" && tokens.size() >= 2) {
            current.ncoeff_freq = static_cast<std::size_t>(std::stoull(tokens[1]));
        } else if (kw == "coeffs") {
            if (current.ncoeff_time == 0 || current.ncoeff_freq == 0)
                throw Error(ErrorCode::InvalidArgument,
                            "T2PREDICT: COEFFS before NCOEFF_TIME/NCOEFF_FREQ");
            row.clear();
            for (std::size_t t = 1; t < tokens.size(); ++t)
                row.push_back(std::stod(tokens[t]));
            reading_coeffs = true;
            flush_row();
        }
    }

    if (inside)
        throw Error(ErrorCode::InvalidArgument, "T2PREDICT: unfinished ChebyModel block");

    if (segments.empty())
        throw Error(ErrorCode::InvalidArgument, "T2PREDICT: no ChebyModel segments found");

    // Validate segments.
    for (const auto& seg : segments) {
        if (seg.ncoeff_time == 0 || seg.ncoeff_freq == 0)
            throw Error(ErrorCode::InvalidArgument,
                        "T2PREDICT: segment '" + seg.pulsar_name +
                            "' has zero NCOEFF_TIME or NCOEFF_FREQ");
        if (seg.mjd_end <= seg.mjd_start)
            throw Error(ErrorCode::InvalidArgument,
                        "T2PREDICT: segment '" + seg.pulsar_name +
                            "' has empty TIME_RANGE");
        const std::size_t expected = seg.ncoeff_time * seg.ncoeff_freq;
        if (seg.coeffs.size() != expected)
            throw Error(ErrorCode::InvalidArgument,
                        "T2PREDICT: segment '" + seg.pulsar_name + "' expects " +
                            std::to_string(expected) + " coefficients, got " +
                            std::to_string(seg.coeffs.size()));
    }

    result.segments_ = std::move(segments);
    return result;
}

T2Predictor T2Predictor::load(const std::string& path) {
    std::ifstream file(path);
    if (!file) throw Error(ErrorCode::FileNotFound, "cannot open '" + path + "'");
    std::string text((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
    return parse(text);
}

//! MJD to double days: day + (sec + frac) / 86400.
inline double to_double_days(const Mjd& t) noexcept {
    return static_cast<double>(t.day) +
           (static_cast<double>(t.sec) + t.frac) / 86400.0;
}

const ChebyshevSegment& T2Predictor::covering(double mjd_day) const {
    for (const auto& seg : segments_) {
        if (mjd_day >= seg.mjd_start && mjd_day < seg.mjd_end)
            return seg;
    }
    throw Error(ErrorCode::OutOfRange,
                "T2PREDICT: MJD " + std::to_string(mjd_day) +
                    " is not covered by any ChebyModel segment");
}

bool T2Predictor::covers(const Mjd& time) const noexcept {
    const double mjd = to_double_days(time);
    for (const auto& seg : segments_) {
        if (mjd >= seg.mjd_start && mjd < seg.mjd_end) return true;
    }
    return false;
}

Phase T2Predictor::phase(const Mjd& time) const {
    const double mjd = to_double_days(time);
    const auto& seg = covering(mjd);

    // Normalised coordinates in [-1, 1].
    const double u_t = -1.0 + 2.0 * (mjd - seg.mjd_start) / (seg.mjd_end - seg.mjd_start);
    // The frequency at which to evaluate: use the midpoint of the segment's range.
    const double freq_mhz = 0.5 * (seg.freq_start_mhz + seg.freq_end_mhz);
    const double u_f =
        -1.0 + 2.0 * (freq_mhz - seg.freq_start_mhz) / (seg.freq_end_mhz - seg.freq_start_mhz);

    // Chebyshev bases.
    std::vector<double> T_t, T_f;
    eval_chebyshev(u_t, seg.ncoeff_time, T_t);
    eval_chebyshev(u_f, seg.ncoeff_freq, T_f);

    // 2D surface: sum c[ifreq*nt + itime] * T_t[itime] * T_f[ifreq].
    double phi = 0.0;
    for (std::size_t ifreq = 0; ifreq < seg.ncoeff_freq; ++ifreq) {
        for (std::size_t itime = 0; itime < seg.ncoeff_time; ++itime) {
            phi += seg.coeffs[ifreq * seg.ncoeff_time + itime] * T_t[itime] * T_f[ifreq];
        }
    }

    // Add the cold-plasma dispersion term: K / freq_mhz^2.
    if (freq_mhz > 0.0) phi += seg.dispersion_constant / (freq_mhz * freq_mhz);

    return Phase(phi);
}

long double T2Predictor::frequency(const Mjd& time) const {
    const double mjd = to_double_days(time);
    const auto& seg = covering(mjd);

    const double u_t = -1.0 + 2.0 * (mjd - seg.mjd_start) / (seg.mjd_end - seg.mjd_start);
    const double freq_mhz = 0.5 * (seg.freq_start_mhz + seg.freq_end_mhz);
    const double u_f =
        -1.0 + 2.0 * (freq_mhz - seg.freq_start_mhz) / (seg.freq_end_mhz - seg.freq_start_mhz);

    std::vector<double> T_t, T_t_deriv, T_f;
    eval_chebyshev(u_t, seg.ncoeff_time, T_t);
    eval_chebyshev_deriv(u_t, T_t, T_t_deriv);
    eval_chebyshev(u_f, seg.ncoeff_freq, T_f);

    // dphi/du_t: sum c[ifreq*nt + itime] * dT_t/du_t[itime] * T_f[ifreq].
    double dphi_du = 0.0;
    for (std::size_t ifreq = 0; ifreq < seg.ncoeff_freq; ++ifreq) {
        for (std::size_t itime = 0; itime < seg.ncoeff_time; ++itime) {
            dphi_du += seg.coeffs[ifreq * seg.ncoeff_time + itime] * T_t_deriv[itime] * T_f[ifreq];
        }
    }

    // Chain rule: du_t/dmjd = 2/(mjd_end - mjd_start).
    const double dphi_dmjd = dphi_du * 2.0 / (seg.mjd_end - seg.mjd_start);
    // Convert from turns/day to Hz.
    return static_cast<long double>(dphi_dmjd / 86400.0);
}

Mjd T2Predictor::iphase(const Phase& p) const {
    // Newton's method from the midpoint of the first segment, stopping within 0.1 ns.
    // If the phase is out of range, return the nearest boundary that still covers it.
    if (segments_.empty())
        throw Error(ErrorCode::OutOfRange, "T2PREDICT: no segments");

    const double mjd_mid =
        0.5 * (segments_.front().mjd_start + segments_.front().mjd_end);
    Mjd guess{static_cast<std::int64_t>(mjd_mid),
              static_cast<std::int32_t>((mjd_mid - static_cast<double>(static_cast<std::int64_t>(mjd_mid))) * 86400.0),
              0.0};
    constexpr double kPrecision = 1e-10;  // 0.1 ns in seconds.

    for (int iter = 0; iter < 20; ++iter) {
        const Phase current = phase(guess);
        const Phase diff = p - current;
        const long double freq = frequency(guess);
        if (std::abs(diff.in_turns()) < kPrecision * static_cast<double>(freq))
            return guess;

        // Advance by diff / freq seconds.
        const double dt = diff.in_turns() / static_cast<double>(freq);
        guess = guess.add_seconds(dt);
    }
    return guess;
}

} // namespace phasotron