// Tests for the T2PREDICT predictor.
//
// Checks: (1) a synthetic ChebyModelSet can be parsed, (2) phase and frequency
// predictions match hand-computed values, (3) covers() and error cases work.

#include "check.hpp"
#include "phasotron/predict/t2predictor.hpp"

#include <cmath>
#include <cstdio>
#include <string>

namespace {

using phasotron::ChebyshevSegment;
using phasotron::Error;
using phasotron::ErrorCode;
using phasotron::Mjd;
using phasotron::Phase;
using phasotron::T2Predictor;

//! The message of the Error thrown by `action`, or empty.
template <typename Action>
std::string thrown(Action action) {
    try { action(); } catch (const Error& e) { return e.what(); }
    return {};
}

} // namespace

int main() {
    // ---- 1. Parse a synthetic T2PREDICT ----
    std::string text =
        "ChebyModelSet 1 segments\n"
        "ChebyModel BEGIN\n"
        "  PSRNAME  J1644-4559\n"
        "  SITENAME parkes\n"
        "  TIME_RANGE  58000.0  58001.0\n"
        "  FREQ_RANGE  100.0  3000.0\n"
        "  DISPERSION_CONSTANT  0.0\n"
        "  NCOEFF_TIME  2\n"
        "  NCOEFF_FREQ  1\n"
        "  COEFFS  0.0\n"
        "  COEFFS  6000.0\n"
        "ChebyModel END\n";

    T2Predictor t2 = T2Predictor::parse(text);
    CHECK(t2.format() == "T2PREDICT");
    CHECK(t2.segments().size() == 1);

    const auto& seg = t2.segments()[0];
    CHECK(seg.pulsar_name == "J1644-4559");
    CHECK(seg.site_name == "parkes");
    CHECK(seg.ncoeff_time == 2);
    CHECK(seg.ncoeff_freq == 1);
    CHECK(seg.coeffs.size() == 2);

    // ---- 2. Phase predictions ----
    // Phase(turns) = 0*T_0(u_t) + 6000*T_1(u_t) = 6000*u_t
    // u_t = -1 + 2*(mjd-58000)
    Mjd t0(58000, 0, 0.0);          // MJD 58000.0 → u_t = -1 → phase = -6000
    Mjd t1(58000, 43200, 0.0);      // MJD 58000.5 → u_t = 0  → phase = 0
    // TIME_RANGE [58000, 58001) is half-open; 58001.0 itself is not covered.
    Mjd t_edge(58000, 86399, 0.0);  // 58000.999988 → just inside [58000, 58001)

    CHECK(t2.covers(t0));
    CHECK(t2.covers(t1));
    CHECK(t2.covers(t_edge));

    Phase p0 = t2.phase(t0);
    // u_t = -1, phase = -6000 turns
    CHECK(std::abs(p0.in_turns() + 6000.0) < 0.01);

    Phase p1 = t2.phase(t1);
    // u_t = 0, phase = 0 turns
    CHECK(std::abs(p1.in_turns()) < 0.01);

    Phase pe = t2.phase(t_edge);
    // u_t ≈ 1, phase ≈ 6000 turns
    CHECK(std::abs(pe.in_turns() - 6000.0) < 0.01);

    // ---- 3. Frequency ----
    // dphi/dmjd = 6000 * 2 = 12000 turns/day
    // f = 12000/86400 = 0.138888... Hz
    // period = 7.2 s
    long double f = t2.frequency(t1);
    CHECK(std::abs(static_cast<double>(f) - 0.1388889) < 0.001);

    // ---- 4. Does not cover outside TIME_RANGE ----
    Mjd too_early(57999, 0, 0.0);
    CHECK(!t2.covers(too_early));

    // ---- 5. Parse error: empty text ----
    {
        const std::string msg = thrown([] { T2Predictor::parse(""); });
        CHECK(!msg.empty());
    }

    // ---- 6. Parse error: no segments ----
    {
        const std::string msg = thrown(
            [] { T2Predictor::parse("ChebyModelSet 0 segments\n"); });
        CHECK(!msg.empty());
    }

    std::printf("t2predict test passed\n");
    return 0;
}