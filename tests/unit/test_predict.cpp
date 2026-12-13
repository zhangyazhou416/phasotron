// Tests for the phase prediction layer: Phase arithmetic, TEMPO polyco files, and the phase
// model a fold is driven by.
//
// The polyco text below describes a 10 Hz pulsar slowing down at -1e-10 Hz/s, in the layout
// TEMPO writes. Expected phases are worked out from that description with plain arithmetic,
// independently of the polynomial evaluation under test.

#include "check.hpp"

#include "phasotron/core/error.hpp"
#include "phasotron/predict/phase.hpp"
#include "phasotron/predict/phase_model.hpp"
#include "phasotron/predict/polyco.hpp"

#include <cmath>
#include <cstdint>
#include <functional>
#include <memory>
#include <string>

namespace {

using phasotron::Error;
using phasotron::ErrorCode;
using phasotron::Mjd;
using phasotron::Phase;
using phasotron::PhaseModel;
using phasotron::Polyco;
using phasotron::PolynomialSet;

//! Two sets three hours apart for J1234+1234; the second starts where the first phase left off.
//! The phase is that of a 10 Hz pulsar slowing down at -1e-10 Hz/s, so the spin-down is the
//! quadratic coefficient, -1/2 * 1e-10 * 3600.
const char* kPolycoText =
    "J1234+1234 13-12-26 12345 58000.00000000000 2.0000 -0.100 -4.500\n"
    "  28277258113.118664   10.000000000000   7  180   15  1400.000 0.0000  0.0000\n"
    " -0.10129080938447999D-04  0.10000000000000000D-15 -0.18000000000000000D-06\n"
    "  0.25000000000000000D-21  0.00000000000000000D+00  0.00000000000000000D+00\n"
    "  0.00000000000000000D+00  0.00000000000000000D+00  0.00000000000000000D+00\n"
    "  0.00000000000000000D+00  0.00000000000000000D+00  0.00000000000000000D+00\n"
    "  0.00000000000000000D+00  0.00000000000000000D+00  0.00000000000000000D+00\n"
    "J1234+1234 13-12-26 15345 58000.12500000000 2.0000 -0.100 -4.500\n"
    "  28277368913.112832   10.000000000000   7  180   15  1400.000 0.0000  0.0000\n"
    " -0.10129080938447999D-04  0.10000000000000000D-15 -0.18000000000000000D-06\n"
    "  0.25000000000000000D-21  0.00000000000000000D+00  0.00000000000000000D+00\n"
    "  0.00000000000000000D+00  0.00000000000000000D+00  0.00000000000000000D+00\n"
    "  0.00000000000000000D+00  0.00000000000000000D+00  0.00000000000000000D+00\n"
    "  0.00000000000000000D+00  0.00000000000000000D+00  0.00000000000000000D+00";

//! The description the coefficients were made from.
constexpr double kFrequencyHz = 10.0;
constexpr double kFrequencyDerivative = -1.0e-10;
constexpr double kReferenceFraction = 0.118664;
constexpr double kConstantTerm = -0.10129080938447999e-04;

//! Fractional phase of the first set `seconds` after its reference epoch, from the description.
double described_fraction(double seconds) {
    // Phase = integral of the frequency: f0 * t + 1/2 * fdot * t^2, plus the fitted constant.
    const double turns = kReferenceFraction + kConstantTerm + kFrequencyHz * seconds +
                         0.5 * kFrequencyDerivative * seconds * seconds;
    return turns - std::floor(turns);
}

bool near(double got, double want, double tolerance) {
    return std::fabs(got - want) <= tolerance;
}

std::string thrown(const std::function<void()>& action, ErrorCode* code = nullptr) {
    try {
        action();
    } catch (const Error& error) {
        if (code != nullptr) {
            *code = error.code();
        }
        return error.what();
    }
    return "";
}

void test_phase() {
    testkit::section("phase");
    CHECK(Phase(5.25).turns == 5);
    CHECK(Phase(5.25).frac == 0.25);
    CHECK(Phase(-5.25).turns == -5);
    CHECK(Phase(-5.25).frac == -0.25);
    // A fraction outside [0, 1) is carried into the whole turns.
    CHECK(Phase(5, 1.75).in_turns() == 6.75);
    CHECK(Phase(5, -0.25).in_turns() == 4.75);
    CHECK(Phase(5, -0.25).turns == 4);
    CHECK(Phase(5, -0.25).frac == 0.75);
    CHECK(Phase(-5, 0.25).in_turns() == -4.75);
    // Tiny excursions below zero are tolerated rather than borrowed from the whole turns.
    CHECK(Phase(5, -1.0e-12).turns == 5);
    CHECK(Phase(5, -1.0e-12).frac < 0.0);
    CHECK(Phase(5, -1.0e-12) != Phase(5, 0.0));
    CHECK(Phase(5, -1.0e-16) == Phase(5, 0.0));

    CHECK((Phase(5, 0.75) + Phase(2, 0.5)).in_turns() == 8.25);
    CHECK((Phase(5, 0.25) - Phase(2, 0.5)).in_turns() == 2.75);
    CHECK((-Phase(5, 0.25)).in_turns() == -5.25);
    CHECK((Phase(5, 0.25) + 2.5).in_turns() == 7.75);
    CHECK((Phase(5, 0.25) - 0.5).in_turns() == 4.75);
    CHECK(Phase(5, 0.25).floor().in_turns() == 5.0);
    CHECK(Phase(-5, 0.25).floor().in_turns() == -5.0);
    CHECK(Phase(5, 0.25).rint().in_turns() == 5.0);
    CHECK(Phase(5, 0.75).rint().in_turns() == 6.0);
    CHECK(Phase(1, 0.5) < Phase(2, 0.5));
    CHECK(Phase(2, 0.25) < Phase(2, 0.5));
    CHECK(!(Phase(2, 0.5) < Phase(2, 0.5)));

    // The fraction keeps its digits however many turns have gone by.
    Phase large(28277258113LL, 0.123456789012345);
    large += Phase(0, 1.0e-7);
    CHECK(large.turns == 28277258113LL);
    CHECK(near(large.frac, 0.123456889012345, 1e-15));

    // A phase of many turns at a known frequency is an interval of the matching length.
    const Mjd interval = phasotron::to_interval(Phase(28277258113LL, 0.5), 10.0L);
    CHECK(interval.day == 32728);
    CHECK(interval.sec == 26611);
    CHECK(near(interval.frac, 0.35, 1e-6));
    CHECK(near(interval.in_seconds(), 28277258113.5 / 10.0, 1e-3));
    const Mjd brief = phasotron::to_interval(Phase(0, 0.25), 10.0L);
    CHECK(brief.day == 0 && brief.sec == 0 && near(brief.frac, 0.025, 1e-12));
}

void test_parse() {
    testkit::section("polyco file");
    const Polyco polyco = Polyco::parse(kPolycoText);
    CHECK(polyco.sets().size() == 2);
    CHECK(polyco.format() == "polyco");
    CHECK(polyco.text() == kPolycoText);

    const PolynomialSet& first = polyco.sets()[0];
    CHECK(first.pulsar == "J1234+1234");
    CHECK(first.date == "13-12-26");
    CHECK(first.utc == "12345");
    CHECK(first.reference_time == Mjd(58000, 0, 0.0));
    CHECK(first.reference_phase.turns == 28277258113LL);
    CHECK(first.reference_phase.frac == kReferenceFraction);
    CHECK(first.reference_frequency_hz == kFrequencyHz);
    CHECK(first.span_minutes == 180.0);
    CHECK(first.frequency_mhz == 1400.0);
    CHECK(first.telescope == '7');
    CHECK(near(first.dispersion_measure, 2.0, 1e-6));
    CHECK(near(first.doppler_shift, -0.1, 1e-12));
    CHECK(near(first.log_rms_residual, -4.5, 1e-12));
    CHECK(!first.binary);
    CHECK(first.coefficients.size() == 15);
    CHECK(first.coefficients[0] == kConstantTerm);
    CHECK(first.coefficients[1] == 1.0e-16);
    CHECK(first.coefficients[2] == -1.8e-7);
    CHECK(first.coefficients[3] == 2.5e-22);
    CHECK(first.coefficients[14] == 0.0);

    const PolynomialSet& second = polyco.sets()[1];
    CHECK(second.reference_time == Mjd(58000, 10800, 0.0));
    CHECK(second.reference_phase.turns == 28277368913LL);
    CHECK(near(second.reference_phase.frac, 0.112832, 1e-15));

    testkit::section("malformed files name the set and the line");
    ErrorCode code = ErrorCode::InvalidArgument;
    std::string message = thrown([] { static_cast<void>(Polyco::parse("")); }, &code);
    CHECK(code == ErrorCode::InvalidArgument);
    CHECK(message.find("no polynomial sets") != std::string::npos);

    code = ErrorCode::InvalidArgument;
    message = thrown([] { static_cast<void>(Polyco::parse("J1234+1234 13-12-26 12345 58000.0 2.0\n")); }, &code);
    CHECK(message.find("set 0: header is incomplete") != std::string::npos);

    code = ErrorCode::InvalidArgument;
    message = thrown([] { static_cast<void>(Polyco::parse("J1234+1234 13-12-26 12345 fifty 2.0\n"
                                                          "  1.0 10.0 7 180 2 1400.0\n 1.0 2.0\n")); },
                        &code);
    CHECK(message.find("set 0: reference MJD is not a number") != std::string::npos);

    code = ErrorCode::InvalidArgument;
    message = thrown([] { static_cast<void>(Polyco::parse("J1234+1234 13-12-26 12345 58000.0 2.0\n"
                                                          "  1.0 10.0 7 180 3 1400.0\n 1.0 2.0\n")); },
                        &code);
    CHECK(message.find("expected 3 coefficients") != std::string::npos);

    code = ErrorCode::FileNotFound;
    message = thrown([] { static_cast<void>(Polyco::load("/nonexistent/polyco.dat")); }, &code);
    CHECK(code == ErrorCode::FileNotFound);
    CHECK(message.find("/nonexistent/polyco.dat") != std::string::npos);

    // A shorter name leaves blanks in the ten columns it owns, and CRLF line ends are fine.
    const Polyco short_name = Polyco::parse(
        "J0437-47  13-12-26 12345 58000.0 2.0\r\n"
        "  1.0 10.0 7 180 1 1400.0\r\n"
        " 0.0\r\n");
    CHECK(short_name.sets().size() == 1);
    CHECK(short_name.sets()[0].pulsar == "J0437-47");
    CHECK(short_name.sets()[0].coefficients.size() == 1);
}

void test_evaluation() {
    testkit::section("phase and frequency follow the polynomial");
    const Polyco polyco = Polyco::parse(kPolycoText);
    const Mjd reference = polyco.sets()[0].reference_time;
    for (const double seconds : {0.0, 30.0, 3600.0, -5400.0, 5000.5}) {
        const Mjd time = reference.add_seconds(seconds);
        const Phase phase = polyco.phase(time);
        CHECK(phase.turns == 28277258113LL + static_cast<std::int64_t>(std::floor(10.0 * seconds + kReferenceFraction)));
        CHECK(near(phase.frac, described_fraction(seconds), 1e-9));
        const double frequency = static_cast<double>(polyco.frequency(time));
        CHECK(near(frequency, kFrequencyHz + kFrequencyDerivative * seconds, 1e-15));
    }
    // The second set carries the phase on from where the first one ended: just before the
    // handover the first set answers, just after it the second, and they agree.
    const Mjd handover = reference.add_seconds(10800.0);
    const Phase before = polyco.phase(reference.add_seconds(10799.0));
    const Phase after = polyco.phase(reference.add_seconds(10801.0));
    // Both neighbours of the handover lie nearest to the second set, so the phase is one
    // polynomial there and the two seconds apart are exactly twenty turns.
    CHECK(near((after - before).in_turns(), 20.0, 1e-9));
    CHECK(polyco.phase(handover).turns == 28277368913LL);
    CHECK(near(polyco.phase(handover).frac, described_fraction(10800.0), 1e-9));

    testkit::section("the nearest set is used, within its span and ten percent beyond");
    CHECK(polyco.covers(reference.add_seconds(80.0 * 60.0)));
    CHECK(polyco.covers(reference.add_seconds(98.9 * 60.0)));
    CHECK(polyco.covers(reference.add_seconds(99.1 * 60.0)));
    CHECK(polyco.covering(reference.add_seconds(99.1 * 60.0)).reference_time ==
          polyco.sets()[1].reference_time);
    CHECK(!polyco.covers(reference.add_seconds(-99.1 * 60.0)));
    CHECK(polyco.covers(Mjd(57999, 0, 0.0)) == false);
    ErrorCode code = ErrorCode::InvalidArgument;
    const std::string message =
        thrown([&] { static_cast<void>(polyco.phase(reference.add_seconds(-120.0 * 60.0))); }, &code);
    CHECK(code == ErrorCode::OutOfRange);
    CHECK(message.find("no set covers MJD 57999.9166666666667") != std::string::npos);
    CHECK(message.find("spans MJD 57999.93125") != std::string::npos);
    CHECK(message.find("to 58000.06875") != std::string::npos);
    code = ErrorCode::InvalidArgument;
    CHECK(!thrown([&] { static_cast<void>(polyco.frequency(Mjd(59000, 0, 0.0))); }, &code).empty());
    CHECK(code == ErrorCode::OutOfRange);

    testkit::section("every phase has its time");
    for (const double seconds : {0.0, 0.0371, 30.0, 1234.5678, 5400.0}) {
        const Mjd time = reference.add_seconds(seconds);
        const Mjd back = polyco.iphase(polyco.phase(time));
        CHECK(near(back.seconds_since(time), 0.0, 1e-9));
    }
    const Mjd whole = polyco.iphase(Phase(28277258114LL, 0.0));
    CHECK(near(whole.seconds_since(reference), (1.0 - kReferenceFraction - kConstantTerm) / kFrequencyHz, 1e-9));
}

void test_fixed_period_model() {
    testkit::section("phase model: constant period");
    const Mjd epoch(58000, 0, 0.0);
    const PhaseModel model = PhaseModel::fixed_period(0.1, epoch);
    CHECK(!model.has_predictor());
    CHECK(model.valid());
    CHECK(model.fixed_period() == 0.1);
    CHECK(model.reference_phase() == 0.0);
    CHECK(model.phi(epoch) == 0.0);
    CHECK(near(model.phi(epoch.add_seconds(0.025)), 0.25, 1e-12));
    CHECK(near(model.phi(epoch.add_seconds(0.225)), 0.25, 1e-12));
    CHECK(model.period(epoch.add_seconds(1.0e6)) == 0.1);
    // Phase is not reduced to [0, 1): the fold wraps each sample as it goes.
    CHECK(near(model.phi(epoch.add_seconds(-0.025)), -0.25, 1e-12));

    // The reference phase moves bin zero, and is itself kept in [0, 1).
    const PhaseModel shifted = PhaseModel::fixed_period(0.1, epoch, 1.1);
    CHECK(near(shifted.reference_phase(), 0.1, 1e-15));
    CHECK(near(shifted.phi(epoch.add_seconds(0.125)), 0.15, 1e-12));

    // Without an epoch the period is counted from MJD 0, as dspsr does with -c alone. The period
    // is the double nearest to 0.1, longer by 5.6e-17, so by MJD 58000 bin zero has drifted
    // 2.8e-7 s later: the middle of an integration at 5.0 s falls that much short of a whole
    // number of turns and is stamped one period earlier. dspsr writes the same 4.900000278 s.
    const PhaseModel from_zero = PhaseModel::fixed_period(0.1);
    const Mjd mid(58000, 0, 5.0);
    const Mjd aligned = from_zero.align_to_bin_zero(mid);
    CHECK(aligned <= mid);
    CHECK(near(aligned.seconds_since(Mjd(58000, 0, 0.0)), 4.900000278177481, 1e-12));
    const double aligned_phi = from_zero.phi(aligned);
    CHECK(near(aligned_phi - std::round(aligned_phi), 0.0, 1e-12));

    // With an epoch the middle of an integration rounds down to a start of bin zero exactly.
    const Mjd exact = model.align_to_bin_zero(epoch.add_seconds(5.225));
    CHECK(exact.seconds_since(epoch) == 0.1 * 52);
    // With bin zero at phase 0.1, the starts of bin zero are at 5.01, 5.11, ... s: the last
    // before 5.225 s is 5.21 s, and the phase there is a whole number.
    const PhaseModel tenth = PhaseModel::fixed_period(0.1, epoch, 0.1);
    const Mjd tenth_aligned = tenth.align_to_bin_zero(epoch.add_seconds(5.225));
    CHECK(tenth_aligned <= epoch.add_seconds(5.225));
    CHECK(near(tenth_aligned.seconds_since(epoch), 5.21, 1e-12));
    const double tenth_phi = tenth.phi(tenth_aligned);
    CHECK(near(tenth_phi - std::round(tenth_phi), 0.0, 1e-12));

    // A time that all but lies on the next start of bin zero is stamped at it, not a period
    // earlier: 5.0 s comes 2.8e-16 of a turn short of fifty periods of the double nearest to 0.1,
    // and half a nanosecond before it is still within the nanosecond that is let pass. Two
    // nanoseconds short of it is a time in the period before, as 4.900000278 s is from MJD 0.
    CHECK(model.align_to_bin_zero(epoch.add_seconds(5.0)) == epoch.add_seconds(5.0));
    CHECK(model.align_to_bin_zero(epoch.add_seconds(5.0 - 5.0e-10)) == epoch.add_seconds(5.0));
    const Mjd short_of_it = model.align_to_bin_zero(epoch.add_seconds(5.0 - 2.0e-9));
    CHECK(short_of_it < epoch.add_seconds(5.0));
    CHECK(near(short_of_it.seconds_since(epoch), 4.9, 1e-12));

    CHECK(!PhaseModel().valid());
}

void test_far_epoch_precision() {
    testkit::section("phase model: precision of an epoch as far off as MJD 0");
    // The phase of MJD 58000 plus so many seconds under a period of 1.4 ms counted from MJD 0,
    // worked out in exact arithmetic.
    const PhaseModel model = PhaseModel::fixed_period(0.0014);
    CHECK(near(model.phi(Mjd(58000, 12345, 0.678901234)), 0.643774940385286, 1e-12));
    CHECK(near(model.phi(Mjd(58000, 86399, 0.9999995)), 0.285393512351323, 1e-12));
    // The time as a single double of seconds since MJD 0, the way dspsr takes it, is off by
    // 3e-4 of a turn here: a third of a bin in 1024.
    const double single = std::fmod(Mjd(58000, 12345, 0.678901234).in_seconds(), 0.0014) / 0.0014;
    CHECK(std::fabs(single - 0.643774940385286) > 1e-4);
    const Mjd aligned = model.align_to_bin_zero(Mjd(58000, 12345, 0.678901234));
    const double aligned_phi = model.phi(aligned);
    CHECK(near(aligned_phi - std::round(aligned_phi), 0.0, 1e-12));

    // A period that is an exact binary fraction makes the right answer plain: MJD 58000 is a
    // whole number of 1/1024 s, so the phase is the fraction of a second times 1024, and the
    // start of bin zero is that fraction rounded down to a multiple of 1/1024 s.
    const PhaseModel binary = PhaseModel::fixed_period(1.0 / 1024);
    const Mjd time(58000, 12345, 0.678901234);
    CHECK(binary.phi(time) == std::fmod(0.678901234 * 1024.0, 1.0));
    CHECK(binary.align_to_bin_zero(time) == Mjd(58000, 12345, 0.6787109375));
    CHECK(binary.phi(Mjd(58000, 0, 0.0)) == 0.0);
}

void test_predictor_model() {
    testkit::section("phase model: predictor");
    auto polyco = std::make_shared<const Polyco>(Polyco::parse(kPolycoText));
    const Mjd reference = polyco->sets()[0].reference_time;
    const PhaseModel model = PhaseModel::from_predictor(polyco, 0.1);
    CHECK(model.has_predictor());
    CHECK(model.valid());
    CHECK(model.fixed_period() == 0.0);
    CHECK(model.predictor() == polyco);
    for (const double seconds : {0.0, 30.0, 3600.0}) {
        const Mjd time = reference.add_seconds(seconds);
        CHECK(near(model.phi(time), described_fraction(seconds) - 0.1, 1e-9));
        CHECK(near(model.period(time), 1.0 / (kFrequencyHz + kFrequencyDerivative * seconds), 1e-16));
        // Aligned times are starts of bin zero: the phase there is a whole number plus 0.1.
        const Mjd aligned = model.align_to_bin_zero(time);
        CHECK(aligned <= time);
        CHECK(time.seconds_since(aligned) < 0.1);
        const double aligned_phi = model.phi(aligned);
        CHECK(near(aligned_phi - std::round(aligned_phi), 0.0, 1e-9));
    }
    // Also before its phase has come round to the reference phase again: 0.05 turns into a turn,
    // with bin zero starting at 0.1 turns, belongs to the period that began the turn before.
    const Phase here = polyco->phase(reference);
    const Mjd early = polyco->iphase(Phase(here.turns, 0.05));
    const Mjd before = model.align_to_bin_zero(early);
    CHECK(before <= early);
    CHECK(near(early.seconds_since(before), 0.95 / kFrequencyHz, 1e-9));
    // Outside the spans the model refuses, like the predictor it wraps.
    ErrorCode code = ErrorCode::InvalidArgument;
    CHECK(!thrown([&] { static_cast<void>(model.phi(Mjd(59000, 0, 0.0))); }, &code).empty());
    CHECK(code == ErrorCode::OutOfRange);
}

} // namespace

int main() {
    test_phase();
    test_parse();
    test_evaluation();
    test_fixed_period_model();
    test_far_epoch_precision();
    test_predictor_model();
    return testkit::report("predict");
}
