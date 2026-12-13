// Tests for the core time and observation model: Mjd arithmetic keeps its precision regardless of
// the day number, Observation derives channel frequencies, and a Signal can tell the time of its
// samples.

#include "check.hpp"

#include "phasotron/core/observation.hpp"
#include "phasotron/core/signal.hpp"

#include <cmath>
#include <string>

namespace {

using phasotron::DateTime;
using phasotron::Mjd;
using phasotron::Observation;
using phasotron::Signal;
using phasotron::SignalType;

//! Same day, same second, fractions equal to within a picosecond: generous next to the rounding
//! of one double operation on a time of a few hundred seconds, strict next to any real clock.
bool same(const Mjd& got, std::int64_t day, std::int32_t sec, double frac) {
    return got.day == day && got.sec == sec && std::fabs(got.frac - frac) < 1e-12;
}

bool same(const DateTime& got, int year, int month, int day, int hour, int minute, double second) {
    return got.year == year && got.month == month && got.day == day && got.hour == hour &&
           got.minute == minute && std::fabs(got.second - second) < 1e-9;
}

void test_normalization() {
    testkit::section("normalization");
    CHECK(same(Mjd(58000, 0, 1.5), 58000, 1, 0.5));
    CHECK(same(Mjd(58000, 86399, 1.5), 58001, 0, 0.5));
    CHECK(same(Mjd(58000, 86400, 0.0), 58001, 0, 0.0));
    CHECK(same(Mjd(58000, 5, -0.3), 58000, 4, 0.7));
    CHECK(same(Mjd(58000, 0, -0.3), 57999, 86399, 0.7));
    CHECK(same(Mjd(58000, 0, 90000.25), 58001, 3600, 0.25));
    // Negative intervals keep one sign across their parts.
    CHECK(same(Mjd(0, 0, -0.3), 0, 0, -0.3));
    CHECK(same(Mjd(0, -30, 0.3), 0, -29, -0.7));
    CHECK(same(Mjd(-1, 86399, 0.7), 0, 0, -0.3));
}

void test_precision() {
    testkit::section("differences keep the precision of the fractions");
    const Mjd a(58000, 50000, 0.123456789012);
    const Mjd b(58000, 50000, 0.123456789011);
    CHECK(std::fabs(a.seconds_since(b) - 1.0e-12) < 1e-16);
    // A single double cannot hold that: at 60000 days its step is about a microsecond.
    CHECK(a.in_seconds() == b.in_seconds());
    CHECK(std::fabs(a.in_seconds() - 5011250000.123456789) < 1e-6);

    testkit::section("offsets only touch the fraction they need to");
    const Mjd t(58000, 0, 0.123456789012345);
    const Mjd later = t.add_seconds(1.0e-6);
    CHECK(same(later, 58000, 0, 0.123457789012345));
    CHECK(same(t.add_seconds(-0.123456789012345), 58000, 0, 0.0));
    CHECK(same(t.add_seconds(-0.5), 57999, 86399, 0.623456789012345));
    CHECK(same(t.add_seconds(86400.25), 58001, 0, 0.373456789012345));
    CHECK(same(t.add_seconds(59.876543210987655), 58000, 60, 0.0));
    CHECK(same(t.add_seconds(0.0), 58000, 0, 0.123456789012345));
    // Ten million samples into a 12500 Hz stream: no digit of the sub-microsecond part is lost.
    const Mjd s = Mjd(58000, 0, 0.0).add_seconds(10000000.5 / 12500.0);
    CHECK(same(s, 58000, 800, 4.0e-5));
    CHECK(std::fabs(s.seconds_since(Mjd(58000, 800, 0.0)) - 4.0e-5) < 1e-13);
}

void test_comparison() {
    testkit::section("comparison");
    const Mjd a(58000, 10, 0.5);
    CHECK(a == Mjd(58000, 10, 0.5 + 1.0e-13));
    CHECK(a != Mjd(58000, 10, 0.5 + 1.0e-9));
    CHECK(a <= a && a >= a && !(a < a) && !(a > a));
    CHECK(Mjd(58000, 9, 0.9999999) < a);
    CHECK(Mjd(58000, 11, 0.0) > a);
    CHECK(Mjd(57999, 86399, 0.99999999) < a);
    CHECK(Mjd(58000, 10, 0.5) == Mjd(58000, 10, 0.5));
    // The tolerance only applies to the fraction: a second apart is a second apart.
    CHECK(Mjd(58000, 10, 0.999999999999) < Mjd(58000, 11, 0.0));
}

void test_arithmetic() {
    testkit::section("sum, difference, scaling");
    CHECK(same(Mjd(58000, 10, 0.5) - Mjd(57999, 86395, 0.7), 0, 14, 0.8));
    CHECK(same(Mjd(57999, 86395, 0.7) - Mjd(58000, 10, 0.5), 0, -14, -0.8));
    CHECK(same(Mjd(58000, 10, 0.5) + Mjd(0, 0, -10.5), 58000, 0, 0.0));
    CHECK(same((Mjd(58000, 10, 0.5) + Mjd(58000, 11, 0.5)) * 0.5, 58000, 11, 0.0));
    CHECK(same(Mjd(58000, 1, 0.5) * 0.5, 29000, 0, 0.75));
    CHECK(same(Mjd(58000, 0, 0.25) * 2.0, 116000, 0, 0.5));
    CHECK(same(Mjd(58000, 43200, 0.0) * 2.0, 116001, 0, 0.0));
    // The midpoint of an integration that starts and ends on odd fractions stays exact.
    const Mjd start(58000, 0, 0.123456789012345);
    const Mjd end = start.add_seconds(9.999999999999998);
    const Mjd mid = (start + end) * 0.5;
    CHECK(std::fabs(mid.seconds_since(start) - 4.999999999999999) < 1e-12);
}

void test_conversion() {
    testkit::section("days, text and calendar");
    CHECK(Mjd::from_days(58000.5) == Mjd(58000, 43200, 0.0));
    CHECK(same(Mjd::from_days(58000.0), 58000, 0, 0.0));
    CHECK(std::fabs(Mjd::from_days(0.5).in_days() - 0.5) < 1e-15);

    testkit::section("epochs as written");
    CHECK(Mjd::parse("58000") == Mjd(58000, 0, 0.0));
    CHECK(same(Mjd::parse("58000.125"), 58000, 10800, 0.0));
    CHECK(same(Mjd::parse("58000.00001"), 58000, 0, 0.864));
    CHECK(same(Mjd::parse("58000.999999"), 58000, 86399, 0.9136));
    // The first eight digits of the fraction and the next ten are scaled to seconds apart.
    CHECK(same(Mjd::parse("58000.12345678901234567"), 58000, 10666, 0.666570666665888));
    CHECK(same(Mjd::parse("-1.5"), -1, -43200, 0.0));
    // A double number of days places this 123.456789 microseconds only to within a few hundred ns.
    CHECK(same(Mjd::parse("58000.000000001428898021"), 58000, 0, 1.23456789e-4));
    CHECK(std::fabs(Mjd::from_days(58000.000000001428898021).seconds_since(Mjd(58000, 0, 1.23456789e-4))) > 1e-8);
    // What to_string writes reads back the same, to within the ten picoseconds of its digits.
    for (const Mjd& epoch : {Mjd(58000, 54321, 0.123456789012), Mjd(60001, 86399, 0.999999999999),
                             Mjd(0, 0, 1.0e-9), Mjd(2451545, 0, 0.5)}) {
        CHECK(std::fabs(Mjd::parse(epoch.to_string(17)).seconds_since(epoch)) < 1e-11);
    }
    for (const char* bad : {"", "abc", "58000.", "58000.1a", "58000.1.5", "58000 5", "58000,5",
                            "99999999999999999999"}) {
        bool refused = false;
        try {
            static_cast<void>(Mjd::parse(bad));
        } catch (const phasotron::Error& error) {
            refused = error.code() == phasotron::ErrorCode::InvalidArgument;
        }
        CHECK(refused);
    }
    CHECK(Mjd(58000, 0, 0.0).to_string(9) == "58000.000000000");
    CHECK(Mjd(58000, 43200, 0.0).to_string(3) == "58000.500");
    CHECK(Mjd(58000, 54321, 0.123456789).to_string(9) == "58000.628716707");
    CHECK(Mjd(58000, 0, 0.0).to_string(0) == "58000");
    CHECK(Mjd(58000, 86399, 0.9999999999999999).to_string(9) == "58001.000000000");

    CHECK(same(Mjd(0, 0, 0.0).to_datetime(), 1858, 11, 17, 0, 0, 0.0));
    CHECK(same(Mjd(40587, 0, 0.5).to_datetime(), 1970, 1, 1, 0, 0, 0.5));
    CHECK(same(Mjd(58000, 45296, 0.25).to_datetime(), 2017, 9, 4, 12, 34, 56.25));
    CHECK(same(Mjd(57754, 0, 0.0).to_datetime(), 2017, 1, 1, 0, 0, 0.0));
    CHECK(same(Mjd(57892, 86399, 0.999).to_datetime(), 2017, 5, 19, 23, 59, 59.999));
    CHECK(phasotron::to_iso_date(Mjd(58000, 45296, 0.999)) == "2017-09-04T12:34:56");
}

void test_observation() {
    testkit::section("channel frequencies");
    Observation even;
    even.centre_frequency_mhz = 432.015;
    even.bandwidth_mhz = -3.968;
    CHECK(std::fabs(even.frequency_mhz(0, 64) - 433.968) < 1e-9);
    CHECK(std::fabs(even.frequency_mhz(63, 64) - 430.062) < 1e-9);
    CHECK(std::fabs(even.frequency_mhz(31, 64) - 432.046) < 1e-9);

    Observation listed;
    listed.frequencies_mhz = {100.0, 200.0, 300.0};
    CHECK(listed.frequency_mhz(2, 3) == 300.0);

    CHECK(phasotron::is_detected(phasotron::SignalState::Intensity));
    CHECK(phasotron::is_detected(phasotron::SignalState::PPQQ));
    CHECK(!phasotron::is_detected(phasotron::SignalState::Nyquist));
    CHECK(!phasotron::is_detected(phasotron::SignalState::Analytic));
    CHECK(phasotron::to_string(phasotron::SignalState::Coherence) == "Coherence");
    CHECK(phasotron::to_string(phasotron::Basis::Circular) == "Circular");
}

void test_signal_time() {
    testkit::section("a signal tells the time of its samples");
    Observation observation;
    observation.rate_hz = 12500.0;
    observation.start_time = Mjd(58000, 0, 0.0);
    Signal signal;
    signal.type = SignalType{};
    signal.observation = &observation;
    signal.window = phasotron::Window{65536, 131072};
    signal.epoch = observation.start_time.add_seconds(65536.0 / observation.rate_hz);
    CHECK(signal.sample_rate_hz() == 12500.0);
    CHECK(same(signal.time_of(0), 58000, 5, 0.24288));
    CHECK(same(signal.time_of(static_cast<std::int64_t>(signal.window.size())), 58000, 10, 0.48576));
    // A signal running at a third of the source rate.
    signal.type.rate = phasotron::Rational{1, 3};
    CHECK(std::fabs(signal.sample_rate_hz() - 12500.0 / 3.0) < 1e-9);
}

} // namespace

int main() {
    test_normalization();
    test_precision();
    test_comparison();
    test_arithmetic();
    test_conversion();
    test_observation();
    test_signal_time();
    return testkit::report("time_model");
}
