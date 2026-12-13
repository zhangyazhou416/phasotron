#include "phasotron/core/time.hpp"

#include <cmath>
#include <cstdio>

namespace phasotron {

namespace {

constexpr std::int64_t kSecondsPerDay = 86400;
constexpr std::int64_t kDaysToUnixEpoch = 40587;  // MJD of 1970-01-01.

//! The largest multiple of `divisor` that is not greater than `value`.
constexpr std::int64_t floor_div(std::int64_t value, std::int64_t divisor) noexcept {
    const std::int64_t quotient = value / divisor;
    return quotient - (value % divisor < 0 ? 1 : 0);
}

//! The days since 1970-01-01 of a proleptic Gregorian date (Howard Hinnant's algorithm).
constexpr std::int64_t days_from_civil(std::int64_t year, std::int64_t month, std::int64_t day) noexcept {
    const std::int64_t y = year - (month <= 2 ? 1 : 0);
    const std::int64_t era = floor_div(y, 400);
    const std::int64_t yoe = y - era * 400;                                            // [0, 399]
    const std::int64_t doy = (153 * (month + (month > 2 ? -3 : 9)) + 2) / 5 + day - 1; // [0, 365]
    const std::int64_t doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;                    // [0, 146096]
    return era * 146097 + doe - 719468;
}

//! The proleptic Gregorian date of a day count since 1970-01-01 (Howard Hinnant's algorithm).
DateTime civil_from_days(std::int64_t days) noexcept {
    const std::int64_t z = days + 719468;
    const std::int64_t era = floor_div(z, 146097);
    const std::int64_t doe = z - era * 146097;                                          // [0, 146096]
    const std::int64_t yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;     // [0, 399]
    const std::int64_t doy = doe - (365 * yoe + yoe / 4 - yoe / 100);                   // [0, 365]
    const std::int64_t mp = (5 * doy + 2) / 153;                                        // [0, 11]
    DateTime date;
    date.year = static_cast<int>(yoe + era * 400 + (mp < 10 ? 0 : 1));
    date.month = static_cast<int>(mp < 10 ? mp + 3 : mp - 9);
    date.day = static_cast<int>(doy - (153 * mp + 2) / 5 + 1);
    return date;
}

} // namespace

void Mjd::normalize() noexcept {
    // Seconds hidden in the fraction, then days hidden in the seconds.
    const std::int64_t hidden_seconds = static_cast<std::int64_t>(frac);
    frac -= static_cast<double>(hidden_seconds);
    std::int64_t secs = static_cast<std::int64_t>(sec) + hidden_seconds;
    const std::int64_t hidden_days = floor_div(secs, kSecondsPerDay);
    secs -= hidden_days * kSecondsPerDay;
    std::int64_t days = day + hidden_days;

    // The parts share the sign of the epoch; borrow where they do not.
    const double rest = (static_cast<double>(secs) + frac) / static_cast<double>(kSecondsPerDay);
    if (days + rest < 0.0) {
        if (frac > 0.0) {
            frac -= 1.0;
            secs += 1;
        }
        if (secs > 0) {
            days += 1;
            secs -= kSecondsPerDay;
        }
    } else {
        if (frac < 0.0) {
            frac += 1.0;
            secs -= 1;
        }
        if (secs < 0) {
            days -= 1;
            secs += kSecondsPerDay;
        }
    }
    day = days;
    sec = static_cast<std::int32_t>(secs);
}

double Mjd::seconds_since(const Mjd& other) const noexcept {
    return (*this - other).in_seconds();
}

Mjd Mjd::add_seconds(double seconds) const noexcept {
    // The integer part lands in `sec`, so `frac` only ever receives the sub-second remainder.
    const std::int64_t whole = static_cast<std::int64_t>(seconds);
    return Mjd(day, static_cast<std::int32_t>(static_cast<std::int64_t>(sec) + whole),
               frac + (seconds - static_cast<double>(whole)));
}

double Mjd::in_days() const noexcept {
    return static_cast<double>(day) +
           (static_cast<double>(sec) + frac) / static_cast<double>(kSecondsPerDay);
}

double Mjd::in_seconds() const noexcept {
    return (static_cast<double>(day) * static_cast<double>(kSecondsPerDay) +
            static_cast<double>(sec)) +
           frac;
}

double Mjd::in_minutes() const noexcept {
    return static_cast<double>(day) * 1440.0 + (static_cast<double>(sec) + frac) / 60.0;
}

Mjd Mjd::from_days(double days) noexcept {
    const std::int64_t whole_days = static_cast<std::int64_t>(days);
    const double seconds = (days - static_cast<double>(whole_days)) * static_cast<double>(kSecondsPerDay);
    const std::int64_t whole_seconds = static_cast<std::int64_t>(seconds);
    return Mjd(whole_days, static_cast<std::int32_t>(whole_seconds),
               seconds - static_cast<double>(whole_seconds));
}

Mjd Mjd::from_datetime(const DateTime& date) noexcept {
    const double seconds =
        (static_cast<double>(date.hour) * 60.0 + static_cast<double>(date.minute)) * 60.0 + date.second;
    const std::int64_t whole = static_cast<std::int64_t>(seconds);
    return Mjd(days_from_civil(date.year, date.month, date.day) + kDaysToUnixEpoch,
               static_cast<std::int32_t>(whole), seconds - static_cast<double>(whole));
}

DateTime Mjd::to_datetime() const noexcept {
    DateTime date = civil_from_days(day - kDaysToUnixEpoch);
    date.hour = static_cast<int>(sec / 3600);
    date.minute = static_cast<int>((sec % 3600) / 60);
    date.second = static_cast<double>(sec % 60) + frac;
    return date;
}

std::string Mjd::to_string(unsigned digits) const {
    // The fraction of the day is formatted on its own, so the digits do not depend on the size
    // of the day number. More than 17 digits would only print noise.
    const unsigned shown = digits > 17 ? 17 : digits;
    char buffer[40];
    if (day < 0) {
        const long double value = static_cast<long double>(day) + (static_cast<double>(sec) + frac) / kSecondsPerDay;
        std::snprintf(buffer, sizeof(buffer), "%.*Lf", static_cast<int>(shown), value);
        return buffer;
    }
    const double fraction = (static_cast<double>(sec) + frac) / static_cast<double>(kSecondsPerDay);
    std::snprintf(buffer, sizeof(buffer), "%.*f", static_cast<int>(shown), fraction);
    // Rounding may push the printed fraction up to a whole day.
    const bool carried = buffer[0] != '0';
    std::string text = std::to_string(day + (carried ? 1 : 0));
    return shown == 0 ? text : text + (buffer + 1);
}

bool operator==(Mjd a, Mjd b) noexcept {
    return a.day == b.day && a.sec == b.sec && std::fabs(a.frac - b.frac) < kMjdPrecision;
}

bool operator!=(Mjd a, Mjd b) noexcept {
    return !(a == b);
}

bool operator<(Mjd a, Mjd b) noexcept {
    if (a.day != b.day) {
        return a.day < b.day;
    }
    if (a.sec != b.sec) {
        return a.sec < b.sec;
    }
    return a.frac < b.frac - kMjdPrecision;
}

bool operator>(Mjd a, Mjd b) noexcept {
    return b < a;
}

bool operator<=(Mjd a, Mjd b) noexcept {
    return !(b < a);
}

bool operator>=(Mjd a, Mjd b) noexcept {
    return !(a < b);
}

Mjd operator+(Mjd a, Mjd b) noexcept {
    return Mjd(a.day + b.day, static_cast<std::int32_t>(a.sec + b.sec), a.frac + b.frac);
}

Mjd operator-(Mjd a, Mjd b) noexcept {
    return Mjd(a.day - b.day, static_cast<std::int32_t>(a.sec - b.sec), a.frac - b.frac);
}

Mjd operator*(Mjd a, double factor) noexcept {
    // Each part is scaled on its own, and its integer share is split off, so that a large day
    // count never smears the fraction.
    const double days = static_cast<double>(a.day) * factor;
    const double secs = static_cast<double>(a.sec) * factor;
    double frac = a.frac * factor;
    std::int64_t whole = static_cast<std::int64_t>(frac);
    frac -= static_cast<double>(whole);
    const std::int64_t whole_secs = static_cast<std::int64_t>(secs);
    whole += whole_secs;
    frac += secs - static_cast<double>(whole_secs);
    const std::int64_t whole_days = static_cast<std::int64_t>(days);
    const double rest = (days - static_cast<double>(whole_days)) * static_cast<double>(kSecondsPerDay);
    const std::int64_t rest_secs = static_cast<std::int64_t>(rest);
    whole += rest_secs;
    frac += rest - static_cast<double>(rest_secs);
    return Mjd(whole_days, static_cast<std::int32_t>(whole), frac);
}

std::string to_iso_date(const Mjd& epoch) {
    const DateTime date = epoch.to_datetime();
    char buffer[32];
    std::snprintf(buffer, sizeof(buffer), "%04d-%02d-%02dT%02d:%02d:%02d", date.year, date.month, date.day,
                  date.hour, date.minute, static_cast<int>(date.second));
    return buffer;
}

} // namespace phasotron
