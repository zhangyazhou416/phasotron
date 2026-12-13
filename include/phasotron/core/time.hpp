#pragma once

#include <cstdint>
#include <string>

namespace phasotron {

//! A calendar date and time of day in UTC.
struct DateTime {
    int year = 1970;
    int month = 1;    // 1..12
    int day = 1;      // 1..31
    int hour = 0;     // 0..23
    int minute = 0;   // 0..59
    double second = 0.0;
};

//! An epoch held as integer day, integer second and fractional second.
//!
//! Differences and offsets are computed on the three parts, so no time loses precision to the
//! size of its day number: `frac` alone carries the sub-microsecond digits of a 60000-day epoch.
//! Never convert an epoch to a single double to locate an event in time.
//!
//! A normalized epoch that is not negative has 0 <= sec < 86400 and 0 <= frac < 1; a negative one
//! has -86400 < sec <= 0 and -1 < frac <= 0, so that the parts always share one sign.
struct Mjd {
    std::int64_t day = 0;
    std::int32_t sec = 0;
    double frac = 0.0;

    Mjd() = default;

    //! The epoch built from parts that may lie outside their ranges; it is normalized.
    Mjd(std::int64_t days, std::int32_t seconds, double fraction) noexcept
        : day(days), sec(seconds), frac(fraction) {
        normalize();
    }

    //! Fold seconds hidden in `frac` and days hidden in `sec` into their own parts.
    void normalize() noexcept;

    //! Seconds from `other` to this epoch. Exact to the precision of the two fractions.
    double seconds_since(const Mjd& other) const noexcept;

    //! The epoch this many seconds later, or earlier for a negative offset.
    Mjd add_seconds(double seconds) const noexcept;

    //! Whole and fractional days, seconds or minutes since MJD 0. For display and coarse
    //! arithmetic only: at 60000 days a double carries only about ten digits of a second.
    double in_days() const noexcept;
    double in_seconds() const noexcept;
    double in_minutes() const noexcept;

    static Mjd from_days(double days) noexcept;

    //! The epoch as written, a number of days such as "58000.123456789012": the whole days, then
    //! the digits after the point as a fraction of a day, good to a picosecond where a double
    //! number of days is good to about a microsecond at 60000 days. Throws InvalidArgument for
    //! anything else.
    static Mjd parse(const std::string& text);

    //! The epoch of a calendar date and time of day.
    static Mjd from_datetime(const DateTime& date) noexcept;

    //! The calendar date and time of day, truncated to whole seconds in `day` and `hour`.
    DateTime to_datetime() const noexcept;

    //! For example "58000.123456789012345" with `digits` fractional digits of the day.
    std::string to_string(unsigned digits = 13) const;
};

//! Two epochs are equal when they fall within this many seconds of each other.
inline constexpr double kMjdPrecision = 2.0e-12;

bool operator==(Mjd a, Mjd b) noexcept;
bool operator!=(Mjd a, Mjd b) noexcept;
bool operator<(Mjd a, Mjd b) noexcept;
bool operator>(Mjd a, Mjd b) noexcept;
bool operator<=(Mjd a, Mjd b) noexcept;
bool operator>=(Mjd a, Mjd b) noexcept;

//! Component-wise sum and difference of two epochs, normalized.
Mjd operator+(Mjd a, Mjd b) noexcept;
Mjd operator-(Mjd a, Mjd b) noexcept;

//! The epoch scaled by `factor`, as a time interval measured from MJD 0.
Mjd operator*(Mjd a, double factor) noexcept;

//! "YYYY-MM-DDThh:mm:ss", the FITS way of writing the whole-second part of an epoch.
std::string to_iso_date(const Mjd& epoch);

} // namespace phasotron
