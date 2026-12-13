#pragma once

#include "phasotron/core/time.hpp"

#include <cmath>
#include <cstdint>

namespace phasotron {

//! Pulse phase in turns, held as whole turns and a fraction.
//!
//! Keeping the two apart lets the fraction keep all its digits after any number of turns, which
//! a single double could not: at 10^11 turns its step is already 1.5e-5 turns.
struct Phase {
    //! A fraction further than this from the range [0, 1) is carried over by one turn.
    static constexpr double kCarryThreshold = 1.0e-9;
    //! Two phases closer than this count as equal.
    static constexpr double kPrecision = 2.0e-15;

    std::int64_t turns = 0;
    double frac = 0.0;

    Phase() = default;

    //! A number of turns, split into its whole and fractional parts.
    explicit Phase(double in_turns) noexcept
        : turns(static_cast<std::int64_t>(in_turns)),
          frac(in_turns - static_cast<double>(static_cast<std::int64_t>(in_turns))) {
        settle();
    }

    //! Whole and fractional turns; a fraction outside [0, 1) is carried into `turns`.
    Phase(std::int64_t whole_turns, double fraction) noexcept
        : turns(whole_turns + static_cast<std::int64_t>(fraction)),
          frac(fraction - static_cast<double>(static_cast<std::int64_t>(fraction))) {
        settle();
    }

    //! Carry a fraction that ended up on the far side of zero by one turn.
    void settle() noexcept {
        if (turns > 0 && frac < -kCarryThreshold) {
            frac += 1.0;
            --turns;
        }
        if (turns < 0 && frac > kCarryThreshold) {
            frac -= 1.0;
            ++turns;
        }
    }

    double in_turns() const noexcept { return static_cast<double>(turns) + frac; }

    //! This phase with its fraction dropped.
    Phase floor() const noexcept {
        return Phase(turns + static_cast<std::int64_t>(std::floor(frac)), 0.0);
    }

    //! This phase rounded to the nearest whole turn.
    Phase rint() const noexcept {
        return Phase(turns + static_cast<std::int64_t>(std::rint(frac)), 0.0);
    }

    Phase& operator+=(Phase other) noexcept {
        return *this = Phase(turns + other.turns, frac + other.frac);
    }

    Phase& operator-=(Phase other) noexcept {
        return *this = Phase(turns - other.turns, frac - other.frac);
    }

    //! Whole turns and a fraction are added separately, so a large phase never smears the fraction.
    Phase& operator+=(double in_turns) noexcept {
        const std::int64_t whole = static_cast<std::int64_t>(in_turns);
        return *this = Phase(turns + whole, frac + (in_turns - static_cast<double>(whole)));
    }
};

inline Phase operator+(Phase a, Phase b) noexcept {
    return Phase(a.turns + b.turns, a.frac + b.frac);
}

inline Phase operator-(Phase a, Phase b) noexcept {
    return Phase(a.turns - b.turns, a.frac - b.frac);
}

inline Phase operator-(Phase a) noexcept {
    return Phase(-a.turns, -a.frac);
}

inline Phase operator+(Phase a, double turns) noexcept {
    return a += turns;
}

inline Phase operator-(Phase a, double turns) noexcept {
    return a += -turns;
}

//! Whether two phases fall within Phase::kPrecision turns of each other.
inline bool operator==(Phase a, Phase b) noexcept {
    return a.turns == b.turns && std::fabs(a.frac - b.frac) < Phase::kPrecision;
}

inline bool operator!=(Phase a, Phase b) noexcept {
    return !(a == b);
}

inline bool operator<(Phase a, Phase b) noexcept {
    if (a.turns != b.turns) {
        return a.turns < b.turns;
    }
    return a.frac < b.frac - Phase::kPrecision;
}

inline bool operator>(Phase a, Phase b) noexcept {
    return b < a;
}

//! The interval it takes to advance by `phase` at `frequency` Hz. Whole turns and the fraction
//! are converted on their own, so a phase of many turns stays exact to the last digit.
inline Mjd to_interval(Phase phase, long double frequency) noexcept {
    const double period = 1.0 / static_cast<double>(frequency);
    const double whole_seconds = static_cast<double>(phase.turns) * period;
    const double frac_seconds = phase.frac * period;
    const std::int64_t whole = static_cast<std::int64_t>(whole_seconds);
    const std::int64_t frac_whole = static_cast<std::int64_t>(frac_seconds);
    // Both counts are reduced to less than a day first, so their sum cannot overflow int32.
    const std::int64_t whole_days = whole / 86400;
    const std::int64_t frac_days = frac_whole / 86400;
    return Mjd(whole_days + frac_days,
               static_cast<std::int32_t>(whole - whole_days * 86400 + frac_whole - frac_days * 86400),
               (whole_seconds - static_cast<double>(whole)) + (frac_seconds - static_cast<double>(frac_whole)));
}

} // namespace phasotron
