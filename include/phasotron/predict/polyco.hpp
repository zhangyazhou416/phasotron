#pragma once

#include "phasotron/predict/predictor.hpp"

#include <string>
#include <vector>

namespace phasotron {

//! One polynomial set of a TEMPO polyco: pulse phase in turns as a polynomial in the minutes
//! since the reference epoch, fitted to half a span on either side of it.
struct PolynomialSet {
    //! How far beyond its span a set still counts as valid: ten percent, as in PSRCHIVE.
    static constexpr double kFlexibility = 0.1;

    Mjd reference_time;                       // Middle of the span.
    Phase reference_phase;                    // Phase at the reference epoch, in turns.
    double reference_frequency_hz = 0.0;      // Spin frequency at the reference epoch.
    double span_minutes = 0.0;
    std::vector<double> coefficients;         // Lowest order first.

    std::string pulsar;                       // Name, ten characters at most.
    std::string date;                         // Day the set was generated, as written.
    std::string utc;                          // Time of day it was generated, as written.
    char telescope = '\0';                    // TEMPO observatory code.
    double frequency_mhz = 0.0;               // Radio frequency the set was made for.
    float dispersion_measure = 0.0F;
    double doppler_shift = 0.0;               // From TEMPO 11 files; 0 otherwise.
    double log_rms_residual = 0.0;            // From TEMPO 11 files; 0 otherwise.
    bool binary = false;                      // The set includes a binary orbit.
    double binary_phase = 0.0;
    double binary_frequency = 0.0;

    Mjd start_time() const noexcept;
    Mjd end_time() const noexcept;
    bool covers(const Mjd& time) const noexcept;

    Phase phase(const Mjd& time) const noexcept;
    long double frequency(const Mjd& time) const noexcept;

    //! By Newton's method from the reference epoch; stops within 0.1 ns.
    Mjd iphase(const Phase& p) const;
};

//! A TEMPO (tempo1) polyco file: polynomial sets ordered by reference epoch.
class Polyco : public PhasePredictor {
public:
    //! Parse the text of a polyco file. Throws Error naming what could not be read.
    static Polyco parse(std::string text);
    static Polyco load(const std::string& path);

    const std::vector<PolynomialSet>& sets() const noexcept { return sets_; }

    //! The set whose reference epoch is closest to `time`. Throws OutOfRange when its span,
    //! grown by PolynomialSet::kFlexibility, does not reach `time`.
    const PolynomialSet& covering(const Mjd& time) const;

    Phase phase(const Mjd& time) const override { return covering(time).phase(time); }
    long double frequency(const Mjd& time) const override { return covering(time).frequency(time); }
    bool covers(const Mjd& time) const noexcept override;
    Mjd iphase(const Phase& p) const override;
    std::string format() const override { return "polyco"; }

    //! The file as it was read, for the record.
    const std::string& text() const noexcept { return text_; }

private:
    //! Index of the set whose reference epoch is closest to `time`.
    std::size_t nearest(const Mjd& time) const noexcept;

    std::vector<PolynomialSet> sets_;
    std::string text_;
};

} // namespace phasotron
