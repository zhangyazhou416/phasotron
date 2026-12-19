#pragma once

#include "phasotron/predict/predictor.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace phasotron {

//! One segment of a Tempo2 T2PREDICT ChebyModelSet: a 2D Chebyshev surface over
//! (time, observing frequency) with an added dispersion term.
struct ChebyshevSegment {
    std::string pulsar_name;
    std::string site_name;

    double mjd_start = 0.0;
    double mjd_end = 0.0;
    double freq_start_mhz = 0.0;
    double freq_end_mhz = 0.0;

    double dispersion_constant = 0.0;  // turns * MHz^2 (K in the equation)

    std::size_t ncoeff_time = 0;
    std::size_t ncoeff_freq = 0;

    // Flat coefficient matrix: coeffs[ifreq * ncoeff_time + itime].
    std::vector<double> coeffs;
};

//! A Tempo2 T2PREDICT file: 2D Chebyshev polynomial sets ordered by time range.
//!
//! Phase and frequency are evaluated as in tempo2's cheby2d model:
//!   u_t = -1 + 2*(mjd - mjd_start) / (mjd_end - mjd_start)
//!   u_f = -1 + 2*(freq_mhz - f_start) / (f_end - f_start)
//!   phi = sum_{i,j} c[ifreq*nt+itime] * T_i(u_t) * T_j(u_f) + K/freq^2   [turns]
//!   f   = (2/(mjd_end-mjd_start)) * sum c[ifreq*nt+itime] * T'_i(u_t) * T_j(u_f) / 86400  [Hz]
class T2Predictor : public PhasePredictor {
public:
    //! Parse the text of a T2PREDICT file (ChebyModelSet format).
    static T2Predictor parse(std::string text);
    static T2Predictor load(const std::string& path);

    const std::vector<ChebyshevSegment>& segments() const noexcept { return segments_; }

    Phase phase(const Mjd& time) const override;
    long double frequency(const Mjd& time) const override;
    bool covers(const Mjd& time) const noexcept override;
    Mjd iphase(const Phase& p) const override;
    std::string format() const override { return "T2PREDICT"; }

    //! The file as it was read, for the record.
    const std::string& text() const noexcept { return text_; }

private:
    //! The segment whose time window [mjd_start, mjd_end) contains `mjd`.  Throws OutOfRange
    //! when no segment covers it.
    const ChebyshevSegment& covering(double mjd_day) const;

    std::vector<ChebyshevSegment> segments_;
    std::string text_;
};

} // namespace phasotron