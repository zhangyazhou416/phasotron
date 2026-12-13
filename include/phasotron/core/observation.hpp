#pragma once

#include "phasotron/core/time.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace phasotron {

//! What one time sample holds.
//!
//! Every detected state holds one real value per polarization (ndim = 1): Intensity, PP, QQ and
//! NthPower have one polarization, PPQQ two, Coherence and Stokes four.
enum class SignalState : std::uint8_t {
    Nyquist,    // Real voltages.
    Analytic,   // Complex voltages (ndim = 2).
    Intensity,  // PP + QQ.
    PPQQ,       // PP and QQ, one polarization each.
    PP,         // PP only.
    QQ,         // QQ only.
    Coherence,  // PP, QQ, Re(PQ), Im(PQ), one polarization each.
    Stokes,     // I, Q, U, V, one polarization each.
    NthPower,   // (PP + QQ)^2.
};

//! Detected samples are powers: they carry no phase information left to remove.
constexpr bool is_detected(SignalState state) noexcept {
    return state != SignalState::Nyquist && state != SignalState::Analytic;
}

//! Orientation of the receiver feeds.
enum class Basis : std::uint8_t { Linear, Circular };

std::string to_string(SignalState state);
std::string to_string(Basis basis);

//! What the header of an observation says, beyond the dimensions that SignalType carries.
//!
//! It travels with the signal: a node reads it at run time through Signal::observation, and
//! says at planning time how it changes the metadata of its output.
struct Observation {
    double rate_hz = 0.0;                 // Source samples per second.
    Mjd start_time;                       // Time at which source sample 0 starts.

    SignalState state = SignalState::Nyquist;
    Basis basis = Basis::Linear;

    double centre_frequency_mhz = 0.0;    // Centre of the band: the mean of the channel frequencies
                                          // while they are evenly spaced.
    double bandwidth_mhz = 0.0;           // Negative when the first channel is the highest.
    std::vector<double> frequencies_mhz;  // One per channel; empty when they are evenly spaced, or
                                          // when they do not sit symmetrically about the centre,
                                          // as after a filterbank.
    double dispersion_measure = 0.0;      // pc / cm^3
    double rotation_measure = 0.0;        // rad / m^2

    std::string source;                   // SRC_NAME
    std::string telescope;                // TELESCOP
    std::string receiver;                 // FRONTEND
    std::string backend;                  // BACKEND
    double right_ascension_deg = 0.0;     // J2000
    double declination_deg = 0.0;         // J2000

    int feed_hand = 1;                    // FD_HAND: +1 or -1.
    double feed_angle_deg = 45.0;         // FD_SANG
    double feed_xy_phase_deg = 0.0;       // FD_XYPH

    //! Centre frequency of channel `chan` of `nchan`, in MHz.
    double frequency_mhz(int chan, int nchan) const;
};

} // namespace phasotron
