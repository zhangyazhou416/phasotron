#pragma once

#include "phasotron/predict/predictor.hpp"

#include <memory>

namespace phasotron {

//! How a fold maps time to phase: a constant period, or a predictor.
//!
//! The functions correspond one to one to what dspsr's Fold and PhaseSeries do, with the same
//! model, so that folding the same data gives the same bins wherever the two agree on them. The
//! phase is worked out from the parts of the two epochs rather than from a double number of
//! seconds between them, so that an epoch far from the data, such as the default of MJD 0, costs
//! no precision: dspsr's phase from MJD 0 wanders by about a microsecond from one way of
//! computing it to the next.
class PhaseModel {
public:
    PhaseModel() = default;

    //! A constant period in seconds. Bin zero starts at `epoch` and at every multiple of the
    //! period since then; the epoch is MJD 0 unless given, as with dspsr's -c without -cepoch.
    static PhaseModel fixed_period(double seconds, Mjd epoch = Mjd(), double reference_phase = 0.0);

    //! A predictor. `reference_phase` is the pulse phase, in turns, at which bin zero starts.
    static PhaseModel from_predictor(std::shared_ptr<const PhasePredictor> predictor,
                                     double reference_phase = 0.0);

    //! Phase at `time` in turns counted from the start of bin zero; not reduced to [0, 1).
    //! This is dspsr's Fold::get_phi.
    double phi(const Mjd& time) const;

    //! The instantaneous period at `time`, in seconds: dspsr's Fold::get_pfold.
    double period(const Mjd& time) const;

    //! Phase at `time` in turns counted from the epoch, not reduced to a fraction. This is what
    //! a sub-integration schedule in turns is built on. With a constant period it is only as
    //! precise as a double number of seconds since the epoch; the fold does not need it there.
    Phase phase(const Mjd& time) const;

    //! The time at which `phase` occurs, the inverse of phase().
    Mjd iphase(const Phase& phase) const;

    //! The last moment at or before `time` at which bin zero starts: dspsr's
    //! PhaseSeries::get_mid_time(phased = true), which rounds the middle of an integration down
    //! to a multiple of the period. A `time` within a nanosecond, or 1e-11 turns, of the next
    //! start is taken to lie on it, so that rounding cannot send it a period back.
    Mjd align_to_bin_zero(const Mjd& time) const;

    bool has_predictor() const noexcept { return predictor_ != nullptr; }

    //! A model is usable once it has a predictor or a positive period.
    bool valid() const noexcept { return predictor_ != nullptr || period_ > 0.0; }

    double reference_phase() const noexcept { return reference_phase_; }

    //! The constant period in seconds, or 0 when a predictor is used.
    double fixed_period() const noexcept { return period_; }

    const std::shared_ptr<const PhasePredictor>& predictor() const noexcept { return predictor_; }

private:
    friend PhaseModel fixed_period(double, Mjd, double);
    friend PhaseModel from_predictor(std::shared_ptr<const PhasePredictor>, double);

    std::shared_ptr<const PhasePredictor> predictor_;
    double period_ = 0.0;
    Mjd epoch_;
    double reference_phase_ = 0.0;
};

} // namespace phasotron
