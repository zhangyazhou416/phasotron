#include "phasotron/predict/phase_model.hpp"

#include <cmath>
#include <utility>

namespace phasotron {

PhaseModel PhaseModel::fixed_period(double seconds, Mjd epoch, double reference_phase) {
    PhaseModel model;
    model.period_ = seconds;
    model.epoch_ = epoch;
    // The phase of bin zero is kept in [0, 1), as dspsr's Fold::set_reference_phase does.
    model.reference_phase_ = reference_phase - std::floor(reference_phase);
    return model;
}

PhaseModel PhaseModel::from_predictor(std::shared_ptr<const PhasePredictor> predictor,
                                      double reference_phase) {
    PhaseModel model;
    model.predictor_ = std::move(predictor);
    model.reference_phase_ = reference_phase - std::floor(reference_phase);
    return model;
}

double PhaseModel::phi(const Mjd& time) const {
    if (predictor_) {
        return predictor_->phase(time).frac - reference_phase_;
    }
    return std::fmod(time.seconds_since(epoch_), period_) / period_ - reference_phase_;
}

double PhaseModel::period(const Mjd& time) const {
    if (predictor_) {
        return static_cast<double>(1.0L / predictor_->frequency(time));
    }
    return period_;
}

Mjd PhaseModel::align_to_bin_zero(const Mjd& time) const {
    if (predictor_) {
        // The latest whole turn before `time`, moved to where bin zero starts.
        return predictor_->iphase(predictor_->phase(time).floor() + reference_phase_);
    }
    // With a constant period, phase zero repeats at every multiple of the period since MJD 0.
    const double phase = reference_phase_ +
                         std::fmod(time.in_seconds(), period_) / period_;
    return time.add_seconds(-phase * period_);
}

} // namespace phasotron
