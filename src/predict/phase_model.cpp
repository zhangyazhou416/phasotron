#include "phasotron/predict/phase_model.hpp"

#include <cmath>
#include <utility>

namespace phasotron {

namespace {

constexpr double kSecondsPerDay = 86400.0;

//! `time` − `epoch` modulo `period`, in seconds and with the sign of the difference: what fmod of
//! the difference gives, but without first making the difference one double. Its whole seconds and
//! its fraction of a second are reduced each on their own, so an epoch far from the data costs no
//! precision. From MJD 0 a double number of seconds places a time only to within about a
//! microsecond, a sizeable part of a bin of a millisecond pulsar.
double modulo_period(const Mjd& time, const Mjd& epoch, double period) {
    // The parts of a difference of two epochs share one sign, so reducing them apart keeps it.
    const Mjd difference = time - epoch;
    const double whole =
        static_cast<double>(difference.day) * kSecondsPerDay + static_cast<double>(difference.sec);
    return std::fmod(std::fmod(whole, period) + difference.frac, period);
}

} // namespace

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
    return modulo_period(time, epoch_, period_) / period_ - reference_phase_;
}

double PhaseModel::period(const Mjd& time) const {
    if (predictor_) {
        return static_cast<double>(1.0L / predictor_->frequency(time));
    }
    return period_;
}

Phase PhaseModel::phase(const Mjd& time) const {
    if (predictor_) {
        return predictor_->phase(time);
    }
    return Phase(time.seconds_since(epoch_) / period_);
}

Mjd PhaseModel::iphase(const Phase& phase) const {
    if (predictor_) {
        return predictor_->iphase(phase);
    }
    return epoch_.add_seconds(phase.in_turns() * period_);
}

Mjd PhaseModel::align_to_bin_zero(const Mjd& time) const {
    if (predictor_) {
        // The latest whole turn before `time`, moved to where bin zero starts.
        return predictor_->iphase(predictor_->phase(time).floor() + reference_phase_);
    }
    // With a constant period too, the last whole turn of phase before `time` is where to
    // count from; bin zero starts `reference_phase` turns after it.
    const double phase = phi(time);
    return time.add_seconds(-(phase - std::floor(phase)) * period_);
}

} // namespace phasotron
