#include "phasotron/ops/fold.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace phasotron {

namespace {

//! Sub-integrations shorter than a sample hold nothing and are skipped, but only so many of them
//! in a row before that is an error rather than a schedule.
constexpr std::uint64_t kMaxEmptyDivisions = 1000000;

//! The largest number of seconds dspsr's TimeDivide counts in whole seconds.
constexpr double kMaxWholeSeconds = 4294967295.0;

//! The middle of a sample is taken to be on the edge between two bins when it is this close in
//! time: a hundred times the 1e-11 s to which the time of a sample is known, a double's
//! resolution over the seconds of a day.
constexpr double kEdgeSeconds = 1e-9;

//! The same as a fraction of a turn, covering the error left in the phase by stepping it along
//! a stretch of samples.
constexpr double kEdgeTurns = 1e-11;

} // namespace

Signal as_signal(const Profiles& profiles, const Observation& observation, FoldMeta& view) {
    view = profiles.meta;
    view.hits = profiles.hits.data();
    Signal signal;
    signal.type = profiles.type;
    signal.window = Window{0, static_cast<std::uint64_t>(profiles.nbin)};
    signal.epoch = profiles.meta.epoch;
    signal.observation = &observation;
    signal.folded = &view;
    signal.data = BufferRef{const_cast<float*>(profiles.sums.data()),
                            static_cast<std::uint64_t>(profiles.sums.size() * sizeof(float)), Space::Host};
    signal.plane_stride = static_cast<std::uint64_t>(profiles.nbin);
    return signal;
}

Fold::Fold(PhaseModel model, int nbin, Schedule schedule, std::string id)
    : model_(std::move(model)), nbin_(nbin), schedule_(schedule), id_(std::move(id)) {
    if (!model_.valid()) {
        throw Error(ErrorCode::InvalidArgument, id_ + ": no period or predictor to fold with");
    }
    if (nbin_ <= 0) {
        throw Error(ErrorCode::InvalidArgument,
                    id_ + ": the number of phase bins must be positive, got " + std::to_string(nbin_));
    }
    // A sub-integration is cut either in seconds or in turns.
    if ((schedule_.seconds != 0.0) == (schedule_.turns != 0) || schedule_.seconds < 0.0) {
        throw Error(ErrorCode::InvalidArgument, id_ +
                                                    ": give the length of a sub-integration either in seconds (subint) "
                                                    "or in turns (turns)");
    }
}

Contract Fold::contract(const SignalType& in, Observation& /*meta*/) const {
    if (in.domain != Domain::Detected) {
        throw TypeMismatch(Domain::Detected, in, id_);
    }
    require_float(in, id_);
    Contract contract;
    contract.out = in;
    contract.out.domain = Domain::Folded;
    contract.out.layout = TimeLayout::FPT;
    contract.out.rate = Rational{1, 1};
    return contract;
}

Mjd Fold::boundary(std::uint64_t division) const {
    if (seconds_ > 0.0) {
        return anchor_.add_seconds(static_cast<double>(division) * seconds_);
    }
    Phase phase = start_phase_;
    phase += static_cast<double>(division) * static_cast<double>(schedule_.turns);
    return model_.iphase(phase);
}

std::uint64_t Fold::division_at(const Mjd& time) const {
    double index = 0.0;
    if (seconds_ > 0.0) {
        index = (time - anchor_).in_seconds() / seconds_;
    } else {
        index = (model_.phase(time) - start_phase_).in_turns() / static_cast<double>(schedule_.turns);
    }
    return index > 0.0 ? static_cast<std::uint64_t>(index) : 0;
}

std::uint64_t Fold::first_sample(std::uint64_t division) const {
    const double samples = std::rint((boundary(division) - origin_).in_seconds() * rate_);
    return samples > 0.0 ? static_cast<std::uint64_t>(samples) : 0;
}

void Fold::begin(const Signal& in) {
    started_ = true;
    rate_ = in.sample_rate_hz();
    origin_ = in.time_of(-static_cast<std::int64_t>(in.window.begin));
    // The phase is worked out afresh often enough for a slowing pulsar not to drift within a
    // stretch: every 2^k samples with 2^k at most half a second's worth, from 64 up to 8192.
    chunk_ = 64;
    while (chunk_ < 8192 && static_cast<double>(chunk_) * 2.0 <= rate_ * 0.5) {
        chunk_ *= 2;
    }
    phased_ = false;

    const std::size_t bins = static_cast<std::size_t>(in.type.planes()) * static_cast<std::size_t>(nbin_);
    current_.type = in.type;
    current_.type.domain = Domain::Folded;
    current_.type.layout = TimeLayout::FPT;
    current_.type.rate = Rational{1, 1};
    current_.nbin = nbin_;
    current_.sums.assign(bins * static_cast<std::size_t>(in.type.ndim), 0.0f);
    current_.hits.assign(bins, 0);
    current_.meta = FoldMeta{};
    current_.meta.nbin = nbin_;
    if (in.observation != nullptr) {
        observation_ = *in.observation;
    }

    // Where the schedule starts, as dspsr's TimeDivide decides it. With a constant period a
    // number of turns is simply a number of seconds.
    Mjd anchor = in.epoch;
    if (schedule_.seconds != 0.0) {
        seconds_ = schedule_.seconds;
    } else if (!model_.has_predictor()) {
        seconds_ = static_cast<double>(schedule_.turns) * model_.fixed_period();
    }
    if (schedule_.epoch != Mjd()) {
        anchor = schedule_.epoch;
    } else if (seconds_ > 0.0 && seconds_ == std::floor(seconds_) && seconds_ <= kMaxWholeSeconds) {
        // Whole seconds are counted from the start of the day.
        const std::int32_t whole = static_cast<std::int32_t>(seconds_);
        anchor = Mjd(anchor.day, (anchor.sec / whole) * whole, 0.0);
    }
    anchor_ = anchor;
    if (seconds_ == 0.0) {
        // With a predictor, the schedule starts at a whole turn of the reference phase.
        Phase phase = model_.phase(anchor);
        if (phase.frac > model_.reference_phase()) {
            ++phase.turns;
        }
        start_phase_ = Phase(phase.turns, model_.reference_phase());
    }

    // As dspsr does, the first sub-integration is looked up a little after the start.
    division_ = division_at(in.epoch.add_seconds(0.55 / rate_));
    division_start_ = first_sample(division_);
    span_end_ = division_start_;
    next_ = first_sample(division_ + 1);
    current_.meta.start_time = time_of(division_start_);
}

void Fold::integrate(const Signal& in, std::uint64_t first, std::uint64_t last) {
    const int nchan = in.type.nchan;
    const int npol = in.type.npol;
    const int ndim = in.type.ndim;
    const double bins = static_cast<double>(nbin_);
    const bool weighted = !in.weights.empty();
    const std::int64_t stride = static_cast<std::int64_t>(in.sample_stride());
    const std::uint64_t begin = in.window.begin;
    const std::size_t per_plane = static_cast<std::size_t>(nbin_) * static_cast<std::size_t>(ndim);

    std::uint64_t at = first;
    while (at < last) {
        const std::uint64_t stop = std::min(last, (at / chunk_ + 1) * chunk_);
        if (!phased_ || at != valid_from_) {
            // The phase of the middle of the sample, as dspsr's Fold::get_phi works it out, taken
            // from the time of the stream rather than of the window, so that it does not depend
            // on where the windows fall.
            const Mjd time = middle_of(at);
            phi_ = model_.phi(time);
            const double period = model_.period(time);
            step_ = (1.0 / rate_) / period;
            edge_ = std::max(kEdgeSeconds / period, kEdgeTurns) * bins;
            phased_ = true;
        }
        const std::size_t count = static_cast<std::size_t>(stop - at);
        plan_.resize(count);
        for (std::size_t j = 0; j < count; ++j) {
            phi_ -= std::floor(phi_);
            const double in_bins = phi_ * bins;
            unsigned bin = static_cast<unsigned>(in_bins);
            // A sample whose middle falls on the edge between two bins goes into the bin above
            // it, as dspsr's does, whichever side of the edge the rounding of its phase lands on.
            // The edge at the end of the profile is that of bin zero.
            const double edge = std::floor(in_bins + 0.5);
            if (std::fabs(in_bins - edge) < edge_) {
                bin = static_cast<unsigned>(edge) % static_cast<unsigned>(nbin_);
            }
            plan_[j] = bin;
            phi_ += step_;
        }
        valid_from_ = stop;

        const std::int64_t base = static_cast<std::int64_t>(at - begin);
        for (int pol = 0; pol < npol; ++pol) {
            for (int chan = 0; chan < nchan; ++chan) {
                const std::size_t plane = static_cast<std::size_t>(pol * nchan + chan);
                float* sums = current_.sums.data() + plane * per_plane;
                std::uint32_t* hits = current_.hits.data() + plane * static_cast<std::size_t>(nbin_);
                const float* value = in.sample(base, chan, pol);
                // The duration counts the samples that are valid in the first plane.
                const bool counts = pol == 0 && chan == 0;
                for (std::size_t j = 0; j < count; ++j, value += stride) {
                    if (weighted && *in.weight(base + static_cast<std::int64_t>(j), chan, pol) == 0) {
                        continue;
                    }
                    float* into = sums + plan_[j] * static_cast<std::size_t>(ndim);
                    for (int dim = 0; dim < ndim; ++dim) {
                        into[dim] += value[dim];
                    }
                    ++hits[plan_[j]];
                    if (counts) {
                        ++folded_;
                    }
                }
            }
        }
        at = stop;
    }
    span_end_ = last;
}

void Fold::restamp(Profiles& profiles) const {
    FoldMeta& meta = profiles.meta;
    // A sub-integration is stamped with the middle of the time its valid samples cover, moved
    // back to the start of bin zero, as dspsr's Archiver stamps an archive. dspsr takes the
    // middle of the whole span, which differs when samples at an edge of it are invalid; an
    // archive keeps only the length of the valid part, so the middle of that is the time from
    // which a reader gets both ends right.
    const Mjd end = meta.start_time.add_seconds(meta.duration);
    const Mjd middle = (meta.start_time + end) * 0.5;
    meta.epoch = model_.align_to_bin_zero(middle);
    meta.period = model_.period(middle);
    meta.reference_phase = model_.reference_phase();
    // An archive begins at the start of the sub-integration, moved back to a start of pulse
    // phase zero when a predictor gives the phase, as dspsr's Archiver does.
    meta.archive_start = meta.start_time;
    if (model_.has_predictor()) {
        meta.archive_start = model_.iphase(model_.phase(meta.archive_start).floor());
    }
}

void Fold::deliver() {
    FoldMeta& meta = current_.meta;
    meta.duration = static_cast<double>(folded_) / rate_;
    meta.samples = span_end_ - division_start_;
    current_.division = division_;
    restamp(current_);
    if (emitting()) {
        observation_.rate_hz = static_cast<double>(nbin_) / meta.period;
        emit(as_signal(current_, observation_, view_));
    } else {
        results_.push_back(current_);
    }
}

void Fold::complete() {
    if (folded_ != 0) {
        deliver();
    }
    std::fill(current_.sums.begin(), current_.sums.end(), 0.0f);
    std::fill(current_.hits.begin(), current_.hits.end(), 0);
    folded_ = 0;
}

void Fold::accumulate(const Signal& in) {
    if (!started_) {
        begin(in);
    }
    const std::uint64_t end = in.window.begin + in.window.size();
    std::uint64_t at = std::max(in.window.begin, division_start_);
    std::uint64_t empty = 0;
    while (at < end) {
        const std::uint64_t stop = std::min(end, next_);
        integrate(in, at, stop);
        at = stop;
        if (stop < next_) {
            break;   // This sub-integration continues in a later window.
        }
        complete();
        ++division_;
        division_start_ = next_;
        span_end_ = division_start_;
        current_.meta.start_time = time_of(division_start_);
        next_ = first_sample(division_ + 1);
        // Sub-integrations shorter than a sample hold nothing; too many in a row is not a schedule.
        if (at < end && next_ <= at && ++empty > kMaxEmptyDivisions) {
            throw Error(ErrorCode::InvalidArgument, id_ + ": sub-integrations are shorter than a sample");
        }
    }
}

void Fold::reset() {
    // What was being integrated goes out as it is, and nothing is carried over.
    if (started_) {
        complete();
    }
    started_ = false;
    phased_ = false;
}

void Fold::finish() {
    // The last sub-integration goes out however short it is.
    if (started_ && folded_ != 0) {
        complete();
    }
}

} // namespace phasotron
