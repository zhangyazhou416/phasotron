#pragma once

#include "phasotron/ops/node.hpp"
#include "phasotron/predict/phase_model.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace phasotron {

//! One folded sub-integration: sums and hit counts per phase bin, and when it was integrated.
struct Profiles {
    SignalType type;                  // Folded: channels, polarizations and values per bin.
    int nbin = 0;
    std::vector<float> sums;          // [pol][chan][bin][dim]: one period of integrated samples.
    std::vector<std::uint32_t> hits;  // [pol][chan][bin]: samples folded into each bin.
    FoldMeta meta;
    //! Sub-integration number in the folding schedule.  Workers that fold disjoint sample ranges
    //! share the same number for pieces of one sub-integration, so ParallelRuntime can merge them.
    std::uint64_t division = 0;
};

//! `profiles` as a Folded signal: one sub-integration, one sample per phase bin. The signal
//! refers to the storage of `profiles`, and its metadata is `view`, which receives a copy of the
//! sub-integration's with the hit counts attached.
Signal as_signal(const Profiles& profiles, const Observation& observation, FoldMeta& view);

//! Folds detected samples into phase bins, the way dspsr's Fold inside its Subint does.
//!
//! Each sample goes to the bin of its phase. The phase is that of the middle of the sample,
//! worked out from the time as dspsr's Fold::get_phi does, then advanced by one step per sample
//! and worked out afresh at least every few thousand samples. The middle of a sample can fall
//! exactly on the edge between two bins; it then goes into the bin above, as dspsr's does,
//! whichever way the rounding of its phase falls. The sums are kept in float32 and samples are
//! added in stream order, so a profile is the same to the bit however the stream is cut into
//! windows, and the same as dspsr's wherever the two agree on the bins.
//!
//! Sub-integrations are cut as dspsr's TimeDivide cuts them: in seconds, counted from the start
//! of the observation or, for a whole number of seconds, from the start of the day, unless an
//! epoch is given; or in turns of the pulsar. Each one starts at the sample nearest its boundary.
//! A completed sub-integration is handed to the sink nodes downstream, or kept when there are
//! none; the last one, however short, goes at finish().
//!
//! Samples are weighted per polarization and channel: one with weight zero is left out of that
//! plane and its hit count. The duration of a sub-integration counts the samples that were valid
//! in the first polarization and channel, as dspsr's Fold counts them from the input weights, and
//! is stamped at the middle of the time they cover.
class Fold : public ReduceNode {
public:
    //! How long a sub-integration is.
    struct Schedule {
        double seconds = 0.0;     // Seconds per sub-integration; dspsr -L.
        std::uint64_t turns = 0;  // Pulses per sub-integration, used when `seconds` is zero.
        Mjd epoch;                // Start of the first sub-integration; dspsr -Lepoch. MJD 0 when not given.
    };

    //! Throws InvalidArgument for an empty model, no bins, or a schedule that is neither in
    //! seconds nor in turns.
    Fold(PhaseModel model, int nbin, Schedule schedule, std::string id = "fold");

    Contract contract(const SignalType& in, Observation& meta) const override;
    void accumulate(const Signal& in) override;
    void reset() override;
    void finish() override;

    //! Recompute the timing metadata (epoch, period, archive_start) of a profile from its
    //! start_time and duration, using this node's phase model.  Used after merging pieces of
    //! one sub-integration folded by different parallel workers.
    void restamp(Profiles& profiles) const;

    //! The sub-integrations so far. They are kept only while nothing receives them as they
    //! complete; from then on see the sink nodes downstream.
    const std::vector<Profiles>& results() const noexcept { return results_; }

private:
    void begin(const Signal& in);
    void integrate(const Signal& in, std::uint64_t first, std::uint64_t last);
    void complete();
    void deliver();

    //! The time at which sample `sample` of the stream starts.
    Mjd time_of(std::uint64_t sample) const {
        return origin_.add_seconds(static_cast<double>(sample) / rate_);
    }
    //! The time at the middle of sample `sample` of the stream: what places it in a bin.
    Mjd middle_of(std::uint64_t sample) const {
        return origin_.add_seconds((static_cast<double>(sample) + 0.5) / rate_);
    }
    //! The time at which sub-integration `division` starts.
    Mjd boundary(std::uint64_t division) const;
    //! The sub-integration that contains `time`.
    std::uint64_t division_at(const Mjd& time) const;
    //! The sample nearest the start of sub-integration `division`, as dspsr's TimeDivide picks it.
    std::uint64_t first_sample(std::uint64_t division) const;

    PhaseModel model_;
    int nbin_;
    Schedule schedule_;
    std::string id_;

    // The stream and its sub-integration schedule, set from the first window.
    bool started_ = false;
    double rate_ = 0.0;
    Mjd origin_;                      // Time of sample 0.
    double seconds_ = 0.0;            // Seconds per sub-integration; zero when they are cut in turns.
    Mjd anchor_;                      // Start of the schedule in seconds.
    Phase start_phase_;               // Phase, in turns, at which the schedule in turns starts.
    std::uint64_t division_ = 0;      // The sub-integration being integrated.
    std::uint64_t division_start_ = 0;   // The first sample of the sub-integration being integrated.
    std::uint64_t span_end_ = 0;      // One past the last sample of it folded so far, valid or not.
    std::uint64_t next_ = 0;          // The first sample of the sub-integration after it.

    // The phase of the samples: dspsr's phi and phase_per_sample.
    double phi_ = 0.0;
    double step_ = 0.0;
    double edge_ = 0.0;               // How close to the edge between two bins, in bins, is on it.
    bool phased_ = false;
    std::uint64_t valid_from_ = 0;    // The sample whose phase `phi_` is.
    std::uint64_t chunk_ = 0;         // Samples between two workings-out of the phase.

    Profiles current_;
    std::uint64_t folded_ = 0;        // Samples of the current sub-integration that count towards its duration.
    FoldMeta view_;                   // The metadata of the sub-integration being handed over.
    Observation observation_;         // The metadata of the sub-integrations.
    std::vector<unsigned> plan_;      // Phase bin of each sample of the stretch being integrated.
    std::vector<Profiles> results_;
};

} // namespace phasotron
