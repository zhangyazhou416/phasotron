// Tests for the fold node.
//
// Every profile is compared with a fold done the plain way: one sample at a time, the phase of
// each from its own time, the sums in float32 in the same order. The central claim is that none
// of it depends on how the stream was cut into windows. Sub-integrations are cut where dspsr's
// TimeDivide cuts them, and the expected boundaries are written out here from first principles.

#include "check.hpp"
#include "toy_nodes.hpp"

#include "phasotron/io/psrfits_search.hpp"
#include "phasotron/ops/fold.hpp"
#include "phasotron/ops/registry.hpp"
#include "phasotron/pipeline/defaults.hpp"
#include "phasotron/pipeline/flow.hpp"
#include "phasotron/pipeline/plan.hpp"
#include "phasotron/pipeline/runtime.hpp"
#include "phasotron/predict/polyco.hpp"

#include <fitsio.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace {

using phasotron::BufferRef;
using phasotron::Contract;
using phasotron::Domain;
using phasotron::Error;
using phasotron::ErrorCode;
using phasotron::Flow;
using phasotron::Fold;
using phasotron::Mjd;
using phasotron::Node;
using phasotron::NodeRegistry;
using phasotron::Observation;
using phasotron::Params;
using phasotron::Phase;
using phasotron::PhaseModel;
using phasotron::Plan;
using phasotron::Planner;
using phasotron::Polyco;
using phasotron::Profiles;
using phasotron::Signal;
using phasotron::SignalState;
using phasotron::SignalType;
using phasotron::SinkNode;
using phasotron::Space;
using phasotron::TimeLayout;
using phasotron::Window;
using phasotron::io::PsrfitsSearchSource;

const std::string kData = PHASOTRON_TEST_DATA "/";
const std::string kPolyco = kData + "polyco/synthetic.polyco";

using PhaseAt = std::function<double(const Mjd&)>;

//! The message of the Error thrown by `action`, or empty when it does not throw.
template <typename Action>
std::string thrown(Action action, ErrorCode* code = nullptr) {
    try {
        action();
    } catch (const Error& error) {
        if (code != nullptr) {
            *code = error.code();
        }
        return error.what();
    }
    return {};
}

//! Sample `i` of one polarization and channel: different everywhere, of any sign and size.
float wave(int chan, int pol, std::uint64_t i) {
    const double t = static_cast<double>(i) + 3.1 * chan + 17.3 * pol;
    return static_cast<float>(std::sin(0.37 * t) * (1.0 + 0.5 * chan + 0.25 * pol));
}

//! A detected stream of float32 samples: `value` everywhere, one per (pol, chan) and sample.
class Series : public phasotron::Source {
public:
    using Value = std::function<float(int chan, int pol, std::uint64_t i)>;
    using Weight = std::function<std::uint16_t(int chan, int pol, std::uint64_t i)>;

    Series(TimeLayout layout, int nchan, int npol, Mjd start, double rate, std::uint64_t count, Value value,
           Weight weight = {})
        : type_(make_type(layout, nchan, npol)), start_(start), rate_(rate), count_(count),
          value_(std::move(value)), weight_(std::move(weight)) {
        observation_.rate_hz = rate;
        observation_.start_time = start;
        observation_.state = npol == 1 ? SignalState::Intensity : SignalState::PPQQ;
        const std::uint64_t frame = type_.planes();
        data_.resize(static_cast<std::size_t>(count * frame));
        weights_.resize(static_cast<std::size_t>(count * frame), 1);
        for (std::uint64_t i = 0; i < count; ++i) {
            for (int pol = 0; pol < npol; ++pol) {
                for (int chan = 0; chan < nchan; ++chan) {
                    data_[static_cast<std::size_t>(index(i, chan, pol))] = value_(chan, pol, i);
                    if (weight_) {
                        weights_[static_cast<std::size_t>(plane(i, chan, pol))] = weight_(chan, pol, i);
                    }
                }
            }
        }
    }

    const SignalType& info() const override { return type_; }
    const Observation& observation() const override { return observation_; }
    phasotron::SourceCaps caps() const override { return phasotron::SourceCaps{true, false, 1}; }
    std::uint64_t total_samples() const override { return count_; }

    bool read(std::uint64_t sample, std::uint64_t count, Signal& out) override {
        if (sample >= count_) {
            return false;
        }
        count = std::min(count, count_ - sample);
        const std::uint64_t frame = type_.planes();
        out.type = type_;
        out.observation = &observation_;
        out.window = Window{sample, sample + count};
        out.epoch = start_.add_seconds(static_cast<double>(sample) / rate_);
        if (type_.layout == TimeLayout::FPT) {
            // Planes are stored back to back, so one base offset addresses every plane at once.
            out.data = BufferRef{data_.data() + static_cast<std::size_t>(sample),
                                 static_cast<std::size_t>(count * frame) * sizeof(float), Space::Host};
            out.plane_stride = count_;
        } else {
            out.data = BufferRef{data_.data() + static_cast<std::size_t>(sample * frame),
                                 static_cast<std::size_t>(count * frame) * sizeof(float), Space::Host};
        }
        if (weight_) {
            out.weights = BufferRef{weights_.data() + static_cast<std::size_t>(sample),
                                    static_cast<std::size_t>(count * frame) * sizeof(std::uint16_t), Space::Host};
            out.weight_stride = count_;
        }
        return true;
    }

    Mjd start() const { return start_; }
    double rate() const { return rate_; }
    int nchan() const { return type_.nchan; }
    int npol() const { return type_.npol; }
    float sample_value(std::uint64_t i, int chan, int pol) const { return value_(chan, pol, i); }
    std::uint16_t sample_weight(std::uint64_t i, int chan, int pol) const {
        return weight_ ? weights_[static_cast<std::size_t>(plane(i, chan, pol))] : 1;
    }

private:
    static SignalType make_type(TimeLayout layout, int nchan, int npol) {
        SignalType type;
        type.domain = Domain::Detected;
        type.dtype = phasotron::DType::Float32;
        type.layout = layout;
        type.nbit = 32;
        type.nchan = nchan;
        type.npol = npol;
        type.ndim = 1;
        return type;
    }

    //! Where a sample is stored: polarization by polarization and channel by channel in FPT,
    //! channel by channel and polarization by polarization within each sample in TFP.
    std::uint64_t index(std::uint64_t i, int chan, int pol) const {
        const std::uint64_t frame = type_.planes();
        const std::uint64_t uchan = static_cast<std::uint64_t>(chan);
        const std::uint64_t upol = static_cast<std::uint64_t>(pol);
        if (type_.layout == TimeLayout::FPT) {
            return (upol * static_cast<std::uint64_t>(type_.nchan) + uchan) * count_ + i;
        }
        return i * frame + uchan * static_cast<std::uint64_t>(type_.npol) + upol;
    }

    //! Where the weight of a sample is stored; weights are always stored plane by plane.
    std::uint64_t plane(std::uint64_t i, int chan, int pol) const {
        return (static_cast<std::uint64_t>(pol) * static_cast<std::uint64_t>(type_.nchan) +
                static_cast<std::uint64_t>(chan)) *
                   count_ +
               i;
    }

    SignalType type_;
    Observation observation_;
    Mjd start_;
    double rate_;
    std::uint64_t count_;
    Value value_;
    Weight weight_;
    std::vector<float> data_;
    std::vector<std::uint16_t> weights_;
};

//! Keeps every sub-integration it is handed.
class Collector : public SinkNode {
public:
    explicit Collector(std::string id) : id_(std::move(id)) {}

    Contract contract(const SignalType& in, Observation&) const override {
        if (in.domain != Domain::Folded) {
            throw phasotron::TypeMismatch(Domain::Folded, in, id_);
        }
        Contract contract;
        contract.out = in;
        return contract;
    }

    void take(const Signal& result) override {
        const int nchan = result.type.nchan;
        const int ndim = result.type.ndim;
        const int nbin = result.folded->nbin;
        const std::size_t planes = static_cast<std::size_t>(result.type.planes());
        Profiles copy;
        copy.type = result.type;
        copy.nbin = nbin;
        copy.sums.assign(planes * static_cast<std::size_t>(nbin) * static_cast<std::size_t>(ndim), 0.0f);
        copy.hits.assign(result.folded->hits, result.folded->hits + planes * static_cast<std::size_t>(nbin));
        for (int pol = 0; pol < result.type.npol; ++pol) {
            for (int chan = 0; chan < nchan; ++chan) {
                for (int bin = 0; bin < nbin; ++bin) {
                    const std::size_t at =
                        static_cast<std::size_t>(((pol * nchan + chan) * nbin + bin) * ndim);
                    for (int dim = 0; dim < ndim; ++dim) {
                        copy.sums[at + static_cast<std::size_t>(dim)] = result.sample(bin, chan, pol)[dim];
                    }
                }
            }
        }
        copy.meta = *result.folded;
        copy.meta.hits = nullptr;   // A kept sub-integration does not point into its own storage.
        rates_.push_back(result.observation->rate_hz);
        taken_.push_back(std::move(copy));
    }

    const std::vector<Profiles>& taken() const { return taken_; }
    const std::vector<double>& rates() const { return rates_; }

private:
    std::string id_;
    std::vector<Profiles> taken_;
    std::vector<double> rates_;
};

//! What folding gives, worked out one sample at a time. `starts` lists the first sample of each
//! sub-integration, ending with the first sample that is not folded.
std::vector<Profiles> fold_plain(const Series& series, int nbin, const PhaseAt& phi, const PhaseModel& model,
                                 const std::vector<std::uint64_t>& starts) {
    const int nchan = series.nchan();
    const int npol = series.npol();
    std::vector<Profiles> want;
    for (std::size_t d = 0; d + 1 < starts.size(); ++d) {
        Profiles sub;
        sub.type = series.info();
        sub.type.domain = Domain::Folded;
        sub.type.layout = TimeLayout::FPT;
        sub.nbin = nbin;
        sub.sums.assign(static_cast<std::size_t>(npol * nchan * nbin), 0.0f);
        sub.hits.assign(static_cast<std::size_t>(npol * nchan * nbin), 0);
        std::uint64_t folded = 0;
        for (std::uint64_t i = starts[d]; i < starts[d + 1]; ++i) {
            // The phase of the middle of the sample and the bin it falls in. A middle within a
            // nanosecond of the edge between two bins, or 1e-11 of a turn of it, is taken to be
            // on the edge and goes into the bin above, around to bin zero at the end.
            const Mjd time = series.start().add_seconds((static_cast<double>(i) + 0.5) / series.rate());
            double phase = phi(time);
            phase -= std::floor(phase);
            const double bins = static_cast<double>(nbin);
            double in_bins = phase * bins;
            const double edge = std::floor(in_bins + 0.5);
            if (std::fabs(in_bins - edge) < std::max(1e-9 / model.period(time), 1e-11) * bins) {
                in_bins = std::fmod(edge, bins);
            }
            const std::size_t bin = std::min(static_cast<std::size_t>(in_bins), static_cast<std::size_t>(nbin - 1));
            for (int pol = 0; pol < npol; ++pol) {
                for (int chan = 0; chan < nchan; ++chan) {
                    if (series.sample_weight(i, chan, pol) == 0) {
                        continue;
                    }
                    const std::size_t at = static_cast<std::size_t>((pol * nchan + chan) * nbin) + bin;
                    sub.sums[at] += series.sample_value(i, chan, pol);
                    ++sub.hits[at];
                    if (pol == 0 && chan == 0) {
                        ++folded;
                    }
                }
            }
        }
        if (folded == 0) {
            continue;   // Nothing was folded, so there is no sub-integration.
        }
        sub.meta.nbin = nbin;
        sub.meta.start_time = series.start().add_seconds(static_cast<double>(starts[d]) / series.rate());
        sub.meta.duration = static_cast<double>(folded) / series.rate();
        const Mjd middle = (sub.meta.start_time + sub.meta.start_time.add_seconds(sub.meta.duration)) * 0.5;
        sub.meta.epoch = model.align_to_bin_zero(middle);
        sub.meta.period = model.period(middle);
        sub.meta.reference_phase = model.reference_phase();
        want.push_back(std::move(sub));
    }
    return want;
}

//! dspsr's Fold::get_phi for a constant period, written out: phase zero at `epoch`.
PhaseAt period_phase(Mjd epoch, double period, double reference_phase) {
    return [=](const Mjd& time) {
        return std::fmod(time.seconds_since(epoch), period) / period - reference_phase;
    };
}

//! Report the first difference between two sub-integrations.
bool same(const Profiles& got, const Profiles& want) {
    if (got.type != want.type || got.nbin != want.nbin || got.sums.size() != want.sums.size() ||
        got.hits.size() != want.hits.size()) {
        std::printf("   shape: nbin %d/%d, %zu/%zu sums, %zu/%zu hits\n", got.nbin, want.nbin, got.sums.size(),
                    want.sums.size(), got.hits.size(), want.hits.size());
        return false;
    }
    for (std::size_t k = 0; k < got.sums.size(); ++k) {
        if (got.sums[k] != want.sums[k] || got.hits[k] != want.hits[k]) {
            std::printf("   value %zu of %zu: sum %.9g/%.9g, hits %u/%u\n", k, got.sums.size(),
                        static_cast<double>(got.sums[k]), static_cast<double>(want.sums[k]), got.hits[k],
                        want.hits[k]);
            return false;
        }
    }
    const char* what = nullptr;
    if (!(got.meta.start_time == want.meta.start_time)) {
        what = "start time";
    } else if (got.meta.duration != want.meta.duration) {
        what = "duration";
    } else if (!(got.meta.epoch == want.meta.epoch)) {
        what = "epoch";
    } else if (got.meta.period != want.meta.period) {
        what = "period";
    } else if (got.meta.reference_phase != want.meta.reference_phase) {
        what = "reference phase";
    }
    if (what != nullptr) {
        std::printf("   %s: start %s / %s, duration %.12g / %.12g\n", what, got.meta.start_time.to_string().c_str(),
                    want.meta.start_time.to_string().c_str(), got.meta.duration, want.meta.duration);
        return false;
    }
    return true;
}

//! Report the first difference between two lists of sub-integrations.
bool same(const std::vector<Profiles>& got, const std::vector<Profiles>& want) {
    if (got.size() != want.size()) {
        std::printf("   %zu sub-integrations, want %zu\n", got.size(), want.size());
        return false;
    }
    for (std::size_t k = 0; k < got.size(); ++k) {
        if (!same(got[k], want[k])) {
            std::printf("   sub-integration %zu\n", k);
            return false;
        }
    }
    return true;
}

//! Check two lists of sub-integrations against each other, naming the case on failure.
void check(const char* what, const std::vector<Profiles>& got, const std::vector<Profiles>& want) {
    const bool ok = same(got, want);
    if (!ok) {
        std::printf("   %s\n", what);
    }
    CHECK(ok);
}

//! The first sample of each sub-integration, one every `step` samples, cut short by `count`.
std::vector<std::uint64_t> every(std::uint64_t step, std::uint64_t count) {
    std::vector<std::uint64_t> starts;
    for (std::uint64_t at = 0; at < count; at += step) {
        starts.push_back(at);
    }
    starts.push_back(count);
    return starts;
}

//! Fold a series directly, window by window, in windows of `window` samples.
std::vector<Profiles> fold_direct(Series& series, const PhaseModel& model, int nbin,
                                  const Fold::Schedule& schedule, std::uint64_t window) {
    Fold fold(model, nbin, schedule);
    Observation meta = series.observation();
    static_cast<void>(fold.contract(series.info(), meta));
    for (std::uint64_t begin = 0; begin < series.total_samples(); begin += window) {
        Signal in;
        if (!series.read(begin, std::min(window, series.total_samples() - begin), in)) {
            break;
        }
        fold.accumulate(in);
    }
    fold.finish();
    return fold.results();
}

void add_collector(NodeRegistry& nodes) {
    nodes.add("collect", [](const Params&, const std::string& id) {
        return std::unique_ptr<Node>(new Collector(id));
    });
}

//! Run `flow` on `source` with jobs of `span` samples, every node the tests use registered.
std::unique_ptr<Plan> run_flow(phasotron::Source& source, const Flow& flow, std::uint64_t span) {
    NodeRegistry nodes;
    phasotron::register_builtin_nodes(nodes);
    toy::register_all(nodes);
    add_collector(nodes);
    Planner planner;
    planner.options().job_span = span;
    phasotron::register_default_converters(planner);
    std::unique_ptr<Plan> plan(new Plan(planner.plan(flow, source, nodes)));
    phasotron::Runtime runtime(*plan);
    runtime.run(source);
    return plan;
}

const std::vector<Profiles>& results_of(const Plan& plan, std::size_t stage) {
    return dynamic_cast<const Fold&>(*plan.stages()[stage].node).results();
}

const std::vector<Profiles>& collected(const Plan& plan, std::size_t stage) {
    return dynamic_cast<const Collector&>(*plan.stages()[stage].node).taken();
}

//! 100 samples a period, 1000 a sub-integration, three of them and a half: parameters with every
//! boundary on a sample, and a start whose day fraction is exact.
struct Clean {
    Mjd start{58000, 10800, 0.0};
    double rate = 1000.0;
    double period = 0.1;
    int nbin = 50;
    std::uint64_t count = 3500;
    std::vector<std::uint64_t> starts{0, 1000, 2000, 3000, 3500};

    PhaseModel model(double reference_phase = 0.0) const {
        return PhaseModel::fixed_period(period, start, reference_phase);
    }
    Fold::Schedule schedule() const {
        Fold::Schedule schedule;
        schedule.seconds = 1.0;
        return schedule;
    }
    Params params(double reference_phase = 0.0) const {
        return Params{{"nbin", "50"},
                      {"period", "0.1"},
                      {"epoch", "58000.125"},
                      {"phase", std::to_string(reference_phase)},
                      {"subint", "1"}};
    }
};

void test_clean_numbers() {
    testkit::section("fold: 100 samples a period, 1000 a sub-integration");
    const Clean clean;
    for (const double reference_phase : {0.0, 0.25}) {
        const PhaseModel model = clean.model(reference_phase);
        for (const TimeLayout layout : {TimeLayout::FPT, TimeLayout::TFP}) {
            for (const int npol : {1, 2}) {
                Series series(layout, 2, npol, clean.start, clean.rate, clean.count, wave);
                const std::vector<Profiles> want =
                    fold_plain(series, clean.nbin, period_phase(clean.start, clean.period, reference_phase), model,
                               clean.starts);
                CHECK(want.size() == 4u);
                for (const std::uint64_t window : {std::uint64_t{1}, std::uint64_t{7}, std::uint64_t{999},
                                                   std::uint64_t{1000}, std::uint64_t{5000}}) {
                    char what[80];
                    std::snprintf(what, sizeof what, "direct, window %llu, npol %d", static_cast<unsigned long long>(window),
                                  npol);
                    check(what, fold_direct(series, model, clean.nbin, clean.schedule(), window), want);
                }
                Flow flow;
                flow.add("fold", clean.params(reference_phase));
                for (const std::uint64_t span : {std::uint64_t{0}, std::uint64_t{1}, std::uint64_t{7},
                                                 std::uint64_t{333}, std::uint64_t{1000}, std::uint64_t{3501}}) {
                    char what[80];
                    std::snprintf(what, sizeof what, "flow, job span %llu, npol %d", static_cast<unsigned long long>(span),
                                  npol);
                    const std::unique_ptr<Plan> plan = run_flow(series, flow, span);
                    check(what, results_of(*plan, 0), want);
                    // The fold is the last node, so it kept its results itself.
                    CHECK(plan->stages().size() == 1);
                }
            }
        }
    }

    // What the numbers say, without the reference: every bin of a whole sub-integration is hit
    // 20 times, the last one has half the data, each starts where the previous one ended, and
    // each is stamped at the start of bin zero at or just before its middle.
    const PhaseModel model = clean.model();
    Series series(TimeLayout::FPT, 1, 1, clean.start, clean.rate, clean.count, wave);
    const std::vector<Profiles> got = fold_direct(series, model, clean.nbin, clean.schedule(), 777);
    CHECK(got.size() == 4u);
    CHECK(got[0].type.domain == Domain::Folded && got[0].type.layout == TimeLayout::FPT);
    CHECK(got[0].meta.duration == 1.0 && got[3].meta.duration == 0.5);
    for (std::size_t k = 0; k < got.size(); ++k) {
        const std::uint64_t seconds = k == 3 ? 500 : 1000;
        for (std::size_t bin = 0; bin < static_cast<std::size_t>(clean.nbin); ++bin) {
            CHECK(got[k].hits[bin] == seconds / static_cast<std::uint64_t>(clean.nbin));
        }
        CHECK(got[k].meta.start_time == clean.start.add_seconds(static_cast<double>(k)));
        CHECK(got[k].meta.period == clean.period);
        const Mjd middle = (got[k].meta.start_time + got[k].meta.start_time.add_seconds(got[k].meta.duration)) * 0.5;
        CHECK(got[k].meta.epoch <= middle);
        // The phase of the middle is taken from the absolute time, as dspsr takes it, and at
        // MJD 58000 a double resolves that to about a microsecond, or 1e-5 of a turn.
        CHECK(middle.seconds_since(got[k].meta.epoch) <= clean.period + 1e-6);
        const double phase = model.phi(got[k].meta.epoch);
        CHECK(std::fabs(phase - std::round(phase)) < 1e-5);
    }
}

//! Folding the same series through `flow`, with jobs of `span` samples, into the collector that
//! follows the fold; checked against `want`.
void check_on_the_edge(const char* what, Series& series, const Params& fold, const std::vector<Profiles>& want,
                       std::uint64_t span) {
    Flow flow;
    flow.add("fold", fold);
    flow.add("collect");
    const std::unique_ptr<Plan> plan = run_flow(series, flow, span);
    char named[96];
    std::snprintf(named, sizeof named, "%s, job span %llu", what, static_cast<unsigned long long>(span));
    check(named, collected(*plan, 1), want);
}

//! A sample whose middle falls exactly on the edge between two bins goes into the bin above, and
//! goes there the same way however the stream is cut up: left to the rounding of its phase it
//! would fall either way, differently from one window size to the next.
void test_on_the_edge() {
    testkit::section("fold: a sample exactly on the edge between two bins");
    const Mjd start(58000, 0, 0.0);
    const int nbin = 64;

    // Two seconds at 12500 Hz of a 0.1 s period, in one-second sub-integrations of ten periods:
    // 1250 samples a period, and the 313th and the 938th of every period, at phase 0.25 and 0.75,
    // on the edges between bins 15 and 16 and between 47 and 48. Each lower bin so holds 190
    // samples and each upper one 200.
    {
        Series series(TimeLayout::FPT, 1, 1, start, 12500.0, 25000, wave);
        const PhaseModel model = PhaseModel::fixed_period(0.1, start);
        const std::vector<Profiles> want =
            fold_plain(series, nbin, period_phase(start, 0.1, 0.0), model, {0, 12500, 25000});
        CHECK(want.size() == 2u);
        for (const Profiles& sub : want) {
            CHECK(sub.hits[15] == 190 && sub.hits[16] == 200);
            CHECK(sub.hits[47] == 190 && sub.hits[48] == 200);
            CHECK(sub.meta.duration == 1.0);
        }
        Fold::Schedule schedule;
        schedule.seconds = 1.0;
        for (const std::uint64_t window : {std::uint64_t{1}, std::uint64_t{7}, std::uint64_t{999},
                                           std::uint64_t{4096}, std::uint64_t{12500}, std::uint64_t{30000}}) {
            char what[80];
            std::snprintf(what, sizeof what, "direct, window %llu", static_cast<unsigned long long>(window));
            check(what, fold_direct(series, model, nbin, schedule, window), want);
        }
        const Params fold{{"nbin", "64"}, {"period", "0.1"}, {"epoch", "58000"}, {"subint", "1"}};
        for (const std::uint64_t span : {std::uint64_t{0}, std::uint64_t{1}, std::uint64_t{2048},
                                         std::uint64_t{4096}, std::uint64_t{8192}, std::uint64_t{40000}}) {
            check_on_the_edge("flow", series, fold, want, span);
        }
    }

    // Two hundred periods at 1000 Hz of a 0.1005 s period, in one sub-integration of 20.1 s:
    // 100.5 samples a period, so that every other period starts in the middle of a sample, and
    // the middle of the 101st sample of each of those is at phase 1.0, on the edge between the
    // last bin and the first. It goes into bin zero: of every 201 samples, bin zero holds four
    // and the last bin three, so of the 20100, 400 and 300.
    {
        Series series(TimeLayout::FPT, 1, 1, start, 1000.0, 20100, wave);
        const PhaseModel model = PhaseModel::fixed_period(0.1005, start);
        const std::vector<Profiles> want =
            fold_plain(series, nbin, period_phase(start, 0.1005, 0.0), model, {0, 20100});
        CHECK(want.size() == 1u);
        CHECK(want[0].hits[0] == 400 && want[0].hits[63] == 300);
        CHECK(want[0].meta.duration == 20.1);
        Fold::Schedule schedule;
        schedule.seconds = 20.1;
        for (const std::uint64_t window : {std::uint64_t{1}, std::uint64_t{999}, std::uint64_t{4096},
                                           std::uint64_t{30000}}) {
            char what[80];
            std::snprintf(what, sizeof what, "direct, wrap-around, window %llu",
                          static_cast<unsigned long long>(window));
            check(what, fold_direct(series, model, nbin, schedule, window), want);
        }
        const Params fold{{"nbin", "64"}, {"period", "0.1005"}, {"epoch", "58000"}, {"subint", "20.1"}};
        for (const std::uint64_t span : {std::uint64_t{0}, std::uint64_t{1}, std::uint64_t{2048},
                                         std::uint64_t{8192}, std::uint64_t{40000}}) {
            check_on_the_edge("flow, wrap-around", series, fold, want, span);
        }
    }

    // The same two seconds with the period counted from MJD 0, the default. There bin zero has
    // drifted 2.8e-7 s later by MJD 58000 (see the phase model tests), so the same samples fall
    // just short of the edges, into bins 15 and 47. That is a matter of 2e-4 of a bin: dspsr,
    // taking the time as a single double of seconds since MJD 0, cannot tell and scatters these
    // samples either way, differently from one run to the next.
    {
        Series series(TimeLayout::FPT, 1, 1, start, 12500.0, 25000, wave);
        const PhaseModel model = PhaseModel::fixed_period(0.1);
        Fold::Schedule schedule;
        schedule.seconds = 1.0;
        const std::vector<Profiles> want = fold_direct(series, model, nbin, schedule, 999);
        CHECK(want.size() == 2u);
        for (const Profiles& sub : want) {
            CHECK(sub.hits[15] == 200 && sub.hits[16] == 190);
            CHECK(sub.hits[47] == 200 && sub.hits[48] == 190);
        }
        for (const std::uint64_t window : {std::uint64_t{1}, std::uint64_t{7}, std::uint64_t{4096},
                                           std::uint64_t{12500}, std::uint64_t{30000}}) {
            char what[80];
            std::snprintf(what, sizeof what, "direct, from MJD 0, window %llu",
                          static_cast<unsigned long long>(window));
            check(what, fold_direct(series, model, nbin, schedule, window), want);
        }
        const Params fold{{"nbin", "64"}, {"period", "0.1"}, {"subint", "1"}};
        for (const std::uint64_t span : {std::uint64_t{0}, std::uint64_t{1}, std::uint64_t{2048},
                                         std::uint64_t{4096}, std::uint64_t{8192}, std::uint64_t{40000}}) {
            check_on_the_edge("flow, from MJD 0", series, fold, want, span);
        }
    }
}

void test_schedule() {
    testkit::section("fold: where sub-integrations are cut");
    // The start of the search-mode fixtures: 10666.6666 s into the day, at 12500 Hz. With 64
    // bins some samples sit exactly on bin edges (see test_on_the_edge); 50 keeps every sample
    // clear of them.
    const Mjd start(58000, 10666, 0.666569490917027);
    const double rate = 12500.0;
    const int nbin = 50;
    const std::uint64_t count = 12288;
    Series series(TimeLayout::FPT, 2, 2, start, rate, count, wave);
    const PhaseModel model = PhaseModel::fixed_period(0.1, start);
    const PhaseAt phi = period_phase(start, 0.1, 0.0);

    // Whole seconds are counted from the start of the day. One-second sub-integrations begin at
    // 10667.0, 10668.0, ...: the first gets the 0.3334 s up to 10667.0, which is 4167.88 samples,
    // so 4168 of them, the nearest sample to 10667.0 being the 4168th; the second gets the other
    // 8120.
    {
        Fold::Schedule schedule;
        schedule.seconds = 1.0;
        const std::vector<Profiles> got = fold_direct(series, model, nbin, schedule, 1000);
        check("1 s", got, fold_plain(series, nbin, phi, model, {0, 4168, count}));
        CHECK(got.size() == 2u);
        CHECK(got[0].meta.duration == 4168.0 / rate);
        CHECK(got[1].meta.duration == 8120.0 / rate);
        CHECK(got[1].meta.start_time == start.add_seconds(4168.0 / rate));
    }
    {
        // Any other length is counted from the start of the data.
        Fold::Schedule schedule;
        schedule.seconds = 0.5;
        const std::vector<Profiles> got = fold_direct(series, model, nbin, schedule, 1000);
        check("0.5 s", got, fold_plain(series, nbin, phi, model, {0, 6250, count}));
        CHECK(got.size() == 2u);
        CHECK(got[0].meta.duration == 0.5);
        CHECK(got[1].meta.duration == 6038.0 / rate);
    }
    {
        // An epoch moves the schedule: the quarter second before it is not folded.
        Fold::Schedule schedule;
        schedule.seconds = 0.5;
        schedule.epoch = start.add_seconds(0.25);
        check("0.5 s from an epoch", fold_direct(series, model, nbin, schedule, 1000),
              fold_plain(series, nbin, phi, model, {3125, 9375, count}));
    }
    {
        // A fraction of a second is counted from the start of the data.
        Fold::Schedule schedule;
        schedule.seconds = 0.3;
        check("0.3 s", fold_direct(series, model, nbin, schedule, 1000),
              fold_plain(series, nbin, phi, model, {0, 3750, 7500, 11250, count}));
    }
    {
        // In turns of a constant period, also from the start of the data: a pulse is 1250 samples.
        Fold::Schedule schedule;
        schedule.turns = 1;
        const std::vector<Profiles> got = fold_direct(series, model, nbin, schedule, 1000);
        check("one turn", got, fold_plain(series, nbin, phi, model, every(1250, count)));
        CHECK(got.size() == 10u);
        schedule.turns = 4;
        check("four turns", fold_direct(series, model, nbin, schedule, 1000),
              fold_plain(series, nbin, phi, model, every(5000, count)));
    }
}

void test_predictor() {
    testkit::section("fold: with a predictor");
    auto polyco = std::make_shared<const Polyco>(Polyco::load(kPolyco));
    // A minute into the first polynomial set: 10 Hz, slowing down at -1e-10 Hz/s.
    const Mjd start = polyco->sets()[0].reference_time.add_seconds(60.0);
    const double rate = 1000.0;
    const int nbin = 100;
    const std::uint64_t count = 100000;
    Series series(TimeLayout::TFP, 2, 1, start, rate, count, wave);
    const PhaseAt phi = [polyco](const Mjd& time) { return polyco->phase(time).frac; };

    for (const double reference_phase : {0.0, 0.25}) {
        const PhaseModel model = PhaseModel::from_predictor(polyco, reference_phase);
        const PhaseAt at_reference = [polyco, reference_phase](const Mjd& time) {
            return polyco->phase(time).frac - reference_phase;
        };

        // Thirty seconds each: the start is a whole multiple of thirty seconds into the day, so
        // the schedule begins with the data.
        Fold::Schedule schedule;
        schedule.seconds = 30.0;
        const std::vector<std::uint64_t> starts{0, 30000, 60000, 90000, count};
        check("30 s", fold_direct(series, model, nbin, schedule, 4097), fold_plain(series, nbin, at_reference, model, starts));
        // A number of seconds that is not whole is counted from the start of the data as well.
        schedule.seconds = 7.5;
        check("7.5 s", fold_direct(series, model, nbin, schedule, 1000),
              fold_plain(series, nbin, at_reference, model, every(7500, count)));

        // One pulse each: the schedule starts at the first turn of the reference phase, which is
        // after the start of the data unless the phase happens to be below the reference phase.
        Phase first = polyco->phase(start);
        if (first.frac > reference_phase) {
            ++first.turns;
        }
        const Phase origin(first.turns, reference_phase);
        std::vector<std::uint64_t> pulses;
        for (std::uint64_t k = 0;; ++k) {
            Phase at = origin;
            at += static_cast<double>(k);
            const std::int64_t sample =
                static_cast<std::int64_t>(std::rint(polyco->iphase(at).seconds_since(start) * rate));
            if (sample >= static_cast<std::int64_t>(count)) {
                break;
            }
            pulses.push_back(sample > 0 ? static_cast<std::uint64_t>(sample) : 0);
        }
        pulses.push_back(count);
        Fold::Schedule in_turns;
        in_turns.turns = 1;
        const std::vector<Profiles> got = fold_direct(series, model, nbin, in_turns, 1000);
        check("one turn", got, fold_plain(series, nbin, at_reference, model, pulses));
        CHECK(got.size() == pulses.size() - 1);
    }

    // The same through the registry and the runtime, with the polyco read from its file.
    Flow flow;
    flow.add("fold", Params{{"nbin", "100"}, {"polyco", kPolyco}, {"subint", "30"}});
    const std::unique_ptr<Plan> plan = run_flow(series, flow, 4097);
    const PhaseModel model = PhaseModel::from_predictor(polyco);
    check("flow", results_of(*plan, 0),
          fold_plain(series, nbin, phi, model, {0, 30000, 60000, 90000, count}));
}

void test_outside_polyco() {
    testkit::section("fold: outside the polyco");
    auto polyco = std::make_shared<const Polyco>(Polyco::load(kPolyco));
    // Eight hours after the reference time of the second set is past everything it covers.
    const Mjd start = polyco->sets()[1].reference_time.add_seconds(8.0 * 3600.0);
    Series series(TimeLayout::FPT, 1, 1, start, 1000.0, 1000, wave);
    Fold::Schedule schedule;
    schedule.seconds = 30.0;
    Fold fold(PhaseModel::from_predictor(polyco), 50, schedule);
    Observation meta = series.observation();
    static_cast<void>(fold.contract(series.info(), meta));
    Signal in;
    CHECK(series.read(0, 1000, in));
    ErrorCode code = ErrorCode::InvalidArgument;
    const std::string message = thrown([&] { fold.accumulate(in); }, &code);
    CHECK(code == ErrorCode::OutOfRange);
    CHECK(!message.empty());
    // The fold is none the worse for it: reset, and it starts over.
}

void test_weights() {
    testkit::section("fold: weights");
    const Clean clean;
    // Invalid where it hurts: the second polarization at sample 5, the first at sample 7, and
    // channel 1 in both polarizations at sample 1005.
    const auto weight = [](int chan, int pol, std::uint64_t i) {
        return (i == 5 && pol == 1) || (i == 7 && pol == 0) || (i == 1005 && chan == 1) ? 0 : 1;
    };
    for (const TimeLayout layout : {TimeLayout::FPT, TimeLayout::TFP}) {
        Series series(layout, 2, 2, clean.start, clean.rate, clean.count, wave, weight);
        const PhaseModel model = clean.model();
        const std::vector<Profiles> want =
            fold_plain(series, clean.nbin, period_phase(clean.start, clean.period, 0.0), model, clean.starts);
        // The first sub-integration lacks sample 7 in the first plane, where the duration is counted.
        CHECK(want[0].meta.duration == 999.0 / clean.rate);
        check("direct", fold_direct(series, model, clean.nbin, clean.schedule(), 333), want);
        // The first plane kept sample 5 and lost sample 7; the second polarization lost sample 5.
        const std::size_t bin5 = static_cast<std::size_t>(5 * clean.nbin) / 100;
        const std::size_t bin7 = static_cast<std::size_t>(7 * clean.nbin) / 100;
        const std::size_t second_polarization = static_cast<std::size_t>(2 * clean.nbin);
        CHECK(want[0].hits[bin5] == 20);
        CHECK(want[0].hits[bin7] == 19);
        CHECK(want[0].hits[second_polarization + bin5] == 19);
        CHECK(want[0].hits[second_polarization + bin7] == 20);
        Flow flow;
        flow.add("fold", clean.params());
        const std::unique_ptr<Plan> plan = run_flow(series, flow, 777);
        check("flow", results_of(*plan, 0), want);
    }
}

void test_sinks() {
    testkit::section("fold: results go to the sinks downstream");
    const Clean clean;
    Series series(TimeLayout::FPT, 2, 1, clean.start, clean.rate, clean.count, wave);
    const PhaseModel model = clean.model();
    const std::vector<Profiles> want =
        fold_plain(series, clean.nbin, period_phase(clean.start, clean.period, 0.0), model, clean.starts);

    Flow flow;
    flow.add("fold", clean.params());
    flow.add("collect");
    const std::unique_ptr<Plan> plan = run_flow(series, flow, 333);
    CHECK(plan->stages().size() == 2);
    CHECK(plan->stages()[1].sink);
    check("collected", collected(*plan, 1), want);
    // While a sink takes the results, the fold keeps none.
    CHECK(results_of(*plan, 0).empty());
    // Each result is one period, with bins for samples: 50 bins in 0.1 s.
    for (const double rate : dynamic_cast<const Collector&>(*plan->stages()[1].node).rates()) {
        CHECK(rate == 500.0);
    }
    CHECK(plan->describe().find("sink") != std::string::npos);

    // A fan-out: two sinks both take every result.
    Flow forked;
    forked.add("fold", clean.params());
    forked.add("collect");
    forked.add("collect", {}, "fold#1");
    const std::unique_ptr<Plan> both = run_flow(series, forked, 1000);
    check("first sink", collected(*both, 1), want);
    check("second sink", collected(*both, 2), want);
    CHECK(both->describe().find("collect ; collect") != std::string::npos);
}

void test_finish_and_reset() {
    testkit::section("fold: finish and reset");
    const Clean clean;
    Series series(TimeLayout::FPT, 1, 1, clean.start, clean.rate, clean.count, wave);
    Fold fold(clean.model(), clean.nbin, clean.schedule());
    Observation meta = series.observation();
    static_cast<void>(fold.contract(series.info(), meta));

    // Nothing folded: finish has nothing to deliver, and neither has a second finish.
    fold.finish();
    fold.finish();
    CHECK(fold.results().empty());

    // The first sub-integration is delivered as soon as it is complete; the second, at finish,
    // however short it is.
    Signal in;
    CHECK(series.read(0, 1500, in));
    fold.accumulate(in);
    CHECK(fold.results().size() == 1u);
    fold.finish();
    CHECK(fold.results().size() == 2u);
    CHECK(fold.results()[1].meta.duration == 0.5);
    fold.finish();
    CHECK(fold.results().size() == 2u);

    // A reset hands over what was being integrated and starts over from the next window: the
    // sub-integration it was in is then continued from where the schedule says, with a start
    // time that predates its data.
    CHECK(series.read(1500, 1200, in));
    fold.accumulate(in);
    CHECK(fold.results().size() == 3u);   // The second, complete at sample 2000.
    fold.reset();
    CHECK(fold.results().size() == 4u);
    CHECK(fold.results()[3].meta.duration == 0.7);
    CHECK(series.read(2700, 800, in));
    fold.accumulate(in);
    CHECK(fold.results().size() == 5u);
    CHECK(fold.results()[4].meta.duration == 0.3);
    CHECK(fold.results()[4].meta.start_time == clean.start.add_seconds(2.0));
    fold.finish();
    CHECK(fold.results().size() == 6u);
    CHECK(fold.results()[5].meta.duration == 0.5);
    std::uint64_t hits = 0;
    for (const Profiles& sub : fold.results()) {
        for (const std::uint32_t hit : sub.hits) {
            hits += hit;
        }
    }
    CHECK(hits == clean.count);
}

//! The sum of every byte of the DATA column of a search-mode file.
std::uint64_t file_sum(const std::string& path) {
    fitsfile* fits = nullptr;
    int status = 0;
    fits_open_file(&fits, path.c_str(), READONLY, &status);
    char subint[] = "SUBINT";
    fits_movnam_hdu(fits, BINARY_TBL, subint, 0, &status);
    long rows = 0;
    fits_get_num_rows(fits, &rows, &status);
    int column = 0;
    int type = 0;
    long repeat = 0;
    long width = 0;
    char data[] = "DATA";
    fits_get_colnum(fits, CASESEN, data, &column, &status);
    fits_get_coltype(fits, column, &type, &repeat, &width, &status);
    std::vector<unsigned char> bytes(static_cast<std::size_t>(rows * repeat * width));
    int any_null = 0;
    fits_read_col_byt(fits, column, 1, 1, static_cast<long>(bytes.size()), 0, bytes.data(), &any_null, &status);
    fits_close_file(fits, &status);
    CHECK(status == 0);
    std::uint64_t sum = 0;
    for (const unsigned char byte : bytes) {
        sum += byte;
    }
    return sum;
}

void test_file() {
    testkit::section("fold: a PSRFITS file through the runtime");
    // Without an epoch the phase comes from MJD 0, as dspsr does by default. That leaves a
    // little noise in it, so bins are not compared here; the totals are, and they are exact.
    const std::string path = kData + "psrfits/search_8bit_1pol.fits";
    const std::uint64_t sum = file_sum(path);
    CHECK(sum > 0);
    const double rate = 12500.0;
    const std::vector<std::uint64_t> one_second{4168, 8120};    // Samples per sub-integration with -L 1.
    const std::vector<std::uint64_t> half_second{6250, 6038};   // ... and with -L 0.5.
    for (const auto& run : {std::make_pair(Params{{"nbin", "64"}, {"period", "0.1"}, {"subint", "1"}}, &one_second),
                            std::make_pair(Params{{"nbin", "64"}, {"polyco", kPolyco}, {"subint", "0.5"}}, &half_second)}) {
        for (const std::uint64_t span : {std::uint64_t{0}, std::uint64_t{1000}, std::uint64_t{12289}}) {
            PsrfitsSearchSource source(path);
            Flow flow;
            flow.add("fold", run.first);
            const std::unique_ptr<Plan> plan = run_flow(source, flow, span);
            const std::vector<Profiles>& got = results_of(*plan, 1);
            CHECK(plan->stages().size() == 2);   // unpack was inserted before the fold
            CHECK(plan->stages()[0].kind == "unpack" && plan->stages()[0].auto_inserted);
            CHECK(got.size() == 2u);
            CHECK(got[0].type.nchan == 8 && got[0].nbin == 64);
            std::uint64_t total = 0;
            for (std::size_t k = 0; k < got.size() && k < 2; ++k) {
                const Profiles& sub = got[k];
                // The rate is 1 / 80 us, which is not a whole number, so the duration is compared
                // through the number of samples it stands for.
                CHECK(std::rint(sub.meta.duration * rate) == static_cast<double>((*run.second)[k]));
                std::uint64_t hits = 0;
                for (const std::uint32_t hit : sub.hits) {
                    hits += hit;
                }
                CHECK(hits == (*run.second)[k] * sub.type.planes());   // One hit count per channel.
                for (const float value : sub.sums) {
                    total += static_cast<std::uint64_t>(value);
                }
            }
            CHECK(total == sum);
        }
    }
}

void test_errors() {
    testkit::section("fold: bad input");
    const Clean clean;
    Series series(TimeLayout::FPT, 1, 1, clean.start, clean.rate, clean.count, wave);
    Observation meta = series.observation();

    // Powers are needed; a type mismatch lets the planner insert what is missing.
    SignalType baseband = series.info();
    baseband.domain = Domain::Baseband;
    ErrorCode code = ErrorCode::InvalidArgument;
    std::string message =
        thrown([&] { static_cast<void>(Fold(clean.model(), clean.nbin, clean.schedule()).contract(baseband, meta)); },
               &code);
    CHECK(code == ErrorCode::InvalidState);
    CHECK(message == "fold: needs Detected input, got Baseband/FPT[1,1,1]");

    Fold::Schedule schedule = clean.schedule();
    message = thrown([&] { static_cast<void>(Fold(PhaseModel(), clean.nbin, schedule)); }, &code);
    CHECK(message.find("fold: no period or predictor to fold with") != std::string::npos);
    message = thrown([&] { static_cast<void>(Fold(clean.model(), 0, schedule)); }, &code);
    CHECK(message.find("number of phase bins must be positive") != std::string::npos);
    code = ErrorCode::InvalidArgument;
    message = thrown([&] { static_cast<void>(Fold(clean.model(), clean.nbin, Fold::Schedule{})); }, &code);
    CHECK(code == ErrorCode::InvalidArgument);
    CHECK(message.find("either in seconds (subint) or in turns (turns)") != std::string::npos);
    Fold::Schedule both = schedule;
    both.turns = 1;
    message = thrown([&] { static_cast<void>(Fold(clean.model(), clean.nbin, both)); }, &code);
    CHECK(message.find("either in seconds (subint) or in turns (turns)") != std::string::npos);

    NodeRegistry nodes;
    phasotron::register_builtin_nodes(nodes);
    const auto make = [&](const Params& params) { return nodes.create("fold", params, "fold#1"); };
    message = thrown([&] { static_cast<void>(make(Params{{"period", "0.1"}, {"subint", "1"}})); });
    CHECK(message.find("fold#1: missing parameter nbin") != std::string::npos);
    message = thrown([&] { static_cast<void>(make(Params{{"nbin", "8"}, {"period", "0.1"}})); });
    CHECK(message.find("fold#1: give the length of a sub-integration") != std::string::npos);
    message = thrown(
        [&] { static_cast<void>(make(Params{{"nbin", "8"}, {"period", "0.1"}, {"polyco", kPolyco}, {"subint", "1"}})); });
    CHECK(message.find("exactly one of them") != std::string::npos);
    message = thrown([&] { static_cast<void>(make(Params{{"nbin", "8"}, {"subint", "1"}})); });
    CHECK(message.find("exactly one of them") != std::string::npos);
    message = thrown([&] { static_cast<void>(make(Params{{"nbin", "8"}, {"period", "abc"}, {"subint", "1"}})); });
    CHECK(message.find("fold#1: parameter period must be a number, got 'abc'") != std::string::npos);

    // Only a sink can take what a fold produces, and a sink takes nothing else.
    Flow stream_after_fold;
    stream_after_fold.add("fold", clean.params());
    stream_after_fold.add("boxcar", {{"n", "4"}});
    code = ErrorCode::InvalidArgument;
    message = thrown([&] { static_cast<void>(run_flow(series, stream_after_fold, 100)); }, &code);
    CHECK(message.find("error[flow]: boxcar#1 is fed by fold#1, which produces sub-integrations one at a time") !=
          std::string::npos);
    CHECK(message.find("path: source -> fold#1 -> boxcar#1") != std::string::npos);

    PsrfitsSearchSource source(kData + "psrfits/search_8bit_1pol.fits");
    Flow sink_on_data;
    sink_on_data.add("collect");
    code = ErrorCode::InvalidArgument;
    message = thrown([&] { static_cast<void>(run_flow(source, sink_on_data, 1024)); }, &code);
    // The planner would unpack and fold for the sink, but a fold needs to be told how.
    CHECK(message.find("error[flow]: fold#auto2: missing parameter nbin") != std::string::npos);
    CHECK(message.find("path: source -> unpack#auto1 -> fold#auto2") != std::string::npos);

    // Without the conversions registered the planner says what is missing.
    NodeRegistry bare_nodes;
    phasotron::register_builtin_nodes(bare_nodes);
    add_collector(bare_nodes);
    Flow plain;
    plain.add("collect");
    code = ErrorCode::InvalidArgument;
    message = thrown([&] { static_cast<void>(Planner{}.plan(plain, series, bare_nodes)); }, &code);
    CHECK(code == ErrorCode::InvalidState);
    CHECK(message.find("error[flow]: collect#1: needs Folded input, got Detected/FPT[1,1,1]") != std::string::npos);
    CHECK(message.find("no conversion from Detected to Folded is registered") != std::string::npos);

    // A sink fed by another sink, which produces nothing.
    Flow chain;
    chain.add("fold", clean.params());
    chain.add("collect");
    chain.add("collect");
    message = thrown([&] { static_cast<void>(run_flow(series, chain, 100)); }, &code);
    CHECK(message.find("error[flow]: collect#2 takes the results of a fold (or another reduce node), but collect#1 "
                       "produces a stream of samples") != std::string::npos);

    // A sink fed by a stream of samples: the type check gets there first, and says where.
    PsrfitsSearchSource raw(kData + "psrfits/search_8bit_1pol.fits");
    Flow on_unpack;
    on_unpack.add("unpack");
    on_unpack.add("collect");
    code = ErrorCode::InvalidArgument;
    message = thrown([&] { static_cast<void>(Planner{}.plan(on_unpack, raw, bare_nodes)); }, &code);
    CHECK(code == ErrorCode::InvalidState);
    CHECK(message.find("error[flow]: collect#1: needs Folded input, got Detected/TFP[8,1,1]") != std::string::npos);
    CHECK(message.find("path: source -> unpack#1 -> collect#1") != std::string::npos);
}

} // namespace

int main() {
    test_clean_numbers();
    test_on_the_edge();
    test_schedule();
    test_predictor();
    test_outside_polyco();
    test_weights();
    test_sinks();
    test_finish_and_reset();
    test_file();
    test_errors();
    return testkit::report("fold");
}
