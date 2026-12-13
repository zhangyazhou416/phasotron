// Tests for the processing-flow model: SignalType, Flow, Planner and the single-threaded Runtime.
//
// The chain under test is boxcar | downsample | square | histogram. Its toy nodes exercise every
// part of the window contract, and an independent reference computes the same chain over the whole
// stream at once. The central claim is that the folded result does not depend on how the stream
// was cut into jobs.

#include "check.hpp"
#include "toy_nodes.hpp"

#include "phasotron/core/signal.hpp"
#include "phasotron/pipeline/flow.hpp"
#include "phasotron/pipeline/plan.hpp"
#include "phasotron/pipeline/runtime.hpp"

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace {

using phasotron::Domain;
using phasotron::Error;
using phasotron::ErrorCode;
using phasotron::Flow;
using phasotron::NodeRegistry;
using phasotron::Plan;
using phasotron::Planner;
using phasotron::Rational;
using phasotron::SignalType;
using phasotron::TimeLayout;

struct Settings {
    std::uint64_t n = 4;       // boxcar length
    std::uint64_t q = 2;       // downsampling factor
    std::uint64_t nbin = 8;
    std::uint64_t subint = 7;
};

//! Folded sums and hit counts of the whole chain.
struct Folded {
    std::vector<std::vector<double>> sums;
    std::vector<std::vector<std::uint64_t>> hits;
};

//! The reference: the chain computed over the whole stream in one go, with no jobs or windows.
//! The first n-1 boxcar outputs depend on samples before the stream started and carry weight 0.
Folded reference(const toy::Ramp& source, const Settings& settings) {
    Folded folded;
    const std::uint64_t count = source.count();
    for (int pol = 0; pol < source.npol(); ++pol) {
        for (int chan = 0; chan < source.nchan(); ++chan) {
            const double offset = 100.0 * chan + 1000.0 * pol;
            for (std::uint64_t m = 0; m * settings.q < count; ++m) {
                const std::uint64_t at = m * settings.q;
                if (at + 1 < settings.n) {
                    continue;
                }
                double value = 0.0;
                bool valid = true;
                for (std::uint64_t k = 0; k < settings.n; ++k) {
                    value += static_cast<double>(at - k) + offset;
                    valid = valid && source.valid(at - k);
                }
                if (!valid) {
                    continue;
                }
                value *= value;
                const std::size_t sub = static_cast<std::size_t>(m / settings.subint);
                while (folded.sums.size() <= sub) {
                    folded.sums.emplace_back(settings.nbin, 0.0);
                    folded.hits.emplace_back(settings.nbin, 0);
                }
                const std::size_t bin = static_cast<std::size_t>(m % settings.nbin);
                folded.sums[sub][bin] += value;
                ++folded.hits[sub][bin];
            }
        }
    }
    return folded;
}

Flow chain(const Settings& settings) {
    Flow flow;
    flow.add("boxcar", {{"n", std::to_string(settings.n)}});
    flow.add("downsample", {{"q", std::to_string(settings.q)}});
    flow.add("square");
    flow.add("histogram", {{"nbin", std::to_string(settings.nbin)}, {"subint", std::to_string(settings.subint)}});
    return flow;
}

NodeRegistry registry() {
    NodeRegistry nodes;
    toy::register_all(nodes);
    return nodes;
}

Plan compile(const Flow& flow, const phasotron::Source& source, std::uint64_t job_span,
             bool auto_insert = false) {
    NodeRegistry nodes = registry();
    Planner planner;
    planner.options().job_span = job_span;
    planner.options().auto_insert = auto_insert;
    planner.add_converter(Domain::Baseband, Domain::Detected, "square");
    return planner.plan(flow, source, nodes);
}

const toy::Histogram& histogram(const Plan& plan) {
    return dynamic_cast<const toy::Histogram&>(*plan.stages().back().node);
}

Folded run(toy::Ramp& source, std::uint64_t job_span) {
    Plan plan = compile(chain(Settings{}), source, job_span);
    phasotron::Runtime runtime(plan);
    runtime.run(source);
    const toy::Histogram& result = histogram(plan);
    return Folded{result.sums(), result.hits()};
}

bool same(const Folded& got, const Folded& want) {
    return got.sums == want.sums && got.hits == want.hits;
}

//! Report the first differing sub-integration of two folded results.
void report_difference(const char* what, const Folded& got, const Folded& want) {
    std::printf("   %s: got %zu sub-integrations, want %zu\n", what, got.sums.size(), want.sums.size());
    for (std::size_t sub = 0; sub < std::min(got.sums.size(), want.sums.size()); ++sub) {
        for (std::size_t bin = 0; bin < got.sums[sub].size(); ++bin) {
            if (got.sums[sub][bin] != want.sums[sub][bin] || got.hits[sub][bin] != want.hits[sub][bin]) {
                std::printf("   first difference at sub %zu bin %zu: got %.0f (%llu hits), want %.0f (%llu hits)\n",
                            sub, bin, got.sums[sub][bin],
                            static_cast<unsigned long long>(got.hits[sub][bin]), want.sums[sub][bin],
                            static_cast<unsigned long long>(want.hits[sub][bin]));
                return;
            }
        }
    }
}

//! Keeping every q-th sample, and every q'-th of those, is keeping every q*q'-th sample. A product
//! over eight is left alone: a fusion may say no.
const Planner::Fusion kThinning = [](phasotron::Params& downstream, const phasotron::Params& upstream) {
    const std::uint64_t a = std::stoull(downstream.at("q"));
    const std::uint64_t b = std::stoull(upstream.at("q"));
    if (a * b > 8) {
        return false;
    }
    downstream["q"] = std::to_string(a * b);
    return true;
};

//! compile() with the fusion of the downsamplings registered.
Plan compile_fused(const Flow& flow, const phasotron::Source& source, bool fuse = true) {
    NodeRegistry nodes = registry();
    Planner planner;
    planner.options().job_span = 8;
    planner.options().auto_insert = true;
    planner.options().fuse = fuse;
    planner.add_converter(Domain::Baseband, Domain::Detected, "square");
    planner.add_fusion("downsample", "downsample", kThinning);
    return planner.plan(flow, source, nodes);
}

//! Run `plan` over `source`.
void execute(Plan& plan, toy::Ramp& source) {
    phasotron::Runtime runtime(plan);
    runtime.run(source);
}

//! The folded result of running `plan` over `source`.
Folded folded(Plan& plan, toy::Ramp& source) {
    execute(plan, source);
    const toy::Histogram& result = histogram(plan);
    return Folded{result.sums(), result.hits()};
}

//! The histogram of the stage `at`.
const toy::Histogram& histogram_at(const Plan& plan, std::size_t at) {
    return dynamic_cast<const toy::Histogram&>(*plan.stages()[at].node);
}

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

void test_signal_types() {
    testkit::section("signal types");
    CHECK(phasotron::make_rational(6, 4) == Rational{3, 2});
    CHECK(phasotron::make_rational(0, 7) == Rational{0, 1});
    CHECK(Rational{1, 1024} * Rational{2, 3} == Rational{1, 1536});
    CHECK(phasotron::to_string(Rational{1, 2}) == "1/2");
    CHECK(phasotron::to_string(Rational{1, 1}) == "1");
}

void test_geometry() {
    testkit::section("window geometry");
    toy::Ramp source(64);
    Plan plan = compile(chain(Settings{}), source, 16);

    CHECK(plan.job_span() == 16);
    CHECK(plan.lookback() == 3);
    CHECK(plan.stages().size() == 4);

    const Plan::Stage& boxcar = plan.stages()[0];
    const Plan::Stage& downsample = plan.stages()[1];
    const Plan::Stage& square = plan.stages()[2];
    const Plan::Stage& histogram = plan.stages()[3];

    CHECK(boxcar.contract.lookback == 3);
    CHECK(boxcar.window_capacity == 19);   // 3 of history + 16 new
    CHECK(boxcar.span_capacity == 16);
    CHECK(boxcar.contract.weights == phasotron::WeightRule::Dilate);

    CHECK(downsample.contract.ratio == Rational{1, 2});
    CHECK(downsample.in_rate == Rational{1, 1});
    CHECK(downsample.out_rate == Rational{1, 2});
    CHECK(downsample.window_capacity == 16);
    CHECK(downsample.span_capacity == 8);

    CHECK(square.in_rate == Rational{1, 2});
    CHECK(square.window_capacity == 8);
    CHECK(square.span_capacity == 8);
    CHECK(square.in_type.domain == Domain::Baseband);
    CHECK(square.out_type.domain == Domain::Detected);

    CHECK(histogram.reduce);
    CHECK(histogram.upstream == 2);

    CHECK(plan.describe().find("job = 16 src samples") != std::string::npos);
}

void test_job_span_choice() {
    testkit::section("job span selection");
    toy::Ramp source(64);

    // 3 is not a multiple of the downsampling factor, so it is rounded up to 4.
    CHECK(compile(chain(Settings{}), source, 3).job_span() == 4);

    // Automatic: bounded below by the default floor, far above 20 x lookback = 60.
    const Plan automatic = compile(chain(Settings{}), source, 0);
    CHECK(automatic.job_span() == Planner::Options{}.min_job_span);

    // A node that wants at least 100 input samples per call gets them.
    NodeRegistry nodes = registry();
    Planner planner;
    planner.options().min_job_span = 1;
    Flow flow;
    flow.add("boxcar", {{"n", "4"}, {"min_window", "100"}});
    flow.add("downsample", {{"q", "2"}});
    const Plan wide = planner.plan(flow, source, nodes);
    CHECK(wide.job_span() == 100);
    CHECK(wide.stages()[0].span_capacity == 100);

    // A long lookback drives the span up so that at most 5% is recomputed.
    Planner long_planner;
    Flow long_flow;
    long_flow.add("boxcar", {{"n", "40000"}});
    long_flow.add("square");
    long_planner.options().min_job_span = 1;
    const Plan long_plan = long_planner.plan(long_flow, source, nodes);
    CHECK(long_plan.job_span() == 20 * 39999);

    // A chain of rational rates stays exact.
    Planner rates;
    Flow stepped;
    stepped.add("downsample", {{"q", "3"}});
    stepped.add("downsample", {{"q", "5"}});
    rates.options().job_span = 7;
    CHECK(rates.plan(stepped, source, nodes).job_span() == 15);
}

void test_result_is_independent_of_job_span() {
    testkit::section("result does not depend on the job span");
    const Settings settings{4, 2, 8, 7};

    // A length that is not a multiple of any of the job spans, so the last job is always short.
    toy::Ramp source(37);
    const Folded want = reference(source, settings);
    CHECK(!want.sums.empty());

    for (const std::uint64_t span : {std::uint64_t{0}, std::uint64_t{4}, std::uint64_t{8},
                                     std::uint64_t{16}, std::uint64_t{64}, std::uint64_t{1000}}) {
        const Folded got = run(source, span);
        CHECK(same(got, want));
        if (!same(got, want)) {
            std::printf("   job span %llu differs\n", static_cast<unsigned long long>(span));
        }
    }
    CHECK(run(source, 4).sums.size() == 1 + 18 / 7);
}

void test_stream_of_unknown_length() {
    testkit::section("stream of unknown length");
    const Settings settings{3, 2, 4, 5};
    toy::Ramp counted(50, TimeLayout::FPT, 1, 1, {}, true);
    toy::Ramp uncounted(50, TimeLayout::FPT, 1, 1, {}, false);
    const Folded want = reference(counted, settings);

    Plan plan = compile(chain(settings), uncounted, 8);
    phasotron::Runtime runtime(plan);
    runtime.run(uncounted);
    const toy::Histogram& result = histogram(plan);
    CHECK(same(Folded{result.sums(), result.hits()}, want));
}

void test_weights() {
    testkit::section("weights");
    const Settings settings{4, 2, 8, 7};
    toy::Ramp clean(120);
    toy::Ramp gappy(120, TimeLayout::FPT, 1, 1, {0, 9, 10, 11, 40, 119});

    CHECK(same(run(clean, 16), reference(clean, settings)));
    CHECK(!same(run(gappy, 16), reference(clean, settings)));
    for (const std::uint64_t span : {std::uint64_t{4}, std::uint64_t{16}, std::uint64_t{1000}}) {
        CHECK(same(run(gappy, span), reference(gappy, settings)));
    }

    // A source that says nothing about which samples are valid. The first n-1 outputs of the
    // boxcar still depend on samples before the stream started, so the node that looks back
    // weighs its input from there on: they are left out of the fold as they are with a source
    // that brings weights.
    toy::Ramp bare(37, TimeLayout::FPT, 1, 1, {}, true, false);
    toy::Ramp bare_fpt(37, TimeLayout::TFP, 2, 2, {}, true, false);
    for (const std::uint64_t span : {std::uint64_t{4}, std::uint64_t{8}, std::uint64_t{1000}}) {
        CHECK(same(run(bare, span), reference(bare, settings)));
    }
    {
        Plan plan = compile(chain(settings), bare_fpt, 8);
        phasotron::Runtime runtime(plan);
        runtime.run(bare_fpt);
        CHECK(same(Folded{histogram(plan).sums(), histogram(plan).hits()}, reference(bare_fpt, settings)));
    }
}

void test_planes_and_layouts() {
    testkit::section("planes and layouts");
    const Settings settings{4, 2, 8, 7};
    for (const TimeLayout layout : {TimeLayout::FPT, TimeLayout::TFP}) {
        toy::Ramp source(61, layout, 2, 2, {3, 20, 21});
        const Folded want = reference(source, settings);
        CHECK(want.sums.size() == 5);   // 31 samples survive downsampling, 5 sub-integrations of 7
        for (const std::uint64_t span : {std::uint64_t{4}, std::uint64_t{16}, std::uint64_t{1000}}) {
            const Folded got = run(source, span);
            if (!same(got, want)) {
                std::printf("   %s layout, job span %llu\n",
                            layout == TimeLayout::FPT ? "FPT" : "TFP",
                            static_cast<unsigned long long>(span));
                report_difference("planes", got, want);
            }
            CHECK(same(got, want));
        }
        Plan plan = compile(chain(settings), source, 16);
        CHECK(plan.stages()[0].in_data.bytes() == 2 * 2 * 19 * sizeof(float));
    }
}

void test_type_errors() {
    testkit::section("type errors are reported with a path");
    toy::Ramp source(16);
    Flow skipping_detect;
    skipping_detect.add("boxcar", {{"n", "4"}});
    skipping_detect.add("histogram", {{"nbin", "4"}, {"subint", "3"}});

    ErrorCode code = ErrorCode::InvalidArgument;
    const std::string strict = thrown([&] { static_cast<void>(compile(skipping_detect, source, 16, false)); }, &code);
    CHECK(code == ErrorCode::InvalidState);
    CHECK(strict.find("needs Detected input, got Baseband") != std::string::npos);
    CHECK(strict.find("path: source -> boxcar#1 -> histogram#1") != std::string::npos);
    CHECK(strict.find("automatic insertion is disabled") != std::string::npos);

    // Raw data cannot be windowed until the unpack node exists.
    struct RawStub : public phasotron::Source {
        const SignalType& info() const override { return type; }
        const phasotron::Observation& observation() const override { return meta; }
        phasotron::SourceCaps caps() const override { return {true, false, 1}; }
        std::uint64_t total_samples() const override { return 16; }
        bool read(std::uint64_t, std::uint64_t, phasotron::Signal&) override { return false; }
        SignalType type;
        phasotron::Observation meta;
    } raw;

    Flow on_raw;
    on_raw.add("boxcar", {{"n", "4"}});
    code = ErrorCode::InvalidArgument;
    const std::string unpacked = thrown([&] { static_cast<void>(compile(on_raw, raw, 16)); }, &code);
    CHECK(code == ErrorCode::NotImplemented);
    CHECK(unpacked.find("is not supported yet") != std::string::npos);
}

void test_auto_insert() {
    testkit::section("automatic insertion");
    toy::Ramp source(40);
    Flow skipping_detect;
    skipping_detect.add("boxcar", {{"n", "4"}});
    skipping_detect.add("histogram", {{"nbin", "8"}, {"subint", "7"}});

    // Without a registered conversion the mismatch is an error that says so.
    NodeRegistry nodes = registry();
    Planner plain;
    plain.options().job_span = 8;
    Flow plain_flow = skipping_detect;
    const std::string missing = thrown([&] { static_cast<void>(plain.plan(plain_flow, source, nodes)); });
    CHECK(missing.find("no conversion from Baseband to Detected is registered") != std::string::npos);

    // With one, the planner inserts the node and the result matches the reference for the
    // same chain, which here has no downsampling.
    Plan plan = compile(skipping_detect, source, 8, true);
    CHECK(plan.stages().size() == 3);
    CHECK(plan.stages()[1].kind == "square");
    CHECK(plan.stages()[1].auto_inserted);
    CHECK(plan.stages()[1].upstream == 0);
    CHECK(plan.stages()[2].upstream == 1);
    CHECK(plan.describe().find("[auto]") != std::string::npos);

    phasotron::Runtime runtime(plan);
    runtime.run(source);
    const toy::Histogram& result = histogram(plan);
    CHECK(same(Folded{result.sums(), result.hits()}, reference(source, Settings{4, 1, 8, 7})));
}

void test_flow_text() {
    testkit::section("flow text");
    Flow flow = chain(Settings{});
    CHECK(flow.to_string() ==
          "boxcar(n=4) | downsample(q=2) | square | histogram(nbin=8, subint=7)");

    // One input feeding two folds is a fan-out.
    Flow forked;
    forked.add("boxcar", {{"n", "4"}});
    forked.add("histogram", {{"nbin", "2"}, {"subint", "5"}});
    forked.add("downsample", {{"q", "2"}}, "boxcar#1");
    forked.add("histogram", {{"nbin", "2"}, {"subint", "5"}});
    CHECK(forked.to_string() ==
          "boxcar(n=4) | { histogram(nbin=2, subint=5) ; downsample(q=2) | histogram(nbin=2, subint=5) }");

    toy::Ramp source(30);
    Plan plan = compile(forked, source, 8, true);
    CHECK(plan.stages().size() == 6);
    CHECK(plan.stages()[1].kind == "square");
    CHECK(plan.stages()[4].kind == "square");
    phasotron::Runtime runtime(plan);
    runtime.run(source);

    // With samples equal to their index, boxcar(4) gives 4j - 6 from j = 3 on.
    const auto total = [](const toy::Histogram& fold) {
        std::pair<double, std::uint64_t> sum{0.0, 0};
        for (const auto& sub : fold.sums()) {
            for (const double value : sub) {
                sum.first += value;
            }
        }
        for (const auto& sub : fold.hits()) {
            for (const std::uint64_t hits : sub) {
                sum.second += hits;
            }
        }
        return sum;
    };

    std::pair<double, std::uint64_t> raw{0.0, 0};
    for (std::uint64_t j = 3; j < 30; ++j) {
        raw.first += (4.0 * static_cast<double>(j) - 6.0) * (4.0 * static_cast<double>(j) - 6.0);
        ++raw.second;
    }
    std::pair<double, std::uint64_t> even{0.0, 0};
    for (std::uint64_t j = 4; j < 30; j += 2) {
        even.first += (4.0 * static_cast<double>(j) - 6.0) * (4.0 * static_cast<double>(j) - 6.0);
        ++even.second;
    }

    const auto& first = dynamic_cast<const toy::Histogram&>(*plan.stages()[2].node);
    const auto& second = dynamic_cast<const toy::Histogram&>(*plan.stages()[5].node);
    CHECK(total(first) == raw);
    CHECK(total(second) == even);
}

void test_bad_input() {
    testkit::section("bad input");
    toy::Ramp source(16);
    NodeRegistry nodes = registry();

    Flow unknown;
    unknown.add("nope");
    const std::string message = thrown([&] { static_cast<void>(Planner{}.plan(unknown, source, nodes)); });
    CHECK(message.find("unknown node kind 'nope'") != std::string::npos);
    CHECK(message.find("boxcar") != std::string::npos);

    Flow dangling;
    const std::string missing = thrown([&] { dangling.add("boxcar", {{"n", "4"}}, "boxcar#9"); });
    CHECK(missing.find("flow has no node 'boxcar#9'") != std::string::npos);

    Flow bad_parameter;
    bad_parameter.add("boxcar", {{"n", "four"}});
    const std::string parameter = thrown([&] { static_cast<void>(Planner{}.plan(bad_parameter, source, nodes)); });
    CHECK(parameter.find("boxcar#1: parameter n must be a non-negative integer, got 'four'") != std::string::npos);

    CHECK(!thrown([] { static_cast<void>(phasotron::make_rational(1, 0)); }).empty());
}

void test_fusion() {
    testkit::section("fusion");
    toy::Ramp source(40);
    Flow chain;
    chain.add("boxcar", {{"n", "4"}});
    chain.add("downsample", {{"q", "2"}});
    chain.add("downsample", {{"q", "3"}});
    chain.add("histogram", {{"nbin", "8"}, {"subint", "7"}});

    // Every other sample, and every third of those, is every sixth sample: two nodes are made
    // one that says so, and the rest of the flow is as it was. The square the planner puts in
    // is not in the flow as written.
    Plan plan = compile_fused(chain, source);
    CHECK(plan.stages().size() == 4);
    CHECK(plan.describe().find("flow:  boxcar(n=4) | downsample(q=6) | histogram(nbin=8, subint=7)\n") !=
          std::string::npos);
    CHECK(plan.stages()[2].kind == "square" && plan.stages()[2].auto_inserted);
    const Folded want = reference(source, Settings{4, 6, 8, 7});
    const Folded got = folded(plan, source);
    if (!same(got, want)) {
        report_difference("two downsamplings made one", got, want);
    }
    CHECK(same(got, want));

    // Kept apart, they come to the same.
    Plan apart = compile_fused(chain, source, false);
    CHECK(apart.stages().size() == 5);
    CHECK(apart.stages()[1].kind == "downsample" && apart.stages()[2].kind == "downsample");
    CHECK(apart.lookback() == plan.lookback());
    const Folded unfused = folded(apart, source);
    if (!same(unfused, want)) {
        report_difference("two downsamplings kept apart", unfused, want);
    }
    CHECK(same(unfused, want));

    // The sum of what each histogram folds, and how many samples went into it.
    const auto total = [](const toy::Histogram& fold) {
        std::pair<double, std::uint64_t> sum{0.0, 0};
        for (const auto& sub : fold.sums()) {
            for (const double value : sub) {
                sum.first += value;
            }
        }
        for (const auto& sub : fold.hits()) {
            for (const std::uint64_t hits : sub) {
                sum.second += hits;
            }
        }
        return sum;
    };
    // The square of what boxcar(4) makes of sample j, where that is worth something.
    const auto value = [&source](std::uint64_t j) {
        const double made = 4.0 * static_cast<double>(j) - 6.0;
        return made * made;
    };
    std::pair<double, std::uint64_t> every_second{0.0, 0};
    for (std::uint64_t j = 4; j < 40; j += 2) {
        every_second.first += value(j);
        ++every_second.second;
    }
    std::pair<double, std::uint64_t> every_sixth{0.0, 0};
    for (std::uint64_t j = 6; j < 40; j += 6) {
        every_sixth.first += value(j);
        ++every_sixth.second;
    }

    // A downsampling that something else reads as well is left whole, so that that still gets
    // every second sample, and not every sixth.
    Flow forked;
    forked.add("boxcar", {{"n", "4"}});
    forked.add("downsample", {{"q", "2"}});
    forked.add("histogram", {{"nbin", "2"}, {"subint", "5"}}, "downsample#1");
    forked.add("downsample", {{"q", "3"}}, "downsample#1");
    forked.add("histogram", {{"nbin", "2"}, {"subint", "5"}});
    Plan shared = compile_fused(forked, source);
    CHECK(shared.stages().size() == 7);
    CHECK(shared.stages()[1].kind == "downsample" && shared.stages()[4].kind == "downsample");
    execute(shared, source);
    CHECK(total(histogram_at(shared, 3)) == every_second);
    CHECK(total(histogram_at(shared, 6)) == every_sixth);

    // A node fed by one further back than the node before it takes that one over all the same.
    // Here every second sample goes two ways: to a histogram, and through a second downsampling
    // to another.
    Flow apart_in_order;
    apart_in_order.add("boxcar", {{"n", "4"}});
    apart_in_order.add("downsample", {{"q", "2"}});
    apart_in_order.add("histogram", {{"nbin", "2"}, {"subint", "5"}}, "boxcar#1");
    apart_in_order.add("downsample", {{"q", "3"}}, "downsample#1");
    apart_in_order.add("histogram", {{"nbin", "2"}, {"subint", "5"}});
    Plan jumped = compile_fused(apart_in_order, source);
    // The node that took over sits where the one it took over sat. The first histogram is fed
    // by the boxcar, and folds every sample; the second by the downsampling, every sixth.
    std::pair<double, std::uint64_t> every_one{0.0, 0};
    for (std::uint64_t j = 3; j < 40; ++j) {
        every_one.first += value(j);
        ++every_one.second;
    }
    CHECK(jumped.stages().size() == 6);
    CHECK(jumped.stages()[1].kind == "downsample");
    CHECK(jumped.describe().find("boxcar(n=4) | { downsample(q=6) | histogram(nbin=2, subint=5) ; histogram(nbin=2, "
                                 "subint=5) }") != std::string::npos);
    execute(jumped, source);
    CHECK(total(histogram_at(jumped, 3)) == every_one);
    CHECK(total(histogram_at(jumped, 5)) == every_sixth);

    // What the fusion says no to stays apart.
    Flow thin;
    thin.add("downsample", {{"q", "4"}});
    thin.add("downsample", {{"q", "4"}});
    Plan refused = compile_fused(thin, source);
    CHECK(refused.stages().size() == 2);
    CHECK(refused.describe().find("downsample(q=4) | downsample(q=4)") != std::string::npos);

    // The first node has nothing in front of it to take over.
    Flow single;
    single.add("downsample", {{"q", "2"}});
    Plan alone = compile_fused(single, source);
    CHECK(alone.stages().size() == 1);
}

void print_plan() {
    toy::Ramp source(40);
    const Plan plan = compile(chain(Settings{}), source, 16);
    std::printf("%s", plan.describe().c_str());
}

} // namespace

int main() {
    test_signal_types();
    test_geometry();
    test_job_span_choice();
    test_result_is_independent_of_job_span();
    test_stream_of_unknown_length();
    test_weights();
    test_planes_and_layouts();
    test_type_errors();
    test_auto_insert();
    test_flow_text();
    test_bad_input();
    test_fusion();
    print_plan();
    return testkit::report("flow model");
}
