// Tests for the convolution node.
//
// A response with a short impulse response, written down beforehand, is convolved by the node and
// by a direct sum in double, over several job spans, both layouts and several channels: the two
// agree, and the outcome does not depend on how the stream is cut into jobs. The dedispersion
// response is held against dspsr, which left the voltages it made of the DADA baseband fixture,
// one sample in eight, next to it.

#include "check.hpp"
#include "series.hpp"
#include "voltages.hpp"

#include "phasotron/core/signal.hpp"
#include "phasotron/io/dada_file.hpp"
#include "phasotron/io/source.hpp"
#include "phasotron/ops/convolve.hpp"
#include "phasotron/ops/registry.hpp"
#include "phasotron/ops/response.hpp"
#include "phasotron/pipeline/defaults.hpp"
#include "phasotron/pipeline/flow.hpp"
#include "phasotron/pipeline/plan.hpp"
#include "phasotron/pipeline/runtime.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

namespace {

using phasotron::BufferRef;
using phasotron::Channel;
using phasotron::Contract;
using phasotron::Convolve;
using phasotron::Dedispersion;
using phasotron::Error;
using phasotron::ErrorCode;
using phasotron::Flow;
using phasotron::Impulse;
using phasotron::Mjd;
using phasotron::Node;
using phasotron::NodeRegistry;
using phasotron::Observation;
using phasotron::Params;
using phasotron::Plan;
using phasotron::Planner;
using phasotron::Response;
using phasotron::Rational;
using phasotron::Runtime;
using phasotron::Signal;
using phasotron::SignalState;
using phasotron::SignalType;
using phasotron::Space;
using phasotron::TimeLayout;
using phasotron::Window;
using phasotron::io::DadaFileSource;
using testkit::Series;
using testkit::Complex;
using testkit::Recorder;
using testkit::Run;
using testkit::Voltages;
using testkit::input_of;
using testkit::kPi;
using testkit::kRate;
using testkit::kStart;
using testkit::thrown;

using Complex = std::complex<double>;

const std::string kData = PHASOTRON_TEST_DATA "/";


//! A response given by its impulse response: an FFT of `nfft` samples, and taps that reach
//! `before` samples into the past and `after` into the future. `nfft` 0 leaves the length to the
//! node.
class Taps : public Response {
public:
    Taps(std::uint64_t nfft, std::uint64_t before, std::uint64_t after)
        : nfft_(nfft), impulse_{before, after} {}

    //! The tap `m` samples from the reference time in channel `chan`: it dies away from there and
    //! turns with the channel.
    static Complex tap(int chan, std::int64_t m) {
        const double distance = static_cast<double>(m < 0 ? -m : m);
        return std::polar(1.0 / (1.0 + distance), 0.37 * chan * static_cast<double>(m) +
                                                     0.11 * static_cast<double>(m * m));
    }

    void build(const Observation&, const Channel& channel, std::uint64_t nfft, Complex* values) const override {
        // What the cyclical convolution multiplies the spectrum by: the transform of the taps.
        const std::int64_t before = static_cast<std::int64_t>(impulse_.before);
        const std::int64_t after = static_cast<std::int64_t>(impulse_.after);
        for (std::uint64_t k = 0; k < nfft; ++k) {
            const std::int64_t index = static_cast<std::int64_t>(k < nfft / 2 ? k : k - nfft);
            Complex factor = 0.0;
            for (std::int64_t m = -before; m <= after; ++m) {
                factor += tap(channel.index, m) *
                          std::polar(1.0, -2.0 * kPi * static_cast<double>(index * m) / static_cast<double>(nfft));
            }
            values[k] *= factor;
        }
    }

    Impulse impulse(const Observation&, int, double) const override { return impulse_; }
    std::uint64_t nfft() const noexcept override { return nfft_; }

private:
    std::uint64_t nfft_;
    Impulse impulse_;
};

//! The whole stream convolved with the taps in one go, in double: each output is the taps over
//! the input around it, taken as zero outside the stream.
std::vector<std::vector<Complex>> direct(const std::vector<std::vector<Complex>>& input, int nchan, const Taps& taps) {
    const std::uint64_t count = input[0].size();
    std::vector<std::vector<Complex>> out(input.size(), std::vector<Complex>(count));
    const std::int64_t before = static_cast<std::int64_t>(taps.impulse(Observation{}, 1, kRate).before);
    const std::int64_t after = static_cast<std::int64_t>(taps.impulse(Observation{}, 1, kRate).after);
    for (std::size_t plane = 0; plane < input.size(); ++plane) {
        const int chan = static_cast<int>(plane) % nchan;
        for (std::uint64_t t = 0; t < count; ++t) {
            Complex sum = 0.0;
            for (std::int64_t m = -before; m <= after; ++m) {
                const std::int64_t at = static_cast<std::int64_t>(t) - m;
                if (at >= 0 && static_cast<std::uint64_t>(at) < count) {
                    sum += Taps::tap(chan, m) * input[plane][static_cast<std::size_t>(at)];
                }
            }
            out[plane][t] = sum;
        }
    }
    return out;
}


//! Whether output `j` of a convolution is valid: the whole segment of its block lies in the
//! stream, and every sample of it is valid, as `input_valid` says of the input.
template <typename Valid>
bool output_valid(std::uint64_t j, std::uint64_t nfft, std::uint64_t step, std::uint64_t lookback,
                  std::uint64_t count, Valid input_valid) {
    const std::int64_t start = static_cast<std::int64_t>(j / step * step) - static_cast<std::int64_t>(lookback);
    if (start < 0) {
        return false;   // Its segment begins before the stream started.
    }
    if (static_cast<std::uint64_t>(start) + nfft > count) {
        return false;   // Its segment reaches past the end of the stream.
    }
    for (std::uint64_t i = static_cast<std::uint64_t>(start); i < static_cast<std::uint64_t>(start) + nfft; ++i) {
        if (!input_valid(i)) {
            return false;
        }
    }
    return true;
}


//! Run `stages` convolutions with `response`, `stages` times `nfft`, over `source`, and record
//! what comes out.
Run convolve(phasotron::Source& source, const std::shared_ptr<const Response>& response, std::uint64_t nfft,
             std::uint64_t job_span, int stages = 1) {
    Run run;
    NodeRegistry nodes;
    nodes.add("conv", [response, nfft](const Params&, const std::string& id) {
        return std::unique_ptr<Node>(new Convolve({response}, nfft, id));
    });
    nodes.add("record", [&run](const Params&, const std::string&) {
        run.recorder = new Recorder;
        return std::unique_ptr<Node>(run.recorder);
    });
    Planner planner;
    planner.options().job_span = job_span;
    Flow flow;
    for (int i = 0; i < stages; ++i) {
        flow.add("conv");
    }
    flow.add("record");
    run.plan.reset(new Plan(planner.plan(flow, source, nodes)));
    Runtime runtime(*run.plan);
    runtime.run(source);
    return run;
}

//! Check one run of a convolution of `taps` against the direct one, and say what was off.
void check_convolution(const Run& run, const Voltages& source, const Taps& taps,
                       const std::vector<std::vector<Complex>>& want, const char* what) {
    const Impulse reach = taps.impulse(Observation{}, 1, kRate);
    const Contract& made = run.plan->stages()[0].contract;
    const std::uint64_t step = made.alignment;
    const std::uint64_t nfft = step + reach.total();
    const std::int64_t lag = static_cast<std::int64_t>(made.lookback) - static_cast<std::int64_t>(reach.after);
    std::vector<char> valid(source.count(), 0);
    std::size_t valid_count = 0;
    for (std::uint64_t j = 0; j < source.count(); ++j) {
        valid[j] = output_valid(j, nfft, step, made.lookback, source.count(),
                                [&source](std::uint64_t i) { return source.valid(i); }) ? 1 : 0;
        valid_count += valid[j] != 0 ? 1 : 0;
    }
    double scale = 0.0;
    for (const auto& plane : want) {
        for (const Complex& value : plane) {
            scale = std::max(scale, std::abs(value));
        }
    }
    const std::pair<double, std::uint64_t> got = run.recorder->worst(want, source.nchan(), lag, valid);
    if (got.first > 1e-5 * scale || got.second != valid_count * want.size()) {
        std::printf("   %s: error %g of %g over %llu of %llu samples\n", what, got.first, scale,
                    static_cast<unsigned long long>(got.second),
                    static_cast<unsigned long long>(valid_count * want.size()));
    }
    CHECK(got.second == valid_count * want.size());
    CHECK(got.first <= 1e-5 * scale);
    CHECK(run.recorder->weights_are(valid));
    // The stream comes out lagging by as much as the convolution delays it.
    const double lag_seconds = static_cast<double>(lag) / kRate;
    CHECK(std::fabs((run.recorder->first_epoch() - kStart).in_seconds() + lag_seconds) < 1e-12);
}

void test_known_impulse_response() {
    testkit::section("convolve: a known impulse response, against the sum written out directly");
    // 64-point FFT, taps from 5 samples before to 3 after: 56 outputs a block, and the output
    // lags by 53 samples. The stream ends 7 samples into a block whose segment it does not fill.
    const auto taps = std::make_shared<const Taps>(64, 5, 3);
    for (const TimeLayout layout : {TimeLayout::FPT, TimeLayout::TFP}) {
        Voltages source(layout, 3, 2, 1967, {100, 700, 701});
        const std::vector<std::vector<Complex>> want = direct(input_of(source), 3, *taps);
        Run first;
        for (const std::uint64_t span : {std::uint64_t{0}, std::uint64_t{56}, std::uint64_t{168},
                                         std::uint64_t{1000}, std::uint64_t{2000}}) {
            Run run = convolve(source, taps, 64, span);
            check_convolution(run, source, *taps, want, layout == TimeLayout::FPT ? "FPT" : "TFP");
            // However the stream is cut, it is the same to the bit.
            if (first.recorder == nullptr) {
                first.plan = std::move(run.plan);
                first.recorder = run.recorder;
            } else {
                CHECK(run.recorder->raw(1, 1) == first.recorder->raw(1, 1));
                CHECK(run.recorder->weights(1, 1) == first.recorder->weights(1, 1));
            }
        }
        // Exactly which outputs are worth something: none of the first block; the block whose
        // segment holds an invalid sample; and the one the stream ends in.
        std::size_t valid_count = 0;
        for (std::uint64_t j = 0; j < source.count(); ++j) {
            valid_count += first.recorder->weight(j, 0, 0) != 0 ? 1 : 0;
        }
        CHECK(valid_count == 1967 - 56 - 56 - 56 - 7);
        CHECK(first.recorder->weight(55, 0, 0) == 0 && first.recorder->weight(56, 0, 0) == 1);
        CHECK(first.recorder->weight(111, 0, 0) == 1 && first.recorder->weight(112, 0, 0) == 0 &&
              first.recorder->weight(167, 0, 0) == 0 && first.recorder->weight(168, 0, 0) == 1);
        CHECK(first.recorder->weight(727, 0, 0) == 1 && first.recorder->weight(728, 0, 0) == 0 &&
              first.recorder->weight(783, 0, 0) == 0 && first.recorder->weight(784, 0, 0) == 1);
        CHECK(first.recorder->weight(1959, 0, 0) == 1 && first.recorder->weight(1960, 0, 0) == 0);
    }

    // Taps that reach much further past their reference time than a step holds: 40 of them after
    // 1 before leaves 23 outputs a block, so the segment of a block starts two steps before it and
    // the output lags by 2 x 23 - 40 = 6 samples. Three blocks share the sample at 100 in their
    // segments, three the pair at 700 and 701, and the stream ends 12 samples into the last block.
    {
        const auto far = std::make_shared<const Taps>(64, 1, 40);
        Voltages source(TimeLayout::FPT, 1, 1, 1967, {100, 700, 701});
        const std::vector<std::vector<Complex>> want = direct(input_of(source), 1, *far);
        Run first;
        for (const std::uint64_t span : {std::uint64_t{0}, std::uint64_t{23}, std::uint64_t{161},
                                         std::uint64_t{1000}}) {
            Run run = convolve(source, far, 64, span);
            check_convolution(run, source, *far, want, "asymmetric");
            if (first.recorder == nullptr) {
                first.plan = std::move(run.plan);
                first.recorder = run.recorder;
            } else {
                CHECK(run.recorder->raw(0, 0) == first.recorder->raw(0, 0));
            }
        }
        std::size_t valid_count = 0;
        for (std::uint64_t j = 0; j < source.count(); ++j) {
            valid_count += first.recorder->weight(j, 0, 0) != 0 ? 1 : 0;
        }
        // The two blocks whose segments begin in the zeroed history, three for the sample at 100,
        // three for the pair at 700 and 701, and the one the stream ends in.
        CHECK(valid_count == 1967 - 46 - 69 - 69 - 12);
        CHECK(first.recorder->weight(91, 0, 0) == 1 && first.recorder->weight(92, 0, 0) == 0 &&
              first.recorder->weight(160, 0, 0) == 0 && first.recorder->weight(161, 0, 0) == 1);
        CHECK(first.recorder->weight(689, 0, 0) == 1 && first.recorder->weight(690, 0, 0) == 0 &&
              first.recorder->weight(758, 0, 0) == 0 && first.recorder->weight(759, 0, 0) == 1);
        CHECK(first.recorder->weight(1954, 0, 0) == 1 && first.recorder->weight(1955, 0, 0) == 0);
    }
}

void test_two_in_a_row() {
    testkit::section("convolve: two in a row");
    // Each delays the stream by its own lag, and each weighs its own outputs.
    const auto taps = std::make_shared<const Taps>(64, 5, 3);
    Voltages source(TimeLayout::FPT, 2, 1, 1500, {300});
    const std::vector<std::vector<Complex>> once = direct(input_of(source), 2, *taps);
    const std::vector<std::vector<Complex>> twice = direct(once, 2, *taps);
    Run run = convolve(source, taps, 64, 112, 2);
    CHECK(run.plan->stages().size() == 3u);
    const std::uint64_t step = 56;
    std::vector<char> valid_once(source.count(), 0), valid_twice(source.count(), 0);
    for (std::uint64_t j = 0; j < source.count(); ++j) {
        valid_once[j] = output_valid(j, 64, step, step, source.count(),
                                     [&source](std::uint64_t i) { return source.valid(i); }) ? 1 : 0;
    }
    for (std::uint64_t j = 0; j < source.count(); ++j) {
        valid_twice[j] = output_valid(j, 64, step, step, source.count(),
                                      [&valid_once](std::uint64_t i) { return valid_once[i] != 0; }) ? 1 : 0;
    }
    // The first convolution drops its first block and the block around sample 300; the second
    // drops the two blocks whose segments touch either.
    CHECK(valid_once[55] == 0 && valid_once[56] == 1);
    CHECK(valid_once[335] == 1 && valid_once[336] == 0 && valid_once[391] == 0 && valid_once[392] == 1);
    CHECK(valid_twice[111] == 0 && valid_twice[112] == 1);
    CHECK(valid_twice[335] == 1 && valid_twice[336] == 0 && valid_twice[447] == 0 && valid_twice[448] == 1);
    const std::pair<double, std::uint64_t> got = run.recorder->worst(twice, 2, 2 * 53, valid_twice);
    CHECK(got.first <= 1e-5);
    CHECK(run.recorder->weights_are(valid_twice));
    CHECK(std::fabs((run.recorder->first_epoch() - kStart).in_seconds() + 106.0 / kRate) < 1e-12);
}

void test_fft_length() {
    testkit::section("convolve: the length of FFT dspsr would choose");
    // dspsr's rule (optimize_fft.c) for what it throws away of each segment, here the reach of
    // the impulse response.
    struct Choice {
        std::uint64_t reach;
        std::uint64_t nfft;
    };
    const Choice choices[] = {Choice{1, 2},     Choice{4, 16},     Choice{16, 128},   Choice{32, 256},
                              Choice{64, 512},   Choice{128, 1024}, Choice{224, 2048}, Choice{512, 4096},
                              Choice{1024, 8192}, Choice{2048, 32768}};
    Voltages source(TimeLayout::FPT, 1, 1, 64);
    NodeRegistry nodes;
    nodes.add("conv", [](const Params& params, const std::string& id) {
        const std::uint64_t reach = phasotron::require_uint(params, "reach", id);
        return std::unique_ptr<Node>(
            new Convolve({std::make_shared<const Taps>(0, reach / 2, reach - reach / 2)}, 0, id));
    });
    Planner planner;
    for (const Choice& choice : choices) {
        Flow flow;
        flow.add("conv", Params{{"reach", std::to_string(choice.reach)}});
        const Plan plan = planner.plan(flow, source, nodes);
        const Contract& contract = plan.stages()[0].contract;
        if (contract.lookback + choice.reach != choice.nfft) {
            std::printf("   reach %llu: got nfft %llu, want %llu\n",
                        static_cast<unsigned long long>(choice.reach),
                        static_cast<unsigned long long>(contract.lookback + choice.reach),
                        static_cast<unsigned long long>(choice.nfft));
        }
        CHECK(contract.lookback + choice.reach == choice.nfft);
        CHECK(contract.alignment == contract.lookback);
        CHECK(plan.job_span() % contract.lookback == 0);
    }
}

void test_refused() {
    testkit::section("convolve: what is refused, and how it is said");
    const auto taps = std::make_shared<const Taps>(64, 5, 3);
    {
        ErrorCode code = ErrorCode::InvalidArgument;
        CHECK(thrown([] { static_cast<void>(Convolve({}, 0, "conv")); }, &code).find("needs a response") != std::string::npos);
        Voltages source(TimeLayout::FPT, 1, 1, 64);
        Observation meta = source.observation();
        // A length that is too short to leave an output of a segment, and one the response is
        // not defined for.
        const Convolve any_length({std::make_shared<const Taps>(0, 5, 3)}, 8, "conv#1");
        const std::string short_fft = thrown([&] { static_cast<void>(any_length.contract(source.info(), meta)); }, &code);
        CHECK(short_fft.find("conv#1: nfft=8 leaves no output of a segment") != std::string::npos);
        const Convolve other_length({taps}, 128, "conv#1");
        const std::string other = thrown([&] { static_cast<void>(other_length.contract(source.info(), meta)); }, &code);
        CHECK(other.find("conv#1: nfft=128 does not suit the response, which is defined for 64") != std::string::npos);
    }
    {
        // Powers cannot be convolved, and real voltages cannot yet.
        const Convolve convolve({taps}, 64, "conv#1");
        SignalType type;
        type.domain = phasotron::Domain::Detected;
        type.dtype = phasotron::DType::Float32;
        Observation meta;
        type.ndim = 1;
        ErrorCode code = ErrorCode::InvalidState;
        CHECK(thrown([&] { static_cast<void>(convolve.contract(type, meta)); }, &code)
                  .find("conv#1: needs Baseband input, got Detected") != std::string::npos);
        code = ErrorCode::InvalidState;
        type.domain = phasotron::Domain::Baseband;
        CHECK(thrown([&] { static_cast<void>(convolve.contract(type, meta)); }, &code)
                  .find("needs complex voltages, two") != std::string::npos);
        CHECK(code == ErrorCode::NotImplemented);
    }
    {
        // Through the registry, where the planner says where it went wrong.
        NodeRegistry nodes;
        phasotron::register_builtin_nodes(nodes);
        Planner planner;
        phasotron::register_default_converters(planner);
        Voltages source(TimeLayout::FPT, 1, 1, 64);
        const auto plan_with = [&](const Params& params, phasotron::Source& data) {
            Flow flow;
            flow.add("dedisperse", params);
            return planner.plan(flow, data, nodes);
        };
        Params dm{{"dm", "0"}};
        const std::string zero = thrown([&] { static_cast<void>(plan_with(dm, source)); });
        CHECK(zero.find("dm=0 would leave the signal as it is") != std::string::npos);
        const std::string missing = thrown([&] { static_cast<void>(plan_with(Params{}, source)); });
        CHECK(missing.find("dedisperse#1: missing parameter dm") != std::string::npos);
        // Detected data, as a search-mode file holds: no conversion back to voltages is registered.
        Series detected(TimeLayout::TFP, 1, 1, kStart, kRate, 64, [](int, int, std::uint64_t i) {
            return static_cast<float>(i % 7);
        });
        dm["dm"] = "10";
        const std::string powers = thrown([&] { static_cast<void>(plan_with(dm, detected)); });
        CHECK(powers.find("needs Baseband input, got Detected") != std::string::npos);
    }
}

void test_dspsr_dedispersion() {
    testkit::section("convolve: the voltages dspsr dedispers out of the DADA baseband fixture");
    // dspsr -D 10 on baseband_2pol.dada: a 256-point FFT, 32 samples thrown away of each segment,
    // so 224 outputs a segment, the first at 16 us. Its dump, less one sample in eight (both ends
    // of every segment included), is kept in dspsr_dedispersed_dm10.f32 as [sample][pol][re, im].
    // dspsr scales its voltages by the square root of the FFT length, 16 here.
    std::ifstream file(kData + "dada/dspsr_dedispersed_dm10.f32", std::ios::binary);
    const std::vector<char> bytes((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
    std::vector<float> dump(bytes.size() / sizeof(float));
    std::memcpy(dump.data(), bytes.data(), bytes.size());
    CHECK(dump.size() == 8176u * 4u);

    DadaFileSource source(kData + "dada/baseband_2pol.dada");
    NodeRegistry nodes;
    phasotron::register_builtin_nodes(nodes);
    Run run;
    nodes.add("record", [&run](const Params&, const std::string&) {
        run.recorder = new Recorder;
        return std::unique_ptr<Node>(run.recorder);
    });
    Run first;
    for (const std::uint64_t span : {std::uint64_t{0}, std::uint64_t{224}, std::uint64_t{896}, std::uint64_t{65536}}) {
        Planner planner;
        planner.options().job_span = span;
        phasotron::register_default_converters(planner);
        Flow flow;
        flow.add("dedisperse", Params{{"dm", "10"}});
        flow.add("record");
        run.plan.reset(new Plan(planner.plan(flow, source, nodes)));
        // What the node promises for this band and dispersion measure.
        const Plan::Stage& stage = run.plan->stages()[1];
        CHECK(stage.kind == "dedisperse");
        CHECK(stage.contract.lookback == 224);
        CHECK(stage.contract.alignment == 224);
        CHECK(std::fabs(stage.contract.delay - 208e-6) < 1e-15);
        CHECK(stage.out_observation.dispersion_measure == 10.0);
        Runtime runtime(*run.plan);
        runtime.run(source);

        CHECK(run.recorder->count() == 65536);
        CHECK(std::fabs((run.recorder->first_epoch() - kStart).in_seconds() + 208e-6) < 1e-12);
        // dspsr's first output is at 16 us: here it is the one at index 224.
        for (std::uint64_t j = 0; j < 224; ++j) {
            CHECK(run.recorder->weight(j, 0, 0) == 0);
        }
        CHECK(run.recorder->weight(224, 0, 0) == 1 && run.recorder->weight(65535, 1, 0) == 1);
        if (first.recorder == nullptr) {
            first.plan = std::move(run.plan);
            first.recorder = run.recorder;
        } else {
            CHECK(run.recorder->raw(0, 1) == first.recorder->raw(0, 1));
            CHECK(run.recorder->raw(1, 0) == first.recorder->raw(1, 0));
        }
    }

    // Every kept sample of the dump against the output 224 samples later.
    double scale = 0.0;
    for (std::size_t k = 0; k < dump.size(); k += 4) {
        scale = std::max(scale, std::max(std::fabs(dump[k]), std::fabs(dump[k + 2])) / 16.0);
    }
    double error = 0.0;
    std::size_t compared = 0;
    for (std::size_t kept = 0; kept < 8176; ++kept) {
        const std::uint64_t at = 224 + 16 * (kept / 2) + 15 * (kept % 2);
        if (at >= first.recorder->count()) {
            continue;
        }
        for (int pol = 0; pol < 2; ++pol) {
            const Complex got = first.recorder->sample(at, 0, pol);
            error = std::max(error, std::abs(got - Complex(dump[4 * kept + 2 * pol], dump[4 * kept + 2 * pol + 1]) / 16.0));
        }
        ++compared;
    }
    if (error > 1e-6 * scale) {
        std::printf("   error %g of %g over %zu samples\n", error, scale, compared);
    }
    // The last 96 samples of the dump, twelve of them kept, lie past the end of what the 65536
    // samples of the file become: an output lags its input by 208 samples.
    CHECK(compared == 8164);
    CHECK(error <= 1e-6 * scale);

    // A dispersion measure that makes for a longer FFT: 128 samples thrown away, a 1024-point
    // FFT, 896 outputs a segment, the first at 64 us. That is what dspsr cuts, too: the archive
    // it folds of a cut of the fixture at this measure is compared in test_write.
    {
        Planner planner;
        phasotron::register_default_converters(planner);
        Flow flow;
        flow.add("dedisperse", Params{{"dm", "40"}});
        flow.add("record");
        const Plan plan = planner.plan(flow, source, nodes);
        const Plan::Stage& stage = plan.stages()[1];
        CHECK(stage.contract.lookback == 896);
        CHECK(std::fabs(stage.contract.delay - 832e-6) < 1e-15);
    }
    std::printf("%s", first.plan->describe().c_str());
}

} // namespace

int main() {
    test_known_impulse_response();
    test_two_in_a_row();
    test_fft_length();
    test_refused();
    test_dspsr_dedispersion();
    return testkit::report("convolve");
}
