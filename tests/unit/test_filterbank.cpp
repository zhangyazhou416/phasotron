// Tests for the filterbank node.
//
// Voltages are split into channels by the node and by a Fourier transform written out in double,
// over several job spans, both layouts, several input channels and every taper: the two agree,
// and the outcome does not depend on how the stream is cut into jobs. A tone lands in its channel
// alone. What dspsr makes of the DADA baseband fixture with its -F is held against it: the
// voltages it leaves before the detection, a sample in 64 of them, are next to the fixture; the
// archive it folds is compared in test_write.

#include "check.hpp"
#include "series.hpp"
#include "voltages.hpp"

#include "phasotron/core/signal.hpp"
#include "phasotron/io/dada_file.hpp"
#include "phasotron/ops/filterbank.hpp"
#include "phasotron/ops/registry.hpp"
#include "phasotron/pipeline/defaults.hpp"
#include "phasotron/pipeline/flow.hpp"
#include "phasotron/pipeline/plan.hpp"
#include "phasotron/pipeline/runtime.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

namespace {

using testkit::Complex;
using testkit::Recorder;
using testkit::Run;
using testkit::Voltages;
using testkit::kPi;
using testkit::kRate;
using testkit::kStart;
using testkit::thrown;

using phasotron::Contract;
using phasotron::ErrorCode;
using phasotron::Filterbank;
using phasotron::Flow;
using phasotron::Node;
using phasotron::NodeRegistry;
using phasotron::Observation;
using phasotron::Params;
using phasotron::Plan;
using phasotron::Planner;
using phasotron::Rational;
using phasotron::Runtime;
using phasotron::SignalType;
using phasotron::TimeLayout;
using phasotron::WeightRule;
using phasotron::io::DadaFileSource;
using testkit::Series;

const std::string kData = PHASOTRON_TEST_DATA "/";

//! The taper `name` over `nfft` samples, in double; all ones when there is none.
std::vector<double> window_of(const std::string& name, std::uint64_t nfft) {
    std::vector<double> window(static_cast<std::size_t>(nfft), 1.0);
    const double n = static_cast<double>(nfft);
    for (std::uint64_t i = 0; i < nfft; ++i) {
        const double x = static_cast<double>(i);
        if (name == "hanning") {
            window[static_cast<std::size_t>(i)] = 0.5 * (1.0 - std::cos(2.0 * kPi * x / (n - 1.0)));
        } else if (name == "welch") {
            const double scaled = (x - 0.5 * (n - 1.0)) / (0.5 * (n + 1.0));
            window[static_cast<std::size_t>(i)] = 1.0 - scaled * scaled;
        } else if (name == "bartlett") {
            window[static_cast<std::size_t>(i)] = 1.0 - std::fabs((x - 0.5 * (n - 1.0)) / (0.5 * (n - 1.0)));
        }
    }
    return window;
}

//! The FFT bin that becomes output channel `s` of an FFT of `nfft` samples.
std::uint64_t bin_of(std::uint64_t s, std::uint64_t nfft) {
    return (s + (nfft + 1) / 2) % nfft;
}

//! The filterbank worked out in double: every block of `nfft` samples of each input channel is
//! transformed and scaled by 1/sqrt(nfft), and each output channel takes one bin of it. The input
//! is taken as zero past the end of the stream, as the node does. The planes of the result are
//! (polarization, output channel), each input channel spread over its own `nfft` of them.
std::vector<std::vector<Complex>> direct(const Voltages& source, int nfft, const std::vector<double>& window) {
    const int nchan_in = source.nchan();
    const int npol = source.npol();
    const std::uint64_t count = source.count();
    const std::uint64_t blocks = (count + static_cast<std::uint64_t>(nfft) - 1) / static_cast<std::uint64_t>(nfft);
    std::vector<std::vector<Complex>> out(static_cast<std::size_t>(npol * nchan_in * nfft),
                                          std::vector<Complex>(static_cast<std::size_t>(blocks), Complex(0.0, 0.0)));
    for (int pol = 0; pol < npol; ++pol) {
        for (int chan = 0; chan < nchan_in; ++chan) {
            for (std::uint64_t m = 0; m < blocks; ++m) {
                std::vector<Complex> block(static_cast<std::size_t>(nfft), Complex(0.0, 0.0));
                for (std::uint64_t n = 0; n < static_cast<std::uint64_t>(nfft); ++n) {
                    const std::uint64_t at = m * static_cast<std::uint64_t>(nfft) + n;
                    if (at < count) {
                        block[static_cast<std::size_t>(n)] = source.value(at, chan, pol) * window[static_cast<std::size_t>(n)];
                    }
                }
                for (std::uint64_t bin = 0; bin < static_cast<std::uint64_t>(nfft); ++bin) {
                    Complex sum = 0.0;
                    for (std::uint64_t n = 0; n < static_cast<std::uint64_t>(nfft); ++n) {
                        sum += block[static_cast<std::size_t>(n)] *
                               std::polar(1.0, -2.0 * kPi * static_cast<double>(bin * n) / static_cast<double>(nfft));
                    }
                    const std::uint64_t u_nfft = static_cast<std::uint64_t>(nfft);
                    const std::uint64_t s = (bin + u_nfft - (u_nfft + 1) / 2) % u_nfft;   // The channel of this bin.
                    const std::size_t plane =
                        static_cast<std::size_t>(pol * nchan_in * nfft + chan * nfft + static_cast<int>(s));
                    out[plane][static_cast<std::size_t>(m)] = sum / std::sqrt(static_cast<double>(nfft));
                }
            }
        }
    }
    return out;
}

//! Whether output `m` is worth something: its block lies in the stream and every sample of it is
//! valid.
bool output_valid(std::uint64_t m, std::uint64_t nfft, std::uint64_t count, const Voltages& source) {
    const std::uint64_t start = m * nfft;
    if (start + nfft > count) {
        return false;
    }
    for (std::uint64_t i = start; i < start + nfft; ++i) {
        if (!source.valid(i)) {
            return false;
        }
    }
    return true;
}

//! Run a filterbank of `nchan` channels and the taper `taper` over `source`, and record what
//! comes out. The plan owns the recorder.
Run filterbank(phasotron::Source& source, int nchan, const std::string& taper, std::uint64_t job_span) {
    Run run;
    NodeRegistry nodes;
    nodes.add("bank", [nchan, taper](const Params&, const std::string& id) {
        return std::unique_ptr<Node>(new Filterbank(nchan, taper, id));
    });
    nodes.add("record", [&run](const Params&, const std::string&) {
        run.recorder = new Recorder;
        return std::unique_ptr<Node>(run.recorder);
    });
    Planner planner;
    planner.options().job_span = job_span;
    Flow flow;
    flow.add("bank");
    flow.add("record");
    run.plan.reset(new Plan(planner.plan(flow, source, nodes)));
    Runtime runtime(*run.plan);
    runtime.run(source);
    return run;
}

//! Check one run of a filterbank against the direct one and say what was off: the valid outputs,
//! their weights, how many samples came out and when the stream started.
void check_split(const Run& run, const Voltages& source, const std::vector<std::vector<Complex>>& want,
                 std::uint64_t nfft, const char* what) {
    const std::uint64_t blocks = (source.count() + nfft - 1) / nfft;
    std::vector<char> valid(static_cast<std::size_t>(blocks), 0);
    std::size_t valid_count = 0;
    for (std::uint64_t m = 0; m < blocks; ++m) {
        valid[static_cast<std::size_t>(m)] = output_valid(m, nfft, source.count(), source) ? 1 : 0;
        valid_count += valid[static_cast<std::size_t>(m)] != 0 ? 1 : 0;
    }
    double scale = 0.0;
    for (const auto& plane : want) {
        for (const Complex& value : plane) {
            scale = std::max(scale, std::abs(value));
        }
    }
    const std::pair<double, std::uint64_t> got = run.recorder->worst(want, run.recorder->nchan(), 0, valid);
    if (got.first > 1e-5 * scale || got.second != valid_count * want.size()) {
        std::printf("   %s: error %g of %g over %llu of %llu samples\n", what, got.first, scale,
                    static_cast<unsigned long long>(got.second),
                    static_cast<unsigned long long>(valid_count * want.size()));
    }
    CHECK(got.second == valid_count * want.size());
    CHECK(got.first <= 1e-5 * scale);
    CHECK(run.recorder->weights_are(valid));
    // One sample out of every block, and the stream starts when the input does: an output is
    // stamped at the start of its block.
    CHECK(run.recorder->count() == blocks);
    CHECK(std::fabs((run.recorder->first_epoch() - kStart).in_seconds()) < 1e-12);
}

//! What the plan says of the filterbank: the channels, the rate, and the geometry that makes the
//! blocks the same wherever the windows fall.
void check_contract(const Run& run, int nchan_out, std::uint64_t nfft) {
    const Plan::Stage& stage = run.plan->stages()[0];
    CHECK(stage.out_type.nchan == nchan_out);
    CHECK(stage.out_type.npol == stage.in_type.npol);
    CHECK(stage.out_type.ndim == 2);
    CHECK(stage.out_type.rate == Rational{1, nfft});
    CHECK(stage.contract.ratio == Rational{1, nfft});
    CHECK(stage.contract.lookback == 0);
    CHECK(stage.contract.alignment == nfft);
    CHECK(stage.contract.delay == 0.0);
    CHECK(stage.contract.weights == WeightRule::Recompute);
}

void test_known_transform() {
    testkit::section("filterbank: against the transform written out directly");
    // One channel in, eight out: blocks of 8 samples, 247 of them for the 1971 samples of the
    // stream, the last three samples long. The blocks that hold the samples at 100 and 700 are
    // worth nothing, and the last one, which does not fill, neither.
    for (const TimeLayout layout : {TimeLayout::FPT, TimeLayout::TFP}) {
        Voltages source(layout, 1, 2, 1971, {100, 700});
        const std::vector<std::vector<Complex>> want = direct(source, 8, window_of("none", 8));
        Run first;
        for (const std::uint64_t span : {std::uint64_t{0}, std::uint64_t{8}, std::uint64_t{56},
                                         std::uint64_t{1000}, std::uint64_t{2000}}) {
            Run run = filterbank(source, 8, "none", span);
            check_split(run, source, want, 8, layout == TimeLayout::FPT ? "FPT" : "TFP");
            // However the stream is cut, it is the same to the bit.
            if (first.recorder == nullptr) {
                first.plan = std::move(run.plan);
                first.recorder = run.recorder;
            } else {
                CHECK(run.recorder->raw(3, 0) == first.recorder->raw(3, 0));
                CHECK(run.recorder->raw(7, 1) == first.recorder->raw(7, 1));
                CHECK(run.recorder->weights(5, 0) == first.recorder->weights(5, 0));
            }
        }
        check_contract(first, 8, 8);
        CHECK(first.recorder->nchan() == 8 && first.recorder->npol() == 2);
        // Exactly which outputs are worth something: none of the three blocks said above.
        std::size_t valid_count = 0;
        for (std::uint64_t m = 0; m < 247; ++m) {
            valid_count += first.recorder->weight(m, 0, 0) != 0 ? 1 : 0;
        }
        CHECK(valid_count == 247 - 3);
        CHECK(first.recorder->weight(12, 0, 0) == 0 && first.recorder->weight(13, 7, 1) == 1);
        CHECK(first.recorder->weight(87, 4, 1) == 0 && first.recorder->weight(88, 0, 0) == 1);
        CHECK(first.recorder->weight(245, 0, 0) == 1 && first.recorder->weight(246, 0, 0) == 0);
    }

    // Three channels in, four out of each, with the samples that lie `nfft` apart stored next to
    // each other in either layout: every input channel is split within its own band.
    for (const TimeLayout layout : {TimeLayout::FPT, TimeLayout::TFP}) {
        Voltages source(layout, 3, 2, 1003);
        const std::vector<std::vector<Complex>> want = direct(source, 4, window_of("none", 4));
        Run first;
        for (const std::uint64_t span : {std::uint64_t{0}, std::uint64_t{4}, std::uint64_t{28},
                                         std::uint64_t{1000}}) {
            Run run = filterbank(source, 12, "none", span);
            check_split(run, source, want, 4, layout == TimeLayout::FPT ? "FPT" : "TFP");
            if (first.recorder == nullptr) {
                first.plan = std::move(run.plan);
                first.recorder = run.recorder;
            } else {
                CHECK(run.recorder->raw(11, 1) == first.recorder->raw(11, 1));
                CHECK(run.recorder->weights(1, 0) == first.recorder->weights(1, 0));
            }
        }
        check_contract(first, 12, 4);
        // The last block holds three of the four samples it needs.
        CHECK(first.recorder->weight(250, 2, 1) == 0 && first.recorder->weight(249, 2, 1) == 1);
    }

    // A stream that carries no weights: the outputs are worth something all the same, but for
    // those of the block that does not fill.
    {
        Voltages source(TimeLayout::FPT, 1, 1, 45);
        source.drop_weights();
        const Run run = filterbank(source, 8, "none", 0);
        CHECK(run.recorder->count() == 6);
        CHECK(run.recorder->weight(0, 0, 0) == 1 && run.recorder->weight(4, 7, 0) == 1);
        CHECK(run.recorder->weight(5, 0, 0) == 0);
    }
}

void test_a_tone() {
    testkit::section("filterbank: a tone lands in its channel alone");
    // A tone at 3/16 of the sampling rate is bin 3 of every 16-point transform and no other bin:
    // all of it in the channel that takes bin 3, the twelfth, sqrt(16) times the size it had,
    // and a constant there, for the channel keeps one sample in 16.
    constexpr std::uint64_t kNfft = 16;
    constexpr std::uint64_t kBin = 3;
    constexpr int kChannel = 11;
    Voltages tone(TimeLayout::FPT, 1, 2, kNfft * 40, {}, -1.0, 1420.0,
                  [](std::uint64_t i, int, int pol) {
                      return std::polar(1.0, 2.0 * kPi * static_cast<double>(kBin) * static_cast<double>(i) /
                                                 static_cast<double>(kNfft) +
                                             0.7 * pol);
                  });
    const Run run = filterbank(tone, 16, "none", 0);
    CHECK(bin_of(static_cast<std::uint64_t>(kChannel), kNfft) == kBin);
    for (int pol = 0; pol < 2; ++pol) {
        for (std::uint64_t m = 0; m < 40; ++m) {
            // Taken one sample in 16, the tone is a constant in its channel.
            const Complex want = 4.0 * std::polar(1.0, 0.7 * pol);
            CHECK(std::abs(run.recorder->sample(m, kChannel, pol) - want) < 1e-5);
            for (int other = 0; other < 16; ++other) {
                if (other != kChannel) {
                    CHECK(std::abs(run.recorder->sample(m, other, pol)) < 1e-5);
                }
            }
        }
    }
    // The twelfth channel, counted from the top of a band that runs downwards, is 3/16 of the band
    // below its centre.
    CHECK(run.plan->stages()[0].out_observation.frequency_mhz(kChannel, 16) == 1420.0 - 3.0 / 16.0);

    // An odd number of channels: bin 3 of a 5-point transform is 2/5 of a cycle per sample below
    // the centre, the lowest of the five. No channel sits at an edge of the band, and the middle
    // one, the third, sits at the centre.
    Voltages low(TimeLayout::FPT, 1, 1, 5 * 7, {}, -1.0, 1420.0, [](std::uint64_t i, int, int) {
        return std::polar(1.0, 2.0 * kPi * 3.0 * static_cast<double>(i) / 5.0);
    });
    const Run odd = filterbank(low, 5, "none", 0);
    CHECK(bin_of(0, 5) == 3);
    for (std::uint64_t m = 0; m < 7; ++m) {
        CHECK(std::abs(odd.recorder->sample(m, 0, 0) - std::sqrt(5.0)) < 1e-5);
        for (int other = 1; other < 5; ++other) {
            CHECK(std::abs(odd.recorder->sample(m, other, 0)) < 1e-5);
        }
    }
    const Observation& out = odd.plan->stages()[0].out_observation;
    for (int chan = 0; chan < 5; ++chan) {
        CHECK(std::fabs(out.frequency_mhz(chan, 5) - (1420.0 + (2.0 - chan) / 5.0)) < 1e-12);
    }
}

void test_tapers() {
    testkit::section("filterbank: tapers");
    // Blocks of 16 samples: the one holding sample 500 is worth nothing, and the last one, eleven
    // samples long, neither. The windows are 63 blocks.
    Voltages source(TimeLayout::TFP, 1, 2, 1003, {500});
    Run flat;
    for (const char* taper : {"hanning", "welch", "bartlett", "top_hat"}) {
        const std::string name(taper);
        const std::vector<std::vector<Complex>> want = direct(source, 16, window_of(name, 16));
        const Run run = filterbank(source, 16, name, 1008);
        check_split(run, source, want, 16, taper);
        CHECK(run.recorder->weight(31, 0, 0) == 0 && run.recorder->weight(30, 0, 0) == 1);
        CHECK(run.recorder->weight(62, 0, 0) == 0 && run.recorder->weight(61, 0, 0) == 1);
        if (name == "top_hat") {
            flat = filterbank(source, 16, "none", 1008);
            CHECK(run.recorder->raw(9, 0) == flat.recorder->raw(9, 0));
        }
    }
}

void test_channels() {
    testkit::section("filterbank: the channels and where they sit in the band");
    // The band of the DADA fixture runs downwards, and the FFT puts the centre of the band in bin
    // 0: so the channels come out from the top edge of the band, one channel width apart, with the
    // centre in the fifth. These are the frequencies of dspsr's archive of the same data.
    {
        Voltages source(TimeLayout::FPT, 1, 1, 64);
        const Run run = filterbank(source, 8, "none", 0);
        const Observation& out = run.plan->stages()[0].out_observation;
        const double expected[] = {1420.5, 1420.375, 1420.25, 1420.125, 1420.0, 1419.875, 1419.75, 1419.625};
        CHECK(out.frequencies_mhz.size() == 8u);
        for (int chan = 0; chan < 8; ++chan) {
            CHECK(out.frequency_mhz(chan, 8) == expected[chan]);
        }
        // What was true of the band stays true of it.
        CHECK(out.centre_frequency_mhz == 1420.0);
        CHECK(out.bandwidth_mhz == -1.0);
        CHECK(out.rate_hz == kRate);
    }
    // A band that runs upwards, three channels in, four out of each: each input channel is split
    // within its own band, from the edge where it starts.
    {
        Voltages source(TimeLayout::FPT, 3, 1, 64, {}, 1.5, 1000.0);
        const Run run = filterbank(source, 12, "none", 0);
        const Observation& in = source.observation();
        const Observation& out = run.plan->stages()[0].out_observation;
        const double width = 1.5 / 3.0;
        for (int chan = 0; chan < 3; ++chan) {
            for (int s = 0; s < 4; ++s) {
                const double want = in.frequency_mhz(chan, 3) - 0.5 * width + static_cast<double>(s) * width / 4.0;
                CHECK(std::fabs(out.frequency_mhz(4 * chan + s, 12) - want) < 1e-12);
            }
        }
        CHECK(out.frequency_mhz(0, 12) < out.frequency_mhz(11, 12));
        CHECK(std::fabs(out.centre_frequency_mhz - 1000.0) < 1e-12);
    }
    // Input channels that are not evenly spaced keep their own places.
    {
        Voltages source(TimeLayout::FPT, 2, 1, 64);
        source.metadata().frequencies_mhz = {1419.0, 1421.0};
        const Run run = filterbank(source, 4, "none", 0);
        const Observation& out = run.plan->stages()[0].out_observation;
        CHECK(out.frequencies_mhz == std::vector<double>({1419.25, 1419.0, 1421.25, 1421.0}));
    }
}

void test_refused() {
    testkit::section("filterbank: what is refused, and how it is said");
    {
        ErrorCode code = ErrorCode::InvalidArgument;
        CHECK(thrown([] { static_cast<void>(Filterbank(8, "cosine", "filterbank#1")); }, &code)
                  .find("filterbank#1: taper 'cosine' is not one of none, top_hat, hanning, welch, bartlett") !=
              std::string::npos);
        Voltages source(TimeLayout::FPT, 3, 1, 64);
        Observation meta = source.observation();
        const std::string odd = thrown(
            [&] { static_cast<void>(Filterbank(10, "none", "filterbank#1").contract(source.info(), meta)); }, &code);
        CHECK(odd.find("filterbank#1: n=10 is not a positive multiple of the 3 input channels") != std::string::npos);
        const std::string none = thrown(
            [&] { static_cast<void>(Filterbank(0, "none", "filterbank#1").contract(source.info(), meta)); }, &code);
        CHECK(none.find("filterbank#1: n=0 is not a positive multiple") != std::string::npos);
    }
    {
        // Powers cannot be split, and real voltages cannot yet.
        const Filterbank bank(8, "none", "filterbank#1");
        SignalType type;
        type.domain = phasotron::Domain::Detected;
        type.dtype = phasotron::DType::Float32;
        type.ndim = 1;
        Observation meta;
        ErrorCode code = ErrorCode::InvalidState;
        CHECK(thrown([&] { static_cast<void>(bank.contract(type, meta)); }, &code)
                  .find("filterbank#1: needs Baseband input, got Detected") != std::string::npos);
        code = ErrorCode::InvalidState;
        type.domain = phasotron::Domain::Baseband;
        CHECK(thrown([&] { static_cast<void>(bank.contract(type, meta)); }, &code)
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
            flow.add("filterbank", params);
            return planner.plan(flow, data, nodes);
        };
        Params n{{"n", "8"}};
        const std::string missing = thrown([&] { static_cast<void>(plan_with(Params{}, source)); });
        CHECK(missing.find("filterbank#1: missing parameter n") != std::string::npos);
        const std::string negative = thrown([&] { static_cast<void>(plan_with(Params{{"n", "-8"}}, source)); });
        // A negative number is read as the huge unsigned one it wraps into, and refused for its size.
        CHECK(negative.find("filterbank#1: n=18446744073709551608 is more channels than there can be") !=
              std::string::npos);
        const std::string unknown = thrown([&] { static_cast<void>(plan_with(Params{{"n", "8"}, {"taper", "cosine"}}, source)); });
        CHECK(unknown.find("filterbank#1: taper 'cosine' is not one of") != std::string::npos);
        const Plan plan = plan_with(n, source);
        CHECK(plan.stages().size() == 1u);
        CHECK(plan.stages()[0].kind == "filterbank" && !plan.stages()[0].auto_inserted);
        // Detected data, as a search-mode file holds: no conversion back to voltages is registered.
        Series detected(TimeLayout::TFP, 1, 1, kStart, kRate, 64, [](int, int, std::uint64_t i) {
            return static_cast<float>(i % 7);
        });
        const std::string powers = thrown([&] { static_cast<void>(plan_with(n, detected)); });
        CHECK(powers.find("needs Baseband input, got Detected") != std::string::npos);
    }
}

void test_dspsr_filterbank() {
    testkit::section("filterbank: the voltages dspsr splits the DADA baseband fixture into");
    // dspsr -F 8 with nothing to dedisperse (-D 0): the 1 MHz band in eight channels of 125 kHz,
    // one sample of eight. Its dumps of the voltages before the detection, without the header and
    // a sample in 64 kept, are [sample][channel][pol][re, im] in the order of the FFT bins; here
    // the channels are in the order of the band, channel k of the dump being channel (k + 4) mod 8.
    DadaFileSource source(kData + "dada/baseband_2pol.dada");
    NodeRegistry nodes;
    phasotron::register_builtin_nodes(nodes);
    struct Reference {
        const char* file;
        const char* taper;
    };
    Run run;
    nodes.add("record", [&run](const Params&, const std::string&) {
        run.recorder = new Recorder;
        return std::unique_ptr<Node>(run.recorder);
    });
    std::unique_ptr<Plan> shown;
    for (const Reference& reference : {Reference{"dspsr_filterbank_8.f32", "none"},
                                       Reference{"dspsr_filterbank_8_hanning.f32", "hanning"}}) {
        std::ifstream file(kData + "dada/" + reference.file, std::ios::binary);
        const std::vector<char> bytes((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
        std::vector<float> dump(bytes.size() / sizeof(float));
        std::memcpy(dump.data(), bytes.data(), bytes.size());
        CHECK(dump.size() == 254u * 32u);

        Run first;
        for (const std::uint64_t span : {std::uint64_t{0}, std::uint64_t{8}, std::uint64_t{64},
                                         std::uint64_t{65536}}) {
            Planner planner;
            planner.options().job_span = span;
            phasotron::register_default_converters(planner);
            Flow flow;
            flow.add("filterbank", Params{{"n", "8"}, {"taper", reference.taper}});
            flow.add("record");
            run.plan.reset(new Plan(planner.plan(flow, source, nodes)));
            const Plan::Stage& stage = run.plan->stages()[1];
            CHECK(stage.kind == "filterbank");
            CHECK(stage.contract.ratio == Rational{1, 8});
            CHECK(stage.contract.alignment == 8);
            CHECK(stage.contract.lookback == 0);
            CHECK(stage.out_type.rate == Rational{1, 8} && stage.out_type.nchan == 8);
            Runtime runtime(*run.plan);
            runtime.run(source);

            // The 65536 samples of the file are 8192 whole blocks: every output is worth something.
            CHECK(run.recorder->count() == 8192);
            CHECK(std::fabs((run.recorder->first_epoch() - kStart).in_seconds()) < 1e-12);
            CHECK(run.recorder->weight(0, 0, 0) == 1 && run.recorder->weight(8191, 7, 1) == 1);
            if (first.recorder == nullptr) {
                first.plan = std::move(run.plan);
                first.recorder = run.recorder;
            } else {
                CHECK(run.recorder->raw(2, 0) == first.recorder->raw(2, 0));
                CHECK(run.recorder->raw(6, 1) == first.recorder->raw(6, 1));
                CHECK(run.recorder->weights(4, 0) == first.recorder->weights(4, 0));
            }
        }
        const Observation& out = first.plan->stages()[1].out_observation;
        CHECK(out.frequency_mhz(0, 8) == 1420.5 && out.frequency_mhz(4, 8) == 1420.0 &&
              out.frequency_mhz(7, 8) == 1419.625);

        // Every kept sample of the dump against the output, a rounding of two FFT libraries apart.
        double scale = 0.0;
        double error = 0.0;
        std::size_t compared = 0;
        for (std::uint64_t m = 0; m < 8192; ++m) {
            if (!(m < 64 || m >= 8128 || m % 64 == 0)) {
                continue;
            }
            for (int bin = 0; bin < 8; ++bin) {
                for (int pol = 0; pol < 2; ++pol) {
                    const Complex want(dump[32 * compared + 4 * bin + 2 * pol], dump[32 * compared + 4 * bin + 2 * pol + 1]);
                    scale = std::max(scale, std::abs(want));
                    error = std::max(error, std::abs(first.recorder->sample(m, (bin + 4) % 8, pol) - want));
                }
            }
            ++compared;
        }
        if (error > 1e-6 * scale) {
            std::printf("   %s: error %g of %g over %zu samples\n", reference.taper, error, scale, compared);
        }
        CHECK(compared == 254u);
        CHECK(error <= 1e-6 * scale);
        if (shown == nullptr) {
            shown = std::move(first.plan);
        }
    }
    std::printf("%s", shown->describe().c_str());
}

} // namespace

int main() {
    test_known_transform();
    test_a_tone();
    test_tapers();
    test_channels();
    test_refused();
    test_dspsr_filterbank();
    return testkit::report("filterbank");
}
