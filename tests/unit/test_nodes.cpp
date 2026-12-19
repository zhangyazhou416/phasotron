// Tests for the unpack and detect nodes.
//
// unpack is checked sample by sample against the bytes of the PSRFITS fixtures, decoded here
// independently through CFITSIO. The order of the values inside a sample is the one dspsr reads:
// polarization by polarization, channel fastest. That was established by folding the two-polarization
// fixtures with dspsr itself; their polarizations hold independent noise, so any other order fails
// these checks too. detect is checked against the formulas of dspsr's Detection: in double for
// every sample, and operation by operation in float32 over whole volumes.

#include "check.hpp"
#include "toy_nodes.hpp"

#include "phasotron/io/psrfits_search.hpp"
#include "phasotron/ops/detect.hpp"
#include "phasotron/ops/registry.hpp"
#include "phasotron/ops/unpack.hpp"
#include "phasotron/pipeline/defaults.hpp"
#include "phasotron/pipeline/flow.hpp"
#include "phasotron/pipeline/plan.hpp"
#include "phasotron/pipeline/runtime.hpp"

#include <fitsio.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <string>
#include <utility>
#include <vector>

namespace {

using phasotron::BufferRef;
using phasotron::Contract;
using phasotron::Detect;
using phasotron::DetectMode;
using phasotron::Domain;
using phasotron::Error;
using phasotron::ErrorCode;
using phasotron::Flow;
using phasotron::LayoutChoice;
using phasotron::Node;
using phasotron::NodeRegistry;
using phasotron::Observation;
using phasotron::Params;
using phasotron::Plan;
using phasotron::Planner;
using phasotron::Rational;
using phasotron::RawOrder;
using phasotron::RawPacking;
using phasotron::Signal;
using phasotron::SignalState;
using phasotron::SignalType;
using phasotron::Space;
using phasotron::TimeLayout;
using phasotron::Unpack;
using phasotron::WeightRule;
using phasotron::Window;
using phasotron::io::PsrfitsSearchSource;

const std::string kData = PHASOTRON_TEST_DATA "/psrfits/";

//! The levels dspsr gives 2-bit samples.
constexpr float kTwoBit[4] = {-2.0f, -0.5f, 0.5f, 2.0f};

const DetectMode kModes[] = {DetectMode::Intensity,     DetectMode::PPQQ,    DetectMode::PP,
                             DetectMode::QQ,            DetectMode::Power,   DetectMode::Coherence,
                             DetectMode::Stokes};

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


//! Keeps every sample it is fed, per polarization and channel, in stream order.
class Tap : public phasotron::ReduceNode {
public:
    Contract contract(const SignalType& in, Observation&) const override {
        phasotron::require_float(in, "tap");
        Contract contract;
        contract.out = in;
        return contract;
    }

    void accumulate(const Signal& in) override {
        if (series_.empty()) {
            nchan_ = in.type.nchan;
            series_.resize(static_cast<std::size_t>(in.type.planes()));
        }
        for (int pol = 0; pol < in.type.npol; ++pol) {
            for (int chan = 0; chan < in.type.nchan; ++chan) {
                std::vector<float>& series = series_[static_cast<std::size_t>(pol * nchan_ + chan)];
                for (std::int64_t j = 0; j < static_cast<std::int64_t>(in.window.size()); ++j) {
                    series.push_back(*in.sample(j, chan, pol));
                }
            }
        }
    }

    float at(int chan, int pol, std::uint64_t i) const {
        return series_[static_cast<std::size_t>(pol * nchan_ + chan)][static_cast<std::size_t>(i)];
    }

    std::size_t count(int chan, int pol) const {
        return series_[static_cast<std::size_t>(pol * nchan_ + chan)].size();
    }

private:
    int nchan_ = 0;
    std::vector<std::vector<float>> series_;
};

void add_tap(NodeRegistry& nodes) {
    nodes.add("tap", [](const Params&, const std::string&) { return std::unique_ptr<Node>(new Tap); });
}

// ---------------------------------------------------------------------------------------------
// unpack

//! The DATA, DAT_SCL and DAT_OFFS columns of a fixture, read straight through CFITSIO.
struct File {
    int nchan = 0;
    int npol = 0;
    int nbit = 0;
    long rows = 0;                      // Rows of the SUBINT table.
    long per_row = 0;                   // Samples in a row (NSBLK).
    long row_bytes = 0;                 // Bytes of DATA in a row.
    double zero_offset = 0.0;           // ZERO_OFF
    bool has_scales = false;            // Whether DAT_SCL and DAT_OFFS are there.
    std::vector<unsigned char> bytes;   // DATA, rows back to back.
    std::vector<float> scales;          // DAT_SCL, rows back to back.
    std::vector<float> offsets;         // DAT_OFFS, rows back to back.
};

File read_file(const std::string& path) {
    fitsfile* fits = nullptr;
    int status = 0;
    fits_open_file(&fits, path.c_str(), READONLY, &status);
    char subint[] = "SUBINT";
    fits_movnam_hdu(fits, BINARY_TBL, subint, 0, &status);
    File file;
    fits_get_num_rows(fits, &file.rows, &status);
    fits_read_key(fits, TINT, "NCHAN", &file.nchan, nullptr, &status);
    fits_read_key(fits, TINT, "NPOL", &file.npol, nullptr, &status);
    fits_read_key(fits, TINT, "NBITS", &file.nbit, nullptr, &status);
    int samples_per_row = 0;
    fits_read_key(fits, TINT, "NSBLK", &samples_per_row, nullptr, &status);
    file.per_row = samples_per_row;
    fits_read_key(fits, TDOUBLE, "ZERO_OFF", &file.zero_offset, nullptr, &status);

    int column = 0;
    int column_type = 0;
    long repeat = 0;
    long width = 0;
    int any_null = 0;
    char data[] = "DATA";
    char scale[] = "DAT_SCL";
    char offset[] = "DAT_OFFS";
    fits_get_colnum(fits, CASESEN, data, &column, &status);
    fits_get_coltype(fits, column, &column_type, &repeat, &width, &status);
    file.row_bytes = repeat * width;
    file.bytes.resize(static_cast<std::size_t>(file.rows * file.row_bytes));
    fits_read_col_byt(fits, column, 1, 1, static_cast<long>(file.bytes.size()), 0, file.bytes.data(),
                      &any_null, &status);

    fits_get_colnum(fits, CASESEN, scale, &column, &status);
    if (status == 0) {
        file.has_scales = true;
        const long count = file.rows * file.npol * file.nchan;
        file.scales.resize(static_cast<std::size_t>(count));
        file.offsets.resize(static_cast<std::size_t>(count));
        fits_read_col(fits, TFLOAT, column, 1, 1, count, nullptr, file.scales.data(), &any_null, &status);
        fits_get_colnum(fits, CASESEN, offset, &column, &status);
        fits_read_col(fits, TFLOAT, column, 1, 1, count, nullptr, file.offsets.data(), &any_null, &status);
    } else if (status == BAD_COL_NUM) {
        status = 0;
    }

    fits_close_file(fits, &status);
    CHECK(status == 0);
    return file;
}

//! The float32 value dspsr's FITSUnpacker makes of sample `i`, channel `chan`, polarization `pol`.
float reference(const File& file, std::uint64_t i, int chan, int pol, bool scloffs) {
    const std::uint64_t values = static_cast<std::uint64_t>(file.nchan * file.npol);
    const std::uint64_t row = i / static_cast<std::uint64_t>(file.per_row);
    const std::uint64_t local = i % static_cast<std::uint64_t>(file.per_row);
    // PSRFITS lists the values of a sample polarization by polarization, channel fastest.
    std::uint64_t bit = (local * values + static_cast<std::uint64_t>(pol * file.nchan + chan)) *
                        static_cast<std::uint64_t>(file.nbit);
    const unsigned char* bytes =
        file.bytes.data() + static_cast<std::size_t>(row) * static_cast<std::size_t>(file.row_bytes);
    unsigned raw = 0;
    for (int b = 0; b < file.nbit; ++b, ++bit) {
        raw = raw * 2 + ((bytes[bit / 8] >> (7 - bit % 8)) & 1);
    }
    const bool scaled = scloffs && file.has_scales;
    const float zero = scaled ? static_cast<float>(std::fabs(file.zero_offset)) : 0.0f;
    // Unlike the other widths, 2-bit values go through their non-linear levels.
    float value = file.nbit == 2 ? kTwoBit[raw] : static_cast<float>(raw) - zero;
    if (scaled) {
        const std::size_t entry =
            static_cast<std::size_t>(row * values + static_cast<std::uint64_t>(pol * file.nchan + chan));
        value = std::fmaf(value, file.scales[entry], file.offsets[entry]);
    }
    return value;
}

struct Fixture {
    const char* file;
    int nbit;
    int nchan;
    int npol;
};

//! Whether every sample of a fixture came out of `tap` as the reference decodes it.
bool matches(const Tap& tap, const File& file, bool scloffs, std::uint64_t total) {
    for (int pol = 0; pol < file.npol; ++pol) {
        for (int chan = 0; chan < file.nchan; ++chan) {
            if (tap.count(chan, pol) != total) {
                std::printf("   pol %d chan %d: %zu samples, want %llu\n", pol, chan, tap.count(chan, pol),
                            static_cast<unsigned long long>(total));
                return false;
            }
        }
    }
    for (std::uint64_t i = 0; i < total; ++i) {
        for (int pol = 0; pol < file.npol; ++pol) {
            for (int chan = 0; chan < file.nchan; ++chan) {
                const float want = reference(file, i, chan, pol, scloffs);
                if (tap.at(chan, pol, i) != want) {
                    std::printf("   sample %llu pol %d chan %d: got %.9g, want %.9g\n",
                                static_cast<unsigned long long>(i), pol, chan,
                                static_cast<double>(tap.at(chan, pol, i)), static_cast<double>(want));
                    return false;
                }
            }
        }
    }
    return true;
}

//! The whole fixture through the runtime, cut into jobs of `span` samples, with `detect` after
//! `unpack` to show that detected data pass through it.
bool runs_to_reference(const Fixture& fixture, bool scloffs, TimeLayout layout, std::uint64_t span) {
    PsrfitsSearchSource source(kData + fixture.file);
    NodeRegistry nodes;
    phasotron::register_builtin_nodes(nodes);
    add_tap(nodes);
    Flow flow;
    flow.add("unpack", {{"layout", layout == TimeLayout::FPT ? "fpt" : "tfp"}, {"scloffs", scloffs ? "1" : "0"}});
    flow.add("detect");
    flow.add("tap");
    Planner planner;
    planner.options().job_span = span;
    Plan plan = planner.plan(flow, source, nodes);
    // Raw data are read in place: the first stage has no input window of its own.
    if (plan.stages()[0].in_data.bytes() != 0 || plan.stages()[0].window_capacity != 0 ||
        plan.stages()[1].in_data.bytes() == 0) {
        std::printf("   %s: window buffers of the head stage\n", fixture.file);
        return false;
    }
    phasotron::Runtime runtime(plan);
    runtime.run(source);
    const Tap& tap = dynamic_cast<const Tap&>(*plan.stages().back().node);
    if (!matches(tap, read_file(kData + fixture.file), scloffs, source.total_samples())) {
        std::printf("   %s scloffs %d layout %s span %llu\n", fixture.file, scloffs ? 1 : 0,
                    layout == TimeLayout::FPT ? "fpt" : "tfp", static_cast<unsigned long long>(span));
        return false;
    }
    return true;
}

//! Every sample of every fixture, read window by window straight from the source.
void test_unpack_windows() {
    testkit::section("unpack: every sample against the bytes of the file");
    const Fixture fixtures[] = {
        {"search_8bit_1pol.fits", 8, 8, 1},        //
        {"search_8bit_2pol.fits", 8, 8, 2},        //
        {"search_2bit_2pol.fits", 2, 8, 2},        //
        {"search_4bit_1pol_const.fits", 4, 8, 1},  //
        {"search_2bit_1pol.fits", 2, 8, 1},        //
        {"search_1bit_1pol.fits", 1, 8, 1},        //
    };
    for (const Fixture& fixture : fixtures) {
        const File file = read_file(kData + fixture.file);
        PsrfitsSearchSource source(kData + fixture.file);
        const std::uint64_t total = source.total_samples();
        CHECK(file.nbit == fixture.nbit && file.nchan == fixture.nchan && file.npol == fixture.npol);
        CHECK(file.rows > 1);
        for (const TimeLayout layout : {TimeLayout::FPT, TimeLayout::TFP}) {
            for (const bool scloffs : {false, true}) {
                Unpack unpack(layout == TimeLayout::FPT ? LayoutChoice::Fpt : LayoutChoice::Tfp, scloffs);
                Observation meta = source.observation();
                const Contract contract = unpack.contract(source.info(), meta);
                std::vector<float> data(static_cast<std::size_t>(total * file.nchan * file.npol));
                // Window sizes that start inside rows and cut rows in two.
                for (const std::uint64_t size : {std::uint64_t{1}, std::uint64_t{3}, std::uint64_t{1000},
                                                 std::uint64_t{2047}, std::uint64_t{12288}, std::uint64_t{70000}}) {
                    for (std::uint64_t begin = 0; begin < total; begin += size) {
                        const std::uint64_t count = std::min(size, total - begin);
                        Signal in;
                        if (!source.read(begin, count, in)) {
                            CHECK(false);
                            return;
                        }
                        Signal out;
                        out.type = contract.out;
                        out.window = in.window;
                        out.data = BufferRef{data.data(), static_cast<std::uint64_t>(data.size() * sizeof(float)),
                                             Space::Host};
                        out.plane_stride = count;
                        unpack.process(in, out);
                        for (std::uint64_t j = 0; j < count; ++j) {
                            for (int pol = 0; pol < file.npol; ++pol) {
                                for (int chan = 0; chan < file.nchan; ++chan) {
                                    const float got = *out.sample(static_cast<std::int64_t>(j), chan, pol);
                                    const float want = reference(file, begin + j, chan, pol, scloffs);
                                    if (got != want) {
                                        CHECK(got == want);
                                        std::printf("   %s %s scloffs %d: sample %llu pol %d chan %d: got %.9g, want %.9g\n",
                                                    fixture.file, layout == TimeLayout::FPT ? "fpt" : "tfp",
                                                    scloffs ? 1 : 0, static_cast<unsigned long long>(begin + j), pol,
                                                    chan, static_cast<double>(got), static_cast<double>(want));
                                        return;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

//! The same through the planner and runtime: the result does not depend on the job span.
void test_unpack_runtime() {
    testkit::section("unpack: through the runtime, any job span");
    const Fixture fixtures[] = {
        {"search_8bit_2pol.fits", 8, 8, 2},
        {"search_2bit_2pol.fits", 2, 8, 2},
        {"search_4bit_1pol_const.fits", 4, 8, 1},
        {"search_1bit_1pol.fits", 1, 8, 1},
    };
    for (const Fixture& fixture : fixtures) {
        for (const TimeLayout layout : {TimeLayout::FPT, TimeLayout::TFP}) {
            for (const bool scloffs : {false, true}) {
                // 0 is the automatic span, one job here; 400 and 12289 cut rows and the file short.
                for (const std::uint64_t span : {std::uint64_t{0}, std::uint64_t{1024}, std::uint64_t{400},
                                                 std::uint64_t{12289}}) {
                    CHECK(runs_to_reference(fixture, scloffs, layout, span));
                }
            }
        }
    }
}

//! Raw bytes for `count` samples, packed most significant bits first in the order `order` says.
std::vector<unsigned char> encode(int nbit, int nchan, int npol, RawOrder order, std::uint64_t count,
                                  const std::function<unsigned(int chan, int pol, std::uint64_t i)>& code) {
    const std::uint64_t values = static_cast<std::uint64_t>(nchan * npol);
    std::vector<unsigned char> bytes(
        static_cast<std::size_t>(count * values * static_cast<std::uint64_t>(nbit) / 8), 0);
    for (std::uint64_t i = 0; i < count; ++i) {
        for (int pol = 0; pol < npol; ++pol) {
            for (int chan = 0; chan < nchan; ++chan) {
                const std::uint64_t index = order == RawOrder::PolChan
                                                ? static_cast<std::uint64_t>(pol * nchan + chan)
                                                : static_cast<std::uint64_t>(chan * npol + pol);
                std::uint64_t bit = (i * values + index) * static_cast<std::uint64_t>(nbit);
                const unsigned raw = code(chan, pol, i);
                for (int b = nbit - 1; b >= 0; --b, ++bit) {
                    bytes[static_cast<std::size_t>(bit / 8)] |=
                        static_cast<unsigned char>(((raw >> b) & 1u) << (7 - bit % 8));
                }
            }
        }
    }
    return bytes;
}

//! Unpack one row of synthetic bytes and check every value, with and without digitizer scales.
void check_packing(const char* what, int nbit, int nchan, int npol, RawOrder order, bool big_endian,
                   bool is_signed, float zero) {
    const std::uint64_t count = 5;
    const unsigned mask = nbit == 16 ? 0xFFFFu : (1u << nbit) - 1;
    // Every (sample, channel, polarization) gets its own code.
    const auto code = [=](int chan, int pol, std::uint64_t i) {
        return static_cast<unsigned>((i * 12345 + static_cast<std::uint64_t>(chan) * 4321 +
                                      static_cast<std::uint64_t>(pol) * 23456 + 7) &
                                     mask);
    };
    // Digitizer scales differ from one (polarization, channel) to the next.
    const auto scale_of = [=](int chan, int pol) {
        return 1.0f + 0.25f * static_cast<float>(pol * nchan + chan);
    };
    const auto offset_of = [=](int chan, int pol) {
        return -10.0f - static_cast<float>(pol * nchan + chan);
    };
    // The bytes a digitizer writes: the code as it is, unless 16-bit values are stored the other
    // way around.
    const auto stored = [=](int chan, int pol, std::uint64_t i) {
        const unsigned raw = code(chan, pol, i);
        return nbit == 16 && !big_endian ? ((raw & 0xFFu) << 8) | (raw >> 8) : raw;
    };
    std::vector<unsigned char> bytes = encode(nbit, nchan, npol, order, count, stored);
    std::vector<std::uint64_t> row_counts{count};
    std::vector<float> scales;
    std::vector<float> offsets;
    for (int pol = 0; pol < npol; ++pol) {
        for (int chan = 0; chan < nchan; ++chan) {
            scales.push_back(scale_of(chan, pol));
            offsets.push_back(offset_of(chan, pol));
        }
    }

    for (const bool scloffs : {false, true}) {
        // What dspsr's FITSUnpacker makes of a code.
        const auto value_of = [=](int chan, int pol, std::uint64_t i) {
            const unsigned raw = code(chan, pol, i);
            float value = static_cast<float>(raw);
            if (nbit == 2) {
                value = kTwoBit[raw];
            } else {
                if (nbit == 16 && is_signed) {
                    value = static_cast<float>(static_cast<std::int16_t>(raw));
                } else if (nbit == 8 && is_signed) {
                    value = static_cast<float>(static_cast<signed char>(raw));
                }
                // 16-bit values have no zero level.
                if (nbit != 16 && scloffs) {
                    value = value - zero;
                }
            }
            if (scloffs) {
                value = std::fmaf(value, scale_of(chan, pol), offset_of(chan, pol));
            }
            return value;
        };

        SignalType type;
        type.domain = Domain::Raw;
        type.dtype = phasotron::DType::Packed;
        type.layout = TimeLayout::TFP;
        type.nbit = nbit;
        type.nchan = nchan;
        type.npol = npol;
        type.ndim = 1;
        RawPacking packing;
        packing.order = order;
        packing.big_endian = big_endian;
        packing.is_signed = is_signed;
        packing.zero_offset = zero;
        packing.row_counts = row_counts.data();
        packing.rows = 1;
        packing.scales = scales.data();
        packing.offsets = offsets.data();
        Signal in;
        in.type = type;
        in.window = Window{0, count};
        in.data = BufferRef{bytes.data(), bytes.size(), Space::Host};
        in.raw = &packing;

        for (const TimeLayout layout : {TimeLayout::FPT, TimeLayout::TFP}) {
            Unpack unpack(layout == TimeLayout::FPT ? LayoutChoice::Fpt : LayoutChoice::Tfp, scloffs);
            Observation meta;
            meta.state = SignalState::Intensity;
            const Contract contract = unpack.contract(type, meta);
            std::vector<float> out_data(static_cast<std::size_t>(count * nchan * npol));
            Signal out;
            out.type = contract.out;
            out.window = in.window;
            out.data = BufferRef{out_data.data(), static_cast<std::uint64_t>(out_data.size() * sizeof(float)),
                                 Space::Host};
            out.plane_stride = count;
            unpack.process(in, out);
            for (std::uint64_t i = 0; i < count; ++i) {
                for (int pol = 0; pol < npol; ++pol) {
                    for (int chan = 0; chan < nchan; ++chan) {
                        const float got = *out.sample(static_cast<std::int64_t>(i), chan, pol);
                        const float want = value_of(chan, pol, i);
                        if (got != want) {
                            CHECK(got == want);
                            std::printf("   %s %s scloffs %d: sample %llu pol %d chan %d: got %.9g, want %.9g\n", what,
                                        layout == TimeLayout::FPT ? "fpt" : "tfp", scloffs ? 1 : 0,
                                        static_cast<unsigned long long>(i), pol, chan, static_cast<double>(got),
                                        static_cast<double>(want));
                            return;
                        }
                    }
                }
            }
        }
    }
}

void test_unpack_packing() {
    testkit::section("unpack: widths and orders no fixture has");
    check_packing("16-bit big-endian signed", 16, 2, 2, RawOrder::PolChan, true, true, 0.0f);
    check_packing("16-bit little-endian unsigned", 16, 2, 2, RawOrder::PolChan, false, false, 0.0f);
    check_packing("8-bit signed", 8, 3, 2, RawOrder::PolChan, false, true, 3.5f);
    check_packing("8-bit with zero offset", 8, 3, 2, RawOrder::PolChan, false, false, 127.5f);
    check_packing("4-bit channel fastest", 4, 4, 2, RawOrder::ChanPol, false, false, 7.5f);
    check_packing("4-bit polarization fastest", 4, 4, 2, RawOrder::PolChan, false, false, 7.5f);
    check_packing("2-bit channel fastest", 2, 4, 2, RawOrder::ChanPol, false, false, 1.5f);
    check_packing("2-bit polarization fastest", 2, 4, 2, RawOrder::PolChan, false, false, 1.5f);
    check_packing("1-bit channel fastest", 1, 8, 2, RawOrder::ChanPol, false, false, 0.5f);
    check_packing("1-bit polarization fastest", 1, 8, 2, RawOrder::PolChan, false, false, 0.5f);
}

void test_unpack_contract() {
    testkit::section("unpack: contract and rejected input");
    PsrfitsSearchSource source(kData + "search_8bit_1pol.fits");
    Unpack auto_unpack;
    Observation meta = source.observation();
    Contract contract = auto_unpack.contract(source.info(), meta);
    // Detected data are best in TFP order, baseband in FPT order.
    CHECK(contract.out.layout == TimeLayout::TFP);
    CHECK(contract.out.domain == Domain::Detected);
    CHECK(contract.out.dtype == phasotron::DType::Float32);
    CHECK(contract.out.nbit == 32);
    CHECK(contract.out.nchan == 8 && contract.out.npol == 1 && contract.out.ndim == 1);
    CHECK(contract.out.rate == phasotron::Rational{1, 1});
    CHECK(contract.lookback == 0 && contract.ratio == phasotron::Rational{1, 1} && contract.delay == 0.0);
    CHECK(contract.weights == WeightRule::PassThrough);
    CHECK(meta.state == source.observation().state);

    meta = source.observation();
    meta.state = SignalState::Analytic;
    contract = auto_unpack.contract(source.info(), meta);
    CHECK(contract.out.layout == TimeLayout::FPT);
    CHECK(contract.out.domain == Domain::Baseband);
    CHECK(meta.state == SignalState::Analytic);
    meta = source.observation();
    contract = Unpack(LayoutChoice::Fpt).contract(source.info(), meta);
    CHECK(contract.out.layout == TimeLayout::FPT);

    SignalType baseband;
    baseband.domain = Domain::Baseband;
    baseband.dtype = phasotron::DType::Float32;
    baseband.nbit = 32;
    ErrorCode code = ErrorCode::InvalidArgument;
    std::string message = thrown([&] { static_cast<void>(auto_unpack.contract(baseband, meta)); }, &code);
    CHECK(code == ErrorCode::InvalidState);
    CHECK(message == "unpack: needs Raw input, got Baseband/FPT[1,1,1]");

    SignalType raw = source.info();
    raw.layout = TimeLayout::FPT;
    code = ErrorCode::InvalidArgument;
    message = thrown([&] { static_cast<void>(auto_unpack.contract(raw, meta)); }, &code);
    CHECK(code == ErrorCode::NotImplemented);
    CHECK(message.find("stored plane by plane") != std::string::npos);

    raw = source.info();
    raw.nbit = 3;
    code = ErrorCode::InvalidArgument;
    message = thrown([&] { static_cast<void>(auto_unpack.contract(raw, meta)); }, &code);
    CHECK(code == ErrorCode::NotImplemented);
    CHECK(message.find("samples of 3 bits") != std::string::npos);

    // Three channels of 4 bits leave half a byte in every sample.
    raw = source.info();
    raw.nbit = 4;
    raw.nchan = 3;
    code = ErrorCode::InvalidArgument;
    message = thrown([&] { static_cast<void>(auto_unpack.contract(raw, meta)); }, &code);
    CHECK(code == ErrorCode::UnsupportedFormat);
    CHECK(message.find("does not fill a whole number of bytes") != std::string::npos);
}

// ---------------------------------------------------------------------------------------------
// detect

constexpr int kChannels = 2;

using Value = std::function<float(int chan, int pol, int dim, std::uint64_t i)>;
using Weight = std::function<std::uint16_t(int chan, int pol, std::uint64_t i)>;

//! Values with a wide range of magnitudes, different for every (sample, channel, polarization, dimension).
float arbitrary(int chan, int pol, int dim, std::uint64_t i) {
    const double t = static_cast<double>(i) + 0.37 * chan + 1.1 * pol + 2.3 * dim;
    return static_cast<float>(std::sin(0.7 * t) * std::pow(2.0, 6.0 * std::sin(0.21 * t)));
}

//! Invalid where it hurts: the second polarization at sample 3, the first at sample 7.
std::uint16_t holed(int /*chan*/, int pol, std::uint64_t i) {
    return (i == 3 && pol == 1) || (i == 7 && pol == 0) ? 0 : 1;
}

//! A signal of `count` samples, laid out the way the runtime lays out its windows.
struct Volume {
    SignalType type;
    std::vector<float> data;
    std::vector<std::uint16_t> weights;
    Signal signal;

    //! Room for `count` samples of `signal_type`: `value` everywhere and, when asked for, the
    //! weights of `weight`.
    void allocate(const SignalType& signal_type, std::uint64_t count, const Value& value, bool with_weights,
                  const Weight& weight) {
        type = signal_type;
        data.assign(static_cast<std::size_t>(count) * static_cast<std::size_t>(type.planes()) *
                        static_cast<std::size_t>(type.ndim),
                    0.0f);
        signal = Signal{};
        signal.type = type;
        signal.window = Window{0, count};
        signal.data = BufferRef{data.data(), static_cast<std::uint64_t>(data.size() * sizeof(float)), Space::Host};
        signal.plane_stride = count * static_cast<std::uint64_t>(type.ndim);
        for (std::int64_t i = 0; i < static_cast<std::int64_t>(count); ++i) {
            for (int pol = 0; pol < type.npol; ++pol) {
                for (int chan = 0; chan < type.nchan; ++chan) {
                    for (int dim = 0; dim < type.ndim; ++dim) {
                        signal.sample(i, chan, pol)[dim] = value(chan, pol, dim, static_cast<std::uint64_t>(i));
                    }
                }
            }
        }
        if (with_weights) {
            weights.assign(static_cast<std::size_t>(count) * static_cast<std::size_t>(type.planes()), 1);
            signal.weights = BufferRef{weights.data(), static_cast<std::uint64_t>(weights.size() * sizeof(std::uint16_t)),
                                       Space::Host};
            signal.weight_stride = count;
            for (std::int64_t i = 0; i < static_cast<std::int64_t>(count); ++i) {
                for (int pol = 0; pol < type.npol; ++pol) {
                    for (int chan = 0; chan < type.nchan; ++chan) {
                        *signal.weight(i, chan, pol) = weight(chan, pol, static_cast<std::uint64_t>(i));
                    }
                }
            }
        }
    }
};

SignalType time_series(Domain domain, TimeLayout layout, int npol, int ndim) {
    SignalType type;
    type.domain = domain;
    type.dtype = phasotron::DType::Float32;
    type.layout = layout;
    type.nbit = 32;
    type.nchan = kChannels;
    type.npol = npol;
    type.ndim = ndim;
    return type;
}

const Value kZero = [](int, int, int, std::uint64_t) { return 0.0f; };
const Weight kZeroWeight = [](int, int, std::uint64_t) { return std::uint16_t{0}; };

//! Run `mode` on `in` the way the planner and runtime would: contract() rewrites a copy of the
//! input metadata, the output gets zeroed room for what the contract says, then process().
Contract detect_into(DetectMode mode, const Volume& in, const Observation& in_meta, Volume& out,
                     Observation& out_meta) {
    Detect detect(mode);
    out_meta = in_meta;
    const Contract contract = detect.contract(in.type, out_meta);
    const bool with_weights = !in.signal.weights.empty() && contract.weights != WeightRule::Drop;
    out.allocate(contract.out, in.signal.window.size(), kZero, with_weights, kZeroWeight);
    out.signal.observation = &out_meta;
    detect.process(in.signal, out.signal);
    return contract;
}

//! The first of the input polarizations that feed output polarization `o`, and how many there are.
void feeders(DetectMode mode, int npol, int o, int* first, int* fed) {
    *first = mode == DetectMode::PPQQ ? o : mode == DetectMode::QQ && npol > 1 ? 1 : 0;
    *fed = mode == DetectMode::Intensity || mode == DetectMode::Power ? npol : 1;
}

//! The magnitude of the terms the output sample is formed from. The comparison against the double
//! result is relative to it, so that cancellation does not fail the check.
double magnitude(DetectMode mode, const Volume& in, int o, int chan, std::int64_t i) {
    if (in.type.npol > 1 && (mode == DetectMode::Coherence || mode == DetectMode::Stokes)) {
        const auto a = [&](int pol, int dim) {
            return std::fabs(static_cast<double>(in.signal.sample(i, chan, pol)[dim]));
        };
        const double m = a(0, 0) + a(0, 1) + a(1, 0) + a(1, 1);
        return m * m;
    }
    int first = 0;
    int fed = 0;
    feeders(mode, in.type.npol, o, &first, &fed);
    double m = 0.0;
    for (int feeder = first; feeder < first + fed; ++feeder) {
        for (int dim = 0; dim < in.type.ndim; ++dim) {
            m += std::fabs(static_cast<double>(in.signal.sample(i, chan, feeder)[dim]));
        }
    }
    m *= m;   // Every term of the output is a product of two samples.
    return mode == DetectMode::Power ? m * m : m;
}

//! The output sample `i` of polarization `o` in channel `chan`, computed in double.
double reference(DetectMode mode, const Volume& in, int o, int chan, std::int64_t i) {
    const auto v = [&](int pol, int dim) { return static_cast<double>(in.signal.sample(i, chan, pol)[dim]); };
    if (in.type.npol > 1 && (mode == DetectMode::Coherence || mode == DetectMode::Stokes)) {
        const double p_r = v(0, 0);
        const double p_i = v(0, 1);
        const double q_r = v(1, 0);
        const double q_i = v(1, 1);
        const double pp = p_r * p_r + p_i * p_i;
        const double qq = q_r * q_r + q_i * q_i;
        if (mode == DetectMode::Coherence) {
            const double product[4] = {pp, qq, p_r * q_r + p_i * q_i, p_r * q_i - p_i * q_r};
            return product[o];
        }
        const double stokes[4] = {pp + qq, pp - qq, 2.0 * (p_r * q_r + p_i * q_i), 2.0 * (p_r * q_i - p_i * q_r)};
        return stokes[o];
    }
    int first = 0;
    int fed = 0;
    feeders(mode, in.type.npol, o, &first, &fed);
    double sum = 0.0;
    for (int feeder = first; feeder < first + fed; ++feeder) {
        for (int dim = 0; dim < in.type.ndim; ++dim) {
            sum += v(feeder, dim) * v(feeder, dim);
        }
    }
    return mode == DetectMode::Power ? sum * sum : sum;
}

//! Whether `mode` is defined for an input of `npol` polarizations of `ndim` values each.
bool applies(DetectMode mode, int npol, int ndim) {
    const bool pair = mode == DetectMode::PPQQ || mode == DetectMode::QQ || mode == DetectMode::Coherence ||
                      mode == DetectMode::Stokes;
    if (npol == 1) {
        return true;   // Whatever the mode, a single polarization gives its power.
    }
    if (pair && npol != 2) {
        return false;
    }
    if (!pair && npol > 2) {
        return false;
    }
    return ndim == 2 || (mode != DetectMode::Coherence && mode != DetectMode::Stokes);
}

SignalState state_of(DetectMode mode, int npol) {
    if (npol == 1) {
        return SignalState::PP;   // A single polarization has nothing to combine with.
    }
    switch (mode) {
        case DetectMode::Intensity: return SignalState::Intensity;
        case DetectMode::PPQQ:      return SignalState::PPQQ;
        case DetectMode::PP:        return SignalState::PP;
        case DetectMode::QQ:        return SignalState::QQ;
        case DetectMode::Power:     return SignalState::NthPower;
        case DetectMode::Coherence: return SignalState::Coherence;
        case DetectMode::Stokes:    return SignalState::Stokes;
    }
    return SignalState::PP;
}

int npol_of(DetectMode mode, int npol) {
    if (npol == 1) {
        return 1;
    }
    return mode == DetectMode::Coherence || mode == DetectMode::Stokes ? 4 : mode == DetectMode::PPQQ ? 2 : 1;
}

const std::pair<int, int> kInputs[] = {{1, 1}, {1, 2}, {2, 1}, {2, 2}};   // Polarizations, values per sample.

//! The kinds of baseband input: real or complex, one or two polarizations.
SignalState input_state(int ndim) {
    return ndim == 2 ? SignalState::Analytic : SignalState::Nyquist;
}

//! Every mode on every kind of input, in both layouts, in double.
void test_detect_modes() {
    testkit::section("detect: every mode against the formulas, in double");
    const std::uint64_t count = 61;
    for (const TimeLayout layout : {TimeLayout::FPT, TimeLayout::TFP}) {
        for (const auto& input : kInputs) {
            const int npol = input.first;
            const int ndim = input.second;
            Observation in_meta;
            in_meta.state = input_state(ndim);
            Volume in;
            in.allocate(time_series(Domain::Baseband, layout, npol, ndim), count, arbitrary, true, holed);
            in.signal.observation = &in_meta;

            for (const DetectMode mode : kModes) {
                Volume out;
                Observation out_meta;
                Contract contract;
                ErrorCode code = ErrorCode::InvalidArgument;
                const std::string message =
                    thrown([&] { contract = detect_into(mode, in, in_meta, out, out_meta); }, &code);
                if (!applies(mode, npol, ndim)) {
                    CHECK(code == ErrorCode::InvalidArgument);
                    CHECK(message.find("detect: mode '" + phasotron::to_string(mode) + "'") == 0);
                    continue;
                }
                CHECK(message.empty());
                CHECK(out_meta.state == state_of(mode, npol));
                CHECK(contract.out.domain == Domain::Detected);
                CHECK(contract.out.npol == npol_of(mode, npol));
                CHECK(contract.out.ndim == 1);
                CHECK(contract.out.layout == layout && contract.out.nchan == kChannels);
                CHECK(contract.ratio == phasotron::Rational{1, 1} && contract.lookback == 0);
                CHECK(in_meta.state == input_state(ndim));

                for (std::int64_t i = 0; i < static_cast<std::int64_t>(count); ++i) {
                    for (int o = 0; o < out.type.npol; ++o) {
                        for (int chan = 0; chan < kChannels; ++chan) {
                            const float got = *out.signal.sample(i, chan, o);
                            const double want = reference(mode, in, o, chan, i);
                            if (std::fabs(got - want) > 1e-5 * magnitude(mode, in, o, chan, i)) {
                                CHECK(std::fabs(got - want) <= 1e-5 * magnitude(mode, in, o, chan, i));
                                std::printf("   mode %s on %d pol of ndim %d, layout %s: sample %lld pol %d chan %d: got %.9g, want %.9g\n",
                                            phasotron::to_string(mode).c_str(), npol, ndim,
                                            layout == TimeLayout::FPT ? "fpt" : "tfp", static_cast<long long>(i), o, chan,
                                            static_cast<double>(got), want);
                                return;
                            }
                        }
                    }
                }

                // The runtime copies the weights when each output has a polarization of its own;
                // otherwise the node takes the least weight of those that feed each output.
                if (contract.weights == WeightRule::Recompute) {
                    for (std::int64_t i = 0; i < static_cast<std::int64_t>(count); ++i) {
                        for (int o = 0; o < out.type.npol; ++o) {
                            int first = 0;
                            int fed = 0;
                            feeders(mode, npol, o, &first, &fed);
                            for (int chan = 0; chan < kChannels; ++chan) {
                                std::uint16_t want = *in.signal.weight(i, chan, first);
                                for (int feeder = 1; feeder < fed; ++feeder) {
                                    want = std::min(want, *in.signal.weight(i, chan, first + feeder));
                                }
                                CHECK(*out.signal.weight(i, chan, o) == want);
                            }
                        }
                    }
                }
            }
        }
    }
}

//! The float32 value dspsr's Detection forms, one operation at a time. `sample[pol]` holds the
//! values of one polarization at this time.
float dspsr_value(DetectMode mode, int npol, int ndim, const float* const* sample, int o) {
    if (npol > 1 && (mode == DetectMode::Coherence || mode == DetectMode::Stokes)) {
        const float* p = sample[0];
        const float* q = sample[1];
        const float p_r = p[0];
        const float p_i = p[1];
        const float q_r = q[0];
        const float q_i = q[1];
        const float pp = p_r * p_r + p_i * p_i;
        const float qq = q_r * q_r + q_i * q_i;
        if (mode == DetectMode::Coherence) {
            const float product[4] = {pp, qq, p_r * q_r + p_i * q_i, p_r * q_i - p_i * q_r};
            return product[o];
        }
        const float stokes[4] = {pp + qq, pp - qq, 2.0f * (p_r * q_r + p_i * q_i), 2.0f * (p_r * q_i - p_i * q_r)};
        return stokes[o];
    }
    int first = 0;
    int fed = 0;
    feeders(mode, npol, o, &first, &fed);
    float sum = 0.0f;
    for (int feeder = first; feeder < first + fed; ++feeder) {
        const float* values = sample[feeder];
        for (int dim = 0; dim < ndim; ++dim) {
            sum += values[dim] * values[dim];
        }
    }
    return mode == DetectMode::Power ? sum * sum : sum;
}

//! The float32 operations are dspsr's, one at a time: not a double sum rounded once at the end.
void test_detect_bit_exact() {
    testkit::section("detect: float32 operation by operation, as dspsr does");
    const std::uint64_t count = 500;
    for (const TimeLayout layout : {TimeLayout::FPT, TimeLayout::TFP}) {
        for (const auto& input : kInputs) {
            const int npol = input.first;
            const int ndim = input.second;
            Observation in_meta;
            in_meta.state = input_state(ndim);
            Volume in;
            in.allocate(time_series(Domain::Baseband, layout, npol, ndim), count, arbitrary, false, holed);
            in.signal.observation = &in_meta;
            for (const DetectMode mode : kModes) {
                if (!applies(mode, npol, ndim)) {
                    continue;
                }
                Volume out;
                Observation out_meta;
                static_cast<void>(detect_into(mode, in, in_meta, out, out_meta));
                std::uint64_t rounded = 0;   // Samples that are not the double result rounded once.
                std::uint64_t wrong = 0;
                for (std::int64_t i = 0; i < static_cast<std::int64_t>(count); ++i) {
                    for (int o = 0; o < out.type.npol; ++o) {
                        for (int chan = 0; chan < kChannels; ++chan) {
                            const float* sample[2] = {in.signal.sample(i, chan, 0),
                                                      in.signal.sample(i, chan, std::min(npol, 2) - 1)};
                            const float got = *out.signal.sample(i, chan, o);
                            wrong += got != dspsr_value(mode, npol, ndim, sample, o);
                            rounded += got != static_cast<float>(reference(mode, in, o, chan, i));
                        }
                    }
                }
                CHECK(wrong == 0);
                // Wherever more than one product is added, some results differ from the double
                // sum rounded once; a comparison that could not tell the two apart proves nothing.
                int first = 0;
                int fed = 0;
                feeders(mode, npol, 0, &first, &fed);
                const bool several = fed * ndim > 1;
                CHECK(!several || rounded > 0);
                if (wrong != 0 || (several && rounded == 0)) {
                    std::printf("   mode %s on %d pol of ndim %d, layout %s: %llu wrong, %llu differ from the rounded double\n",
                                phasotron::to_string(mode).c_str(), npol, ndim,
                                layout == TimeLayout::FPT ? "fpt" : "tfp", static_cast<unsigned long long>(wrong),
                                static_cast<unsigned long long>(rounded));
                }
            }
        }
    }
}

//! Detected input comes out unchanged, whatever the mode: the state, every value and every weight.
void test_detect_passthrough() {
    testkit::section("detect: detected input passes through");
    const std::uint64_t count = 23;
    const SignalState states[] = {SignalState::Intensity, SignalState::PPQQ, SignalState::Coherence,
                                  SignalState::Stokes, SignalState::NthPower};
    for (const TimeLayout layout : {TimeLayout::FPT, TimeLayout::TFP}) {
        for (const SignalState state : states) {
            const int npol = state == SignalState::Intensity || state == SignalState::NthPower
                                 ? 1
                                 : state == SignalState::PPQQ ? 2 : 4;
            Observation in_meta;
            in_meta.state = state;
            Volume in;
            in.allocate(time_series(Domain::Detected, layout, npol, 1), count, arbitrary, true, holed);
            in.signal.observation = &in_meta;
            for (const DetectMode mode : kModes) {
                Volume out;
                Observation out_meta;
                const Contract contract = detect_into(mode, in, in_meta, out, out_meta);
                CHECK(contract.out == in.type);
                CHECK(contract.weights == WeightRule::PassThrough);
                CHECK(out_meta.state == state);
                // The output was zeroed first, so equal data and weights were copied by the node.
                const bool same = out.data == in.data && out.weights == in.weights;
                if (!same) {
                    CHECK(same);
                    std::printf("   state %d mode %s layout %s\n", static_cast<int>(state),
                                phasotron::to_string(mode).c_str(), layout == TimeLayout::FPT ? "fpt" : "tfp");
                    return;
                }
            }
        }
    }
}

void test_detect_errors() {
    testkit::section("detect: rejected input");
    Observation meta;
    SignalType type = time_series(Domain::Baseband, TimeLayout::FPT, 2, 1);
    ErrorCode code = ErrorCode::InvalidArgument;
    std::string message =
        thrown([&] { static_cast<void>(Detect(DetectMode::Stokes).contract(type, meta)); }, &code);
    CHECK(code == ErrorCode::InvalidArgument);
    CHECK(message.find("detect: mode 'stokes' needs analytic input, two values per sample; the input has 1") !=
          std::string::npos);

    type.npol = 3;
    message = thrown([&] { static_cast<void>(Detect(DetectMode::QQ).contract(type, meta)); }, &code);
    CHECK(message.find("detect: mode 'qq' needs two polarizations, the input has 3") != std::string::npos);

    type.npol = 4;
    message = thrown([&] { static_cast<void>(Detect(DetectMode::PP).contract(type, meta)); }, &code);
    CHECK(message.find("detect: mode 'pp' is defined for one or two polarizations, the input has 4") !=
          std::string::npos);

    // Raw data are not detected before they are unpacked.
    PsrfitsSearchSource source(kData + "search_8bit_1pol.fits");
    Observation raw_meta = source.observation();
    code = ErrorCode::InvalidArgument;
    message = thrown([&] { static_cast<void>(Detect().contract(source.info(), raw_meta)); }, &code);
    CHECK(code == ErrorCode::InvalidState);
    CHECK(message == "detect: needs Baseband input, got Raw[8bit,8,1,1]");

    message = thrown([] { static_cast<void>(phasotron::detect_mode("PPQQ")); });
    CHECK(message.find("unknown detection mode 'PPQQ'") != std::string::npos);
    CHECK(phasotron::to_string(DetectMode::Power) == "power");
}

// ---------------------------------------------------------------------------------------------
// registry and flows

void test_registry() {
    testkit::section("registry: parameters");
    NodeRegistry nodes;
    phasotron::register_builtin_nodes(nodes);
    CHECK(nodes.kinds() == std::vector<std::string>({"dedisperse", "detect", "filterbank", "fold", "sample_delay", "unpack", "write", "write_sigproc"}));

    // dedisperse: the dispersion measure says how long the FFT has to be, and nfft can say instead.
    {
        Observation baseband;
        baseband.rate_hz = 1e6;
        baseband.centre_frequency_mhz = 1420.0;
        baseband.bandwidth_mhz = -1.0;
        SignalType voltages;
        voltages.domain = Domain::Baseband;
        voltages.dtype = phasotron::DType::Float32;
        voltages.nbit = 32;
        voltages.npol = 2;
        voltages.ndim = 2;
        const Contract chosen = nodes.create("dedisperse", Params{{"dm", "10"}}, "dedisperse#1")->contract(voltages, baseband);
        CHECK(chosen.lookback == 224 && chosen.alignment == 224);
        CHECK(chosen.out == voltages);
        CHECK(baseband.dispersion_measure == 10.0);
        Observation other = baseband;
        const Contract given = nodes.create("dedisperse", Params{{"dm", "10"}, {"nfft", "512"}}, "dedisperse#1")
                                   ->contract(voltages, other);
        CHECK(given.lookback == 480 && std::fabs(given.delay - 464e-6) < 1e-15);
    }

    // filterbank: n channels where one came in, a sample left of every block of n, and every
    // channel said to be where it sits in the band.
    {
        Observation baseband;
        baseband.rate_hz = 1e6;
        baseband.centre_frequency_mhz = 1420.0;
        baseband.bandwidth_mhz = -1.0;
        SignalType voltages;
        voltages.domain = Domain::Baseband;
        voltages.dtype = phasotron::DType::Float32;
        voltages.nbit = 32;
        voltages.npol = 2;
        voltages.ndim = 2;
        const Contract made =
            nodes.create("filterbank", Params{{"n", "8"}, {"taper", "hanning"}}, "filterbank#1")->contract(voltages, baseband);
        CHECK(made.lookback == 0 && made.alignment == 8);
        CHECK(made.ratio == Rational{1, 8} && made.out.rate == Rational{1, 8});
        CHECK(made.out.nchan == 8 && made.out.npol == 2 && made.out.ndim == 2);
        CHECK(baseband.frequencies_mhz ==
              std::vector<double>({1420.5, 1420.375, 1420.25, 1420.125, 1420.0, 1419.875, 1419.75, 1419.625}));
        CHECK(baseband.centre_frequency_mhz == 1420.0 && baseband.bandwidth_mhz == -1.0);
    }

    PsrfitsSearchSource source(kData + "search_8bit_1pol.fits");
    Observation meta = source.observation();
    const auto unpack = [&](const Params& params) { return nodes.create("unpack", params, "unpack#1"); };
    CHECK(unpack({})->contract(source.info(), meta).out.layout == TimeLayout::TFP);
    CHECK(unpack({{"layout", "fpt"}})->contract(source.info(), meta).out.layout == TimeLayout::FPT);
    CHECK(unpack({{"layout", "tfp"}, {"scloffs", "0"}})->contract(source.info(), meta).out.layout == TimeLayout::TFP);

    // scloffs is a switch: with it the digitizer scale of the row is applied.
    const File file = read_file(kData + "search_8bit_1pol.fits");
    Signal in;
    CHECK(source.read(0, 4, in));
    std::vector<float> data(32);
    Signal out;
    out.window = in.window;
    out.data = BufferRef{data.data(), static_cast<std::uint64_t>(data.size() * sizeof(float)), Space::Host};
    out.plane_stride = 4;
    Observation scaled_meta = source.observation();
    out.type = unpack({{"scloffs", "1"}})->contract(source.info(), scaled_meta).out;
    unpack({{"scloffs", "1"}})->process(in, out);
    CHECK(*out.sample(0) == reference(file, 0, 0, 0, true));
    CHECK(*out.sample(0) != reference(file, 0, 0, 0, false));

    Observation baseband_meta;
    baseband_meta.state = SignalState::Analytic;
    const SignalType analytic = time_series(Domain::Baseband, TimeLayout::FPT, 2, 2);
    const auto detect = [&](const Params& params) { return nodes.create("detect", params, "detect#1"); };
    CHECK(detect({})->contract(analytic, baseband_meta).out.npol == 4);
    CHECK(baseband_meta.state == SignalState::Coherence);   // The default, as dspsr's and its -d 4.
    baseband_meta.state = SignalState::Analytic;
    CHECK(detect({{"mode", "stokes"}})->contract(analytic, baseband_meta).out.npol == 4);
    CHECK(baseband_meta.state == SignalState::Stokes);
    baseband_meta.state = SignalState::Analytic;
    CHECK(detect({{"mode", "ppqq"}})->contract(analytic, baseband_meta).out.npol == 2);
    CHECK(baseband_meta.state == SignalState::PPQQ);
    baseband_meta.state = SignalState::Analytic;
    CHECK(detect({{"mode", "intensity"}})->contract(analytic, baseband_meta).out.npol == 1);
    CHECK(baseband_meta.state == SignalState::Intensity);

    ErrorCode code = ErrorCode::InvalidArgument;
    std::string message = thrown([&] { static_cast<void>(unpack({{"layout", "nope"}})); }, &code);
    CHECK(message == "unpack#1: parameter layout must be one of auto, fpt, tfp, got 'nope'");
    message = thrown([&] { static_cast<void>(unpack({{"scloffs", "2"}})); }, &code);
    CHECK(message == "unpack#1: parameter scloffs must be one of 0, 1, got '2'");
    message = thrown([&] { static_cast<void>(detect({{"mode", "PPQQ"}})); }, &code);
    CHECK(message.find("detect#1: parameter mode must be one of intensity, ppqq, pp, qq, power, coherence, stokes, "
                       "got 'PPQQ'") != std::string::npos);
}

//! Sums of the squares of the sample values of a toy::Ramp by sample index modulo `nbin`, per
//! `subint` samples: what a histogram sees after each polarization was detected on its own.
std::vector<std::vector<double>> squares(const toy::Ramp& source, int nbin, int subint) {
    std::vector<std::vector<double>> sums;
    for (std::uint64_t i = 0; i < source.count(); ++i) {
        const std::size_t part = static_cast<std::size_t>(i / static_cast<std::uint64_t>(subint));
        while (sums.size() <= part) {
            sums.emplace_back(static_cast<std::size_t>(nbin), 0.0);
        }
        if (!source.valid(i)) {
            continue;
        }
        for (int pol = 0; pol < source.npol(); ++pol) {
            for (int chan = 0; chan < source.nchan(); ++chan) {
                const double value = static_cast<double>(i) + 100.0 * chan + 1000.0 * pol;
                sums[part][static_cast<std::size_t>(i % static_cast<std::uint64_t>(nbin))] += value * value;
            }
        }
    }
    return sums;
}

void test_auto_insert() {
    testkit::section("automatic insertion of unpack and detect");
    NodeRegistry nodes;
    phasotron::register_builtin_nodes(nodes);
    toy::register_all(nodes);
    Planner planner;
    phasotron::register_default_converters(planner);

    // Detected data that go straight into a node that needs powers: only unpack is inserted.
    PsrfitsSearchSource source(kData + "search_8bit_2pol.fits");
    Flow flow;
    flow.add("histogram", {{"nbin", "8"}, {"subint", "1000"}});
    Plan plan = planner.plan(flow, source, nodes);
    CHECK(plan.stages().size() == 2);
    CHECK(plan.stages()[0].kind == "unpack" && plan.stages()[0].auto_inserted);
    CHECK(plan.stages()[0].id == "unpack#auto1");
    CHECK(plan.describe().find("unpack#auto1 [auto]") != std::string::npos);
    {
        phasotron::Runtime runtime(plan);
        runtime.run(source);
    }
    const File file = read_file(kData + "search_8bit_2pol.fits");
    std::vector<std::vector<double>> want(13, std::vector<double>(8, 0.0));
    std::vector<std::vector<std::uint64_t>> hits(13, std::vector<std::uint64_t>(8, 0));
    // The histogram counts one hit per polarization and channel.
    for (std::uint64_t i = 0; i < source.total_samples(); ++i) {
        for (int pol = 0; pol < 2; ++pol) {
            for (int chan = 0; chan < 8; ++chan) {
                want[i / 1000][i % 8] += reference(file, i, chan, pol, false);
                ++hits[i / 1000][i % 8];
            }
        }
    }
    const auto& folded = dynamic_cast<const toy::Histogram&>(*plan.stages().back().node);
    CHECK(folded.sums() == want);
    CHECK(folded.hits() == hits);

    // Baseband data on their way to the same node: detect is inserted, and with a single
    // polarization it gives the power of that one.
    toy::Ramp ramp(40, TimeLayout::FPT, 2, 1);
    plan = planner.plan(flow, ramp, nodes);
    CHECK(plan.stages().size() == 2);
    CHECK(plan.stages()[0].kind == "detect" && plan.stages()[0].auto_inserted);
    CHECK(plan.stages()[1].kind == "histogram");
    {
        phasotron::Runtime runtime(plan);
        runtime.run(ramp);
    }
    const auto& detected = dynamic_cast<const toy::Histogram&>(*plan.stages().back().node);
    CHECK(detected.sums() == squares(ramp, 8, 1000));

    // Two polarizations summed, written out in the flow: nothing is inserted.
    toy::Ramp pair(37, TimeLayout::FPT, 1, 2);
    Flow explicit_flow;
    explicit_flow.add("detect", {{"mode", "intensity"}});
    explicit_flow.add("histogram", {{"nbin", "8"}, {"subint", "5"}});
    plan = planner.plan(explicit_flow, pair, nodes);
    CHECK(plan.stages().size() == 2);
    CHECK(!plan.stages()[0].auto_inserted && !plan.stages()[1].auto_inserted);
    {
        phasotron::Runtime runtime(plan);
        runtime.run(pair);
    }
    const auto& summed = dynamic_cast<const toy::Histogram&>(*plan.stages().back().node);
    CHECK(summed.sums() == squares(pair, 8, 5));
    CHECK(plan.describe().find("detect(mode=intensity) | histogram(nbin=8, subint=5)") != std::string::npos);

    // A detect written in front of detected data: unpack is inserted for it, and it lets the data
    // through, so the histogram sums the raw values.
    PsrfitsSearchSource two_pol(kData + "search_8bit_2pol.fits");
    Flow through;
    through.add("detect", {{"mode", "ppqq"}});
    through.add("histogram", {{"nbin", "8"}, {"subint", "1000"}});
    plan = planner.plan(through, two_pol, nodes);
    CHECK(plan.stages().size() == 3);
    CHECK(plan.stages()[0].kind == "unpack" && plan.stages()[0].auto_inserted);
    CHECK(plan.stages()[1].kind == "detect" && !plan.stages()[1].auto_inserted);
    {
        phasotron::Runtime runtime(plan);
        runtime.run(two_pol);
    }
    const auto& passed = dynamic_cast<const toy::Histogram&>(*plan.stages().back().node);
    CHECK(passed.sums() == want);
    CHECK(passed.hits() == hits);

    // Without the conversions registered, the planner says what is missing and where.
    Planner strict;
    strict.options().job_span = 1024;
    ErrorCode code = ErrorCode::InvalidArgument;
    const std::string message =
        thrown([&] { static_cast<void>(strict.plan(through, two_pol, nodes)); }, &code);
    CHECK(code == ErrorCode::InvalidState);
    CHECK(message.find("error[flow]: detect#1: needs Baseband input, got Raw[8bit,8,2,1]") != std::string::npos);
    CHECK(message.find("path: source -> detect#1") != std::string::npos);
    CHECK(message.find("no conversion from Raw to Baseband is registered") != std::string::npos);
}

} // namespace

int main() {
    test_unpack_windows();
    test_unpack_runtime();
    test_unpack_packing();
    test_unpack_contract();
    test_detect_modes();
    test_detect_bit_exact();
    test_detect_passthrough();
    test_detect_errors();
    test_registry();
    test_auto_insert();
    return testkit::report("unpack and detect nodes");
}
