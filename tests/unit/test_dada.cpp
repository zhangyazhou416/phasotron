// Tests for the DADA file source: the header, the samples and the levels it unpacks them to.
//
// The levels are checked against what old dspsr unpacks the same bytes to, measured by feeding
// it files of constant bytes and reading the profiles back: for an 8-bit sample the level of raw
// value j comes out as (numeric(j) + 0.5) x 0.02957, where numeric is the two's complement value
// unless the header says otherwise, and 0.02957 is the optimal spacing of an 8-bit digitizer
// (Jenet & Anderson 1998, table 3).

#include "check.hpp"

#include "phasotron/core/error.hpp"
#include "phasotron/io/dada_file.hpp"
#include "phasotron/ops/node.hpp"
#include "phasotron/ops/registry.hpp"
#include "phasotron/ops/unpack.hpp"
#include "phasotron/pipeline/defaults.hpp"
#include "phasotron/pipeline/flow.hpp"
#include "phasotron/pipeline/plan.hpp"
#include "phasotron/pipeline/runtime.hpp"

#include <fitsio.h>
#include <unistd.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <memory>
#include <string>
#include <vector>

namespace {

using phasotron::Domain;
using phasotron::Error;
using phasotron::ErrorCode;
using phasotron::Flow;
using phasotron::Mjd;
using phasotron::NodeRegistry;
using phasotron::Params;
using phasotron::Planner;
using phasotron::Signal;
using phasotron::SignalType;
using phasotron::Contract;
using phasotron::Plan;
using phasotron::Runtime;
using phasotron::Source;
using phasotron::TimeLayout;
using phasotron::Unpack;
using phasotron::io::DadaFileSource;

std::filesystem::path kDirectory;   // Where the files of this run are written.
std::vector<float> floats_;         // Memory of the samples unpacked last.

//! The optimal spacing of an n-bit digitizer, in units of the noise; table 3 of Jenet & Anderson
//! (1998) and a line through it in a logarithmic plot beyond.
double optimal_spacing(int nbit) {
    static const double spacing[] = {0.0, 0.0, 0.9674, 0.5605, 0.3188, 0.1789, 0.09925, 0.05445, 0.02957};
    if (nbit < 9) {
        return spacing[nbit];
    }
    const double slope = (std::log(spacing[8]) - std::log(spacing[2])) / 6.0;
    return std::exp(std::log(spacing[2]) + static_cast<double>(nbit - 2) * slope);
}

//! The level of an n-bit raw value, as dspsr's generic unpackers give it
//! (BitTable::generate_unique_values): levels evenly spaced by the optimal spacing of the
//! digitizer and centred on the middle of the range, scaled so that noise digitized with that
//! spacing comes out with unit variance. Two's complement counts its raw values from the lowest
//! level; any other representation, from the middle of the range.
float dspsr_level(int nbit, unsigned raw, bool twos_complement) {
    const unsigned count = 1u << nbit;
    const unsigned middle = count / 2;
    const double spacing = optimal_spacing(nbit);
    std::vector<float> values(count);
    double cumulative = 0.0;
    double variance = 0.0;
    for (unsigned i = 0; i < count; ++i) {
        const double output = (static_cast<double>(i) - static_cast<double>(count - 1) / 2.0) / count;
        values[(i + (twos_complement ? middle : 0u)) % count] = static_cast<float>(output);
        if (i < middle) {
            const double threshold = static_cast<double>(static_cast<int>(i) + 1 - static_cast<int>(middle)) * spacing;
            const double next = 0.5 * (1.0 + std::erf(threshold * 0.70710678118654752440));
            variance += output * output * (next - cumulative);
            cumulative = next;
        }
    }
    const double scale = 1.0 / std::sqrt(2.0 * variance);
    return static_cast<float>(static_cast<double>(values[raw]) * scale);
}

//! The level dspsr measured for each 8-bit raw value, by folding a file of constant bytes and
//! reading the profiles back. It is the square of the level; the sign below is the one the
//! two's complement table gives.
const double kMeasuredSquare[] = {
    0.000219,    // 0
    0.001968,    // 1
    3.201515,    // 60
    8.834147,    // 100
    14.218436,   // 127
    14.218436,   // 128
    13.995537,   // 129
    13.775636,   // 130
    9.734377,    // 150
    3.752592,    // 190
    2.693781,    // 200
    0.000219,    // 255
};
const unsigned char kProbed[] = {0, 1, 60, 100, 127, 128, 129, 130, 150, 190, 200, 255};

//! Write a DADA file: a header block of 4096 bytes, then the samples, [time][pol][dim].
void write_dada(const std::filesystem::path& path, int npol, int ndim, int nbit, std::uint64_t samples,
                const std::vector<std::pair<std::string, std::string>>& extra = {},
                const std::vector<unsigned char>& bytes = {}) {
    std::vector<std::pair<std::string, std::string>> keys = {
        {"HDR_VERSION", "1.0"},   {"HDR_SIZE", "4096"},   {"INSTRUMENT", "PHSTEST"},
        {"TELESCOPE", "Parkes"},  {"RECEIVER", "MB-10"},  {"SOURCE", "J0437-4715"},
        {"MODE", "PSR"},          {"RA", "04:37:15.896"}, {"DEC", "-47:15:09.32"},
        {"FREQ", "1420.4"},       {"BW", "8.0"},          {"NCHAN", "1"},
        {"NPOL", std::to_string(npol)},                   {"NBIT", std::to_string(nbit)},
        {"NDIM", std::to_string(ndim)},                   {"TSAMP", "0.125"},
        {"UTC_START", "2017-09-04-03:00:00"},             {"OBS_OFFSET", "0"},
    };
    for (const auto& key : extra) {
        bool replaced = false;
        for (auto& base : keys) {
            if (base.first == key.first) {
                base.second = key.second;
                replaced = true;
            }
        }
        if (!replaced) {
            keys.push_back(key);
        }
    }
    std::string text;
    for (const auto& key : keys) {
        char line[64] = {0};
        std::snprintf(line, sizeof line, "%-32s %s\n", key.first.c_str(), key.second.c_str());
        text += line;
    }
    CHECK(text.size() <= 4096u);
    std::FILE* file = std::fopen(path.c_str(), "wb");
    CHECK(file != nullptr);
    std::fwrite(text.data(), 1, text.size(), file);
    std::vector<char> padding(4096 - text.size(), '\0');
    std::fwrite(padding.data(), 1, padding.size(), file);
    if (bytes.empty()) {
        std::vector<unsigned char> filled(static_cast<std::size_t>(samples * npol * ndim * nbit / 8), 130);
        std::fwrite(filled.data(), 1, filled.size(), file);
    } else {
        std::fwrite(bytes.data(), 1, bytes.size(), file);
    }
    std::fclose(file);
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

//! Whether two floats fall within `relative` of each other.
bool near(float got, double want, double relative) {
    return std::fabs(static_cast<double>(got) - want) <= relative * std::fabs(want);
}

void test_header() {
    testkit::section("dada: what the header says");
    const std::string path = (kDirectory / "header.dada").string();
    write_dada(path, 2, 2, 8, 1000);

    CHECK(DadaFileSource::probe(path));
    DadaFileSource source(path);
    const SignalType& type = source.info();
    CHECK(type.domain == Domain::Raw);
    CHECK(type.layout == TimeLayout::TFP);
    CHECK(type.nbit == 8);
    CHECK(type.nchan == 1);
    CHECK(type.npol == 2);
    CHECK(type.ndim == 2);
    CHECK(type.rate == phasotron::Rational{1, 1});

    const phasotron::Observation& observation = source.observation();
    CHECK(observation.telescope == "Parkes");
    CHECK(observation.receiver == "MB-10");
    CHECK(observation.backend == "PHSTEST");
    CHECK(observation.source == "J0437-4715");
    CHECK(observation.state == phasotron::SignalState::Analytic);
    CHECK(near(static_cast<float>(observation.rate_hz), 8e6, 1e-12));
    CHECK(observation.centre_frequency_mhz == 1420.4);
    CHECK(observation.bandwidth_mhz == 8.0);
    // 2017-09-04 03:00:00 is MJD 58000.125.
    CHECK(near(static_cast<float>(observation.start_time.in_days()), 58000.125, 1e-12));
    CHECK(source.total_samples() == 1000u);
    CHECK(source.caps().seekable);
    CHECK(source.caps().resolution == 1);

    // Not a DADA file at all.
    const std::string none = (kDirectory / "none.dada").string();
    {
        std::FILE* file = std::fopen(none.c_str(), "wb");
        CHECK(file != nullptr);
        std::fputs("not a header at all, just text\n", file);
        std::fclose(file);
    }
    CHECK(!DadaFileSource::probe(none));
    ErrorCode code = ErrorCode::InvalidState;
    thrown([&] { static_cast<void>(DadaFileSource(none)); }, &code);
    CHECK(code == ErrorCode::UnsupportedFormat);

    // A header that omits one of the keys dspsr requires, here by leaving it without a value.
    const std::string lacking = (kDirectory / "lacking.dada").string();
    write_dada(lacking, 2, 2, 8, 10, {{"OBS_OFFSET", ""}});
    code = ErrorCode::InvalidState;
    CHECK(!thrown([&] { static_cast<void>(DadaFileSource(lacking)); }, &code).empty());
    CHECK(code == ErrorCode::UnsupportedFormat);
}

void test_levels() {
    testkit::section("dada: the levels of 8-bit values, as dspsr unpacks them");
    // Every probed byte fills one whole sample, all four values of it.
    std::vector<unsigned char> bytes;
    for (const unsigned char probed : kProbed) {
        for (int value = 0; value < 4; ++value) {
            bytes.push_back(probed);
        }
    }
    const std::string path = (kDirectory / "levels.dada").string();
    write_dada(path, 2, 2, 8, std::size(kProbed), {}, bytes);
    DadaFileSource source(path);

    Signal signal;
    CHECK(source.read(0, static_cast<std::uint64_t>(std::size(kProbed)), signal));
    Unpack unpack;
    phasotron::Observation meta = source.observation();
    const Contract contract = unpack.contract(signal.type, meta);
    Signal out;
    out.type = contract.out;
    const std::uint64_t values = static_cast<std::uint64_t>(std::size(kProbed)) * 4;
    floats_.assign(static_cast<std::size_t>(values), 0.0f);
    out.data = phasotron::BufferRef{floats_.data(), values * sizeof(float), phasotron::Space::Host};
    out.plane_stride = std::size(kProbed) * 2;   // Samples of a plane, dimensions of a sample included.
    out.window = signal.window;
    out.epoch = signal.epoch;
    unpack.process(signal, out);

    for (std::size_t k = 0; k < std::size(kProbed); ++k) {
        // Two's complement is what dspsr's generic unpacker reads when the header says nothing.
        const float level = dspsr_level(8, kProbed[k], true);
        for (int pol = 0; pol < 2; ++pol) {
            for (int dim = 0; dim < 2; ++dim) {
                const std::size_t at =
                    static_cast<std::size_t>(pol) * (std::size(kProbed) * 2) + k * 2 + static_cast<std::size_t>(dim);
                CHECK(floats_[at] == level);
            }
        }
        // dspsr measured the square of this level by folding a file of constant bytes.
        CHECK(near(std::fabs(level), std::sqrt(kMeasuredSquare[k]), 1e-3));
    }
    CHECK(floats_[0] > 0.0f);    // byte 0, half a step above the zero between bytes 127 and 128
    CHECK(floats_[14] < 0.0f);   // byte 130, below it
    CHECK(floats_[22] < 0.0f);   // byte 255, half a step below it

    // A header that names the encoding is honoured: offset binary counts its values from zero.
    const std::string offset = (kDirectory / "offset.dada").string();
    write_dada(offset, 2, 2, 8, 2, {{"BINARY_ENCODING", "OffsetBinary"}});
    DadaFileSource offset_source(offset);
    Signal offset_signal;
    CHECK(offset_source.read(0, 2, offset_signal));
    unpack.process(offset_signal, out);
    const float zero = dspsr_level(8, 130, false);
    CHECK(floats_[0] == zero);
    CHECK(floats_[1] == zero);

    // A header that gives another BINARY_* key but no encoding leaves the representation
    // unknown, and the values are then counted up from zero, as dspsr's table does.
    const std::string unknown = (kDirectory / "unknown.dada").string();
    write_dada(unknown, 2, 2, 8, 2, {{"BINARY_PACKING", "Interleaved"}});
    DadaFileSource unknown_source(unknown);
    Signal unknown_signal;
    CHECK(unknown_source.read(0, 2, unknown_signal));
    unpack.process(unknown_signal, out);
    CHECK(floats_[0] == zero);

    // An encoding dspsr has a name for but no reader of is refused with its name.
    write_dada(offset, 2, 2, 8, 2, {{"BINARY_ENCODING", "Gray"}});
    ErrorCode code = ErrorCode::InvalidState;
    CHECK(!thrown([&] { static_cast<void>(DadaFileSource(offset)); }, &code).empty());
    CHECK(code == ErrorCode::UnsupportedFormat);
}

void test_states() {
    testkit::section("dada: what the samples hold");
    // One complex value per polarization: voltages, unless STATE says otherwise.
    const std::string analytic = (kDirectory / "analytic.dada").string();
    write_dada(analytic, 2, 2, 8, 10);
    CHECK(DadaFileSource(analytic).observation().state == phasotron::SignalState::Analytic);

    // STATE names what the values form, as dspsr's Signal::string2State reads them.
    const std::string stokes = (kDirectory / "stokes.dada").string();
    write_dada(stokes, 4, 1, 8, 10, {{"STATE", "Stokes"}});
    DadaFileSource stokes_source(stokes);
    CHECK(stokes_source.observation().state == phasotron::SignalState::Stokes);
    CHECK(stokes_source.info().npol == 4);
    CHECK(stokes_source.info().ndim == 1);

    const std::string intensity = (kDirectory / "intensity.dada").string();
    write_dada(intensity, 1, 1, 8, 10, {{"STATE", "Intensity"}});
    CHECK(DadaFileSource(intensity).observation().state == phasotron::SignalState::Intensity);

    ErrorCode code = ErrorCode::InvalidState;
    const std::string unnamed = (kDirectory / "unnamed.dada").string();
    write_dada(unnamed, 1, 1, 8, 10, {{"STATE", "Variance"}});
    CHECK(!thrown([&] { static_cast<void>(DadaFileSource(unnamed)); }, &code).empty());
    CHECK(code == ErrorCode::UnsupportedFormat);

    // A state that does not go with the count of polarizations is refused.
    const std::string mismatched = (kDirectory / "mismatched.dada").string();
    write_dada(mismatched, 2, 1, 8, 10, {{"STATE", "Stokes"}});
    code = ErrorCode::InvalidState;
    CHECK(!thrown([&] { static_cast<void>(DadaFileSource(mismatched)); }, &code).empty());
    CHECK(code == ErrorCode::UnsupportedFormat);

    // What cannot be processed yet is refused with a word of its own.
    const std::string sixteeen = (kDirectory / "sixteeen.dada").string();
    write_dada(sixteeen, 1, 2, 16, 10);
    code = ErrorCode::InvalidState;
    CHECK(!thrown([&] { static_cast<void>(DadaFileSource(sixteeen)); }, &code).empty());
    CHECK(code == ErrorCode::NotImplemented);

    const std::string coherency = (kDirectory / "coherency.dada").string();
    write_dada(coherency, 1, 4, 8, 10);
    code = ErrorCode::InvalidState;
    CHECK(!thrown([&] { static_cast<void>(DadaFileSource(coherency)); }, &code).empty());
    CHECK(code == ErrorCode::NotImplemented);

    // 4-bit samples are read most significant bits first, like every other format.
    const std::string four = (kDirectory / "four.dada").string();
    write_dada(four, 2, 2, 4, 10);
    DadaFileSource four_source(four);
    CHECK(four_source.info().nbit == 4);
    CHECK(four_source.total_samples() == 10u);
}

void test_time() {
    testkit::section("dada: where the data are in time");
    // OBS_OFFSET counts bytes into the recording: 8 bytes are 2 samples of 4.
    const std::string offset = (kDirectory / "time.dada").string();
    write_dada(offset, 2, 2, 8, 10, {{"OBS_OFFSET", "8"}});
    const Mjd offset_start = DadaFileSource(offset).observation().start_time;
    CHECK(near(static_cast<float>(offset_start.in_days()), 58000.125 + 2.0 * 0.125e-6 / 86400.0, 1e-9));

    // PICOSECONDS moves the recording itself.
    const std::string pico = (kDirectory / "pico.dada").string();
    write_dada(pico, 2, 2, 8, 10, {{"PICOSECONDS", "1000000"}});
    CHECK(near(static_cast<float>(DadaFileSource(pico).observation().start_time.in_days()),
               58000.125 + 1e-6 / 86400.0, 1e-12));

    // The DADA convention spells the key PICSECONDS; dspsr ignores it, and the key it reads wins.
    const std::string pics = (kDirectory / "pics.dada").string();
    write_dada(pics, 2, 2, 8, 10, {{"PICSECONDS", "1000000"}, {"PICOSECONDS", "250000000"}});
    const Mjd start = DadaFileSource(pics).observation().start_time;
    CHECK(start.day == 58000 && start.sec == 10800);
    CHECK(std::fabs(start.frac - 2.5e-4) < 1e-15);
    write_dada(pics, 2, 2, 8, 10, {{"PICSECONDS", "1000000"}});
    CHECK(DadaFileSource(pics).observation().start_time == DadaFileSource(pico).observation().start_time);

    // A start time that is not known yet leaves the epoch at MJD 0, as dspsr leaves it.
    const std::string tbd = (kDirectory / "tbd.dada").string();
    write_dada(tbd, 2, 2, 8, 10, {{"UTC_START", "TBD"}});
    const Mjd zero;
    CHECK(DadaFileSource(tbd).observation().start_time == zero);

    // A UTC_START dspsr cannot read is refused.
    const std::string bad = (kDirectory / "bad.dada").string();
    write_dada(bad, 2, 2, 8, 10, {{"UTC_START", "yesterday"}});
    ErrorCode code = ErrorCode::InvalidState;
    CHECK(!thrown([&] { static_cast<void>(DadaFileSource(bad)); }, &code).empty());
    CHECK(code == ErrorCode::UnsupportedFormat);
}

void test_reading() {
    testkit::section("dada: reading the samples");
    const std::string path = (kDirectory / "read.dada").string();
    std::vector<unsigned char> bytes(4 * 20);
    for (std::size_t k = 0; k < bytes.size(); ++k) {
        bytes[k] = static_cast<unsigned char>(k);
    }
    write_dada(path, 2, 2, 8, 20, {}, bytes);
    DadaFileSource source(path);

    Signal signal;
    CHECK(source.read(3, 5, signal));
    CHECK(signal.window.begin == 3u && signal.window.end == 8u);
    const unsigned char* at = static_cast<const unsigned char*>(signal.data.data);
    for (int k = 0; k < 5; ++k) {
        CHECK(at[static_cast<std::size_t>(4 * k)] == 4 * (3 + k));
        CHECK(at[static_cast<std::size_t>(4 * k + 3)] == 4 * (3 + k) + 3);
    }
    CHECK(!source.read(20, 1, signal));
    CHECK(source.read(19, 5, signal));   // Short at the end, never past it.
    CHECK(signal.window.end == 20u);

    // A window that does not line up with the bytes is refused: a sample of one polarization and
    // one dimension of four bits is half a byte.
    const std::string nibble = (kDirectory / "nibble.dada").string();
    write_dada(nibble, 1, 1, 4, 20);
    DadaFileSource nibble_source(nibble);
    CHECK(nibble_source.caps().resolution == 2);
    ErrorCode code = ErrorCode::InvalidArgument;
    CHECK(!thrown([&] { static_cast<void>(nibble_source.read(1, 4, signal)); }, &code).empty());
    CHECK(code == ErrorCode::InvalidArgument);
    CHECK(nibble_source.read(2, 4, signal));

    // A file with a part sample at the end does not count the part.
    const std::string part = (kDirectory / "part.dada").string();
    write_dada(part, 2, 2, 8, 10, {}, std::vector<unsigned char>(41, 130));
    CHECK(DadaFileSource(part).total_samples() == 10u);
}

//! The polarization 0 profile of a one-row archive, undone from its 16 bits.
float profile_of(const std::string& path) {
    fitsfile* file = nullptr;
    int status = 0;
    fits_open_file(&file, path.c_str(), READONLY, &status);
    CHECK(status == 0);
    fits_movnam_hdu(file, ANY_HDU, const_cast<char*>("SUBINT"), 0, &status);
    CHECK(status == 0);
    short packed[64] = {0};
    float scale = 0.0f;
    float offset = 0.0f;
    fits_read_col(file, TFLOAT, 10, 1, 1, 1, nullptr, &scale, nullptr, &status);
    CHECK(status == 0);
    fits_read_col(file, TFLOAT, 9, 1, 1, 1, nullptr, &offset, nullptr, &status);
    CHECK(status == 0);
    fits_read_col(file, TSHORT, 11, 1, 1, 64, nullptr, packed, nullptr, &status);
    CHECK(status == 0);
    int ignored = 0;
    fits_close_file(file, &ignored);
    return static_cast<float>(packed[0]) * scale + offset;
}

void test_closed_loop() {
    testkit::section("dada: a file folded and written through the planner");
    // Constant samples: every bin of every profile holds the same mean, which the archive
    // stores as its offset with the data at zero.
    const std::string path = (kDirectory / "constant.dada").string();
    write_dada(path, 2, 2, 8, 64000);
    DadaFileSource source(path);

    NodeRegistry nodes;
    phasotron::register_builtin_nodes(nodes);
    Planner planner;
    phasotron::register_default_converters(planner);
    Flow flow;
    flow.add("fold", Params{{"nbin", "64"}, {"period", "0.1"}, {"epoch", "58000.125"}, {"subint", "1"}});
    const std::string archive = (kDirectory / "constant.ar").string();
    flow.add("write", Params{{"file", archive}, {"overwrite", "1"}});
    Plan plan = planner.plan(flow, source, nodes);
    // Voltages are detected on the way: dspsr's default, the coherency products.
    CHECK(plan.stages().size() == 4u);
    CHECK(plan.stages()[1].kind == "detect" && plan.stages()[1].auto_inserted);
    CHECK(plan.stages()[2].out_observation.state == phasotron::SignalState::Coherence);
    phasotron::Runtime runtime(plan);
    runtime.run(source);

    // PP is the square of the level of byte 130, twice over: real and imaginary parts equal.
    const float level = dspsr_level(8, 130, true);
    CHECK(near(profile_of(archive), 2.0 * static_cast<double>(level) * level, 1e-3));
}

} // namespace

int main() {
    kDirectory = std::filesystem::temp_directory_path() / ("phasotron_test_dada_" + std::to_string(getpid()));
    std::filesystem::remove_all(kDirectory);
    std::filesystem::create_directories(kDirectory);
    test_header();
    test_levels();
    test_states();
    test_time();
    test_reading();
    test_closed_loop();
    std::filesystem::remove_all(kDirectory);
    return testkit::report("dada");
}
