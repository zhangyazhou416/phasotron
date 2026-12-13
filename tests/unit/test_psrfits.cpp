// Tests for the PSRFITS search-mode source: headers become an Observation and a SignalType, and
// the bytes it hands out are the bytes in the file, whatever window is asked for.
//
// The fixtures in tests/data/psrfits were written by PSRCHIVE's digifits; the reference bytes
// are read here straight through CFITSIO.

#include "check.hpp"

#include "phasotron/core/error.hpp"
#include "phasotron/io/psrfits_search.hpp"

#include <fitsio.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <functional>
#include <string>
#include <vector>

namespace {

using phasotron::ErrorCode;
using phasotron::Error;
using phasotron::RawPacking;
using phasotron::Signal;
using phasotron::SignalState;
using phasotron::io::PsrfitsSearchSource;

const std::string kData = PHASOTRON_TEST_DATA "/psrfits/";

//! Everything the test needs from a fixture, read straight through CFITSIO.
struct Reference {
    long rows = 0;
    long per_row = 0;                 // Values of DAT_SCL in one row.
    std::vector<unsigned char> bytes; // DATA, rows back to back.
    std::vector<float> scales;        // DAT_SCL, rows back to back.
    std::vector<float> offsets;       // DAT_OFFS, rows back to back.
};

Reference read_reference(const std::string& path) {
    fitsfile* file = nullptr;
    int status = 0;
    fits_open_file(&file, path.c_str(), READONLY, &status);
    char subint[] = "SUBINT";
    fits_movnam_hdu(file, BINARY_TBL, subint, 0, &status);
    Reference reference;
    fits_get_num_rows(file, &reference.rows, &status);

    int column = 0;
    int type = 0;
    long repeat = 0;
    long width = 0;
    int any_null = 0;

    char data[] = "DATA";
    char scale[] = "DAT_SCL";
    char offset[] = "DAT_OFFS";
    fits_get_colnum(file, CASESEN, data, &column, &status);
    fits_get_coltype(file, column, &type, &repeat, &width, &status);
    const long row_bytes = repeat * width;
    reference.bytes.resize(static_cast<std::size_t>(reference.rows * row_bytes));
    fits_read_col_byt(file, column, 1, 1, reference.rows * row_bytes, 0, reference.bytes.data(), &any_null,
                      &status);

    fits_get_colnum(file, CASESEN, scale, &column, &status);
    fits_get_coltype(file, column, &type, &repeat, &width, &status);
    reference.per_row = repeat;
    reference.scales.resize(static_cast<std::size_t>(reference.rows * repeat));
    reference.offsets.resize(reference.scales.size());
    fits_read_col(file, TFLOAT, column, 1, 1, reference.rows * repeat, nullptr, reference.scales.data(), &any_null,
                  &status);
    fits_get_colnum(file, CASESEN, offset, &column, &status);
    fits_read_col(file, TFLOAT, column, 1, 1, reference.rows * repeat, nullptr, reference.offsets.data(), &any_null,
                  &status);

    fits_close_file(file, &status);
    CHECK(status == 0);
    return reference;
}

std::string thrown(const std::function<void()>& action, ErrorCode* code = nullptr) {
    try {
        action();
    } catch (const Error& error) {
        if (code != nullptr) {
            *code = error.code();
        }
        return error.what();
    }
    return "";
}

//! A fixture and what its header says.
struct Fixture {
    const char* file;
    int nbit;
    int nchan;
    int npol;
};

void test_header() {
    testkit::section("header");
    const PsrfitsSearchSource source(kData + "search_8bit_1pol.fits");

    const phasotron::SignalType& type = source.info();
    CHECK(type.domain == phasotron::Domain::Raw);
    CHECK(type.dtype == phasotron::DType::Packed);
    CHECK(type.layout == phasotron::TimeLayout::TFP);
    CHECK(type.nbit == 8 && type.nchan == 8 && type.npol == 1 && type.ndim == 1);
    CHECK(type.rate == phasotron::Rational{1, 1});

    const phasotron::Observation& header = source.observation();
    CHECK(header.rate_hz == 1.0 / 8.0e-5);
    CHECK(header.start_time.day == 58000);
    CHECK(header.start_time.sec == 10666);
    CHECK(std::fabs(header.start_time.frac - 0.666569490917027) < 1e-12);
    CHECK(header.state == SignalState::Intensity);
    CHECK(header.telescope == "Parkes");
    CHECK(header.receiver == "unknown");
    CHECK(header.backend == "BPSR");
    CHECK(header.source == "P: 100.000000000000 ms, DM: 2.000");
    CHECK(header.basis == phasotron::Basis::Linear);
    CHECK(header.feed_hand == 1);
    CHECK(header.dispersion_measure == 0.0);  // The file says -1: none applied.
    CHECK(header.frequencies_mhz.size() == 8);
    CHECK(std::fabs(header.frequencies_mhz[0] - 433.968) < 1e-9);
    CHECK(std::fabs(header.frequencies_mhz[7] - 433.534) < 1e-9);
    CHECK(std::fabs(header.centre_frequency_mhz - 433.751) < 1e-9);
    CHECK(std::fabs(header.bandwidth_mhz + 0.496) < 1e-9);

    CHECK(source.total_samples() == 12 * 1024);
    CHECK(source.caps().seekable);
    CHECK(source.caps().resolution == 1);

    const PsrfitsSearchSource two_pol(kData + "search_8bit_2pol.fits");
    CHECK(two_pol.info().npol == 2);
    CHECK(two_pol.observation().state == SignalState::PPQQ);
    CHECK(two_pol.total_samples() == 12 * 1024);
}

//! Every window must reproduce the bytes, rows, scales and offsets of the file.
void check_windows(const Fixture& fixture, const Reference& reference) {
    PsrfitsSearchSource source(kData + fixture.file);
    const std::uint64_t rows = static_cast<std::uint64_t>(reference.rows);
    const std::uint64_t total = source.total_samples();
    CHECK(total % rows == 0);
    const std::uint64_t per_row = total / rows;
    CHECK(total == rows * (fixture.nbit == 4 ? 512U : 1024U));
    CHECK(source.info().nbit == fixture.nbit);
    CHECK(source.info().nchan == fixture.nchan);
    CHECK(source.info().npol == fixture.npol);
    const int polchan = fixture.nchan * fixture.npol;
    CHECK(reference.scales.size() == rows * static_cast<std::uint64_t>(polchan));

    const double rate = source.observation().rate_hz;
    const std::vector<std::pair<std::uint64_t, std::uint64_t>> windows{
        {0, total}, {0, 1}, {total - 1, 1}, {per_row, 3 * per_row}, {per_row - 5, 10}, {1000, 10000}, {17, 4000}};
    for (const auto& window : windows) {
        const std::uint64_t begin = window.first;
        const std::uint64_t count = std::min(window.second, total - begin);
        Signal signal;
        if (!source.read(begin, count, signal)) {
            CHECK(false);
            continue;
        }
        CHECK(signal.window.begin == begin);
        CHECK(signal.window.size() == count);
        CHECK(signal.epoch == source.observation().start_time.add_seconds(static_cast<double>(begin) / rate));
        CHECK(signal.observation == &source.observation());
        CHECK(signal.raw != nullptr);

        // Sample i of the file starts at bit i * nchan * npol * nbit of the DATA column.
        const std::uint64_t bits_per_sample =
            static_cast<std::uint64_t>(fixture.nbit) * static_cast<std::uint64_t>(polchan);
        const unsigned char* expected = reference.bytes.data() + static_cast<std::size_t>(begin * bits_per_sample / 8);
        const std::size_t bytes = static_cast<std::size_t>(count * bits_per_sample / 8);
        CHECK(signal.data.bytes == bytes);
        CHECK(std::memcmp(expected, signal.data.data, bytes) == 0);

        // The rows the window runs through, each with the part of the window that lies in it.
        const RawPacking& packing = *signal.raw;
        std::uint64_t at = begin;
        for (std::uint64_t row = 0; row < packing.rows; ++row) {
            const std::uint64_t file_row = at / per_row;
            const std::uint64_t in_row = std::min(count - (at - begin), per_row - at % per_row);
            CHECK(packing.row_counts[row] == in_row);
            for (int value = 0; value < polchan; ++value) {
                CHECK(packing.scales[row * static_cast<std::uint64_t>(polchan) + static_cast<std::uint64_t>(value)] ==
                      reference.scales[file_row * static_cast<std::uint64_t>(polchan) + static_cast<std::uint64_t>(value)]);
                CHECK(packing.offsets[row * static_cast<std::uint64_t>(polchan) + static_cast<std::uint64_t>(value)] ==
                      reference.offsets[file_row * static_cast<std::uint64_t>(polchan) + static_cast<std::uint64_t>(value)]);
            }
            at += in_row;
        }
        CHECK(at == begin + count);
    }

    // Past the end there is nothing, and a window that runs past it is cut short.
    Signal signal;
    CHECK(!source.read(total, 1, signal));
    CHECK(source.read(total - 100, 5000, signal));
    CHECK(signal.window.begin == total - 100);
    CHECK(signal.window.size() == 100);
}

void test_windows() {
    testkit::section("bytes, rows, scales and offsets of every window");
    const Fixture fixtures[] = {
        {"search_8bit_1pol.fits", 8, 8, 1},     //
        {"search_8bit_2pol.fits", 8, 8, 2},     //
        {"search_4bit_1pol_const.fits", 4, 8, 1},  // 25 rows of 512 samples, constant scale.
        {"search_2bit_1pol.fits", 2, 8, 1},     //
        {"search_1bit_1pol.fits", 1, 8, 1},     //
    };
    for (const Fixture& fixture : fixtures) {
        const Reference reference = read_reference(kData + fixture.file);
        CHECK(reference.rows > 1);
        CHECK(!reference.bytes.empty());
        check_windows(fixture, reference);
    }
}

void test_probe_and_errors() {
    testkit::section("probe and rejected files");
    CHECK(PsrfitsSearchSource::probe(kData + "search_8bit_1pol.fits"));
    CHECK(PsrfitsSearchSource::probe(kData + "search_1bit_1pol.fits"));
    CHECK(!PsrfitsSearchSource::probe(kData + "fold_mode.ar"));  // PSRFITS, but folded.
    CHECK(!PsrfitsSearchSource::probe(__FILE__));                // Not FITS at all.
    CHECK(!PsrfitsSearchSource::probe(kData + "missing.fits"));

    ErrorCode code = ErrorCode::InvalidArgument;
    std::string message =
        thrown([&] { static_cast<void>(PsrfitsSearchSource(kData + "fold_mode.ar")); }, &code);
    CHECK(code == ErrorCode::UnsupportedFormat);
    CHECK(message.find("OBS_MODE is 'PSR'") != std::string::npos);

    code = ErrorCode::InvalidArgument;
    message = thrown([&] { static_cast<void>(PsrfitsSearchSource(__FILE__)); }, &code);
    CHECK(code == ErrorCode::FitsError);

    code = ErrorCode::InvalidArgument;
    message = thrown([&] { static_cast<void>(PsrfitsSearchSource(kData + "missing.fits")); }, &code);
    CHECK(code == ErrorCode::FileNotFound);
    CHECK(message.find("missing.fits") != std::string::npos);
}

} // namespace

int main() {
    test_header();
    test_windows();
    test_probe_and_errors();
    return testkit::report("psrfits_search");
}
