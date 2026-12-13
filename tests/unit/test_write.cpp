// Tests for the PSRFITS archive writer and the write node.
//
// The closed-form cases fold a stream of which every bin's mean can be written down beforehand,
// so that every value of the archive can be too. The dspsr cases fold the two 8-bit search-mode
// fixtures exactly as old dspsr folded them into tests/data/psrfits/dspsr_8bit_*.ar, the DADA
// baseband fixture as it folded that into tests/data/dada/dspsr_baseband_2pol.ar, two cuts of that
// fixture with their dispersion taken out coherently, as it folded those into
// dspsr_dedispersed_dm*.ar, and that fixture split into eight channels, as it folded that into
// dspsr_filterbank_8*.ar, and compare the archives value by value.

#include "check.hpp"
#include "series.hpp"

#include "phasotron/io/dada_file.hpp"
#include "phasotron/io/fits.hpp"
#include "phasotron/io/psrfits_archive.hpp"
#include "phasotron/io/psrfits_search.hpp"
#include "phasotron/ops/registry.hpp"
#include "phasotron/ops/write.hpp"
#include "phasotron/pipeline/defaults.hpp"
#include "phasotron/pipeline/flow.hpp"
#include "phasotron/pipeline/plan.hpp"
#include "phasotron/pipeline/runtime.hpp"

#include <fitsio.h>
#include <unistd.h>

#include <algorithm>
#include <cfloat>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace {

using phasotron::Basis;
using phasotron::Error;
using phasotron::ErrorCode;
using phasotron::Flow;
using phasotron::Mjd;
using phasotron::NodeRegistry;
using phasotron::Observation;
using phasotron::Params;
using phasotron::Plan;
using phasotron::Planner;
using phasotron::Signal;
using phasotron::SignalType;
using phasotron::TimeLayout;
using phasotron::Window;
using phasotron::WriteArchive;
using phasotron::io::DadaFileSource;
using phasotron::io::FitsFile;
using phasotron::io::PsrfitsArchiveWriter;
using phasotron::io::PsrfitsSearchSource;
using testkit::Series;

const std::string kData = PHASOTRON_TEST_DATA "/";
std::filesystem::path kDirectory;   // Where the archives of this run are written.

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

//! An archive as CFITSIO reads it back: what the writer wrote, to check it against what was
//! meant. Every call is a check on its own; a failed one leaves "<missing>" or an empty list.
class Archive {
public:
    explicit Archive(const std::string& path) {
        fits_open_file(&file_, path.c_str(), READONLY, &status_);
        CHECK(status_ == 0);   // Nothing else can be checked of a file that is not there.
        status_ = 0;
    }
    ~Archive() {
        if (file_ != nullptr) {
            int ignored = 0;
            fits_close_file(file_, &ignored);
        }
    }
    Archive(const Archive&) = delete;
    Archive& operator=(const Archive&) = delete;

    //! Make the extension of this name, or the primary header for "", the one being read.
    bool go(const std::string& extension) {
        if (file_ == nullptr) {
            return false;
        }
        if (extension.empty()) {
            fits_movabs_hdu(file_, 1, nullptr, &status_);
        } else {
            fits_movnam_hdu(file_, ANY_HDU, const_cast<char*>(extension.c_str()), 0, &status_);
        }
        return status_ == 0;
    }

    long rows() {
        long rows = 0;
        if (file_ != nullptr) {
            fits_get_num_rows(file_, &rows, &status_);
        }
        return status_ == 0 ? rows : 0;
    }

    std::string text(const char* keyword) {
        char value[FLEN_VALUE + 1] = {0};
        fits_read_key(file_, TSTRING, keyword, value, nullptr, &status_);
        if (status_ != 0) {
            status_ = 0;
            return "<missing>";
        }
        return trimmed(value);
    }

    long long integer(const char* keyword) {
        long long value = 0;
        fits_read_key(file_, TLONGLONG, keyword, &value, nullptr, &status_);
        if (status_ != 0) {
            status_ = 0;
            return LLONG_MIN;
        }
        return value;
    }

    double real(const char* keyword) {
        double value = 0.0;
        fits_read_key(file_, TDOUBLE, keyword, &value, nullptr, &status_);
        if (status_ != 0) {
            status_ = 0;
            return NAN;
        }
        return value;
    }

    //! Names of the columns of the table, in order.
    std::vector<std::string> columns() {
        std::vector<std::string> names;
        int count = 0;
        fits_get_num_cols(file_, &count, &status_);
        for (int column = 1; column <= count && status_ == 0; ++column) {
            char keyword[16] = {0};
            std::snprintf(keyword, sizeof keyword, "TTYPE%d", column);
            names.push_back(text(keyword));
        }
        return names;
    }

    //! The CFITSIO type of a column's values, and how many a row holds; 0 when there is no such
    //! column.
    std::pair<int, long> shape(const std::string& name) {
        int type = 0;
        long repeat = 0;
        long width = 0;
        const int column = number(name);
        if (column != 0) {
            fits_get_coltype(file_, column, &type, &repeat, &width, &status_);
        }
        return status_ == 0 ? std::make_pair(type, repeat) : std::make_pair(0, 0L);
    }

    //! Every value of a column, row after row.
    std::vector<double> doubles(const std::string& name) {
        std::vector<double> out;
        read(name, TDOUBLE, out);
        return out;
    }
    std::vector<float> floats(const std::string& name) {
        std::vector<float> out;
        read(name, TFLOAT, out);
        return out;
    }
    std::vector<short> shorts(const std::string& name) {
        std::vector<short> out;
        read(name, TSHORT, out);
        return out;
    }

    //! The one string of the first row of a column.
    //!
    //! It is read into memory of the column's width: asked to find the memory itself, the CFITSIO
    //! of this machine writes through a null pointer.
    std::string cell(const std::string& name) {
        const int column = number(name);
        int type = 0;
        long repeat = 0;
        long width = 0;
        if (column != 0) {
            fits_get_coltype(file_, column, &type, &repeat, &width, &status_);
        }
        if (column == 0 || status_ != 0) {
            status_ = 0;
            return "<missing>";
        }
        std::string value(static_cast<std::size_t>(repeat * std::max(width, 1L)) + 1, '\0');
        char* text = &value[0];
        fits_read_col(file_, TSTRING, column, 1, 1, 1, nullptr, &text, nullptr, &status_);
        if (status_ != 0) {
            status_ = 0;
            return "<missing>";
        }
        value.resize(std::strlen(text));
        return trimmed(value.c_str());
    }

private:
    template <typename T>
    void read(const std::string& name, int type, std::vector<T>& out) {
        const int column = number(name);
        const long count = rows() * shape(name).second;
        if (column == 0 || count == 0) {
            return;
        }
        out.resize(static_cast<std::size_t>(count));
        fits_read_col(file_, type, column, 1, 1, static_cast<LONGLONG>(count), nullptr, out.data(), nullptr,
                      &status_);
        CHECK(status_ == 0);
        status_ = 0;
    }

    //! Number of the column with this name; 0 when the table has none.
    int number(const std::string& name) {
        char wanted[FLEN_VALUE + 1] = {0};
        std::strncpy(wanted, name.c_str(), FLEN_VALUE);
        int column = 0;
        fits_get_colnum(file_, CASESEN, wanted, &column, &status_);
        if (status_ != 0) {
            status_ = 0;
            return 0;
        }
        return column;
    }

    static std::string trimmed(const char* text) {
        const std::string raw(text);
        const std::size_t end = raw.find_last_not_of(' ');
        return end == std::string::npos ? std::string() : raw.substr(0, end + 1);
    }

    fitsfile* file_ = nullptr;
    int status_ = 0;
};

//! Fold `source` into the archive at `path` through a flow of the registered nodes: the nodes of
//! `before`, if any, then fold, then write with `extra` added to its parameters. Returns the plan,
//! to look at its stages.
std::unique_ptr<Plan> fold_to(phasotron::Source& source, const Params& fold, const std::string& path,
                              Params extra = {}, std::vector<std::pair<std::string, Params>> before = {}) {
    NodeRegistry nodes;
    phasotron::register_builtin_nodes(nodes);
    Planner planner;
    phasotron::register_default_converters(planner);
    phasotron::register_default_fusions(planner);
    Flow flow;
    for (const auto& node : before) {
        flow.add(node.first, node.second);
    }
    flow.add("fold", fold);
    Params write{{"file", path}, {"overwrite", "1"}, {"command", "psrfold test"}};
    write.insert(extra.begin(), extra.end());
    flow.add("write", write);
    std::unique_ptr<Plan> plan(new Plan(planner.plan(flow, source, nodes)));
    phasotron::Runtime runtime(*plan);
    runtime.run(source);
    return plan;
}

//! Give the stream an observation worth finding again in the archive: two channels, the first
//! the higher in frequency.
void describe(Observation& observation) {
    observation.telescope = "Parkes";
    observation.source = "J0437-4715";
    observation.receiver = "MB-10";
    observation.backend = "PDFB4";
    observation.centre_frequency_mhz = 433.751;
    observation.bandwidth_mhz = -0.124;
    observation.frequencies_mhz = {433.782, 433.72};
    observation.dispersion_measure = 2.5;
    observation.rotation_measure = -1.25;
    observation.right_ascension_deg = 69.317625;    // 04h37m16.23s
    observation.declination_deg = -47.244639;       // -47d14'40.70"
    observation.basis = Basis::Circular;
    observation.feed_hand = -1;
}

// The closed-form stream: 800 samples a second and a period of 0.125 s, which is exact in
// binary, so that there are 100 samples to a period and 2 to each of 50 bins. Phase zero is at
// the start of the data, 10800 s into MJD 58000, a whole number of periods after 58000.125.
const Mjd kStart(58000, 10800, 0.0);
constexpr double kRate = 800.0;
constexpr int kBins = 50;
const Params kFold{{"nbin", "50"}, {"period", "0.125"}, {"epoch", "58000.125"}, {"subint", "2"}};

//! The bin that sample `i` falls in: samples 2b and 2b + 1 of every period fall in bin b.
int phase_bin(std::uint64_t i) {
    return static_cast<int>(i % 100) / 2;
}

//! A sample of polarization `pol`: 100 * pol + 1 more than twice its bin, so that the mean of
//! every bin is that number itself.
float step(int /*chan*/, int pol, std::uint64_t i) {
    return static_cast<float>(100 * pol + 2 * phase_bin(i) + 1);
}

//! The mean of bin `bin` of polarization `pol` of the stream of `step`.
float mean(int pol, int bin) {
    return static_cast<float>(100 * pol + 2 * bin + 1);
}

//! The ends of the range that 16-bit values are spread over, margins included.
constexpr double kLowest = 1.0 - 32768.0 + 16.0;
constexpr double kHighest = 32768.0 - 2.0 - 16.0;

//! How a profile comes out in 16 bits: its lowest value becomes kLowest and its highest kHighest;
//! a profile with no range to speak of is kept as it is.
struct Spread {
    float offset = 0.0f;
    float scale = 1.0f;
};

Spread spread(float low, float high) {
    Spread packed;
    packed.offset = static_cast<float>((static_cast<double>(low) * kHighest - static_cast<double>(high) * kLowest) /
                                       (kHighest - kLowest));
    if (std::fabs(static_cast<double>(low - high)) > 100.0 * FLT_MIN) {
        packed.scale = static_cast<float>((high - low) / (kHighest - kLowest));
    }
    return packed;
}

std::int16_t quantized(float value, const Spread& packed) {
    float number = std::round((value - packed.offset) / packed.scale);
    number = std::min(std::max(number, -32768.0f), 32767.0f);
    return static_cast<std::int16_t>(number);
}

//! How many values of two lists differ.
template <typename T>
std::size_t differing(const std::vector<T>& got, const std::vector<T>& want) {
    if (got.size() != want.size()) {
        return got.size() + want.size() + 1;
    }
    std::size_t count = 0;
    for (std::size_t k = 0; k < got.size(); ++k) {
        count += got[k] != want[k] ? 1 : 0;
    }
    return count;
}

//! The header of the closed-form archive, in both of its tables: what was observed, and what was
//! done to it. `npol` picks the polarization identifier, `float32` the form of the data.
void check_header(Archive& archive, int npol, bool float32) {
    CHECK(archive.go(""));
    CHECK(archive.text("FITSTYPE") == "PSRFITS");
    CHECK(archive.text("OBS_MODE") == "PSR");
    CHECK(archive.text("TELESCOP") == "Parkes");
    CHECK(archive.text("SRC_NAME") == "J0437-4715");
    CHECK(archive.text("FRONTEND") == "MB-10");
    CHECK(archive.text("BACKEND") == "PDFB4");
    CHECK(archive.text("FD_POLN") == "CIRC");
    CHECK(archive.integer("FD_HAND") == -1);
    CHECK(archive.real("OBSFREQ") == 433.751);
    // The bandwidth is positive; which way the channels run is CHAN_BW's to say.
    CHECK(archive.real("OBSBW") == 0.124);
    CHECK(archive.integer("OBSNCHAN") == 2);
    CHECK(archive.text("RA") == "04:37:16.230");
    CHECK(archive.text("DEC") == "-47:14:40.700");
    CHECK(archive.text("DATE-OBS") == "2017-09-04T03:00:00");
    CHECK(archive.integer("STT_IMJD") == 58000);
    CHECK(archive.integer("STT_SMJD") == 10800);
    CHECK(archive.real("STT_OFFS") == 0.0);

    CHECK(archive.go("HISTORY"));
    CHECK(archive.cell("PROC_CMD") == "psrfold test");
    CHECK(archive.cell("SCALE") == "FluxDen");
    CHECK(archive.doubles("NSUB") == std::vector<double>({5.0}));
    CHECK(archive.doubles("NPOL") == std::vector<double>({static_cast<double>(npol)}));
    CHECK(archive.doubles("NBIN") == std::vector<double>({50.0}));
    CHECK(archive.doubles("NBIN_PRD") == std::vector<double>({50.0}));
    CHECK(archive.doubles("TBIN") == std::vector<double>({0.0025}));
    CHECK(archive.doubles("CTR_FREQ") == std::vector<double>({433.751}));
    CHECK(archive.doubles("NCHAN") == std::vector<double>({2.0}));
    CHECK(archive.doubles("CHAN_BW") == std::vector<double>({-0.062}));
    CHECK(archive.doubles("DM") == std::vector<double>({2.5}));
    CHECK(archive.doubles("RM") == std::vector<double>({-1.25}));
    CHECK(archive.doubles("DEDISP") == std::vector<double>({0.0}));
    CHECK(archive.cell("DDS_MTHD") == "UNSET");
    CHECK(archive.cell("CAL_MTHD") == "NONE");

    CHECK(archive.go("SUBINT"));
    const char* pol = npol == 2 ? "AABB" : "INTEN";
    CHECK(archive.text("INT_TYPE") == "TIME");
    CHECK(archive.text("INT_UNIT") == "SEC");
    CHECK(archive.text("EPOCHS") == "VALID");
    CHECK(archive.text("SCALE") == "FluxDen");
    CHECK(archive.text("POL_TYPE") == pol);
    CHECK(archive.integer("NPOL") == npol);
    CHECK(archive.integer("NBIN") == 50);
    CHECK(archive.integer("NBIN_PRD") == 50);
    CHECK(archive.integer("NCHAN") == 2);
    CHECK(archive.integer("NBITS") == (float32 ? 32 : 16));
    CHECK(archive.real("CHAN_BW") == -0.062);
    CHECK(archive.real("REFFREQ") == 433.751);
    CHECK(archive.real("DM") == 2.5);
    CHECK(archive.real("RM") == -1.25);
    CHECK(archive.real("TBIN") == 0.0025);
    char keyword[16] = {0};
    char shape[32] = {0};
    std::snprintf(keyword, sizeof keyword, "TDIM%d", float32 ? 9 : 11);
    std::snprintf(shape, sizeof shape, "(50,2,%d)", npol);
    CHECK(archive.text(keyword) == shape);
}

void test_closed_form() {
    testkit::section("write: an archive of a stream whose every bin has a known mean");
    const std::string path = (kDirectory / "steps.ar").string();
    // Ten seconds, in sub-integrations of two: five of them, 1600 samples each.
    Series series(TimeLayout::FPT, 2, 1, kStart, kRate, 8000, step);
    describe(series.metadata());
    const std::unique_ptr<Plan> plan = fold_to(series, kFold, path);
    CHECK(plan->stages().size() == 2u);
    CHECK(dynamic_cast<const WriteArchive&>(*plan->stages()[1].node).written() == 5);
    // The archive is where it was asked for, and nothing is left of the file being written.
    CHECK(std::filesystem::exists(path));
    CHECK(!std::filesystem::exists(path + ".tmp"));

    Archive archive(path);
    check_header(archive, 1, false);
    CHECK(archive.go("SUBINT"));
    CHECK(archive.columns() == std::vector<std::string>({"INDEXVAL", "TSUBINT", "OFFS_SUB", "PERIOD", "AUX_DM",
                                                        "AUX_RM", "DAT_FREQ", "DAT_WTS", "DAT_OFFS", "DAT_SCL",
                                                        "DATA"}));
    CHECK(archive.shape("DATA") == std::make_pair(TSHORT, 100L));
    CHECK(archive.rows() == 5);
    CHECK(archive.doubles("TSUBINT") == std::vector<double>(5, 2.0));
    // A sub-integration is stamped at its middle, which here is a whole number of periods after
    // the start of the archive.
    CHECK(archive.doubles("OFFS_SUB") == std::vector<double>({1.0, 3.0, 5.0, 7.0, 9.0}));
    CHECK(archive.doubles("PERIOD") == std::vector<double>(5, 0.125));
    CHECK(archive.doubles("DAT_FREQ") == std::vector<double>({433.782, 433.72, 433.782, 433.72, 433.782, 433.72,
                                                              433.782, 433.72, 433.782, 433.72}));
    CHECK(archive.floats("DAT_WTS") == std::vector<float>(10, 1.0f));

    // Each profile runs from 1 in bin 0 to 99 in bin 49, which the 16 bits spread from -32751 to
    // 32750, 65501 steps over the 98 between them.
    const Spread packed = spread(1.0f, 99.0f);
    CHECK(packed.scale == static_cast<float>(98.0 / 65501.0));
    const std::vector<float> offsets(10, packed.offset);
    const std::vector<float> scales(10, packed.scale);
    CHECK(archive.floats("DAT_OFFS") == offsets);
    CHECK(archive.floats("DAT_SCL") == scales);
    const std::vector<short> data = archive.shorts("DATA");
    CHECK(data.size() == 500u);
    std::size_t wrong = 0;
    for (std::size_t k = 0; k < data.size(); ++k) {
        wrong += data[k] != quantized(mean(0, static_cast<int>(k % 50)), packed) ? 1 : 0;
    }
    CHECK(wrong == 0u);
    CHECK(data[0] == -32751);
    CHECK(data[49] == 32750);
    // A quarter of the way up the profile is a quarter of the way up the range.
    const double quarter = kLowest + 48.0 / 98.0 * (kHighest - kLowest);
    CHECK(std::fabs(data[24] - quarter) <= 1.0);
}

void test_polarizations_and_weights() {
    testkit::section("write: two polarizations, and samples left out of one of them");
    // In the first polarization the last 25 bins of every period carry no valid sample; the
    // second is whole. A sub-integration then holds 800 valid samples of the first polarization
    // out of 1600, and its bins with nothing in them take the mean of the others, 25.
    const auto valid = [](int, int pol, std::uint64_t i) -> std::uint16_t {
        return pol == 0 && phase_bin(i) >= 25 ? 0 : 1;
    };
    Series series(TimeLayout::FPT, 2, 2, kStart, kRate, 8000, step, valid);
    describe(series.metadata());
    const std::string path = (kDirectory / "pols.ar").string();
    static_cast<void>(fold_to(series, kFold, path));

    Archive archive(path);
    check_header(archive, 2, false);
    CHECK(archive.go("SUBINT"));
    CHECK(archive.columns().back() == "DATA");
    // A channel weighs the share of its samples that were folded; it lasts the valid ones.
    CHECK(archive.floats("DAT_WTS") == std::vector<float>(10, 0.5f));
    CHECK(archive.doubles("TSUBINT") == std::vector<double>(5, 1.0));
    // Stamped at the middle of the valid half: half a second after the start of each.
    CHECK(archive.doubles("OFFS_SUB") == std::vector<double>({0.5, 2.5, 4.5, 6.5, 8.5}));

    // Per row, polarization and channel: the first polarization runs from 1 to 49, with 25
    // where nothing was folded into a bin; the second runs from 101 to 199.
    const Spread first = spread(1.0f, 49.0f);
    const Spread second = spread(101.0f, 199.0f);
    std::vector<float> offsets;
    std::vector<float> scales;
    std::vector<short> data;
    for (int row = 0; row < 5; ++row) {
        for (const int pol : {0, 1}) {
            const Spread& profile = pol == 0 ? first : second;
            for (int chan = 0; chan < 2; ++chan) {
                offsets.push_back(profile.offset);
                scales.push_back(profile.scale);
                for (int bin = 0; bin < 50; ++bin) {
                    data.push_back(quantized(pol == 0 && bin >= 25 ? 25.0f : mean(pol, bin), profile));
                }
            }
        }
    }
    CHECK(archive.floats("DAT_OFFS") == offsets);
    CHECK(archive.floats("DAT_SCL") == scales);
    CHECK(differing(archive.shorts("DATA"), data) == 0u);
}

void test_float32_and_short_ones() {
    testkit::section("write: float32 profiles, a flat profile, and sub-integrations too short to keep");
    {
        // As float32: the means themselves, and no scale and offset to undo.
        Series series(TimeLayout::FPT, 2, 1, kStart, kRate, 8000, step);
        describe(series.metadata());
        const std::string path = (kDirectory / "float.ar").string();
        static_cast<void>(fold_to(series, kFold, path, {{"float32", "1"}}));
        Archive archive(path);
        check_header(archive, 1, true);
        CHECK(archive.go("SUBINT"));
        CHECK(archive.columns() == std::vector<std::string>({"INDEXVAL", "TSUBINT", "OFFS_SUB", "PERIOD", "AUX_DM",
                                                            "AUX_RM", "DAT_FREQ", "DAT_WTS", "DATA"}));
        CHECK(archive.shape("DATA") == std::make_pair(TFLOAT, 100L));
        const std::vector<float> data = archive.floats("DATA");
        CHECK(data.size() == 500u);
        std::size_t wrong = 0;
        for (std::size_t k = 0; k < data.size(); ++k) {
            wrong += data[k] != mean(0, static_cast<int>(k % 50)) ? 1 : 0;
        }
        CHECK(wrong == 0u);
    }
    {
        // A profile with no range: it is kept as it is, offset by itself, so all zeros.
        const auto flat = [](int, int, std::uint64_t) { return 3.5f; };
        Series series(TimeLayout::FPT, 2, 1, kStart, kRate, 8000, flat);
        describe(series.metadata());
        const std::string path = (kDirectory / "flat.ar").string();
        static_cast<void>(fold_to(series, kFold, path));
        Archive archive(path);
        CHECK(archive.go("SUBINT"));
        CHECK(archive.floats("DAT_SCL") == std::vector<float>(10, 1.0f));
        CHECK(archive.floats("DAT_OFFS") == std::vector<float>(10, 3.5f));
        CHECK(archive.shorts("DATA") == std::vector<short>(500, 0));
    }
    {
        // Nine seconds make four sub-integrations of two seconds and one of one. It is written
        // unless asked not to be, and nothing at all is written when everything is too short.
        Series series(TimeLayout::FPT, 2, 1, kStart, kRate, 7200, step);
        describe(series.metadata());
        struct Case {
            const char* name;
            const char* minimum;
            std::vector<double> durations;
        };
        const Case cases[] = {Case{"all", "", {2.0, 2.0, 2.0, 2.0, 1.0}}, Case{"kept", "1.5", {2.0, 2.0, 2.0, 2.0}}};
        for (const Case& run : cases) {
            const std::string path = (kDirectory / (std::string("short_") + run.name + ".ar")).string();
            Params extra;
            if (run.minimum[0] != '\0') {
                extra["Lmin"] = run.minimum;
            }
            const std::unique_ptr<Plan> plan = fold_to(series, kFold, path, extra);
            CHECK(dynamic_cast<const WriteArchive&>(*plan->stages()[1].node).written() ==
                  static_cast<long>(run.durations.size()));
            Archive archive(path);
            CHECK(archive.go("SUBINT"));
            CHECK(archive.rows() == static_cast<long>(run.durations.size()));
            CHECK(archive.doubles("TSUBINT") == run.durations);
        }
        const std::string none = (kDirectory / "none.ar").string();
        const std::unique_ptr<Plan> plan = fold_to(series, kFold, none, {{"Lmin", "12"}});
        CHECK(dynamic_cast<const WriteArchive&>(*plan->stages()[1].node).written() == 0);
        CHECK(!std::filesystem::exists(none));
        CHECK(!std::filesystem::exists(none + ".tmp"));
    }
}

void test_rules() {
    testkit::section("write: what is refused, and what the planner fills in");
    const std::string path = (kDirectory / "rules.ar").string();
    Series series(TimeLayout::FPT, 2, 1, kStart, kRate, 8000, step);
    describe(series.metadata());

    // An archive that is there is not replaced unless told to.
    static_cast<void>(fold_to(series, kFold, path));
    {
        WriteArchive::Options options;
        options.path = path;
        ErrorCode code = ErrorCode::InvalidArgument;
        const std::string message = thrown([&] { static_cast<void>(WriteArchive(options)); }, &code);
        CHECK(code == ErrorCode::IoError);
        CHECK(message.find("the file exists") != std::string::npos);
        options.overwrite = true;
        CHECK(thrown([&] { static_cast<void>(WriteArchive(options)); }).empty());
    }
    {
        // Through the registry: no file, and a negative minimum length.
        NodeRegistry nodes;
        phasotron::register_builtin_nodes(nodes);
        Planner planner;
        Flow no_file;
        no_file.add("write", Params{{"overwrite", "1"}});
        const std::string missing = thrown([&] { static_cast<void>(planner.plan(no_file, series, nodes)); });
        CHECK(missing.find("no file to write to") != std::string::npos);
        Flow negative;
        negative.add("write", Params{{"file", path}, {"overwrite", "1"}, {"Lmin", "-1"}});
        const std::string message = thrown([&] { static_cast<void>(planner.plan(negative, series, nodes)); });
        CHECK(message.find("must not be negative") != std::string::npos);
    }
    {
        // Said alone at the end of a detected stream, it needs a fold, which has nothing to
        // fill in from: the planner names the fold it would put in front and what the flow
        // fails to say of it. With nothing put in, the write node says what it needs.
        NodeRegistry nodes;
        phasotron::register_builtin_nodes(nodes);
        Planner planner;
        phasotron::register_default_converters(planner);
        Flow flow;
        flow.add("write", Params{{"file", path}, {"overwrite", "1"}});
        ErrorCode code = ErrorCode::InvalidState;
        const std::string lacking = thrown([&] { static_cast<void>(planner.plan(flow, series, nodes)); }, &code);
        CHECK(code == ErrorCode::InvalidArgument);
        CHECK(lacking.find("write#1 takes Folded input") != std::string::npos);
        CHECK(lacking.find("fold#auto1: missing parameter nbin") != std::string::npos);
        planner.options().auto_insert = false;
        const std::string needed = thrown([&] { static_cast<void>(planner.plan(flow, series, nodes)); });
        CHECK(needed.find("needs Folded input") != std::string::npos);
    }
    {
        // The writer itself: only folded sub-integrations, one shape per file, and nothing
        // after the file is complete.
        const std::string other = (kDirectory / "direct.ar").string();
        PsrfitsArchiveWriter writer(other);
        Signal signal;
        signal.type.domain = phasotron::Domain::Detected;
        ErrorCode code = ErrorCode::InvalidState;
        CHECK(thrown([&] { writer.write(signal); }, &code).find("folded sub-integrations only") != std::string::npos);
        CHECK(code == ErrorCode::InvalidArgument);
        writer.close();
        writer.close();
        code = ErrorCode::InvalidArgument;
        CHECK(thrown([&] { writer.write(signal); }, &code).find("is closed") != std::string::npos);
        CHECK(code == ErrorCode::InvalidState);
    }
    {
        // Two sub-integrations that do not match make no one archive.
        PsrfitsArchiveWriter writer(path + ".other", PsrfitsArchiveWriter::Options());
        Observation observation;
        phasotron::FoldMeta meta;
        meta.nbin = 4;
        Signal signal;
        signal.type = SignalType();
        signal.type.domain = phasotron::Domain::Folded;
        signal.type.dtype = phasotron::DType::Float32;
        signal.type.layout = TimeLayout::FPT;
        signal.type.nchan = 1;
        signal.type.npol = 1;
        signal.type.ndim = 1;
        signal.window = Window{0, 4};
        signal.observation = &observation;
        signal.folded = &meta;
        const std::vector<float> sums(4, 1.0f);
        const std::vector<std::uint32_t> hits(4, 2);
        signal.data = phasotron::BufferRef{const_cast<float*>(sums.data()), 4 * sizeof(float), phasotron::Space::Host};
        signal.plane_stride = 4;
        meta.hits = hits.data();
        writer.write(signal);
        meta.nbin = 5;
        ErrorCode code = ErrorCode::InvalidState;
        const std::string message = thrown([&] { writer.write(signal); }, &code);
        CHECK(code == ErrorCode::InvalidArgument);
        CHECK(message.find("where the first was") != std::string::npos);
    }
}

//! Fold a search-mode fixture the way dspsr did for its reference archive, and compare every
//! value of the two archives.
void check_against_dspsr(const char* fixture, const char* reference, int npol, const char* pol_type) {
    const std::string path = (kDirectory / (std::string("dspsr_") + fixture)).string();
    PsrfitsSearchSource source(kData + "psrfits/" + fixture);
    static_cast<void>(fold_to(source, Params{{"nbin", "64"}, {"period", "0.1"}, {"subint", "1"}}, path));

    Archive mine(path);
    Archive theirs(kData + "psrfits/" + reference);
    CHECK(mine.go("SUBINT"));
    CHECK(theirs.go("SUBINT"));
    CHECK(mine.rows() == 2);
    CHECK(theirs.rows() == 2);
    CHECK(mine.text("POL_TYPE") == pol_type);
    CHECK(theirs.text("POL_TYPE") == pol_type);
    CHECK(mine.integer("NPOL") == npol);
    CHECK(mine.integer("NBIN") == 64);
    CHECK(mine.integer("NCHAN") == 8);
    CHECK(mine.columns() == theirs.columns());

    // The profiles, and what it takes to undo their 16 bits: the same to the last bit.
    CHECK(differing(mine.shorts("DATA"), theirs.shorts("DATA")) == 0u);
    CHECK(differing(mine.floats("DAT_SCL"), theirs.floats("DAT_SCL")) == 0u);
    CHECK(differing(mine.floats("DAT_OFFS"), theirs.floats("DAT_OFFS")) == 0u);
    CHECK(differing(mine.floats("DAT_WTS"), theirs.floats("DAT_WTS")) == 0u);
    // How long each one took and with what period: the same. Where each one is in time: the same
    // to well under a microsecond, which is as far as dspsr's own arithmetic of the middle of a
    // sub-integration goes.
    CHECK(differing(mine.doubles("TSUBINT"), theirs.doubles("TSUBINT")) == 0u);
    CHECK(differing(mine.doubles("PERIOD"), theirs.doubles("PERIOD")) == 0u);
    const std::vector<double> here = mine.doubles("OFFS_SUB");
    const std::vector<double> there = theirs.doubles("OFFS_SUB");
    CHECK(here.size() == 2u && there.size() == 2u);
    for (std::size_t k = 0; k < 2 && k < here.size() && k < there.size(); ++k) {
        CHECK(std::fabs(here[k] - there[k]) < 1e-6);
    }
    // The channel frequencies are those of the file, exactly, in every row.
    {
        FitsFile input = FitsFile::open(kData + "psrfits/" + fixture);
        input.move_to("SUBINT");
        const int column = input.column("DAT_FREQ");
        CHECK(column != 0);
        std::vector<double> frequencies(static_cast<std::size_t>(input.rows() * 8));
        input.read_doubles(column, 1, static_cast<long>(frequencies.size()), frequencies.data());
        const std::vector<double> written = mine.doubles("DAT_FREQ");
        CHECK(written.size() == 16u);
        CHECK(std::equal(written.begin(), written.end(), frequencies.begin()));
        CHECK(std::equal(written.begin() + 8, written.end(), frequencies.begin()));
    }
    CHECK(mine.go("HISTORY"));
    CHECK(mine.doubles("NSUB") == std::vector<double>({2.0}));
}

void test_dspsr() {
    testkit::section("write: the same archives dspsr makes of the search-mode fixtures");
    // dspsr -b 64 -c 0.1 -L 1 -A on each: the second of data lies in two one-second divisions,
    // 0.3334 s of the first and 0.65 s of the second.
    check_against_dspsr("search_8bit_1pol.fits", "dspsr_8bit_1pol.ar", 1, "INTEN");
    check_against_dspsr("search_8bit_2pol.fits", "dspsr_8bit_2pol.ar", 2, "AABB");
}

//! Fold the DADA baseband fixture as dspsr did for its reference archive: dspsr -D 0 -b 64
//! -c 0.002048 -cepoch start -L 1 -Lmin 0.01 -A. The file holds voltages, so the planner puts
//! the unpacking and the detection in front of the fold. Phase zero is at the start of the data:
//! with dspsr's default of MJD 0 the two would not agree on the edges between bins at 1 MHz, see
//! tests/data/dada/README.md.
void test_dspsr_dada() {
    testkit::section("write: the same archive dspsr makes of the DADA baseband fixture");
    const std::string path = (kDirectory / "dspsr_baseband_2pol.ar").string();
    DadaFileSource source(kData + "dada/baseband_2pol.dada");
    const std::unique_ptr<Plan> plan =
        fold_to(source, Params{{"nbin", "64"}, {"period", "0.002048"}, {"epoch", "58000.125"}, {"subint", "1"}},
                path, Params{{"Lmin", "0.01"}});
    CHECK(plan->stages().size() == 4);   // unpack, detect, fold, write
    CHECK(plan->stages()[0].kind == "unpack" && plan->stages()[0].auto_inserted);
    CHECK(plan->stages()[1].kind == "detect" && plan->stages()[1].auto_inserted);

    // What the archive says of the observation is what the header of the file said.
    Archive mine(path);
    CHECK(mine.go(""));
    CHECK(mine.text("TELESCOP") == "Parkes");
    CHECK(mine.text("SRC_NAME") == "J0437-4715");
    CHECK(mine.text("FRONTEND") == "MB-10");
    CHECK(mine.text("BACKEND") == "PHSTEST");
    CHECK(mine.real("OBSFREQ") == 1420.0);
    CHECK(mine.real("OBSBW") == 1.0);
    CHECK(mine.integer("OBSNCHAN") == 1);
    CHECK(mine.text("RA") == "04:37:15.896");
    CHECK(mine.text("DEC") == "-47:15:09.320");
    CHECK(mine.text("DATE-OBS") == "2017-09-04T03:00:00");
    CHECK(mine.integer("STT_IMJD") == 58000);
    CHECK(mine.integer("STT_SMJD") == 10800);
    CHECK(mine.real("STT_OFFS") == 0.0);

    Archive theirs(kData + "dada/dspsr_baseband_2pol.ar");
    CHECK(mine.go("SUBINT"));
    CHECK(theirs.go("SUBINT"));
    CHECK(mine.rows() == 1);
    CHECK(theirs.rows() == 1);
    // The coherency products: PP, QQ, Re(PQ) and Im(PQ), dspsr's default detection.
    CHECK(mine.text("POL_TYPE") == "AABBCRCI");
    CHECK(theirs.text("POL_TYPE") == "AABBCRCI");
    CHECK(mine.integer("NPOL") == 4);
    CHECK(mine.integer("NBIN") == 64);
    CHECK(mine.integer("NCHAN") == 1);
    CHECK(mine.real("CHAN_BW") == -1.0);
    CHECK(mine.real("REFFREQ") == 1420.0);
    CHECK(mine.columns() == theirs.columns());

    // The profiles, and what it takes to undo their 16 bits: the same to the last bit, and so
    // the levels the unpacker gave the bytes, the products of the detection and the sums of the
    // fold. How long it took: the same.
    CHECK(differing(mine.shorts("DATA"), theirs.shorts("DATA")) == 0u);
    CHECK(differing(mine.floats("DAT_SCL"), theirs.floats("DAT_SCL")) == 0u);
    CHECK(differing(mine.floats("DAT_OFFS"), theirs.floats("DAT_OFFS")) == 0u);
    CHECK(differing(mine.floats("DAT_WTS"), theirs.floats("DAT_WTS")) == 0u);
    CHECK(differing(mine.doubles("TSUBINT"), theirs.doubles("TSUBINT")) == 0u);
    CHECK(differing(mine.doubles("PERIOD"), theirs.doubles("PERIOD")) == 0u);
    // The 65.536 ms of data are all there is of the one-second sub-integration they lie in, and
    // their middle is 16 periods after phase zero, so that is where it is stamped. dspsr works
    // the phase of the middle out from MJD 0 and shifts it once more by the reference phase, and
    // stamps the sub-integration 0.0317435 s after the start: half a period off.
    CHECK(mine.doubles("TSUBINT") == std::vector<double>({0.065536}));
    CHECK(mine.doubles("OFFS_SUB") == std::vector<double>({0.032768}));
}

//! What the first `samples` samples of the DADA baseband fixture are in a file of their own,
//! header included.
std::string cut_of_fixture(const std::string& path, std::uint64_t samples) {
    std::ifstream in(kData + "dada/baseband_2pol.dada", std::ios::binary);
    constexpr std::uint64_t header = 4096;
    std::vector<char> bytes(static_cast<std::size_t>(header + 4 * samples));
    in.read(bytes.data(), static_cast<std::streamsize>(bytes.size()));
    CHECK(in.gcount() == static_cast<std::streamsize>(bytes.size()));
    std::ofstream out(path, std::ios::binary);
    out.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
    return path;
}

//! Fold a cut of the DADA baseband fixture with its dispersion taken out coherently, as dspsr did
//! for its reference archive: dspsr -D DM -b 64 -c 0.002048 -cepoch start -L 1 -Lmin 0.01 -A.
//! Both make the same valid samples of such a cut, `samples` long, a whole number of the
//! convolution's segments: from `after` us, the first sample whose whole impulse response lies in
//! the stream, to the end of the last segment that does. `nfft` is the length of FFT dspsr's rule
//! picks, and `valid` how many samples of the `span` of the sub-integration are worth something.
void check_dedispersed(const char* dm, std::uint64_t samples, std::uint64_t nfft, std::uint64_t valid,
                       std::uint64_t span) {
    const std::string reference = kData + "dada/dspsr_dedispersed_dm" + dm + ".ar";
    const std::string cut = cut_of_fixture((kDirectory / ("cut_dm" + std::string(dm) + ".dada")).string(), samples);
    const std::string path = (kDirectory / ("dspsr_dedispersed_dm" + std::string(dm) + ".ar")).string();
    DadaFileSource source(cut);
    const std::unique_ptr<Plan> plan = fold_to(
        source, Params{{"nbin", "64"}, {"period", "0.002048"}, {"epoch", "58000.125"}, {"subint", "1"}}, path,
        Params{{"Lmin", "0.01"}}, {{"dedisperse", Params{{"dm", dm}}}});
    // The voltages are unpacked, dedispersed, detected and folded.
    CHECK(plan->stages().size() == 5);
    CHECK(plan->stages()[0].kind == "unpack" && plan->stages()[1].kind == "dedisperse");
    CHECK(plan->stages()[2].kind == "detect" && plan->stages()[2].auto_inserted);

    Archive mine(path);
    Archive theirs(reference);
    CHECK(mine.go("SUBINT"));
    CHECK(theirs.go("SUBINT"));
    CHECK(mine.rows() == 1);
    CHECK(theirs.rows() == 1);
    CHECK(mine.text("POL_TYPE") == "AABBCRCI" && theirs.text("POL_TYPE") == "AABBCRCI");
    CHECK(mine.integer("NPOL") == 4);
    CHECK(mine.integer("NBIN") == 64);
    CHECK(mine.columns() == theirs.columns());
    CHECK(mine.real("DM") == std::stod(dm));

    // The four profiles in 16 bits: the same, give or take one step where the rounding of two
    // FFT libraries puts a sum on the other side of an edge.
    const std::vector<short> here = mine.shorts("DATA");
    const std::vector<short> there = theirs.shorts("DATA");
    CHECK(here.size() == 256u && there.size() == 256u);
    std::size_t apart = 0;
    int furthest = 0;
    for (std::size_t k = 0; k < here.size() && k < there.size(); ++k) {
        const int steps = std::abs(static_cast<int>(here[k]) - static_cast<int>(there[k]));
        apart += steps != 0 ? 1 : 0;
        furthest = std::max(furthest, steps);
    }
    if (apart > 8 || furthest > 1) {
        std::printf("   DM %s: %zu values differ, by up to %d steps\n", dm, apart, furthest);
    }
    CHECK(furthest <= 1);
    CHECK(apart <= 8);

    // The scale and the offset undo those bits. dspsr's dedispersed voltages are larger than
    // Phasotron's by the square root of the FFT length: it divides its response by that once,
    // where its two unnormalized transforms call for the length itself. Phasotron keeps the
    // power of the signal as it was.
    const std::vector<float> scale = mine.floats("DAT_SCL");
    const std::vector<float> offset = mine.floats("DAT_OFFS");
    const std::vector<float> their_scale = theirs.floats("DAT_SCL");
    const std::vector<float> their_offset = theirs.floats("DAT_OFFS");
    CHECK(scale.size() == 4u && offset.size() == 4u && their_scale.size() == 4u && their_offset.size() == 4u);
    for (std::size_t k = 0; k < scale.size() && k < their_scale.size(); ++k) {
        CHECK(std::fabs(static_cast<double>(scale[k]) * static_cast<double>(nfft) / their_scale[k] - 1.0) < 1e-5);
        CHECK(std::fabs(static_cast<double>(offset[k]) * static_cast<double>(nfft) - their_offset[k]) <= their_scale[k]);
    }

    // How long it took, and with what period: the same. A channel weighs the share of the
    // sub-integration's span that was valid: the convolution makes nothing of the first samples
    // of the stream, which dspsr's stream does not hold at all.
    CHECK(differing(mine.doubles("TSUBINT"), theirs.doubles("TSUBINT")) == 0u);
    CHECK(differing(mine.doubles("PERIOD"), theirs.doubles("PERIOD")) == 0u);
    CHECK(mine.doubles("TSUBINT") == std::vector<double>({static_cast<double>(valid) / 1e6}));
    const std::vector<float> weights = mine.floats("DAT_WTS");
    CHECK(weights.size() == 1u);
    CHECK(std::fabs(static_cast<double>(weights[0]) - static_cast<double>(valid) / static_cast<double>(span)) < 1e-6);
}

void test_dspsr_dedispersed() {
    testkit::section("write: the same archives dspsr makes of the baseband fixture, coherently dedispersed");
    // 65184 samples: 291 segments of 224 outputs from a 256-point FFT, the first valid output at
    // 16 us. And 64512 samples with four times the dispersion measure: 71 segments of 896 outputs
    // from a 1024-point FFT, the first valid output at 64 us.
    check_dedispersed("10", 65184, 256, 64960, 64976);
    check_dedispersed("40", 64512, 1024, 63616, 63680);
}

//! Split the DADA baseband fixture into eight channels and fold it, as dspsr did for its
//! reference archive: dspsr -F 8 -D 0 -b 64 -c 0.002048 -cepoch start -L 1 -Lmin 0.01 -A, with
//! the taper when there is one, on the whole fixture or on a cut of its first `samples`. `suffix`
//! tells the reference apart, and is added to the name of what is written here.
void check_filterbank(const char* suffix, const char* taper, std::uint64_t samples = 65536) {
    const std::string reference = kData + "dada/dspsr_filterbank_8" + suffix + ".ar";
    const std::string path = (kDirectory / ("dspsr_filterbank_8" + std::string(suffix) + ".ar")).string();
    std::string file = kData + "dada/baseband_2pol.dada";
    if (samples != 65536) {
        file = cut_of_fixture((kDirectory / ("cut" + std::string(suffix) + ".dada")).string(), samples);
    }
    DadaFileSource source(file);
    Params bank{{"n", "8"}};
    if (taper != nullptr) {
        bank["taper"] = taper;
    }
    const std::unique_ptr<Plan> plan = fold_to(
        source, Params{{"nbin", "64"}, {"period", "0.002048"}, {"epoch", "58000.125"}, {"subint", "1"}}, path,
        Params{{"Lmin", "0.01"}}, {{"filterbank", bank}});
    // The voltages are unpacked, split, detected and folded.
    CHECK(plan->stages().size() == 5);
    CHECK(plan->stages()[0].kind == "unpack" && plan->stages()[1].kind == "filterbank");
    CHECK(plan->stages()[2].kind == "detect" && plan->stages()[2].auto_inserted);

    Archive mine(path);
    Archive theirs(reference);
    CHECK(mine.go("SUBINT"));
    CHECK(theirs.go("SUBINT"));
    CHECK(mine.rows() == 1);
    CHECK(theirs.rows() == 1);
    CHECK(mine.text("POL_TYPE") == "AABBCRCI" && theirs.text("POL_TYPE") == "AABBCRCI");
    CHECK(mine.integer("NPOL") == 4);
    CHECK(mine.integer("NBIN") == 64);
    CHECK(mine.integer("NCHAN") == 8);
    CHECK(mine.real("CHAN_BW") == -0.125);
    CHECK(mine.real("REFFREQ") == 1420.0 && theirs.real("REFFREQ") == 1420.0);
    CHECK(mine.columns() == theirs.columns());

    // Where the channels sit: from the top edge of the band, a channel width at a time, the same
    // to the bit. dspsr's stream has the channels in the order of the FFT and swaps them here.
    const std::vector<double> frequencies({1420.5, 1420.375, 1420.25, 1420.125, 1420.0, 1419.875, 1419.75, 1419.625});
    CHECK(mine.doubles("DAT_FREQ") == frequencies);
    CHECK(theirs.doubles("DAT_FREQ") == frequencies);

    // The 32 profiles in 16 bits: the same, give or take one step where the rounding of two FFT
    // libraries puts a sum on the other side of an edge.
    const std::vector<short> here = mine.shorts("DATA");
    const std::vector<short> there = theirs.shorts("DATA");
    CHECK(here.size() == 2048u && there.size() == 2048u);
    std::size_t apart = 0;
    int furthest = 0;
    for (std::size_t k = 0; k < here.size() && k < there.size(); ++k) {
        const int steps = std::abs(static_cast<int>(here[k]) - static_cast<int>(there[k]));
        apart += steps != 0 ? 1 : 0;
        furthest = std::max(furthest, steps);
    }
    if (apart > 8 || furthest > 1) {
        std::printf("   filterbank%s: %zu values differ, by up to %d steps\n", suffix, apart, furthest);
    }
    CHECK(furthest <= 1);
    CHECK(apart <= 8);

    // The scale and the offset undo those bits: each channel keeps the power of the input in its
    // band in both programs, so they are the same up to that rounding.
    const std::vector<float> scale = mine.floats("DAT_SCL");
    const std::vector<float> offset = mine.floats("DAT_OFFS");
    const std::vector<float> their_scale = theirs.floats("DAT_SCL");
    const std::vector<float> their_offset = theirs.floats("DAT_OFFS");
    CHECK(scale.size() == 32u && offset.size() == 32u && their_scale.size() == 32u && their_offset.size() == 32u);
    for (std::size_t k = 0; k < scale.size() && k < their_scale.size(); ++k) {
        CHECK(std::fabs(static_cast<double>(scale[k]) / their_scale[k] - 1.0) < 1e-5);
        CHECK(std::fabs(static_cast<double>(offset[k]) - their_offset[k]) <= their_scale[k]);
    }

    // How long it took, and with what period: the same. A block is worth its eight samples, and
    // the one at the end of a cut that does not fill is worth nothing: dspsr's stream holds whole
    // blocks only and weighs the sub-integration 1, where Phasotron's spans the cut as it is.
    const std::uint64_t blocks = samples / 8;
    const std::uint64_t outputs = (samples + 7) / 8;
    CHECK(differing(mine.doubles("TSUBINT"), theirs.doubles("TSUBINT")) == 0u);
    CHECK(differing(mine.doubles("PERIOD"), theirs.doubles("PERIOD")) == 0u);
    CHECK(mine.doubles("TSUBINT") == std::vector<double>({static_cast<double>(blocks * 8) / 1e6}));
    const std::vector<float> weights = mine.floats("DAT_WTS");
    CHECK(weights.size() == 8u);
    for (const float weight : weights) {
        CHECK(std::fabs(static_cast<double>(weight) - static_cast<double>(blocks) / static_cast<double>(outputs)) < 1e-6);
    }
    CHECK(theirs.floats("DAT_WTS") == std::vector<float>(8, 1.0f));
}

void test_dspsr_filterbank() {
    testkit::section("write: the same archives dspsr makes of the baseband fixture, split into eight channels");
    check_filterbank("", nullptr);
    check_filterbank("_hanning", "hanning");
    // The first 65530 samples: 8191 whole blocks and six samples of another, which nothing is
    // made of. The sub-integration lasts the 8191 blocks, and weighs their share of its span.
    check_filterbank("_cut", nullptr, 65530);
}

void test_dspsr_filterbank_dedispersed() {
    testkit::section("write: the same archive dspsr makes of the baseband fixture with the dedispersion inside the filterbank");
    // dspsr -F 8:D -D 10 -b 64 -c 0.002048 -cepoch start -L 1 -Lmin 0.01 -A, and psrfold -F 8:D
    // -D 10 with the rest the same: a filterbank with the dedispersion inside its FFT.
    const std::string reference = kData + "dada/dspsr_filterbank_8_dm10.ar";
    const std::string path = (kDirectory / "dspsr_filterbank_8_dm10.ar").string();
    DadaFileSource source(kData + "dada/baseband_2pol.dada");
    const std::unique_ptr<Plan> plan = fold_to(
        source, Params{{"nbin", "64"}, {"period", "0.002048"}, {"epoch", "58000.125"}, {"subint", "1"}}, path,
        Params{{"Lmin", "0.01"}}, {{"filterbank", Params{{"n", "8"}, {"dm", "10"}}}});
    // The voltages are unpacked, split with the dedispersion, detected and folded.
    CHECK(plan->stages().size() == 5);
    CHECK(plan->stages()[0].kind == "unpack" && plan->stages()[1].kind == "filterbank");
    CHECK(plan->stages()[2].kind == "detect" && plan->stages()[2].auto_inserted);
    CHECK(plan->describe().find("filterbank(dm=10, n=8)") != std::string::npos);

    Archive mine(path);
    Archive theirs(reference);
    CHECK(mine.go("SUBINT"));
    CHECK(theirs.go("SUBINT"));
    CHECK(mine.rows() == 1);
    CHECK(theirs.rows() == 1);
    CHECK(mine.text("POL_TYPE") == "AABBCRCI" && theirs.text("POL_TYPE") == "AABBCRCI");
    CHECK(mine.integer("NPOL") == 4);
    CHECK(mine.integer("NBIN") == 64);
    CHECK(mine.integer("NCHAN") == 8);
    CHECK(mine.real("CHAN_BW") == -0.125);
    CHECK(mine.real("REFFREQ") == 1420.0 && theirs.real("REFFREQ") == 1420.0);
    CHECK(mine.real("DM") == 10.0 && theirs.real("DM") == 10.0);
    CHECK(mine.columns() == theirs.columns());

    // Where the channels sit: eight bins to a channel, each in the middle of its band, half a
    // channel further in than with one bin to a channel. The same to the bit.
    const std::vector<double> frequencies(
        {1420.4375, 1420.3125, 1420.1875, 1420.0625, 1419.9375, 1419.8125, 1419.6875, 1419.5625});
    CHECK(mine.doubles("DAT_FREQ") == frequencies);
    CHECK(theirs.doubles("DAT_FREQ") == frequencies);

    // The 32 profiles in 16 bits: the same, give or take one step where the rounding of two FFT
    // libraries puts a sum on the other side of an edge. Two transforms go into every sample
    // here where one did before, so one sum in fifty may land there.
    const std::vector<short> here = mine.shorts("DATA");
    const std::vector<short> there = theirs.shorts("DATA");
    CHECK(here.size() == 2048u && there.size() == 2048u);
    std::size_t apart = 0;
    int furthest = 0;
    for (std::size_t k = 0; k < here.size() && k < there.size(); ++k) {
        const int steps = std::abs(static_cast<int>(here[k]) - static_cast<int>(there[k]));
        apart += steps != 0 ? 1 : 0;
        furthest = std::max(furthest, steps);
    }
    if (apart > 51 || furthest > 1) {
        std::printf("   filterbank with the dedispersion inside: %zu values differ, by up to %d steps\n", apart, furthest);
    }
    CHECK(furthest <= 1);
    CHECK(apart <= 51);

    // The scale and the offset undo those bits: each channel keeps the power of the input in its
    // band in both programs, so they are the same up to that rounding.
    const std::vector<float> scale = mine.floats("DAT_SCL");
    const std::vector<float> offset = mine.floats("DAT_OFFS");
    const std::vector<float> their_scale = theirs.floats("DAT_SCL");
    const std::vector<float> their_offset = theirs.floats("DAT_OFFS");
    CHECK(scale.size() == 32u && offset.size() == 32u && their_scale.size() == 32u && their_offset.size() == 32u);
    for (std::size_t k = 0; k < scale.size() && k < their_scale.size(); ++k) {
        CHECK(std::fabs(static_cast<double>(scale[k]) / their_scale[k] - 1.0) < 1e-5);
        CHECK(std::fabs(static_cast<double>(offset[k]) - their_offset[k]) <= their_scale[k]);
    }

    // How long it took, and with what period: the same, and as long as the 8190 outputs that dspsr
    // makes. Its stream begins at its first output, 8 us in, and weighs 1. Phasotron's begins
    // with the file, where six outputs are cut from before the first sample and worth nothing; the
    // sub-integration spans the 8191 outputs from the start of the stream on, 8190 of them worth
    // something.
    CHECK(differing(mine.doubles("TSUBINT"), theirs.doubles("TSUBINT")) == 0u);
    CHECK(differing(mine.doubles("PERIOD"), theirs.doubles("PERIOD")) == 0u);
    CHECK(mine.doubles("TSUBINT") == std::vector<double>({8190 * 8 / 1e6}));
    const std::vector<float> weights = mine.floats("DAT_WTS");
    CHECK(weights.size() == 8u);
    for (const float weight : weights) {
        CHECK(std::fabs(static_cast<double>(weight) - 8190 / 8191.0) < 1e-6);
    }
    CHECK(theirs.floats("DAT_WTS") == std::vector<float>(8, 1.0f));
}

} // namespace

int main() {
    kDirectory = std::filesystem::temp_directory_path() / ("phasotron_test_write_" + std::to_string(getpid()));
    std::filesystem::remove_all(kDirectory);
    std::filesystem::create_directories(kDirectory);
    test_closed_form();
    test_polarizations_and_weights();
    test_float32_and_short_ones();
    test_rules();
    test_dspsr();
    test_dspsr_dada();
    test_dspsr_dedispersed();
    test_dspsr_filterbank();
    test_dspsr_filterbank_dedispersed();
    std::filesystem::remove_all(kDirectory);
    return testkit::report("write");
}
