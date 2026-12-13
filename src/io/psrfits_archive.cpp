#include "phasotron/io/psrfits_archive.hpp"

#include "internal/fits_writer.hpp"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <string>
#include <utility>
#include <vector>

namespace phasotron::io {

namespace {

//! The ends of the 16-bit range between which PSRCHIVE spreads a profile; it keeps a margin at
//! both ends.
constexpr double kLowest = 1.0 - 32768.0 + 16.0;
constexpr double kHighest = 32768.0 - 2.0 - 16.0;

//! The polarization identifier PSRCHIVE writes for each state.
const char* pol_type(SignalState state) {
    switch (state) {
        case SignalState::PPQQ:      return "AABB";
        case SignalState::Stokes:    return "IQUV";
        case SignalState::Coherence: return "AABBCRCI";
        default:                     return "INTEN";
    }
}

//! An angle as PSRFITS writes it: "hh:mm:ss.sss", or "±dd:mm:ss.sss" for `degrees`.
std::string sexagesimal(double angle, bool degrees) {
    if (!degrees) {
        angle *= 24.0 / 360.0;
    }
    const bool negative = std::signbit(angle);
    angle = std::fabs(angle);
    const int big = static_cast<int>(angle);
    const double rest = (angle - static_cast<double>(big)) * 60.0;
    const int middle = static_cast<int>(rest);
    const double small = (rest - static_cast<double>(middle)) * 60.0;
    char text[32] = {0};
    if (degrees) {
        std::snprintf(text, sizeof text, "%c%02d:%02d:%06.3f", negative ? '-' : '+', big, middle, small);
    } else {
        std::snprintf(text, sizeof text, "%02d:%02d:%06.3f", big, middle, small);
    }
    return text;
}

//! The time now, in UTC and in the given format.
std::string now(const char* format) {
    const std::time_t clock = std::time(nullptr);
    const std::tm* utc = std::gmtime(&clock);
    char text[64] = {0};
    std::strftime(text, sizeof text, format, utc);
    return text;
}

//! A column of a binary table.
struct Column {
    const char* name;
    std::string form;   // A FITS TFORM.
    const char* unit;   // Null when the column has none.
};

//! Append a table with these columns after the header that is current.
void create_table(internal::FitsWriter& file, const char* name, const std::vector<Column>& columns) {
    std::vector<char*> names;
    std::vector<char*> forms;
    std::vector<char*> units;
    for (const Column& column : columns) {
        names.push_back(const_cast<char*>(column.name));
        forms.push_back(const_cast<char*>(column.form.c_str()));
        units.push_back(const_cast<char*>(column.unit));
    }
    fits_create_tbl(file.file, BINARY_TBL, 0, static_cast<int>(columns.size()), names.data(), forms.data(),
                    units.data(), const_cast<char*>(name), &file.status);
    internal::check(file, std::string("cannot create the ") + name + " table");
}

//! The columns of the processing history, in the order PSRCHIVE writes them.
std::vector<Column> history_columns() {
    const std::vector<Column> columns = {
        {"DATE_PRO", "24A", nullptr},       {"PROC_CMD", "256A", nullptr}, {"SCALE", "8A", nullptr},
        {"POL_TYPE", "8A", nullptr},        {"NSUB", "1J", nullptr},       {"NPOL", "1I", nullptr},
        {"NBIN", "1I", nullptr},            {"NBIN_PRD", "1I", nullptr},   {"TBIN", "1D", "s"},
        {"CTR_FREQ", "1D", "MHz"},          {"NCHAN", "1J", nullptr},      {"CHAN_BW", "1D", "MHz"},
        {"REF_FREQ", "1D", "MHz"},          {"DM", "1D", "CM-3"},          {"RM", "1D", "RAD"},
        {"PR_CORR", "1I", nullptr},         {"FD_CORR", "1I", nullptr},    {"BE_CORR", "1I", nullptr},
        {"RM_CORR", "1I", nullptr},         {"DEDISP", "1I", nullptr},     {"DDS_MTHD", "32A", nullptr},
        {"SC_MTHD", "32A", nullptr},        {"CAL_MTHD", "32A", nullptr},  {"CAL_FILE", "256A", nullptr},
        {"RFI_MTHD", "32A", nullptr},       {"RM_MODEL", "32A", nullptr},  {"AUX_RM_C", "1I", nullptr},
        {"DM_MODEL", "32A", nullptr},       {"AUX_DM_C", "1I", nullptr},
    };
    return columns;
}

//! The columns of the sub-integrations. A profile stored as 16-bit values needs its scale and
//! offset; one stored as float32 does not.
std::vector<Column> subint_columns(int nchan, std::size_t profiles, std::size_t values, bool float32) {
    const std::string count = std::to_string(profiles);
    std::vector<Column> columns = {{"INDEXVAL", "1D", nullptr}, {"TSUBINT", "1D", "s"},
                                   {"OFFS_SUB", "1D", "s"},     {"PERIOD", "1D", "s"},
                                   {"AUX_DM", "1D", "CM-3"},    {"AUX_RM", "1D", "RAD"},
                                   {"DAT_FREQ", std::to_string(nchan) + "D", "MHz"},
                                   {"DAT_WTS", std::to_string(nchan) + "E", nullptr}};
    if (!float32) {
        columns.push_back(Column{"DAT_OFFS", count + "E", nullptr});
        columns.push_back(Column{"DAT_SCL", count + "E", nullptr});
    }
    columns.push_back(Column{"DATA", std::to_string(values) + (float32 ? "E" : "I"), "Jy"});
    return columns;
}

} // namespace

PsrfitsArchiveWriter::PsrfitsArchiveWriter(std::string path)
    : PsrfitsArchiveWriter(std::move(path), Options()) {}

PsrfitsArchiveWriter::PsrfitsArchiveWriter(std::string path, Options options)
    : path_(std::move(path)), options_(std::move(options)) {
    if (path_.empty()) {
        throw Error(ErrorCode::InvalidArgument, "psrfits: no file to write to");
    }
    if (!options_.overwrite) {
        std::FILE* existing = std::fopen(path_.c_str(), "rb");
        if (existing != nullptr) {
            std::fclose(existing);
            throw Error(ErrorCode::IoError,
                        "psrfits: cannot write '" + path_ + "': the file exists; give overwrite to replace it");
        }
    }

    std::unique_ptr<internal::FitsWriter> file(new internal::FitsWriter);
    file->path = path_ + ".tmp";
    fits_create_file(&file->file, file->path.c_str(), &file->status);
    internal::check(*file, "cannot create the file");
    // A new file has no header at all until an image is made of its first unit: an empty one,
    // as a file of tables begins.
    fits_create_img(file->file, BYTE_IMG, 0, nullptr, &file->status);
    internal::check(*file, "cannot start the file");
    internal::Keywords keys{*file};
    keys.flag("EXTEND", true, "Extensions may follow");
    file_ = std::move(file);
}

PsrfitsArchiveWriter::~PsrfitsArchiveWriter() {
    close();
}

void PsrfitsArchiveWriter::close() noexcept {
    if (file_ == nullptr || closed_) {
        return;
    }
    closed_ = true;
    try {
        const std::string temporary = file_->path;
        if (rows_ == 0) {
            // Nothing was folded into it, and an archive without a sub-integration is no archive.
            fits_close_file(file_->file, &file_->status);
            file_->file = nullptr;
            std::remove(temporary.c_str());
            return;
        }
        // How many sub-integrations the file holds was not known when the processing history
        // was written.
        fits_movnam_hdu(file_->file, ANY_HDU, const_cast<char*>("HISTORY"), 0, &file_->status);
        internal::check(*file_, "cannot go back to the processing history");
        long long count = rows_;
        fits_write_col(file_->file, TLONGLONG, 5, 1, 1, 1, &count, &file_->status);
        internal::check(*file_, "cannot write the number of sub-integrations");
        fits_close_file(file_->file, &file_->status);
        file_->file = nullptr;
        internal::check(*file_, "cannot complete the file");
        if (std::rename(temporary.c_str(), path_.c_str()) != 0) {
            throw Error(ErrorCode::IoError, "psrfits: cannot move '" + temporary + "' to '" + path_ + "'");
        }
    } catch (const Error& error) {
        error_ = error.what();
    }
}

void PsrfitsArchiveWriter::write(const Signal& subint) {
    if (file_ == nullptr || closed_) {
        throw Error(ErrorCode::InvalidState, "psrfits: " + path_ + " is closed");
    }
    if (subint.type.domain != Domain::Folded || subint.folded == nullptr || subint.observation == nullptr) {
        throw Error(ErrorCode::InvalidArgument,
                    "psrfits: " + path_ + ": can write folded sub-integrations only, got " + to_string(subint.type));
    }
    if (subint.type.dtype != DType::Float32 || subint.type.layout != TimeLayout::FPT) {
        throw Error(ErrorCode::NotImplemented, "psrfits: " + path_ + ": sub-integrations of type " +
                                                   to_string(subint.type) + " are not supported yet");
    }
    if (subint.type.ndim != 1) {
        throw Error(ErrorCode::NotImplemented, "psrfits: " + path_ + ": " + std::to_string(subint.type.ndim) +
                                                   " values per phase bin are not supported yet");
    }
    const int nbin = subint.folded->nbin;
    if (nbin <= 0 || subint.folded->hits == nullptr) {
        throw Error(ErrorCode::InvalidArgument, "psrfits: " + path_ + ": a sub-integration without hit counts");
    }
    if (rows_ == 0) {
        type_ = subint.type;
        observation_ = *subint.observation;
        nbin_ = nbin;
        archive_start_ = subint.folded->archive_start;
        write_headers(subint);
    } else if (subint.type != type_ || nbin != nbin_) {
        throw Error(ErrorCode::InvalidArgument,
                    "psrfits: " + path_ + ": sub-integration " + std::to_string(rows_ + 1) + " is " +
                        to_string(subint.type) + " in " + std::to_string(nbin) + " bins, where the first was " +
                        to_string(type_) + " in " + std::to_string(nbin_) + " bins");
    }
    write_row(subint);
    ++rows_;
}

void PsrfitsArchiveWriter::write_headers(const Signal& first) {
    internal::FitsWriter& file = *file_;
    const int nchan = type_.nchan;
    const int npol = type_.npol;
    const int nbin = nbin_;
    const std::size_t profiles = static_cast<std::size_t>(npol) * static_cast<std::size_t>(nchan);
    const std::size_t values = profiles * static_cast<std::size_t>(nbin);

    frequencies_.resize(static_cast<std::size_t>(nchan));
    for (int chan = 0; chan < nchan; ++chan) {
        frequencies_[static_cast<std::size_t>(chan)] = observation_.frequency_mhz(chan, nchan);
    }
    const double width = observation_.bandwidth_mhz / static_cast<double>(nchan);
    const double tbin = first.folded->period / static_cast<double>(nbin);
    const std::string pol = pol_type(observation_.state);
    const std::string ra = sexagesimal(observation_.right_ascension_deg, false);
    const std::string dec = sexagesimal(observation_.declination_deg, true);
    internal::Keywords keys{file};

    // The primary header: what was observed.
    keys.text("HDRVER", "7.1", "Header version");
    keys.text("FITSTYPE", "PSRFITS", "FITS definition for pulsar data files");
    keys.text("DATE", now("%Y-%m-%dT%H:%M:%S"), "File creation date (YYYY-MM-DDThh:mm:ss UTC)");
    keys.text("OBSERVER", "", "Observer name(s)");
    keys.text("PROJID", "", "Project name");
    keys.text("TELESCOP", observation_.telescope, "Telescope name");
    keys.text("ANT_X", "*", "[m] Antenna ITRF X-coordinate (D)");
    keys.text("ANT_Y", "*", "[m] Antenna ITRF Y-coordinate (D)");
    keys.text("ANT_Z", "*", "[m] Antenna ITRF Z-coordinate (D)");
    keys.text("FRONTEND", observation_.receiver, "Receiver ID");
    keys.text("IBEAM", "", "Beam ID for multibeam systems");
    keys.integer("NRCVR", npol, "Number of receiver polarisation channels");
    keys.text("FD_POLN", observation_.basis == Basis::Circular ? "CIRC" : "LIN", "LIN or CIRC");
    keys.integer("FD_HAND", observation_.feed_hand, "+/- 1. +1 is LIN:A=X,B=Y, CIRC:A=L,B=R (I)");
    keys.real("FD_SANG", observation_.feed_angle_deg, "[deg] FA of E vect for equal sig in A&B (E)");
    keys.real("FD_XYPH", observation_.feed_xy_phase_deg, "[deg] Phase of A^* B for injected cal (E)");
    keys.text("BACKEND", observation_.backend, "Backend ID");
    keys.text("BECONFIG", "", "Backend configuration file name");
    keys.integer("BE_PHASE", 1, "0/+1/-1 BE cross-phase:0 unknown,+/-1 std/rev");
    keys.integer("BE_DCC", 0, "0/1 BE downconversion conjugation corrected");
    keys.real("BE_DELAY", 0.0, "[s] Backend propn delay from digitiser input");
    keys.real("TCYCLE", 0.0, "[s] On-line cycle time (D)");
    keys.text("OBS_MODE", "PSR", "(PSR, CAL, SEARCH)");
    keys.text("DATE-OBS", to_iso_date(observation_.start_time), "Date of observation (YYYY-MM-DDThh:mm:ss UTC)");
    keys.real("OBSFREQ", observation_.centre_frequency_mhz, "[MHz] Centre frequency for observation");
    // The bandwidth is positive; which way the channels run is CHAN_BW's to say.
    keys.real("OBSBW", std::fabs(observation_.bandwidth_mhz), "[MHz] Bandwidth for observation");
    keys.integer("OBSNCHAN", nchan, "Number of frequency channels (original)");
    keys.text("CHAN_DM", "*", "[cm-3 pc] DM used for on-line dedispersion");
    keys.text("PNT_ID", "", "Name or ID for pointing ctr (multibeam feeds)");
    keys.text("SRC_NAME", observation_.source, "Source or scan ID");
    keys.text("COORD_MD", "J2000", "Coordinate mode (J2000, GALACTIC, ECLIPTIC)");
    keys.real("EQUINOX", 2000.0, "Equinox of coords (e.g. 2000.0)");
    keys.text("RA", ra, "Right ascension (hh:mm:ss.ssss)");
    keys.text("DEC", dec, "Declination (-dd:mm:ss.ssss)");
    keys.real("BMAJ", 0.0, "[deg] Beam major axis length");
    keys.real("BMIN", 0.0, "[deg] Beam minor axis length");
    keys.real("BPA", 0.0, "[deg] Beam position angle");
    keys.text("STT_CRD1", ra, "Start coord 1 (hh:mm:ss.ssss or ddd.ddd)");
    keys.text("STT_CRD2", dec, "Start coord 2 (-dd:mm:ss.ssss or -dd.ddd)");
    keys.text("TRK_MODE", "UNSET", "Track mode (TRACK, SCANGC, SCANLAT)");
    keys.text("STP_CRD1", "UNSET", "Stop coord 1 (hh:mm:ss.ssss or ddd.ddd)");
    keys.text("STP_CRD2", "UNSET", "Stop coord 2 (-dd:mm:ss.ssss or -dd.ddd)");
    keys.text("SCANLEN", "*", "[s] Requested scan length (E)");
    keys.text("FD_MODE", "FA", "Feed track mode - FA, CPA, SPA, TPA");
    keys.real("FA_REQ", 0.0, "[deg] Feed/Posn angle requested (E)");
    keys.text("CAL_MODE", "OFF", "Cal mode (OFF, SYNC, EXT1, EXT2)");
    keys.text("CAL_FREQ", "*", "[Hz] Cal modulation frequency (E)");
    keys.text("CAL_DCYC", "*", "Cal duty cycle (E)");
    keys.text("CAL_PHS", "*", "Cal phase (wrt start time) (E)");
    keys.text("CAL_NPHS", "*", "Number of states in cal pulse (I)");
    keys.integer("STT_IMJD", archive_start_.day, "Start MJD (UTC days) (J - long integer)");
    keys.integer("STT_SMJD", archive_start_.sec, "[s] Start time (sec past UTC 00h) (J)");
    keys.real("STT_OFFS", archive_start_.frac, "[s] Start time offset (D)");
    keys.real("STT_LST", 0.0, "[s] Start LST (D)");

    // The processing history: one row.
    create_table(file, "HISTORY", history_columns());
    keys.integer("EXTVER", 1, "auto assigned by template parser");
    internal::write_text(file, 1, 1, now("%a %b %d %H:%M:%S %Y"), 24);
    internal::write_text(file, 2, 1, options_.command.empty() ? std::string("UNKNOWN") : options_.command, 256);
    internal::write_text(file, 3, 1, options_.scale, 8);
    internal::write_text(file, 4, 1, pol, 8);
    // How many sub-integrations the file holds is written by close(), once it is known.
    const long long count = 0;
    internal::write_column(file, TLONGLONG, 5, 1, &count, 1);
    const std::int16_t polarizations = static_cast<std::int16_t>(npol);
    const std::int16_t bins = static_cast<std::int16_t>(nbin);
    internal::write_column(file, TSHORT, 6, 1, &polarizations, 1);
    internal::write_column(file, TSHORT, 7, 1, &bins, 1);
    internal::write_column(file, TSHORT, 8, 1, &bins, 1);
    internal::write_column(file, TDOUBLE, 9, 1, &tbin, 1);
    internal::write_column(file, TDOUBLE, 10, 1, &observation_.centre_frequency_mhz, 1);
    const long long channels = nchan;
    internal::write_column(file, TLONGLONG, 11, 1, &channels, 1);
    internal::write_column(file, TDOUBLE, 12, 1, &width, 1);
    const double nothing = 0.0;
    internal::write_column(file, TDOUBLE, 13, 1, &nothing, 1);
    internal::write_column(file, TDOUBLE, 14, 1, &observation_.dispersion_measure, 1);
    internal::write_column(file, TDOUBLE, 15, 1, &observation_.rotation_measure, 1);
    const std::int16_t no = 0;
    for (int column = 16; column <= 20; ++column) {
        internal::write_column(file, TSHORT, column, 1, &no, 1);
    }
    internal::write_text(file, 21, 1, "UNSET", 32);
    for (int column = 22; column <= 26; ++column) {
        internal::write_text(file, column, 1, "NONE", column == 24 ? 256 : 32);
    }
    internal::write_column(file, TSHORT, 27, 1, &no, 1);
    internal::write_text(file, 28, 1, "NONE", 32);
    internal::write_column(file, TSHORT, 29, 1, &no, 1);

    // The sub-integrations: one row each.
    const std::vector<Column> columns = subint_columns(nchan, profiles, values, options_.float32);
    create_table(file, "SUBINT", columns);
    keys.text("INT_TYPE", "TIME", "Time axis (TIME, BINPHSPERI, BINLNGASC, etc)");
    keys.text("INT_UNIT", "SEC", "Unit of time axis (SEC, PHS (0-1), DEG)");
    keys.text("SCALE", options_.scale, "Intensity units (FluxDen/RefFlux/Jansky)");
    keys.text("POL_TYPE", pol, "Polarisation identifier (e.g., AABBCRCI, AA+BB)");
    keys.integer("NPOL", npol, "Nr of polarisations");
    keys.real("TBIN", tbin, "[s] Time per bin or sample");
    keys.integer("NBIN", nbin, "Nr of bins (PSR/CAL mode; else 1)");
    keys.integer("NBIN_PRD", nbin, "Nr of bins/pulse period (for gated data)");
    keys.real("PHS_OFFS", 0.0, "Phase offset of bin 0 for gated data");
    keys.integer("NBITS", options_.float32 ? 32 : 16, "Nr of bits/datum");
    keys.real("ZERO_OFF", 0.0, "Zero offset for SEARCH-mode data");
    keys.integer("SIGNINT", 0, "1 for signed ints in SEARCH-mode data, else 0");
    keys.integer("NSUBOFFS", 0, "Subint offset (Contiguous SEARCH-mode files)");
    keys.integer("NCHAN", nchan, "Number of channels/sub-bands in this file");
    keys.real("CHAN_BW", width, "[MHz] Channel/sub-band width");
    keys.integer("EXTVER", 1, "auto assigned by template parser");
    keys.text("EPOCHS", "VALID", "Epoch convention (VALID, MIDTIME, STT_MJD)");
    keys.real("REFFREQ", observation_.centre_frequency_mhz, "[MHz] Reference frequency");
    keys.real("DM", observation_.dispersion_measure, "[cm-3 pc] DM for post-detection dedisperion");
    keys.real("RM", observation_.rotation_measure, "[rad m-2] RM for post-detection deFaraday");
    keys.integer("NCHNOFFS", 0, "Channel/sub-band offset for split files");
    keys.integer("NSBLK", 1, "Samples/row (SEARCH mode, else 1)");
    keys.integer("NSTOT", 1, "Total number of samples (SEARCH mode, else 1)");
    keys.integer("NINFO", 0, "Number of additional information columns");
    long shape[3] = {nbin, nchan, npol};
    fits_write_tdim(file.file, static_cast<int>(columns.size()), 3, shape, &file.status);
    internal::check(file, "cannot describe the shape of DATA");
}

void PsrfitsArchiveWriter::write_row(const Signal& subint) {
    internal::FitsWriter& file = *file_;
    const FoldMeta& meta = *subint.folded;
    const int nbin = nbin_;
    const int nchan = type_.nchan;
    const int npol = type_.npol;
    const std::size_t bins = static_cast<std::size_t>(nbin);
    const std::size_t channels = static_cast<std::size_t>(nchan);
    const std::size_t profiles = static_cast<std::size_t>(npol) * channels;
    const long row = rows_ + 1;

    weights_.resize(channels);
    amps_.resize(profiles * bins);
    if (!options_.float32) {
        offsets_.resize(profiles);
        scales_.resize(profiles);
        packed_.resize(profiles * bins);
    }
    // A channel weighs the share of the samples of the sub-integration that were folded into it.
    for (int chan = 0; chan < nchan; ++chan) {
        std::uint64_t folded = 0;
        for (std::size_t bin = 0; bin < bins; ++bin) {
            folded += meta.hits[static_cast<std::size_t>(chan) * bins + bin];
        }
        weights_[static_cast<std::size_t>(chan)] =
            meta.samples != 0 ? static_cast<float>(folded) / static_cast<float>(meta.samples) : 1.0f;
    }

    for (int pol = 0; pol < npol; ++pol) {
        for (int chan = 0; chan < nchan; ++chan) {
            const std::size_t plane = static_cast<std::size_t>(pol * nchan + chan);
            const std::uint32_t* hits = meta.hits + plane * bins;
            const float* sums = subint.sample(0, chan, pol);
            float* amps = amps_.data() + plane * bins;

            // What each bin holds on average: dspsr divides the float32 sum by the hit count.
            std::uint64_t hit_bins = 0;
            double total = 0.0;
            bool finite = true;
            for (std::size_t bin = 0; bin < bins; ++bin) {
                if (hits[bin] == 0) {
                    amps[bin] = 0.0f;
                    continue;
                }
                const double mean = static_cast<double>(sums[bin]) / static_cast<double>(hits[bin]);
                if (!std::isfinite(mean)) {
                    finite = false;
                    continue;
                }
                amps[bin] = static_cast<float>(mean);
                total += amps[bin];
                ++hit_bins;
            }
            if (!finite) {
                std::fill(amps, amps + bins, 0.0f);
                weights_[static_cast<std::size_t>(chan)] = 0.0f;
            } else if (hit_bins != bins) {
                // A bin nothing was folded into takes the mean of the others.
                const float mean = static_cast<float>(total / static_cast<double>(hit_bins != 0 ? hit_bins : 1));
                for (std::size_t bin = 0; bin < bins; ++bin) {
                    if (hits[bin] == 0) {
                        amps[bin] = mean;
                    }
                }
            }
            if (options_.float32) {
                continue;
            }

            // 16 bits spread over the profile, with one scale and offset per profile. This is
            // PSRCHIVE's arithmetic, so that the same fold gives the same values.
            float low = amps[0];
            float high = amps[0];
            for (std::size_t bin = 1; bin < bins; ++bin) {
                low = std::min(low, amps[bin]);
                high = std::max(high, amps[bin]);
            }
            const float offset = static_cast<float>((static_cast<double>(low) * kHighest -
                                                     static_cast<double>(high) * kLowest) /
                                                    (kHighest - kLowest));
            float scale = 1.0f;
            if (std::fabs(static_cast<double>(low - high)) > 100.0 * FLT_MIN) {
                scale = static_cast<float>((high - low) / (kHighest - kLowest));
            }
            offsets_[plane] = offset;
            scales_[plane] = scale;
            std::int16_t* packed = packed_.data() + plane * bins;
            for (std::size_t bin = 0; bin < bins; ++bin) {
                float value = std::round((amps[bin] - offset) / scale);
                value = std::min(std::max(value, -32768.0f), 32767.0f);
                packed[bin] = static_cast<std::int16_t>(value);
            }
        }
    }

    const double index = 0.0;
    double duration = meta.duration;
    const double offset_seconds = (meta.epoch - archive_start_).in_seconds();
    double period = meta.period;
    const double nothing = 0.0;
    internal::write_column(file, TDOUBLE, 1, row, &index, 1);
    internal::write_column(file, TDOUBLE, 2, row, &duration, 1);
    internal::write_column(file, TDOUBLE, 3, row, &offset_seconds, 1);
    internal::write_column(file, TDOUBLE, 4, row, &period, 1);
    internal::write_column(file, TDOUBLE, 5, row, &nothing, 1);
    internal::write_column(file, TDOUBLE, 6, row, &nothing, 1);
    internal::write_column(file, TDOUBLE, 7, row, frequencies_.data(), channels);
    internal::write_column(file, TFLOAT, 8, row, weights_.data(), channels);
    if (options_.float32) {
        internal::write_column(file, TFLOAT, 9, row, amps_.data(), profiles * bins);
    } else {
        internal::write_column(file, TFLOAT, 9, row, offsets_.data(), profiles);
        internal::write_column(file, TFLOAT, 10, row, scales_.data(), profiles);
        internal::write_column(file, TSHORT, 11, row, packed_.data(), profiles * bins);
    }
}

} // namespace phasotron::io
