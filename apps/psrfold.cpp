// psrfold: fold search-mode data into a PSRFITS archive, the way dspsr does.
//
// CLI11 binds every option to a variable declaratively; help text, validation and the grouping
// into sections mirror dspsr's own output.  See docs/CLI_COMPAT.md for the full matrix.
//
#include "phasotron/core/log.hpp"
#include "phasotron/io/file_source.hpp"
#include "phasotron/ops/registry.hpp"
#include "phasotron/pipeline/defaults.hpp"
#include "phasotron/pipeline/flow.hpp"
#include "phasotron/pipeline/parallel_runtime.hpp"
#include "phasotron/pipeline/plan.hpp"
#include "phasotron/pipeline/runtime.hpp"

#include <CLI/CLI.hpp>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

namespace {

using phasotron::Error;
using phasotron::ErrorCode;
using phasotron::Flow;
using phasotron::NodeRegistry;
using phasotron::Params;
using phasotron::Plan;
using phasotron::ParallelRuntime;
using phasotron::Planner;
using phasotron::Runtime;
using phasotron::Source;

std::string command_line(int argc, char** argv) {
    std::string cmd;
    for (int i = 0; i < argc; ++i) {
        if (i) cmd += ' ';
        cmd += argv[i];
    }
    return cmd;
}

//! Rewrite dspsr-style single-dash long options to CLI11's double-dash form.
//!
//! dspsr uses getopt_long_only, so options such as -cepoch, -threads and -Lmin are accepted with
//! one dash, and unique prefixes work too.  CLI11 would read -cepoch as the short option -c with
//! the value "epoch".  Before parsing, any token of the form -name (name length >= 2) whose
//! name is a unique prefix of one of our long option names becomes --name, preserving =value.
std::vector<std::string> rewrite_single_dash_long_options(int argc, char** argv) {
    static const char* const kLongNames[] = {
        "bandwidth", "frequency", "telescope", "name", "MJD", "offset", "format", "seek",
        "nbin", "predictor", "cepoch", "Lepoch", "Lmin", "turns", "single-pulse",
        "fractional", "single-archive", "t-taper", "fourth", "output", "no-overwrite",
        "float32", "threads", "cuda", "cpu", "minram", "flow", "print-plan", "list-nodes",
        "version", "help"};
    // CLI11's vector overload expects the arguments in reverse order, without the program name.
    std::vector<std::string> args;
    args.reserve(argc > 1 ? static_cast<std::size_t>(argc - 1) : 0);
    for (int i = argc - 1; i >= 1; --i) {
        std::string arg = argv[i];
        if (arg.size() > 2 && arg[0] == '-' && arg[1] != '-') {
            const std::size_t equals = arg.find('=');
            const std::string name = arg.substr(1, equals == std::string::npos ? std::string::npos : equals - 1);
            int matches = 0;
            for (const char* candidate : kLongNames) {
                const std::string text(candidate);
                if (text == name) {
                    matches = 1;
                    break;
                }
                if (text.compare(0, name.size(), name) == 0 && name.size() >= 2) {
                    ++matches;
                }
            }
            if (matches == 1) {
                arg.insert(arg.begin(), '-');
            }
        }
        args.push_back(std::move(arg));
    }
    return args;
}

std::string default_output(const phasotron::Observation& obs) {
    char buf[64];
    const auto& t = obs.start_time;
    const std::string s = t.to_string(0);
    const auto open = s.find('('), comma = s.find(','), close = s.find(')');
    if (open == std::string::npos || comma == std::string::npos || close == std::string::npos) {
        std::string safe;
        for (char c : t.to_string(6))
            safe += (std::isalnum((unsigned char)c) || c == '.' || c == '-') ? c : '_';
        return "m" + safe + ".ar";
    }
    const long long day = std::stoll(s.substr(open + 1, comma - open - 1));
    const long long sec = std::stoll(s.substr(comma + 1, close - comma - 1));
    const long long jd = day + 2400001LL;
    long long l = jd + 68569LL;
    const long long n = 4LL * l / 146097LL;
    l -= (146097LL * n + 3LL) / 4LL;
    long long i = 4000LL * (l + 1LL) / 1461001LL;
    l = l - 1461LL * i / 4LL + 31LL;
    long long j = 80LL * l / 2447LL;
    const long long d = l - 2447LL * j / 80LL;
    l = j / 11LL;
    const long long m = j + 2LL - 12LL * l;
    const long long y = 100LL * (n - 49LL) + i + l;
    std::snprintf(buf, sizeof(buf), "m%04lld-%02lld-%02lld-%02d:%02d:%02d.ar", y, m, d,
                  int(sec / 3600), int((sec % 3600) / 60), int(sec % 60));
    return buf;
}

} // namespace

int main(int argc, char** argv) {
    // ---- Declare all options with CLI11 ----
    CLI::App app{"Fold search-mode PSRFITS, DADA or SIGPROC data into a PSRFITS archive."};

    // Input (positional)
    std::string input_path;
    app.add_option("FILE", input_path, "Input file")->required();

    // Source overrides
    std::string bandwidth, centre_freq, telescope, source_name, start_mjd, clock_offset;
    std::string seek_seconds, total_seconds, seek_mjd, forced_format;
    app.add_option("-B,--bandwidth", bandwidth, "Over-ride bandwidth (MHz)")->group("Source");
    app.add_option("-f,--frequency", centre_freq, "Over-ride centre frequency (MHz)")->group("Source");
    app.add_option("-k,--telescope", telescope, "Over-ride telescope name")->group("Source");
    app.add_option("-N,--name", source_name, "Over-ride source name")->group("Source");
    app.add_option("-m,--MJD", start_mjd, "Over-ride start MJD")->group("Source");
    app.add_option("-C,--offset", clock_offset, "Clock offset (seconds)")->group("Source");
    app.add_option("--format", forced_format, "Force input format")->group("Source");

    // Clock / time
    app.add_option("-S", seek_seconds, "Seek to t=seconds")->group("Clock/Time");
    app.add_option("-T", total_seconds, "Process only t=seconds")->group("Clock/Time");
    app.add_option("--seek", seek_mjd, "Start at MJD")->group("Clock/Time");

    // Folding
    std::string nbin;
    app.add_option("-b,--nbin", nbin, "Phase bins per period")
        ->group("Folding")->check(CLI::PositiveNumber);

    std::string period, predictor_path;
    app.add_option("-c", period, "Constant folding period (seconds)")->group("Folding");
    app.add_option("-P,--predictor", predictor_path, "Polyco or T2PREDICT file")->group("Folding");
    std::string ref_phase;
    app.add_option("-p", ref_phase, "Reference phase of bin zero (turns)")->group("Folding");
    std::string reference_epoch;
    app.add_option("--cepoch", reference_epoch, "Epoch of phase zero (MJD, or 'start')")
        ->group("Folding");
    app.add_option_function<std::string>(
        "-E", [](const std::string&) {
            throw CLI::ValidationError(
                "-E: dspsr uses -E for ephemerides (.par); Phasotron reads polyco/T2PREDICT "
                "with -P.  Generate a predictor with tempo2/PINT and pass it via -P.");
        }, "Ephemeris file — not implemented; use -P instead")
        ->group("Folding");

    // Time division
    std::string subint_length{"60"};
    app.add_option("-L", subint_length, "Sub-integration length (seconds); 60 default")
        ->group("Time division");
    std::string subint_epoch;
    app.add_option("--Lepoch", subint_epoch, "Epoch of first sub-integration (MJD or 'start')")
        ->group("Time division");
    std::string minimum;
    app.add_option("--Lmin", minimum, "Discard sub-integrations shorter than this (seconds)")
        ->group("Time division");
    std::string turns;
    app.add_option("--turns", turns, "Sub-integration duration in turns")->group("Time division");
    bool single_pulse{false};
    app.add_flag("-s,--single-pulse", single_pulse, "Single-pulse sub-integrations (--turns 1)")
        ->group("Time division");
    bool fractional{false};
    app.add_flag("-y,--fractional", fractional, "Output partially completed sub-integrations")
        ->group("Time division");
    bool single_archive{false};
    app.add_flag("-A,--single-archive", single_archive, "All sub-integrations in one file")
        ->group("Time division");

    // Dispersion
    std::string dispersion;
    app.add_option("-D", dispersion, "Dispersion measure (pc/cm^3); 0 for none")
        ->group("Dispersion removal");
    std::string filterbank;
    app.add_option("-F", filterbank, "Split into N channels, :D inside, :B before")
        ->group("Dispersion removal");
    std::string taper;
    app.add_option("--t-taper", taper, "Window each FFT block: hanning, welch, bartlett, top_hat")
        ->group("Dispersion removal");
    bool interchan{false};
    app.add_flag("-K", interchan,
                 "Remove inter-channel dispersion delays (automatic with -F and -D)")
        ->group("Dispersion removal");

    // Detection
    std::string detect_mode;
    app.add_option("-d", detect_mode, "Detection: 0=P,Q 1=PP+QQ 2=PP,QQ 3=(PP+QQ)^2 4=PP,QQ,PQ,QP")
        ->group("Detection");
    app.add_flag("-4,--fourth", "Fourth-order moments — not implemented")->group("Detection");
    app.add_option("-n", "ndim (experimental)")->group("Detection");

    // Output
    std::string output;
    app.add_option("-o,--output", output, "Archive path; default m<MJD>.ar")->group("Output");
    bool overwrite{true};
    app.add_flag("-O", overwrite, "Replace existing archive (default: on)")->group("Output");
    app.add_flag("--no-overwrite", overwrite, "Keep existing archive")->group("Output");
    std::string output_ext;
    app.add_option("-e", output_ext, "Output filename extension")->group("Output");
    std::string archive_class;
    app.add_option("-a", archive_class, "Archive class (PSRFITS only)")->group("Output");
    bool float32{false};
    app.add_flag("--float32", float32, "Float32 profiles instead of int16")->group("Output");

    // Memory and performance
    unsigned nthreads{0};
    std::string cuda_devices, cpu_cores, max_ram, min_ram, fft_library;
    app.add_option("--threads", nthreads, "CPU threads (0=auto)")->group("Memory/Performance");
    app.add_option("--cuda", cuda_devices, "CUDA devices")->group("Memory/Performance");
    app.add_option("--cpu", cpu_cores, "CPU core affinity")->group("Memory/Performance");
    app.add_option("-U", max_ram, "Upper limit on RAM (MB or minXk)")->group("Memory/Performance");
    app.add_option("--minram", min_ram, "Minimum RAM (MB)")->group("Memory/Performance");
    app.add_option("-Z", fft_library, "FFT library (pocketfft, fftw3f, help)")
        ->group("Memory/Performance");
    bool report_time{false};
    app.add_flag("-r", report_time, "Report time per operation")->group("Memory/Performance");

    // Pipeline
    std::string flow_text;
    app.add_option("--flow", flow_text, "Declare flow as pipeline expression")->group("Pipeline");
    bool print_plan{false};
    app.add_flag("--print-plan", print_plan, "Print plan and exit")->group("Pipeline");
    bool list_nodes{false};
    app.add_flag("--list-nodes", list_nodes, "List node kinds")->group("Pipeline");

    // Version and verbosity
    app.set_version_flag("--version", std::string("Phasotron ") + PHASOTRON_VERSION_STR);
    bool verbose{false}, very_verbose{false};
    app.add_flag("-v", verbose, "Verbose");
    app.add_flag("-V", very_verbose, "Very verbose");

    // ---- Parse ----
    try {
        app.parse(rewrite_single_dash_long_options(argc, argv));
    } catch (const CLI::ParseError& error) {
        return app.exit(error);
    }

    // ---- Mode: list nodes ----
    if (list_nodes) {
        NodeRegistry nodes;
        phasotron::register_builtin_nodes(nodes);
        for (const auto& k : nodes.kinds()) std::printf("%s\n", k.c_str());
        return 0;
    }

    // ---- Validate required combos ----
    if (flow_text.empty()) {
        if (nbin.empty()) {
            std::fprintf(stderr, "psrfold: --nbin/-b is required (or use --flow)\n");
            return 2;
        }
        if (period.empty() == predictor_path.empty()) {
            std::fprintf(stderr, "psrfold: give exactly one of -c or -P (or use --flow)\n");
            return 2;
        }
    }

    // ---- Build and run ----
    try {
        std::unique_ptr<Source> source = phasotron::io::open_file_source(input_path);
        const auto& obs = source->observation();

        if (output.empty()) {
            output = default_output(obs);
            if (!output_ext.empty()) {
                const auto dot = output.rfind('.');
                output = (dot == std::string::npos)
                             ? output + "." + output_ext
                             : output.substr(0, dot + 1) + output_ext;
            }
            std::fprintf(stderr, "psrfold: output: %s\n", output.c_str());
        }

        // Not-yet-implemented checks.
        if (!cuda_devices.empty())
            throw Error(ErrorCode::NotImplemented, "--cuda: GPU acceleration is not implemented yet");
        if (!fft_library.empty() && fft_library != "help") {
            std::fprintf(stderr, "psrfold: -Z %s: PocketFFT is always used\n",
                         fft_library.c_str());
        }
        if (fft_library == "help") {
            std::printf("Available: pocketfft (default)\n");
            return 0;
        }
        if (!archive_class.empty() && archive_class != "PSRFITS" && archive_class != "FITS")
            throw Error(ErrorCode::InvalidArgument, "-a: only PSRFITS output, got '" + archive_class + "'");

        // ---- Build the flow ----
        Flow flow;
        if (!flow_text.empty()) {
            flow = phasotron::parse_flow(flow_text);
        } else {
            // Parse -D.  If the input is already detected its phases are gone, so coherent
            // dedispersion is impossible; with -K the DM is still used for the integer
            // inter-channel sample delays (incoherent dedispersion).
            double dm = 0.0;
            if (!dispersion.empty()) {
                std::size_t used = 0;
                dm = std::stod(dispersion, &used);
                if (used != dispersion.size()) throw std::invalid_argument("trailing");
                const bool detected = phasotron::is_detected(obs.state);
                if (dm != 0.0 && detected && !interchan)
                    throw Error(ErrorCode::InvalidArgument,
                                "-D needs voltages to dedisperse coherently, got detected samples");
                if (dm != 0.0 && detected && interchan) {
                    std::fprintf(stderr,
                                 "psrfold: -D %s: coherent dedispersion skipped (detected data); "
                                 "DM used for inter-channel delay (-K) only\n",
                                 dispersion.c_str());
                }
            }
            // Coherent dedispersion only makes sense on voltages with a non-zero DM.
            const bool coherent = dm != 0.0 && !phasotron::is_detected(obs.state);

            std::string channels;
            bool dedisperse_first = false, dedisperse_inside = false;
            if (!filterbank.empty()) {
                const std::size_t colon = filterbank.find(':');
                channels = filterbank.substr(0, colon);
                const std::string where = colon == std::string::npos ? "" : filterbank.substr(colon + 1);
                if (!channels.empty() && channels.find_first_not_of("0123456789") != std::string::npos)
                    throw Error(ErrorCode::InvalidArgument, "-F needs a number, got '" + filterbank + "'");
                if (phasotron::is_detected(obs.state))
                    throw Error(ErrorCode::InvalidArgument, "-F needs voltages, got detected samples");
                if (where == "D" || where == "d") dedisperse_inside = true;
                else if (where == "B" || where == "b") dedisperse_first = true;
                else if (!where.empty() && where.find_first_not_of("0123456789") == std::string::npos)
                    throw Error(ErrorCode::NotImplemented,
                                "-F with frequency resolution not implemented; use -F N");
                else if (!where.empty())
                    throw Error(ErrorCode::InvalidArgument, "-F takes :D or :B, got '" + filterbank + "'");
            }
            if (!taper.empty() && filterbank.empty())
                throw Error(ErrorCode::InvalidArgument, "-t-taper goes with -F");

            if (coherent && dedisperse_first) flow.add("dedisperse", Params{{"dm", dispersion}});
            if (!channels.empty()) {
                Params fb{{"n", channels}};
                if (coherent && dedisperse_inside) fb["dm"] = dispersion;
                if (!taper.empty()) fb["taper"] = taper;
                flow.add("filterbank", std::move(fb));
            }
            if (coherent && !dedisperse_first && !dedisperse_inside)
                flow.add("dedisperse", Params{{"dm", dispersion}});

            // dspsr's -K removes the integer inter-channel dispersion delays after the
            // filterbank.  Its filterbank response only carries the phase within each channel,
            // so with -F N:D (or a filterbank followed by -D) the channels stay mutually
            // dispersed unless the sample delays are removed; therefore we turn -K on
            // automatically in those cases.  With -F N:B dedispersion happens on the full band
            // before splitting, so nothing is left to correct.  Giving -K explicitly adds the
            // node once, never twice.
            bool delay_channels = interchan;
            if (!delay_channels && coherent && !channels.empty() && !dedisperse_first) {
                delay_channels = true;
            }
            if (delay_channels) {
                if (dm == 0.0) {
                    // Use DM from the file header when -D is not given.
                    dm = obs.dispersion_measure;
                    if (dm <= 0.0)
                        throw Error(ErrorCode::InvalidArgument,
                                    "-K needs a dispersion measure; give -D <dm> or a file that has one");
                    dispersion = std::to_string(dm);
                }
                flow.add("sample_delay", Params{{"dm", dispersion}});
            }

            Params fold_params{{"nbin", nbin}, {"subint", subint_length}};
            if (predictor_path.empty()) fold_params["period"] = period;
            else fold_params["polyco"] = predictor_path;
            if (!ref_phase.empty()) fold_params["phase"] = ref_phase;
            const std::string start_str = obs.start_time.to_string(17);
            if (reference_epoch == "start") reference_epoch = start_str;
            if (!reference_epoch.empty()) fold_params["epoch"] = reference_epoch;
            if (subint_epoch == "start") subint_epoch = start_str;
            if (!subint_epoch.empty()) fold_params["subint_epoch"] = subint_epoch;
            if (!turns.empty() || single_pulse) {
                fold_params.erase("subint");
                fold_params["turns"] = turns.empty() ? "1" : turns;
            }
            flow.add("fold", std::move(fold_params));

            Params write_params{{"file", output}, {"command", command_line(argc, argv)}};
            if (overwrite) write_params["overwrite"] = "1";
            if (float32) write_params["float32"] = "1";
            if (fractional) write_params["fractional"] = "1";
            std::size_t used = 0;
            write_params["Lmin"] =
                minimum.empty() ? std::to_string(0.1 * std::stod(subint_length, &used)) : minimum;
            flow.add("write", std::move(write_params));
        }

        NodeRegistry nodes;
        phasotron::register_builtin_nodes(nodes);
        Planner planner;
        phasotron::register_default_converters(planner);
        phasotron::register_default_fusions(planner);
        if (nthreads > 1) {
            // Parallel mode: each worker opens its own Source, compiles its own Plan.
            ParallelRuntime::Options popts;
            popts.threads = nthreads;
            popts.verbose = verbose;
            ParallelRuntime pruntime(flow, nodes, popts);
            pruntime.run(input_path);
        } else {
            Plan plan = planner.plan(flow, *source, nodes);
            if (print_plan || verbose || very_verbose) std::printf("%s", plan.describe().c_str());
            if (print_plan) return 0;

            if (verbose) phasotron::log::set_level(phasotron::log::Level::Info);
            if (very_verbose) phasotron::log::set_level(phasotron::log::Level::Debug);

            Runtime runtime(plan);
            runtime.run(*source);
        }
    } catch (const Error& error) {
        std::fprintf(stderr, "psrfold: %s\n", error.what());
        return 1;
    }
    return 0;
}