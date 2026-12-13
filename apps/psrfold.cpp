// psrfold: fold search-mode data into a PSRFITS archive, the way dspsr does.
//
//   psrfold -b NBIN -c PERIOD [-cepoch MJD] [-L SECONDS] [-D DM] -o ARCHIVE [options] FILE
//
// The smallest front end there is: it says "dedisperse, fold, then write" and leaves the rest to
// the planner, which puts in whatever the input needs first, such as unpacking it, and detecting
// it when it holds voltages. FILE is PSRFITS search-mode data or a DADA file.

#include "phasotron/io/file_source.hpp"
#include "phasotron/ops/registry.hpp"
#include "phasotron/pipeline/defaults.hpp"
#include "phasotron/pipeline/flow.hpp"
#include "phasotron/pipeline/plan.hpp"
#include "phasotron/pipeline/runtime.hpp"

#include <cstdio>
#include <getopt.h>
#include <memory>
#include <stdexcept>
#include <string>

namespace {

using phasotron::Error;
using phasotron::Flow;
using phasotron::NodeRegistry;
using phasotron::Params;
using phasotron::Plan;
using phasotron::Planner;
using phasotron::Runtime;
using phasotron::Source;

void usage(const char* name) {
    std::fprintf(stderr,
                 "usage: %s -b NBIN -c PERIOD [-cepoch MJD] [-L SECONDS] -o ARCHIVE [options] FILE\n"
                 "\n"
                 "Fold search-mode PSRFITS data or a DADA file into a PSRFITS archive.\n"
                 "\n"
                 "  -b NBIN         phase bins per period\n"
                 "  -c SECONDS      period to fold with, unless -E is given\n"
                 "  -D DM           coherently dedisperse voltages with this dispersion measure, in\n"
                 "                  pc/cm^3, before they are detected; 0 for none, as with dspsr's -D\n"
                 "  -E FILE         fold with a polyco file instead of a period\n"
                 "  -cepoch EPOCH    time of phase zero, an MJD or the start of the data (start);\n"
                 "                  MJD 0 unless given, as with dspsr's -c alone\n"
                 "  -L SECONDS      length of a sub-integration; 60 as with dspsr\n"
                 "  -Lepoch EPOCH   time at which the sub-integrations start; dspsr -Lepoch\n"
                 "  -o ARCHIVE      the archive to write; an existing one is kept unless -O is given\n"
                 "  -O              replace the archive if there is one\n"
                 "  --float32       store the profiles as float32 instead of 16-bit\n"
                 "  --Lmin SECONDS  leave out sub-integrations shorter than this; a tenth of -L, as\n"
                 "                  dspsr does unless -Lmin is given\n"
                 "  --print-plan    print what will run, and exit\n"
                 "  -v              say what is going on\n"
                 "  -h              this help\n",
                 name);
}

//! The command line as it was typed, for the processing history of the archive.
std::string command_line(int argc, char** argv) {
    std::string command;
    for (int i = 0; i < argc; ++i) {
        if (i != 0) {
            command += ' ';
        }
        command += argv[i];
    }
    return command;
}

} // namespace

int main(int argc, char** argv) {
    std::string bins;
    std::string period;
    std::string polyco;
    std::string dispersion;
    std::string reference_epoch;
    std::string subint;
    std::string subint_epoch;
    std::string output;
    std::string minimum;
    bool overwrite = false;
    bool float32 = false;
    bool print_plan = false;
    bool verbose = false;

    // getopt_long_only takes "-Lepoch 58000" and "-cepoch 58000" for the long options they are,
    // and "-L 10" and "-c 0.1" for the short ones.
    const option options[] = {
        {"Lepoch", required_argument, nullptr, 1003}, {"cepoch", required_argument, nullptr, 1004},
        {"float32", no_argument, nullptr, 1000},      {"Lmin", required_argument, nullptr, 1001},
        {"print-plan", no_argument, nullptr, 1002},   {nullptr, 0, nullptr, 0},
    };
    int taken = 0;
    while ((taken = getopt_long_only(argc, argv, "b:c:D:E:L:o:Ohv", options, nullptr)) != -1) {
        switch (taken) {
            case 'b': bins = optarg; break;
            case 'c': period = optarg; break;
            case 'D': dispersion = optarg; break;
            case 'E': polyco = optarg; break;
            case 'L': subint = optarg; break;
            case 'o': output = optarg; break;
            case 'O': overwrite = true; break;
            case 'v': verbose = true; break;
            case 1000: float32 = true; break;
            case 1001: minimum = optarg; break;
            case 1002: print_plan = true; break;
            case 1003: subint_epoch = optarg; break;
            case 1004: reference_epoch = optarg; break;
            case 'h': usage(argv[0]); return 0;
            default: usage(argv[0]); return 2;
        }
    }
    if (bins.empty() || output.empty() || (period.empty() == polyco.empty()) || argc - optind != 1) {
        usage(argv[0]);
        return 2;
    }

    try {
        std::unique_ptr<Source> source = phasotron::io::open_file_source(argv[optind]);

        // A dispersion measure of zero is dspsr's way of saying that nothing is to be dedispersed.
        double dm = 0.0;
        if (!dispersion.empty()) {
            try {
                std::size_t used = 0;
                dm = std::stod(dispersion, &used);
                if (used != dispersion.size()) {
                    throw std::invalid_argument("trailing characters");
                }
            } catch (const std::exception&) {
                throw Error(phasotron::ErrorCode::InvalidArgument,
                            "-D needs a dispersion measure, such as 12.45, got '" + dispersion + "'");
            }
            // Powers cannot be dedispersed coherently: the delays within a channel are gone.
            if (dm != 0.0 && phasotron::is_detected(source->observation().state)) {
                throw Error(phasotron::ErrorCode::InvalidArgument,
                            "-D needs voltages to dedisperse, but the file holds detected samples; the incoherent "
                            "dedispersion of dspsr's -K is not implemented yet");
            }
        }

        Params fold{{"nbin", bins}, {"subint", subint.empty() ? "60" : subint}};
        if (polyco.empty()) {
            fold["period"] = period;
        } else {
            fold["polyco"] = polyco;
        }
        // The start of the data; dspsr spells it the same. Its digits are good to ten picoseconds.
        const std::string start = source->observation().start_time.to_string(17);
        if (reference_epoch == "start") {
            reference_epoch = start;
        }
        if (subint_epoch == "start") {
            subint_epoch = start;
        }
        if (!reference_epoch.empty()) {
            fold["epoch"] = reference_epoch;
        }
        if (!subint_epoch.empty()) {
            fold["subint_epoch"] = subint_epoch;
        }
        Params write{{"file", output}, {"command", command_line(argc, argv)}};
        if (overwrite) {
            write["overwrite"] = "1";
        }
        if (float32) {
            write["float32"] = "1";
        }
        // dspsr drops a sub-integration shorter than a tenth of -L unless told otherwise.
        std::size_t used = 0;
        const double length = std::stod(fold.at("subint"), &used);
        write["Lmin"] = minimum.empty() ? std::to_string(0.1 * length) : minimum;
        Flow flow;
        if (dm != 0.0) {
            flow.add("dedisperse", Params{{"dm", dispersion}});
        }
        flow.add("fold", fold);
        flow.add("write", write);

        NodeRegistry nodes;
        phasotron::register_builtin_nodes(nodes);
        Planner planner;
        phasotron::register_default_converters(planner);
        Plan plan = planner.plan(flow, *source, nodes);
        if (print_plan || verbose) {
            std::printf("%s", plan.describe().c_str());
        }
        if (print_plan) {
            return 0;
        }

        Runtime runtime(plan);
        runtime.run(*source);
    } catch (const Error& error) {
        std::fprintf(stderr, "psrfold: %s\n", error.what());
        return 1;
    }
    return 0;
}
