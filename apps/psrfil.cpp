// psrfil: produce a SIGPROC filterbank file from any supported input, the way dspsr's digifil does.
//
//   psrfil -b NBITS [-o FILE] [options] INPUT
//
#include "phasotron/core/log.hpp"
#include "phasotron/io/file_source.hpp"
#include "phasotron/ops/registry.hpp"
#include "phasotron/pipeline/defaults.hpp"
#include "phasotron/pipeline/flow.hpp"
#include "phasotron/pipeline/plan.hpp"
#include "phasotron/pipeline/runtime.hpp"

#include <CLI/CLI.hpp>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>

namespace {

using phasotron::Error;
using phasotron::ErrorCode;
using phasotron::Flow;
using phasotron::NodeRegistry;
using phasotron::Params;
using phasotron::Plan;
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

std::string default_output(const std::string& input) {
    auto dot = input.rfind('.');
    auto slash = input.rfind('/');
    std::string base = (slash == std::string::npos) ? input : input.substr(slash + 1);
    if (dot != std::string::npos && dot > (slash == std::string::npos ? 0 : slash))
        base = base.substr(0, dot - (slash == std::string::npos ? 0 : slash + 1));
    return base.empty() ? "output.fil" : base + ".fil";
}

} // namespace

int main(int argc, char** argv) {
    CLI::App app{"Write search-mode or baseband data to a SIGPROC filterbank file."};

    std::string input_path;
    app.add_option("FILE", input_path, "Input file")->required();

    int nbits{8};
    app.add_option("-b,--nbits", nbits, "Output bits per sample (8, 16, 32)")->check(CLI::Range(1, 32));

    std::string output;
    app.add_option("-o,--output", output, "Output file; default <input>.fil");

    std::string filterbank;
    app.add_option("-F", filterbank, "Split into N channels (:D inside, :B before)")
        ->group("Processing");

    std::string dispersion;
    app.add_option("-D", dispersion, "Dispersion measure (pc/cm^3)")
        ->group("Processing");

    int tscrunch{0}, fscrunch{0};
    app.add_option("-t", tscrunch, "Time scrunch factor")->group("Processing");
    app.add_option("-f", fscrunch, "Frequency scrunch factor")->group("Processing");

    std::string detect_mode;
    app.add_option("-d", detect_mode, "Detection mode")->group("Processing");

    bool float32{false};
    app.add_flag("--float32", float32, "Write 32-bit float samples (set -b 32)");

    std::string flow_text;
    app.add_option("--flow", flow_text, "Declare flow explicitly");

    bool print_plan{false};
    app.add_flag("--print-plan", print_plan, "Print plan and exit");

    bool verbose{false};
    app.add_flag("-v", verbose, "Verbose");

    app.set_version_flag("--version", std::string("Phasotron ") + PHASOTRON_VERSION_STR);

    CLI11_PARSE(app, argc, argv);

    if (float32 && nbits == 8) nbits = 32;

    if (output.empty()) output = default_output(input_path);

    try {
        std::unique_ptr<Source> source = phasotron::io::open_file_source(input_path);
        const auto& obs = source->observation();

        Flow flow;
        if (!flow_text.empty()) {
            flow = phasotron::parse_flow(flow_text);
        } else {
            double dm = 0.0;
            if (!dispersion.empty()) {
                std::size_t used = 0;
                dm = std::stod(dispersion, &used);
                if (dm != 0.0 && phasotron::is_detected(obs.state))
                    throw Error(ErrorCode::InvalidArgument, "-D needs voltages, got detected samples");
            }
            if (!filterbank.empty()) {
                const auto colon = filterbank.find(':');
                std::string ch = filterbank.substr(0, colon);
                std::string where = colon == std::string::npos ? "" : filterbank.substr(colon + 1);
                if (phasotron::is_detected(obs.state))
                    throw Error(ErrorCode::InvalidArgument, "-F needs voltages, got detected samples");
                bool inside = where == "D" || where == "d";
                bool first = where == "B" || where == "b";
                if (dm != 0.0 && first) flow.add("dedisperse", Params{{"dm", dispersion}});
                Params fb{{"n", ch}};
                if (dm != 0.0 && inside) fb["dm"] = dispersion;
                flow.add("filterbank", std::move(fb));
                if (dm != 0.0 && !first && !inside) flow.add("dedisperse", Params{{"dm", dispersion}});
            } else if (dm != 0.0) {
                flow.add("dedisperse", Params{{"dm", dispersion}});
            }
            if (tscrunch > 0 || fscrunch > 0) {
                throw Error(ErrorCode::NotImplemented, "scrunching is not implemented yet");
            }
            flow.add("write_sigproc", Params{{"file", output}, {"nbits", std::to_string(nbits)},
                                              {"command", command_line(argc, argv)}});
        }

        NodeRegistry nodes;
        phasotron::register_builtin_nodes(nodes);
        Planner planner;
        phasotron::register_default_converters(planner);
        phasotron::register_default_fusions(planner);
        Plan plan = planner.plan(flow, *source, nodes);
        if (print_plan || verbose) std::printf("%s", plan.describe().c_str());
        if (print_plan) return 0;

        if (verbose) phasotron::log::set_level(phasotron::log::Level::Info);

        Runtime runtime(plan);
        runtime.run(*source);
    } catch (const Error& error) {
        std::fprintf(stderr, "psrfil: %s\n", error.what());
        return 1;
    }
    return 0;
}