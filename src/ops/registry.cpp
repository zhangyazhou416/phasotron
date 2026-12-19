#include "phasotron/ops/registry.hpp"

#include "phasotron/ops/convolve.hpp"
#include "phasotron/ops/detect.hpp"
#include "phasotron/ops/filterbank.hpp"
#include "phasotron/ops/fold.hpp"
#include "phasotron/ops/response.hpp"
#include "phasotron/ops/sample_delay.hpp"
#include "phasotron/ops/unpack.hpp"
#include "phasotron/ops/write.hpp"
#include "phasotron/ops/write_sigproc.hpp"
#include "phasotron/predict/polyco.hpp"
#include "phasotron/predict/t2predictor.hpp"

#include <cmath>
#include <limits>
#include <memory>
#include <utility>
#include <vector>

namespace phasotron {

namespace {

//! The phase model a fold is given: a constant period (period, in seconds) or a polyco file.
//! `epoch` is the time of phase zero for a period (dspsr -cepoch) and `phase` the pulse phase at
//! which bin zero starts (dspsr -p).
PhaseModel fold_model(const Params& params, const std::string& id) {
    const bool polyco = params.count("polyco") != 0;
    const bool period = params.count("period") != 0;
    if (polyco == period) {
        throw Error(ErrorCode::InvalidArgument,
                    id + ": fold with a period (period, in seconds) or a polyco file (polyco), exactly one of them");
    }
    const double phase =
        params.count("phase") != 0 ? require_double(params, "phase", id) : 0.0;
    if (polyco) {
        const std::string& path = params.at("polyco");
        // Try Polyco first; if the file does not parse as one, try T2PREDICT.
        try {
            return PhaseModel::from_predictor(
                std::make_shared<const Polyco>(Polyco::load(path)), phase);
        } catch (const Error&) {
            return PhaseModel::from_predictor(
                std::make_shared<const T2Predictor>(T2Predictor::load(path)), phase);
        }
    }
    const Mjd epoch = params.count("epoch") != 0 ? require_mjd(params, "epoch", id) : Mjd();
    return PhaseModel::fixed_period(require_double(params, "period", id), epoch, phase);
}

} // namespace

void register_builtin_nodes(NodeRegistry& registry) {
    registry.add("unpack", [](const Params& params, const std::string& id) {
        const std::string layout = choice(params, "layout", {"auto", "fpt", "tfp"}, "auto", id);
        const LayoutChoice choice_of = layout == "tfp"   ? LayoutChoice::Tfp
                                       : layout == "fpt" ? LayoutChoice::Fpt
                                                         : LayoutChoice::Auto;
        return std::unique_ptr<Node>(new Unpack(choice_of, flag(params, "scloffs", id), id));
    });
    // dspsr's default, and its -d 4: the coherency products PP, QQ, Re(PQ) and Im(PQ).
    registry.add("detect", [](const Params& params, const std::string& id) {
        const std::string mode = choice(params, "mode",
                                        {"intensity", "ppqq", "pp", "qq", "power", "coherence", "stokes"},
                                        "coherence", id);
        return std::unique_ptr<Node>(new Detect(detect_mode(mode), id));
    });
    // Coherent dedispersion: the convolution with the dedispersion response.
    registry.add("dedisperse", [](const Params& params, const std::string& id) {
        const double dm = require_double(params, "dm", id);
        if (dm == 0.0) {
            throw Error(ErrorCode::InvalidArgument, id + ": dm=0 would leave the signal as it is; leave the node out");
        }
        const std::uint64_t nfft = params.count("nfft") != 0 ? require_uint(params, "nfft", id) : 0;
        return std::unique_ptr<Node>(new Convolve({std::make_shared<const Dedispersion>(dm)}, nfft, id));
    });
    // The filterbank of dspsr -F: each channel split into channels of its own. With dm, the
    // dedispersion is made inside the FFT of the filterbank, as dspsr's -F N:D makes it; nfft says
    // how many bins go to a channel then.
    registry.add("sample_delay", [](const Params& params, const std::string& id) {
        return std::unique_ptr<Node>(new SampleDelay(require_double(params, "dm", id), id));
    });
    registry.add("filterbank", [](const Params& params, const std::string& id) {
        const std::uint64_t nchan = require_uint(params, "n", id);
        if (nchan > static_cast<std::uint64_t>(std::numeric_limits<int>::max())) {
            throw Error(ErrorCode::InvalidArgument,
                        id + ": n=" + std::to_string(nchan) + " is more channels than there can be");
        }
        std::vector<std::shared_ptr<const Response>> responses;
        if (params.count("dm") != 0) {
            const double dm = require_double(params, "dm", id);
            if (dm == 0.0) {
                throw Error(ErrorCode::InvalidArgument,
                            id + ": dm=0 would leave the signal as it is; leave the parameter out");
            }
            responses.push_back(std::make_shared<const Dedispersion>(dm));
        }
        return std::unique_ptr<Node>(new Filterbank(
            static_cast<int>(nchan), std::move(responses), option(params, "taper", "none"),
            params.count("nfft") != 0 ? require_uint(params, "nfft", id) : 0, id));
    });
    registry.add("fold", [](const Params& params, const std::string& id) {
        Fold::Schedule schedule;
        if (params.count("subint") != 0) {
            schedule.seconds = require_double(params, "subint", id);
        }
        if (params.count("turns") != 0) {
            schedule.turns = require_uint(params, "turns", id);
        }
        if (params.count("subint_epoch") != 0) {
            schedule.epoch = require_mjd(params, "subint_epoch", id);
        }
        return std::unique_ptr<Node>(new Fold(fold_model(params, id), static_cast<int>(require_uint(params, "nbin", id)),
                                              schedule, id));
    });
    registry.add("write", [](const Params& params, const std::string& id) {
        WriteArchive::Options options;
        options.path = option(params, "file", "");
        options.command = option(params, "command", "");
        options.float32 = flag(params, "float32", id);
        options.overwrite = flag(params, "overwrite", id);
        if (params.count("Lmin") != 0) {
            options.minimum_seconds = require_double(params, "Lmin", id);
        }
        return std::unique_ptr<Node>(new WriteArchive(std::move(options), id));
    });
    registry.add("write_sigproc", [](const Params& params, const std::string& id) {
        const int nbits = params.count("nbits") != 0 ? static_cast<int>(require_uint(params, "nbits", id)) : 8;
        return std::unique_ptr<Node>(new WriteSigProc(
            option(params, "file", ""), nbits, option(params, "command", ""), id));
    });
}

} // namespace phasotron
