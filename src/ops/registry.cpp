#include "phasotron/ops/registry.hpp"

#include "phasotron/ops/detect.hpp"
#include "phasotron/ops/unpack.hpp"

namespace phasotron {

void register_builtin_nodes(NodeRegistry& registry) {
    registry.add("unpack", [](const Params& params, const std::string& id) {
        const std::string layout = choice(params, "layout", {"auto", "fpt", "tfp"}, "auto", id);
        const LayoutChoice choice_of = layout == "tfp"   ? LayoutChoice::Tfp
                                       : layout == "fpt" ? LayoutChoice::Fpt
                                                         : LayoutChoice::Auto;
        return std::unique_ptr<Node>(new Unpack(choice_of, flag(params, "scloffs", id), id));
    });
    registry.add("detect", [](const Params& params, const std::string& id) {
        const std::string mode = choice(params, "mode",
                                        {"intensity", "ppqq", "pp", "qq", "power", "coherence", "stokes"},
                                        "stokes", id);
        return std::unique_ptr<Node>(new Detect(detect_mode(mode), id));
    });
}

} // namespace phasotron
