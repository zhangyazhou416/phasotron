#include "phasotron/pipeline/flow.hpp"

#include <functional>
#include <utility>

namespace phasotron {

std::string to_string(const Params& params) {
    std::string text;
    for (const auto& entry : params) {
        text += text.empty() ? "" : ", ";
        text += entry.first + "=" + entry.second;
    }
    return text;
}

const Flow::NodeSpec& Flow::add(const std::string& kind, Params params, const std::string& input) {
    std::string upstream = input;
    if (upstream.empty() && !nodes_.empty()) {
        upstream = nodes_.back().id;
    }
    if (!upstream.empty()) {
        static_cast<void>(index(upstream));
    }

    NodeSpec spec;
    spec.kind = kind;
    spec.params = std::move(params);
    spec.input = upstream;
    spec.id = kind + "#" + std::to_string(++counts_[kind]);
    nodes_.push_back(std::move(spec));
    index_[nodes_.back().id] = nodes_.size() - 1;
    return nodes_.back();
}

std::size_t Flow::index(const std::string& id) const {
    const auto entry = index_.find(id);
    if (entry == index_.end()) {
        throw Error(ErrorCode::InvalidArgument, "flow has no node '" + id + "'");
    }
    return entry->second;
}

std::vector<std::size_t> Flow::consumers(std::size_t node) const {
    std::vector<std::size_t> found;
    for (std::size_t i = node + 1; i < nodes_.size(); ++i) {
        if (nodes_[i].input == nodes_[node].id) {
            found.push_back(i);
        }
    }
    return found;
}

std::string Flow::to_string() const {
    if (nodes_.empty()) {
        return "(empty flow)";
    }
    const std::function<std::string(std::size_t)> expr = [&](std::size_t node) -> std::string {
        const NodeSpec& spec = nodes_[node];
        std::string text = spec.kind;
        if (!spec.params.empty()) {
            text += "(" + phasotron::to_string(spec.params) + ")";
        }
        const std::vector<std::size_t> next = consumers(node);
        if (next.size() == 1) {
            return text + " | " + expr(next[0]);
        }
        if (next.size() > 1) {
            text += " | { ";
            for (std::size_t i = 0; i < next.size(); ++i) {
                text += i == 0 ? "" : " ; ";
                text += expr(next[i]);
            }
            return text + " }";
        }
        return text;
    };
    return expr(0);
}

} // namespace phasotron
