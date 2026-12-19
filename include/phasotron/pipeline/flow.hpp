#pragma once

#include "phasotron/ops/node.hpp"

#include <map>
#include <string>
#include <vector>

namespace phasotron {

//! A declarative processing flow: nodes and their wiring, as data.
//!
//! Each node names one upstream node, so a flow is a tree with a single head. `--flow` parses
//! into this and to_string() prints it back in the same syntax.
class Flow {
public:
    struct NodeSpec {
        std::string id;      // Unique within the flow, e.g. "boxcar#1".
        std::string kind;
        Params params;
        std::string input;   // Upstream node identifier; empty for the head.
    };

    //! Append a node. An empty `input` means "whatever was added just before".
    const NodeSpec& add(const std::string& kind, Params params = {}, const std::string& input = {});

    //! Position of the node called `id`. Throws Error(InvalidArgument) when there is none.
    std::size_t index(const std::string& id) const;

    const std::vector<NodeSpec>& nodes() const noexcept { return nodes_; }

    //! Positions of the nodes that consume node `node`, in insertion order.
    std::vector<std::size_t> consumers(std::size_t node) const;

    //! Canonical single-line form. A chain is joined with " | ", a fan-out is written as "{ a ; b }".
    std::string to_string() const;

private:
    std::vector<NodeSpec> nodes_;
    std::map<std::string, std::size_t> index_;
    std::map<std::string, std::uint64_t> counts_;
};

//! "key=value" entries joined with ", ".
std::string to_string(const Params& params);

//! Parse a flow from its canonical text form.  The syntax is the one to_string()
//! produces: a chain of nodes joined by " | ", each optionally with "(key=val,...)"
//! parameters, and braces "{ a ; b }" for fan-out.  Whitespace around keywords,
//! operators and parentheses is ignored; values are not trimmed so that file paths
//! with spaces work when quoted.
//!
//! Throws Error(InvalidArgument) naming the offending position for any syntax error.
Flow parse_flow(std::string text);

} // namespace phasotron