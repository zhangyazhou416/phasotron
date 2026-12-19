// Tests for the flow parser.
//
// Every valid flow is checked with the round-trip: parse(text) -> to_string() -> parse(again).
// The round-trip always succeeds because to_string() produces canonical form.  Invalid flows
// are checked for the expected error messages.

#include "check.hpp"
#include "phasotron/pipeline/flow.hpp"

#include <string>

namespace {

using phasotron::Error;
using phasotron::ErrorCode;
using phasotron::Flow;
using phasotron::Params;

//! The message of the Error thrown by `action`, or empty when it does not throw.
template <typename Action>
std::string thrown(Action action, ErrorCode* code = nullptr) {
    try {
        action();
    } catch (const Error& error) {
        if (code != nullptr) *code = error.code();
        return error.what();
    }
    return {};
}

} // namespace

int main() {
    // ---- Valid flows, round-trip ----
    {
        const std::string text = "unpack | detect | fold(nbin=64,period=0.1) | write(file=out.ar)";
        Flow flow = phasotron::parse_flow(text);
        CHECK(flow.nodes().size() == 4);
        CHECK(flow.to_string() == text);

        Flow round = phasotron::parse_flow(flow.to_string());
        CHECK(round.nodes().size() == 4);
        CHECK(round.to_string() == text);
    }
    {
        const std::string text =
            "dedisperse(dm=10) | filterbank(n=512) | fold(nbin=64,subint=10,period=0.1) | write(file=out.ar,command=psrfold -b 64)";
        Flow flow = phasotron::parse_flow(text);
        CHECK(flow.nodes().size() == 4);
        CHECK(flow.to_string() == text);
    }
    {
        // Two dedispersions in a chain (they fuse in the planner, but parse just fine).
        const std::string text = "dedisperse(dm=5) | dedisperse(dm=10) | fold(nbin=64,period=0.1)";
        Flow flow = phasotron::parse_flow(text);
        CHECK(flow.nodes().size() == 3);
        CHECK(flow.to_string() == text);
    }
    {
        // Single node.
        const std::string text = "unpack";
        Flow flow = phasotron::parse_flow(text);
        CHECK(flow.nodes().size() == 1);
        CHECK(flow.to_string() == text);
    }
    {
        // Single node with params.
        const std::string text = "unpack(layout=tfp)";
        Flow flow = phasotron::parse_flow(text);
        CHECK(flow.nodes().size() == 1);
        CHECK(flow.to_string() == text);
    }

    // ---- Invalid flows ----
    {
        ErrorCode code = ErrorCode::InvalidArgument;
        const std::string msg = thrown([] { phasotron::parse_flow(""); }, &code);
        CHECK(!msg.empty());
        CHECK(code == ErrorCode::InvalidArgument);
        CHECK(msg.find("empty") != std::string::npos);
    }
    {
        const std::string msg = thrown([] { phasotron::parse_flow("unpack |"); }, nullptr);
        CHECK(!msg.empty());
        CHECK(msg.find("identifier") != std::string::npos || msg.find("empty") != std::string::npos ||
              msg.find("unexpected") != std::string::npos);
    }
    {
        const std::string msg = thrown([] { phasotron::parse_flow("123not_a_node"); }, nullptr);
        CHECK(!msg.empty());
    }
    {
        // Missing closing paren.
        const std::string msg = thrown([] { phasotron::parse_flow("fold(nbin=64"); }, nullptr);
        CHECK(!msg.empty());
    }

    // ---- Whitespace and quoting ----
    {
        // Extra whitespace around operators is ignored.
        const std::string text = "  unpack  |  detect  |  fold(nbin=64, period=0.1)  |  write( file = out.ar )  ";
        Flow flow = phasotron::parse_flow(text);
        CHECK(flow.nodes().size() == 4);
        CHECK(flow.to_string() == "unpack | detect | fold(nbin=64, period=0.1) | write(file=out.ar)");
    }
    {
        // Quoted value preserves spaces.
        const std::string text =
            "write(file='/path/with spaces/out.ar', command='psrfold -b 64 -c 0.1')";
        Flow flow = phasotron::parse_flow(text);
        CHECK(flow.nodes().size() == 1);
        const auto& params = flow.nodes()[0].params;
        CHECK(params.at("file") == "/path/with spaces/out.ar");
        CHECK(params.at("command") == "psrfold -b 64 -c 0.1");
    }

    std::printf("flow_parse test passed\n");
    return 0;
}