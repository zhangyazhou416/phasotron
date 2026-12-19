#include "phasotron/pipeline/flow.hpp"

#include <cctype>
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

// ---------------------------------------------------------------------------
// Flow parser
// ---------------------------------------------------------------------------
namespace {

struct Tokenizer {
    std::string text;
    std::size_t pos = 0;

    explicit Tokenizer(std::string t) : text(std::move(t)) {}

    void skip_whitespace() noexcept {
        while (pos < text.size() && std::isspace(static_cast<unsigned char>(text[pos])) != 0) {
            ++pos;
        }
    }

    bool done() const noexcept { return pos >= text.size(); }

    //! The character at the current position, or '\0' at end.
    char peek() const noexcept { return done() ? '\0' : text[pos]; }

    //! Consume and return the next character.
    char advance() noexcept { return done() ? '\0' : text[pos++]; }

    //! Make an error about what was expected at the current position.
    Error syntax(const std::string& expected) const {
        const std::size_t start = pos > 30 ? pos - 30 : 0;
        const std::size_t end = std::min(pos + 20, text.size());
        std::string context = text.substr(start, end - start);
        const std::size_t mark = pos - start;
        context.insert(mark, " -->");
        return Error(ErrorCode::InvalidArgument,
                     "flow syntax error at position " + std::to_string(pos) + ":\n"
                     "  expected " + expected + "\n"
                     "  near: " + context);
    }
};

//! An identifier: [a-zA-Z_][a-zA-Z0-9_-]*
std::string parse_identifier(Tokenizer& tok) {
    tok.skip_whitespace();
    const std::size_t start = tok.pos;
    if (!tok.done() && (std::isalpha(static_cast<unsigned char>(tok.peek())) != 0 || tok.peek() == '_')) {
        tok.advance();
        while (!tok.done() &&
               (std::isalnum(static_cast<unsigned char>(tok.peek())) != 0 || tok.peek() == '_' ||
                tok.peek() == '-')) {
            tok.advance();
        }
    }
    if (tok.pos == start) {
        throw tok.syntax("an identifier");
    }
    return tok.text.substr(start, tok.pos - start);
}

//! A value up to the next comma, semicolon, brace, pipe, paren or EOF.
//! Whitespace at either end is stripped; a value may be quoted with single or double quotes
//! to include spaces and special characters.
std::string parse_value(Tokenizer& tok) {
    tok.skip_whitespace();
    if (tok.done()) {
        return {};
    }
    const char q = tok.peek();
    if (q == '\'' || q == '"') {
        tok.advance(); // opening quote
        const std::size_t start = tok.pos;
        while (!tok.done() && tok.peek() != q) {
            tok.advance();
        }
        std::string value = tok.text.substr(start, tok.pos - start);
        if (!tok.done()) {
            tok.advance(); // closing quote
        }
        return value;
    }
    const std::size_t start = tok.pos;
    while (!tok.done() && tok.peek() != ',' && tok.peek() != ';' && tok.peek() != '{' &&
           tok.peek() != '}' && tok.peek() != '(' && tok.peek() != ')' && tok.peek() != '|') {
        tok.advance();
    }
    // Trim trailing whitespace.
    std::size_t end = tok.pos;
    while (end > start && std::isspace(static_cast<unsigned char>(tok.text[end - 1])) != 0) {
        --end;
    }
    return tok.text.substr(start, end - start);
}

//! A key=value pair.
std::pair<std::string, std::string> parse_pair(Tokenizer& tok) {
    const std::string key = parse_identifier(tok);
    tok.skip_whitespace();
    if (tok.peek() != '=') {
        throw tok.syntax("'=' after parameter name '" + key + "'");
    }
    tok.advance(); // '='
    std::string value = parse_value(tok);
    return {key, std::move(value)};
}

//! Parameters in parentheses: (key=val, key=val, ...)
Params parse_params(Tokenizer& tok) {
    tok.skip_whitespace();
    if (tok.peek() != '(') {
        return {};
    }
    tok.advance(); // '('
    Params params;
    while (true) {
        tok.skip_whitespace();
        if (tok.done()) {
            throw tok.syntax("')'");
        }
        if (tok.peek() == ')') {
            tok.advance();
            break;
        }
        auto [key, value] = parse_pair(tok);
        params[std::move(key)] = std::move(value);
        tok.skip_whitespace();
        if (tok.peek() == ',') {
            tok.advance();
        }
    }
    return params;
}

// Forward declaration.
Flow parse_chain(Tokenizer& tok);

//! A single element: kind(params) or { chain ; chain ... }
void parse_element(Tokenizer& tok, Flow& flow) {
    tok.skip_whitespace();
    if (tok.peek() == '{') {
        tok.advance(); // '{'
        std::vector<Flow> branches;
        branches.push_back(parse_chain(tok));
        while (true) {
            tok.skip_whitespace();
            if (tok.done()) {
                throw tok.syntax("';' or '}'");
            }
            if (tok.peek() == '}') {
                tok.advance();
                break;
            }
            if (tok.peek() == ';') {
                tok.advance();
                branches.push_back(parse_chain(tok));
                continue;
            }
            throw tok.syntax("';' or '}' in fan-out");
        }
        // Wire the branches: they share the same upstream (the last node before the brace).
        // Each branch's head is wired to the last node of the main flow.
        const std::string upstream = flow.nodes().empty() ? std::string() : flow.nodes().back().id;
        for (auto& branch : branches) {
            for (std::size_t i = 0; i < branch.nodes().size(); ++i) {
                const auto& spec = branch.nodes()[i];
                std::string in = spec.input;
                if (i == 0 && spec.input.empty()) {
                    in = upstream;
                }
                // Relabel: the branch's own ids become ids in the main flow.
                flow.add(spec.kind, spec.params, in);
            }
        }
        return;
    }
    const std::string kind = parse_identifier(tok);
    Params params = parse_params(tok);
    flow.add(kind, std::move(params));
}

//! A chain of elements separated by "|".
Flow parse_chain(Tokenizer& tok) {
    Flow flow;
    parse_element(tok, flow);
    while (true) {
        tok.skip_whitespace();
        if (tok.done() || tok.peek() != '|') {
            break;
        }
        tok.advance(); // '|'
        parse_element(tok, flow);
    }
    return flow;
}

} // namespace

Flow parse_flow(std::string text) {
    Tokenizer tok(std::move(text));
    tok.skip_whitespace();
    if (tok.done()) {
        throw Error(ErrorCode::InvalidArgument, "flow syntax error: empty flow");
    }
    Flow flow = parse_chain(tok);
    tok.skip_whitespace();
    if (!tok.done()) {
        throw Error(ErrorCode::InvalidArgument,
                    "flow syntax error at position " + std::to_string(tok.pos) +
                    ": unexpected '" + std::string(1, tok.peek()) + "' after the flow");
    }
    return flow;
}

} // namespace phasotron