#pragma once

#include "phasotron/core/error.hpp"
#include "phasotron/core/signal.hpp"

#include <cstdint>
#include <functional>
#include <initializer_list>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace phasotron {

//! How a stream node derives output weights from input weights.
enum class WeightRule : std::uint8_t {
    PassThrough,  // Same as the input weights of the valid region (ratio 1, no lookback).
    Dilate,       // Valid only where every input sample the output depends on is valid.
    Recompute,    // The node fills in the output weights itself.
    Drop,         // The output carries no weights.
};

//! Everything the planner needs to know about a node, derived from its input type alone.
struct Contract {
    SignalType out;
    std::uint64_t lookback = 0;    // Earlier input samples needed to produce one output sample.
    Rational ratio{1, 1};          // Output samples per input sample.
    std::uint64_t alignment = 1;   // Job boundaries land on multiples of this, in input samples.
    std::uint64_t min_window = 1;  // Input samples below which a call is not worthwhile.
    double delay = 0.0;            // The output lags the input by this many seconds.
    Space space = Space::Host;
    WeightRule weights = WeightRule::PassThrough;
};

//! Thrown by contract() when a node cannot accept an input type. The planner may insert a converter.
class TypeMismatch : public Error {
public:
    TypeMismatch(Domain expected, const SignalType& got, const std::string& node)
        : Error(ErrorCode::InvalidState,
                node + ": needs " + to_string(expected) + " input, got " + to_string(got)),
          expected_(expected),
          got_(got) {}

    Domain expected() const noexcept { return expected_; }
    const SignalType& got() const noexcept { return got_; }

private:
    Domain expected_;
    SignalType got_;
};

//! Parameters as written on the command line.
using Params = std::map<std::string, std::string>;

//! A node: a pure function of its input window, declared up front by contract().
//!
//! The output window depends only on the input window's contents and its absolute position.
//! Nodes read no global state and do not depend on how many times or in which order they ran
//! (reset() excepted), which is what makes any window schedule safe to run in parallel.
class Node {
public:
    virtual ~Node() = default;

    //! Planning-time query. Must not touch data; throws TypeMismatch when the input type does not
    //! fit. `meta` describes the input; a node that changes metadata rewrites it to describe its
    //! output, and everything else is left as it is.
    virtual Contract contract(const SignalType& in, Observation& meta) const = 0;

    //! Run-time step. `in` holds `lookback` samples of history ahead of its valid region;
    //! the node writes exactly the valid region of `out` and leaves its history alone.
    virtual void process(const Signal& in, Signal& out) = 0;

    //! How many outputs a window of `inputs` samples yields. By default they are the ones that
    //! line up with the inputs: output j with input j * q / p, so that a window holds as many as
    //! if the stream went on. A node whose outputs come in blocks, each made from inputs that
    //! reach up to the end of its block, may round the number up to a whole block.
    virtual std::uint64_t outputs_of(const Contract& contract, std::uint64_t inputs) const {
        return inputs == 0 ? 0 : (inputs - 1) * contract.ratio.p / contract.ratio.q + 1;
    }

    //! Called after a gap or seek: forget anything carried over from earlier windows.
    virtual void reset() {}

    //! Called once after the last job, e.g. to emit a partial result.
    virtual void finish() {}
};

//! A node that accumulates many windows into results instead of producing a window.
//!
//! The runtime always feeds it in stream order, in one thread. Each completed result is handed
//! to the nodes downstream as a Folded signal, one sub-integration at a time; a node that keeps
//! its results itself does not have to emit any.
class ReduceNode : public Node {
public:
    //! Where a result goes. The signal is valid only during the call.
    using Emitter = std::function<void(const Signal&)>;

    void process(const Signal& in, Signal& /*out*/) final {
        accumulate(in);
    }

    virtual void accumulate(const Signal& in) = 0;

    //! Whether anything receives the results as they complete.
    bool emitting() const noexcept { return static_cast<bool>(emitter_); }

    //! Set where the results go. The runtime does this for the sink nodes downstream.
    void send_to(Emitter emitter) {
        emitter_ = std::move(emitter);
    }

protected:
    //! Hand a completed result to whatever receives results.
    void emit(const Signal& result) {
        if (emitter_) {
            emitter_(result);
        }
    }

private:
    Emitter emitter_;
};

//! A node that receives the results of a ReduceNode one at a time, in stream order, and produces
//! nothing: the end of a flow, such as writing sub-integrations to a file.
class SinkNode : public Node {
public:
    void process(const Signal& in, Signal& /*out*/) final {
        take(in);
    }

    virtual void take(const Signal& result) = 0;
};

//! Stream nodes accept float32 time series only; raw data has to be unpacked first.
inline void require_float(const SignalType& in, const std::string& node) {
    if (in.dtype != DType::Float32) {
        throw Error(ErrorCode::NotImplemented,
                    node + ": input of type " + to_string(in) + " is not supported yet");
    }
}

//! Integer parameter lookup that names the node and the offending value.
inline std::uint64_t require_uint(const Params& params, const std::string& key, const std::string& node) {
    const auto entry = params.find(key);
    if (entry == params.end()) {
        throw Error(ErrorCode::InvalidArgument, node + ": missing parameter " + key);
    }
    try {
        std::size_t used = 0;
        const unsigned long long value = std::stoull(entry->second, &used);
        if (used != entry->second.size()) {
            throw std::invalid_argument("trailing characters");
        }
        return static_cast<std::uint64_t>(value);
    } catch (const std::exception&) {
        throw Error(ErrorCode::InvalidArgument, node + ": parameter " + key +
                                                    " must be a non-negative integer, got '" +
                                                    entry->second + "'");
    }
}

//! Floating-point parameter lookup that names the node and the offending value.
inline double require_double(const Params& params, const std::string& key, const std::string& node) {
    const auto entry = params.find(key);
    if (entry == params.end()) {
        throw Error(ErrorCode::InvalidArgument, node + ": missing parameter " + key);
    }
    try {
        std::size_t used = 0;
        const double value = std::stod(entry->second, &used);
        if (used != entry->second.size()) {
            throw std::invalid_argument("trailing characters");
        }
        return value;
    } catch (const std::exception&) {
        throw Error(ErrorCode::InvalidArgument, node + ": parameter " + key + " must be a number, got '" +
                                                    entry->second + "'");
    }
}

//! Epoch parameter lookup, read as it is written; names the node and the offending value.
inline Mjd require_mjd(const Params& params, const std::string& key, const std::string& node) {
    const auto entry = params.find(key);
    if (entry == params.end()) {
        throw Error(ErrorCode::InvalidArgument, node + ": missing parameter " + key);
    }
    try {
        return Mjd::parse(entry->second);
    } catch (const Error&) {
        throw Error(ErrorCode::InvalidArgument, node + ": parameter " + key +
                                                    " must be a Modified Julian Date, such as 58000.125, got '" +
                                                    entry->second + "'");
    }
}

//! The value of an optional parameter, or `fallback` when it is absent.
inline std::string option(const Params& params, const std::string& key, const std::string& fallback) {
    const auto entry = params.find(key);
    return entry == params.end() ? fallback : entry->second;
}

//! The value of an optional parameter that has to be one of `values`; `fallback` when it is absent.
inline std::string choice(const Params& params, const std::string& key, std::initializer_list<const char*> values,
                          const std::string& fallback, const std::string& node) {
    const std::string value = option(params, key, fallback);
    std::string list;
    for (const char* candidate : values) {
        if (value == candidate) {
            return value;
        }
        list += list.empty() ? "" : ", ";
        list += candidate;
    }
    throw Error(ErrorCode::InvalidArgument,
                node + ": parameter " + key + " must be one of " + list + ", got '" + value + "'");
}

//! An optional switch, written as key=1; off when it is absent or 0.
inline bool flag(const Params& params, const std::string& key, const std::string& node) {
    return choice(params, key, {"0", "1"}, "0", node) == "1";
}

//! node kind -> factory. The one place that knows which node names exist.
class NodeRegistry {
public:
    using Factory = std::function<std::unique_ptr<Node>(const Params& params, const std::string& id)>;

    void add(const std::string& kind, Factory factory) {
        factories_[kind] = std::move(factory);
    }

    std::unique_ptr<Node> create(const std::string& kind, const Params& params,
                                 const std::string& id) const {
        const auto entry = factories_.find(kind);
        if (entry == factories_.end()) {
            throw Error(ErrorCode::InvalidArgument,
                        "unknown node kind '" + kind + "' (available: " + join(kinds()) + ")");
        }
        return entry->second(params, id);
    }

    std::vector<std::string> kinds() const {
        std::vector<std::string> names;
        for (const auto& entry : factories_) {
            names.push_back(entry.first);
        }
        return names;
    }

private:
    static std::string join(const std::vector<std::string>& items) {
        std::string text;
        for (const auto& item : items) {
            text += text.empty() ? "" : ", ";
            text += item;
        }
        return text;
    }

    std::map<std::string, Factory> factories_;
};

} // namespace phasotron
