#pragma once

#include "phasotron/core/buffer.hpp"
#include "phasotron/io/source.hpp"
#include "phasotron/pipeline/flow.hpp"

#include <functional>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace phasotron {

//! A flow compiled against a concrete source: node instances, window geometry and buffers.
class Plan {
public:
    struct Stage {
        std::string id;
        std::string kind;
        bool auto_inserted = false;         // Added by the planner rather than written by the user.
        bool reduce = false;                // A ReduceNode: it accumulates instead of producing a window.
        bool sink = false;                  // A SinkNode: it takes the results of a reduce node, one at a time.
        SignalType in_type;
        SignalType out_type;
        Contract contract;
        Observation out_observation;      // Metadata of the output signal.
        Rational in_rate{1, 1};             // Input samples per source sample.
        Rational out_rate{1, 1};
        double delay = 0.0;                 // Seconds by which the output lags the source.
        int upstream = -1;                  // Index of the upstream stage; -1 for the head.
        std::uint64_t window_capacity = 0;  // Input samples per full job, history included.
        std::uint64_t span_capacity = 0;    // Output samples per full job.
        std::unique_ptr<Node> node;

        Buffer in_data;
        Buffer in_weights;
        Buffer out_data;
        Buffer out_weights;

        // Runtime bookkeeping.
        std::uint64_t consumed = 0;         // Valid input samples taken so far.
        std::uint64_t produced = 0;         // Output samples produced so far.
        std::uint64_t buffered = 0;         // Samples currently held in the input window.
    };

    const std::vector<Stage>& stages() const noexcept { return stages_; }
    std::vector<Stage>& stages() noexcept { return stages_; }

    //! Source samples per job. Every job starts at a multiple of this.
    std::uint64_t job_span() const noexcept { return job_span_; }

    //! How far before its start a job window reaches, in source samples.
    std::uint64_t lookback() const noexcept { return lookback_; }

    //! Human-readable summary: the flow, the geometry and one line per stage.
    std::string describe() const;

private:
    friend class Planner;

    std::vector<Stage> stages_;
    std::string flow_;
    std::uint64_t job_span_ = 0;
    std::uint64_t lookback_ = 0;
};

//! Turns a Flow into a Plan: checks types, makes one node of two where a fusion says how,
//! inserts converters and derives the window geometry.
class Planner {
public:
    struct Options {
        std::uint64_t job_span = 0;            // 0 = automatic; otherwise a request that is rounded up as needed.
        std::uint64_t min_job_span = 1 << 16;  // Floor for the automatic choice, in source samples.
        bool auto_insert = true;               // Insert a converter wherever one is registered.
        bool fuse = true;                      // Make one node of two wherever a fusion is registered.
    };

    //! Changes the parameters of a node so that it does the work of the one feeding it too, and
    //! returns false when it cannot.
    using Fusion = std::function<bool(Params& downstream, const Params& upstream)>;

    Options& options() noexcept { return options_; }

    //! Register the node kind that turns `from` into `to`, e.g. Raw -> Baseband: "unpack".
    void add_converter(Domain from, Domain to, std::string kind, Params params = {});

    //! Register that a node of kind `downstream` that is fed by nothing but a node of kind
    //! `upstream` may take over the work of the two, and sit in its place. A fusion has to keep
    //! what the flow computes: it is a way of doing the same with fewer nodes, not of choosing
    //! another operation. None applies where something else reads the upstream node as well, so
    //! that its output is still made.
    void add_fusion(std::string downstream, std::string upstream, Fusion fusion);

    //! Throws Error with the offending node and its path when the flow does not type-check.
    Plan plan(const Flow& flow, const Source& source, const NodeRegistry& registry) const;

private:
    //! The flow with every fusion that can be made made.
    Flow fused(const Flow& flow) const;

    Options options_;
    std::map<std::pair<Domain, Domain>, std::pair<std::string, Params>> converters_;
    std::map<std::pair<std::string, std::string>, Fusion> fusions_;
};

} // namespace phasotron
