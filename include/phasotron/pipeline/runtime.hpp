#pragma once

#include "phasotron/pipeline/plan.hpp"

#include <cstdint>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

namespace phasotron {

//! Executes a plan.
//!
//! This first version is single-threaded. The job pool comes next and relies on exactly the
//! window discipline established here: a job sees only its own window, and reduce nodes are
//! always fed in stream order.
class Runtime {
public:
    explicit Runtime(Plan& plan) noexcept : plan_(plan) {}

    //! Pull jobs from `source` in order, feed each through the plan, then finish every node.
    void run(Source& source);

    //! Process only samples [sample_begin, sample_end).  The source must be seekable.
    void run(Source& source, std::uint64_t sample_begin, std::uint64_t sample_end);

private:
    void connect_results();
    void run_job(const Signal& head);

    Plan& plan_;
};

//! Runs a plan in parallel across CPU cores.
//!
//! Each worker gets its own Source and compiles its own Plan from the same Flow,
//! then processes a disjoint range of source samples with its own Runtime.  The
//! Flow, NodeRegistry and source_path are shared; the Planner is one-per-worker
//! so that buffer allocations are independent.
class ParallelRuntime {
public:
    struct Options {
        unsigned threads = 1;                  // 0 → std::thread::hardware_concurrency()
        bool verbose = false;
    };

    ParallelRuntime(const Flow& flow, const NodeRegistry& registry, Options options);

    //! Run `options.threads` workers over disjoint sample ranges of `source_path`.
    void run(const std::string& source_path);

private:
    const Flow& flow_;
    const NodeRegistry& registry_;
    Options options_;
};

} // namespace phasotron