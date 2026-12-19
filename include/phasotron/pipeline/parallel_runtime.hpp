#pragma once

// ParallelRuntime: runs a Flow in multiple threads by partitioning the total samples
// among workers.  Each worker opens its own Source (independent file handle), compiles
// its own Plan from the same Flow, and processes a disjoint sample range.  The original
// single-threaded Runtime class is not touched.

#include "phasotron/pipeline/plan.hpp"

#include <cstdint>
#include <memory>
#include <mutex>
#include <string>
#include <thread>

namespace phasotron {

class ParallelRuntime {
public:
    struct Options {
        unsigned threads = 1;          // 0 → std::thread::hardware_concurrency()
        bool verbose = false;
    };

    //! `flow` and `registry` are shared (read-only) across workers.
    //! Each worker compiles its own Plan independently.
    ParallelRuntime(const Flow& flow, const NodeRegistry& registry, Options options);

    //! Run `options.threads` workers over disjoint sample ranges of `source_path`.
    //! The writer in each worker's plan is serialised through a shared mutex so that
    //! CFITSIO (which is not thread-safe) is only ever called by one thread at a time.
    void run(const std::string& source_path);

private:
    const Flow& flow_;
    const NodeRegistry& registry_;
    Options options_;
    std::mutex writer_mutex_;
};

} // namespace phasotron