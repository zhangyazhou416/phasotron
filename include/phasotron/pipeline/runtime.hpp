#pragma once

#include "phasotron/pipeline/plan.hpp"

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

} // namespace phasotron