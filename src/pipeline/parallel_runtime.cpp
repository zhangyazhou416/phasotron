// ParallelRuntime: partition total samples among N workers, each with its own
// Source and Plan.  Workers accumulate Fold results; the main thread collects
// and writes them through a single WriteArchive at the end.
//
// The write node is stripped from the Flow before compiling worker Plans, so
// no two threads ever touch the same CFITSIO file handle.  After all workers
// join, sub-integrations from every worker's Fold are sorted by start time
// and written in order through the original write parameters.

#include "phasotron/pipeline/parallel_runtime.hpp"
#include "phasotron/io/file_source.hpp"
#include "phasotron/io/psrfits_archive.hpp"
#include "phasotron/io/source.hpp"
#include "phasotron/ops/fold.hpp"
#include "phasotron/ops/node.hpp"
#include "phasotron/ops/registry.hpp"
#include "phasotron/ops/write.hpp"
#include "phasotron/pipeline/defaults.hpp"
#include "phasotron/pipeline/runtime.hpp"

#include <algorithm>
#include <atomic>
#include <cstdio>
#include <memory>
#include <stdexcept>
#include <thread>
#include <vector>

namespace phasotron {

ParallelRuntime::ParallelRuntime(const Flow& flow, const NodeRegistry& registry, Options options)
    : flow_(flow), registry_(registry), options_(options) {
    if (options_.threads == 0)
        options_.threads = std::max(1u, std::thread::hardware_concurrency());
}

void ParallelRuntime::run(const std::string& source_path) {
    // ----- open one source to learn the total length -----
    auto ref_source = io::open_file_source(source_path);
    const std::uint64_t total = ref_source->total_samples();
    if (total == 0)
        throw Error(ErrorCode::InvalidArgument,
                    "parallel runtime needs a file whose length is known ahead of time");

    // ----- strip the write node from the Flow for workers -----
    // Workers only fold; the main thread writes at the end.
    Flow work_flow;
    Params write_params;
    bool has_write = false;
    for (const auto& spec : flow_.nodes()) {
        if (spec.kind == "write") {
            write_params = spec.params;
            has_write = true;
        } else {
            work_flow.add(spec.kind, spec.params, spec.input);
        }
    }

    // ----- partition [0, total) among n workers -----
    const unsigned n = options_.threads;
    if (options_.verbose)
        std::fprintf(stderr, "psrfold: parallel: %u workers, %lu total samples\n",
                     n, static_cast<unsigned long>(total));

    // Each worker's Plan, kept alive after the thread joins so that Fold results
    // can be collected.
    struct WorkerResult {
        std::unique_ptr<Source> source;
        std::unique_ptr<Plan> plan;
    };
    std::vector<WorkerResult> workers(n);
    std::vector<std::thread> threads;
    std::atomic<bool> error_flag{false};
    std::string error_msg;

    for (unsigned w = 0; w < n; ++w) {
        const std::uint64_t begin = total * w / n;
        const std::uint64_t end   = total * (w + 1) / n;
        if (begin >= end) break;

        threads.emplace_back([&, w, begin, end]() {
            try {
                workers[w].source = io::open_file_source(source_path);

                Planner planner;
                register_default_converters(planner);
                register_default_fusions(planner);
                workers[w].plan = std::make_unique<Plan>(
                    planner.plan(work_flow, *workers[w].source, registry_));

                Runtime runtime(*workers[w].plan);
                runtime.run(*workers[w].source, begin, end);

                if (options_.verbose)
                    std::fprintf(stderr, "psrfold: worker %u done [%lu, %lu)\n",
                                 w, static_cast<unsigned long>(begin),
                                 static_cast<unsigned long>(end));
            } catch (const std::exception& e) {
                bool expected = false;
                if (error_flag.compare_exchange_strong(expected, true))
                    error_msg = std::string("worker ") + std::to_string(w) + ": " + e.what();
            }
        });
    }

    for (auto& t : threads) t.join();
    if (error_flag)
        throw Error(ErrorCode::InvalidState, error_msg);

    // ----- collect Fold results from every worker -----
    struct SubintResult {
        Profiles profiles;
        const Observation* observation;
    };
    std::vector<SubintResult> all;

    Fold* model_fold = nullptr;
    for (auto& worker : workers) {
        if (!worker.plan) continue;
        for (auto& stage : worker.plan->stages()) {
            if (!stage.reduce) continue;
            auto* fold = dynamic_cast<Fold*>(stage.node.get());
            if (!fold) continue;
            model_fold = fold;
            for (const auto& profiles : fold->results()) {
                all.push_back({profiles, &stage.out_observation});
            }
        }
    }

    // Sort by start time so that sub-integrations are written in order.
    std::sort(all.begin(), all.end(),
              [](const SubintResult& a, const SubintResult& b) {
                  return a.profiles.meta.start_time < b.profiles.meta.start_time;
              });

    // Pieces of one sub-integration that fell into different workers carry the same division
    // number and are adjacent in time.  Add their sums and hit counts and restamp the merged
    // sub-integration; this restores the single-thread sub-integration boundaries.
    std::vector<SubintResult> merged;
    constexpr double kMergeTolerance = 0.05;   // seconds between adjacent worker fragments
    for (auto& piece : all) {
        const Mjd piece_start = piece.profiles.meta.start_time;
        const Mjd piece_end = piece_start.add_seconds(piece.profiles.meta.duration);
        if (!merged.empty()) {
            SubintResult& back = merged.back();
            const Mjd back_end = back.profiles.meta.start_time.add_seconds(back.profiles.meta.duration);
            const bool same_division = back.profiles.division == piece.profiles.division;
            const double gap = (piece_start - back_end).in_seconds();
            const bool adjacent = gap <= kMergeTolerance && gap >= -kMergeTolerance;
            if (same_division && adjacent &&
                back.profiles.sums.size() == piece.profiles.sums.size() &&
                back.profiles.hits.size() == piece.profiles.hits.size()) {
                for (std::size_t i = 0; i < back.profiles.sums.size(); ++i)
                    back.profiles.sums[i] += piece.profiles.sums[i];
                for (std::size_t i = 0; i < back.profiles.hits.size(); ++i)
                    back.profiles.hits[i] += piece.profiles.hits[i];
                back.profiles.meta.duration += piece.profiles.meta.duration;
                back.profiles.meta.samples += piece.profiles.meta.samples;
                continue;
            }
        }
        merged.push_back(std::move(piece));
    }
    if (model_fold != nullptr) {
        for (auto& subint : merged) {
            model_fold->restamp(subint.profiles);
        }
    }
    all = std::move(merged);

    if (options_.verbose)
        std::fprintf(stderr, "psrfold: parallel: collected %zu sub-integrations\n", all.size());

    // ----- write through a single WriteArchive -----
if (!has_write || all.empty()) return;

    WriteArchive::Options opts;
    opts.path = write_params.count("file") ? write_params.at("file") : "";
    opts.command = write_params.count("command") ? write_params.at("command") : "";
    opts.float32 = write_params.count("float32") && write_params.at("float32") == "1";
    opts.overwrite = write_params.count("overwrite") && write_params.at("overwrite") == "1";
    if (write_params.count("Lmin"))
        opts.minimum_seconds = std::stod(write_params.at("Lmin"));

    WriteArchive writer(std::move(opts));
    for (const auto& subint : all) {
        FoldMeta meta = subint.profiles.meta;
        Signal signal = as_signal(subint.profiles, *subint.observation, meta);
        writer.take(signal);
    }
    writer.finish();
}

} // namespace phasotron