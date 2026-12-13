#include "phasotron/pipeline/plan.hpp"

#include <algorithm>
#include <functional>
#include <limits>
#include <sstream>
#include <utility>

namespace phasotron {

namespace {

//! Give up rather than loop forever on converters that do not converge.
constexpr std::size_t kMaxAutoInserts = 4;

//! Automatic job spans recompute at most 5% of the stream: span >= 20 x lookback.
constexpr std::uint64_t kLookbackOverheadReciprocal = 20;

constexpr std::uint64_t kMax = std::numeric_limits<std::uint64_t>::max();

std::uint64_t lcm(std::uint64_t a, std::uint64_t b) {
    if (a == 0 || b == 0) {
        throw Error(ErrorCode::InvalidArgument, "alignment must be positive");
    }
    const std::uint64_t g = gcd(a, b);
    if (b / g > kMax / a) {
        throw Error(ErrorCode::InvalidArgument, "alignment requirements are too large to combine");
    }
    return a / g * b;
}

//! x * numerator / denominator, rounded up. Refuses to overflow.
std::uint64_t scale_up(std::uint64_t x, std::uint64_t numerator, std::uint64_t denominator) {
    if (x != 0 && numerator > (kMax - (denominator - 1)) / x) {
        throw Error(ErrorCode::InvalidArgument, "window geometry is too large");
    }
    return (x * numerator + denominator - 1) / denominator;
}

//! The smallest multiple of `multiple` that is at least x.
std::uint64_t round_up(std::uint64_t x, std::uint64_t multiple) {
    const std::uint64_t times = scale_up(x, 1, multiple);
    if (times != 0 && multiple > kMax / times) {
        throw Error(ErrorCode::InvalidArgument, "window geometry is too large");
    }
    return times * multiple;
}

//! x * numerator / denominator, which has to be a whole number.
std::uint64_t scale_exact(std::uint64_t x, std::uint64_t numerator, std::uint64_t denominator,
                          const std::string& what) {
    scale_up(x, numerator, denominator);
    if ((x * numerator) % denominator != 0) {
        throw Error(ErrorCode::InvalidState,
                    what + ": the job span does not give a whole number of samples");
    }
    return x * numerator / denominator;
}

//! Smallest job span, in source samples, for which a stage whose input runs at `rate` gets a
//! whole number of input samples that is a multiple of its alignment and of its ratio denominator.
std::uint64_t job_multiple(Rational rate, std::uint64_t alignment, Rational ratio) {
    const std::uint64_t need = lcm(alignment, ratio.q);
    const std::uint64_t factor = need / gcd(need, rate.p);
    if (rate.q > kMax / factor) {
        throw Error(ErrorCode::InvalidArgument, "alignment requirements are too large to combine");
    }
    return factor * rate.q;
}

std::string path_to(const std::vector<Plan::Stage>& stages, int upstream) {
    std::string text = "source";
    for (int i = 0; i <= upstream; ++i) {
        text += " -> " + stages[static_cast<std::size_t>(i)].id;
    }
    return text;
}

std::string pad(const std::string& text, std::size_t width) {
    return text.size() < width ? text + std::string(width - text.size(), ' ') : text;
}

} // namespace

void Planner::add_converter(Domain from, Domain to, std::string kind, Params params) {
    converters_[std::make_pair(from, to)] = std::make_pair(std::move(kind), std::move(params));
}

void Planner::add_fusion(std::string downstream, std::string upstream, Fusion fusion) {
    fusions_[std::make_pair(std::move(downstream), std::move(upstream))] = std::move(fusion);
}

Flow Planner::fused(const Flow& flow) const {
    // The nodes that stand, each with the node it is fed by, under the ids they have in the flow.
    std::vector<Flow::NodeSpec> kept;
    for (std::size_t i = 0; i < flow.nodes().size(); ++i) {
        const Flow::NodeSpec& spec = flow.nodes()[i];
        Flow::NodeSpec node = spec;
        if (node.input.empty() && i != 0) {
            node.input = flow.nodes()[i - 1].id;
        }
        // A node takes over the one that feeds it when nothing else reads that one, so that its
        // output is not wanted any more. The node takes its place, where its own input is still
        // in front of it.
        const auto feed = std::find_if(kept.begin(), kept.end(),
                                       [&node](const Flow::NodeSpec& standing) { return standing.id == node.input; });
        if (feed != kept.end() && flow.consumers(flow.index(node.input)).size() == 1) {
            const auto rule = fusions_.find(std::make_pair(spec.kind, feed->kind));
            if (rule != fusions_.end()) {
                Params params = spec.params;
                if (rule->second(params, feed->params)) {
                    node.params = std::move(params);
                    node.input = feed->input;
                    *feed = std::move(node);
                    continue;
                }
            }
        }
        kept.push_back(std::move(node));
    }
    // The nodes that have been made one leave gaps in the numbers of their kind.
    Flow out;
    std::map<std::string, std::string> ids;
    for (const Flow::NodeSpec& node : kept) {
        out.add(node.kind, node.params, node.input.empty() ? std::string() : ids[node.input]);
        ids[node.id] = out.nodes().back().id;
    }
    return out;
}

Plan Planner::plan(const Flow& flow, const Source& source, const NodeRegistry& registry) const {
    const SignalType& source_type = source.info();
    if (source_type.rate != Rational{1, 1}) {
        throw Error(ErrorCode::InvalidArgument, "source rate must be 1");
    }

    const Flow graph = options_.fuse ? fused(flow) : flow;
    Plan plan;
    plan.flow_ = graph.to_string();
    plan.stages_.reserve(graph.nodes().size() + kMaxAutoInserts);
    std::vector<int> stage_of(graph.nodes().size(), -1);
    std::uint64_t auto_count = 0;

    // 1. Instantiate the nodes in order, checking every input against the upstream output and
    //    letting each node say what it does to the metadata. Where a type does not fit and a
    //    converter is registered, insert one and try again.
    const std::function<int(int, const SignalType&, const Observation&, const std::string&, const Params&,
                            const std::string&, bool, std::size_t)>
        place = [&](int from, const SignalType& type, const Observation& in_observation,
                    const std::string& node_kind, const Params& node_params, const std::string& node_id,
                    bool inserted, std::size_t depth) -> int {
        std::unique_ptr<Node> instance;
        Observation out_observation = in_observation;
        Contract contract;
        try {
            // A node that cannot even be built, say for want of a parameter, is reported with
            // its place in the flow like any other.
            instance = registry.create(node_kind, node_params, node_id);
            contract = instance->contract(type, out_observation);
        } catch (const TypeMismatch& mismatch) {
            const auto converter =
                converters_.find(std::make_pair(mismatch.got().domain, mismatch.expected()));
            if (!options_.auto_insert || converter == converters_.end() || depth >= kMaxAutoInserts) {
                const std::string hint = converter == converters_.end()
                                             ? "\n  hint: no conversion from " +
                                                   to_string(mismatch.got().domain) + " to " +
                                                   to_string(mismatch.expected()) + " is registered"
                                             : "\n  hint: automatic insertion is disabled (--strict-flow)";
                throw Error(mismatch.code(), "error[flow]: " + std::string(mismatch.what()) +
                                                 "\n  path: " + path_to(plan.stages_, from) + " -> " +
                                                 node_id + hint);
            }
            const std::string fix_id = converter->second.first + "#auto" + std::to_string(++auto_count);
            int fix = 0;
            try {
                fix = place(from, type, in_observation, converter->second.first, converter->second.second,
                            fix_id, true, depth + 1);
            } catch (const Error& lacking) {
                // A node put in that cannot be made has left the flow short of what the node it
                // was meant to feed takes: that is for the flow to say.
                throw Error(lacking.code(),
                            "error[flow]: " + node_id + " takes " + to_string(mismatch.expected()) +
                                " input, and the " + converter->second.first +
                                " put in front of it cannot be made:\n  " + lacking.what() +
                                "\n  path: " + path_to(plan.stages_, from) + " -> " + node_id +
                                "\n  hint: say the " + converter->second.first +
                                " in the flow, with what it takes");
            }
            return place(fix, plan.stages_[static_cast<std::size_t>(fix)].out_type,
                         plan.stages_[static_cast<std::size_t>(fix)].out_observation, node_kind,
                         node_params, node_id, inserted, depth + 1);
        } catch (const Error& error) {
            if (inserted) {
                throw;   // Told of where it was to go in, once it is known why it was wanted.
            }
            throw Error(error.code(), "error[flow]: " + std::string(error.what()) + "\n  path: " +
                                          path_to(plan.stages_, from) + " -> " + node_id);
        }

        Plan::Stage stage;
        stage.id = node_id;
        stage.kind = node_kind;
        stage.auto_inserted = inserted;
        stage.reduce = dynamic_cast<const ReduceNode*>(instance.get()) != nullptr;
        stage.sink = dynamic_cast<const SinkNode*>(instance.get()) != nullptr;
        stage.in_type = type;
        stage.out_type = contract.out;
        stage.contract = contract;
        stage.out_observation = std::move(out_observation);
        stage.upstream = from;
        stage.delay = (from < 0 ? 0.0 : plan.stages_[static_cast<std::size_t>(from)].delay) + contract.delay;
        stage.node = std::move(instance);
        plan.stages_.push_back(std::move(stage));
        return static_cast<int>(plan.stages_.size()) - 1;
    };

    for (std::size_t i = 0; i < graph.nodes().size(); ++i) {
        const Flow::NodeSpec& spec = graph.nodes()[i];
        int upstream = -1;
        if (!spec.input.empty()) {
            upstream = stage_of[graph.index(spec.input)];
        }
        const SignalType in_type =
            upstream < 0 ? source_type : plan.stages_[static_cast<std::size_t>(upstream)].out_type;
        const Observation in_observation =
            upstream < 0 ? source.observation()
                         : plan.stages_[static_cast<std::size_t>(upstream)].out_observation;
        stage_of[i] = place(upstream, in_type, in_observation, spec.kind, spec.params, spec.id, false, 0);
    }

    // 1b. Results leave a reduce node one at a time, as whole sub-integrations rather than as
    //     windows: only a sink can take them, and a sink can take nothing else.
    for (const Plan::Stage& stage : plan.stages_) {
        if (stage.upstream < 0) {
            if (stage.sink) {
                throw Error(ErrorCode::InvalidArgument, "error[flow]: " + stage.id +
                                                            " has no input: a sink takes the results of a fold");
            }
            continue;
        }
        const Plan::Stage& feed = plan.stages_[static_cast<std::size_t>(stage.upstream)];
        const std::string path = path_to(plan.stages_, stage.upstream) + " -> " + stage.id;
        if (feed.reduce && !stage.sink) {
            throw Error(ErrorCode::InvalidArgument,
                        "error[flow]: " + stage.id + " is fed by " + feed.id +
                            ", which produces sub-integrations one at a time; only a sink can take these\n  path: " +
                            path);
        }
        if (stage.sink && !feed.reduce) {
            throw Error(ErrorCode::InvalidArgument,
                        "error[flow]: " + stage.id + " takes the results of a fold (or another reduce node), but " +
                            feed.id + " produces a stream of samples\n  path: " + path);
        }
    }

    // 2. Window geometry: compose lookback, ratio and alignment along the flow.
    std::uint64_t base = source.caps().resolution;
    std::uint64_t lookback = 0;
    std::uint64_t min_span = 0;
    for (auto& stage : plan.stages_) {
        const Rational in_rate =
            stage.upstream < 0 ? Rational{1, 1} : plan.stages_[static_cast<std::size_t>(stage.upstream)].out_rate;
        stage.in_rate = in_rate;
        if (stage.reduce || stage.sink) {
            stage.out_rate = in_rate;
            continue;
        }
        base = lcm(base, job_multiple(in_rate, stage.contract.alignment, stage.contract.ratio));
        lookback = std::max(lookback, scale_up(stage.contract.lookback, in_rate.q, in_rate.p));
        min_span =
            std::max(min_span, scale_up(stage.contract.min_window, in_rate.q, in_rate.p));
        stage.out_rate = in_rate * stage.contract.ratio;
        // Only a plain map can pass weights through unchanged.
        if (stage.contract.weights == WeightRule::PassThrough &&
            (stage.contract.lookback != 0 || stage.contract.ratio != Rational{1, 1})) {
            stage.contract.weights = WeightRule::Dilate;
        }
    }

    // An explicit job span is a request; the floor and the lookback target only shape the automatic choice.
    std::uint64_t span = options_.job_span;
    if (span == 0) {
        span = std::max(options_.min_job_span, scale_up(lookback, kLookbackOverheadReciprocal, 1));
    }
    plan.job_span_ = round_up(std::max(std::max(span, base), min_span), base);
    plan.lookback_ = lookback;

    // 3. Buffers: one input window and one output window per stream stage.
    for (std::size_t i = 0; i < plan.stages_.size(); ++i) {
        Plan::Stage& stage = plan.stages_[i];
        if (stage.reduce || stage.sink) {
            continue;
        }
        if (stage.in_type.dtype != DType::Float32) {
            if (stage.upstream >= 0) {
                throw Error(ErrorCode::NotImplemented,
                            "error[flow]: " + stage.id + ": input of type " + to_string(stage.in_type) +
                                " cannot be windowed yet; raw data has to be unpacked first\n  path: " +
                                path_to(plan.stages_, static_cast<int>(i)));
            }
            // Raw data comes straight from the source, which describes it in the Signal it
            // hands out. Such a stage reads its input in place, so it cannot look back.
            if (stage.contract.lookback != 0 || stage.contract.ratio != Rational{1, 1}) {
                throw Error(ErrorCode::NotImplemented,
                            "error[flow]: " + stage.id +
                                ": cannot look back into raw data; unpack it first\n  path: " +
                                path_to(plan.stages_, static_cast<int>(i)));
            }
            const std::uint64_t out_span = plan.job_span_;
            stage.span_capacity = out_span;
            stage.out_data.resize(stage.out_type.planes() * out_span *
                                  static_cast<std::uint64_t>(stage.out_type.ndim) * sizeof(float));
            if (stage.contract.weights != WeightRule::Drop) {
                stage.out_weights.resize(stage.out_type.planes() * out_span * sizeof(std::uint16_t));
            }
            continue;
        }
        const std::uint64_t in_span = scale_exact(plan.job_span_, stage.in_rate.p, stage.in_rate.q,
                                                  stage.id + " input");
        const std::uint64_t out_span = scale_exact(plan.job_span_, stage.out_rate.p, stage.out_rate.q,
                                                   stage.id + " output");
        stage.window_capacity = stage.contract.lookback + in_span;
        stage.span_capacity = out_span;

        const std::uint64_t ndim_in = static_cast<std::uint64_t>(stage.in_type.ndim);
        const std::uint64_t ndim_out = static_cast<std::uint64_t>(stage.out_type.ndim);
        stage.in_data.resize(stage.in_type.planes() * stage.window_capacity * ndim_in * sizeof(float));
        stage.in_weights.resize(stage.in_type.planes() * stage.window_capacity * sizeof(std::uint16_t));
        stage.out_data.resize(stage.out_type.planes() * stage.span_capacity * ndim_out * sizeof(float));
        if (stage.contract.weights != WeightRule::Drop) {
            stage.out_weights.resize(stage.out_type.planes() * stage.span_capacity * sizeof(std::uint16_t));
        }
    }
    return plan;
}

std::string Plan::describe() const {
    // Column widths, shared by the header and the rows.
    constexpr std::size_t node_width = 17;
    constexpr std::size_t type_width = 48;
    std::ostringstream out;
    out << "flow:  " << flow_ << "\n";
    out << "plan:  job = " << job_span_ << " src samples, lookback = " << lookback_
        << " src samples\n";
    out << " #" << pad("", 2) << pad("node", node_width) << pad("in -> out", type_width)
        << pad("lookback", 9) << pad("ratio", 7) << pad("delay us", 10) << pad("window", 9)
        << pad("span", 10) << "weights\n";
    for (std::size_t i = 0; i < stages_.size(); ++i) {
        const Stage& stage = stages_[i];
        const std::string types = to_string(stage.in_type) + " -> " + to_string(stage.out_type);
        out << pad(std::to_string(i), 3)
            << pad(stage.id + (stage.auto_inserted ? " [auto]" : ""), node_width);
        if (stage.reduce || stage.sink) {
            out << pad(types, type_width) << (stage.reduce ? "reduce" : "sink") << '\n';
            continue;
        }
        // How far the output of the stage lags the source, delays of the stages before it included.
        std::ostringstream delay;
        delay << stage.delay * 1e6;
        out << pad(types, type_width) << pad(std::to_string(stage.contract.lookback), 9)
            << pad(to_string(stage.contract.ratio), 7)
            << pad(delay.str(), 10)
            << pad(std::to_string(stage.window_capacity), 9)
            << pad(std::to_string(stage.span_capacity), 10);
        switch (stage.contract.weights) {
            case WeightRule::PassThrough: out << "passthrough\n"; break;
            case WeightRule::Dilate:      out << "dilate\n"; break;
            case WeightRule::Recompute:   out << "recompute\n"; break;
            case WeightRule::Drop:        out << "drop\n"; break;
        }
    }
    return out.str();
}

} // namespace phasotron
