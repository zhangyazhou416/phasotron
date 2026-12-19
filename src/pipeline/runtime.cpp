#include "phasotron/pipeline/runtime.hpp"

#include <algorithm>
#include <cstring>
#include <vector>

namespace phasotron {

namespace {

//! Elements moved per (pol, chan) plane: a run of `count` samples, or a whole frame when TFP
//! data is moved as a single run.
std::uint64_t run_length(const SignalType& type, std::uint64_t count) {
    const std::uint64_t samples = static_cast<std::uint64_t>(count);
    if (type.layout == TimeLayout::FPT) {
        return samples * static_cast<std::uint64_t>(type.ndim);
    }
    return samples * type.planes() * static_cast<std::uint64_t>(type.ndim);
}

//! Copy `count` samples starting `src_at` samples into the valid region of `src` to the same
//! place in `dst`. Overlapping ranges are allowed. Both signals must share a time-domain type.
void copy_samples(Signal& dst, std::int64_t dst_at, const Signal& src, std::int64_t src_at,
                  std::uint64_t count) {
    if (count == 0) {
        return;
    }
    const SignalType& type = dst.type;
    const bool planar = type.layout == TimeLayout::FPT;
    const std::uint64_t planes = planar ? type.planes() : 1;
    const std::size_t bytes = static_cast<std::size_t>(run_length(type, count)) * sizeof(float);
    const std::uint64_t nchan = static_cast<std::uint64_t>(type.nchan);
    for (std::uint64_t plane = 0; plane < planes; ++plane) {
        const int chan = planar ? static_cast<int>(plane % nchan) : 0;
        const int pol = planar ? static_cast<int>(plane / nchan) : 0;
        std::memmove(dst.sample(dst_at, chan, pol), src.sample(src_at, chan, pol), bytes);
    }
}

//! Copy `count` weights to the same place; weights are always stored as planes.
void copy_weights(Signal& dst, std::int64_t dst_at, const Signal& src, std::int64_t src_at,
                  std::uint64_t count) {
    if (count == 0) {
        return;
    }
    const SignalType& type = dst.type;
    for (int pol = 0; pol < type.npol; ++pol) {
        for (int chan = 0; chan < type.nchan; ++chan) {
            std::memmove(dst.weight(dst_at, chan, pol), src.weight(src_at, chan, pol),
                         static_cast<std::size_t>(count) * sizeof(std::uint16_t));
        }
    }
}

//! Give every sample of the valid region of `signal` the weight 1.
void fill_weights(Signal& signal, std::uint64_t count) {
    for (int pol = 0; pol < signal.type.npol; ++pol) {
        for (int chan = 0; chan < signal.type.nchan; ++chan) {
            std::fill_n(signal.weight(0, chan, pol), static_cast<std::size_t>(count), std::uint16_t(1));
        }
    }
}

//! Set the data, and the weights when there are any, of `count` samples starting at `at` to zero.
void zero_samples(Signal& signal, std::int64_t at, std::uint64_t count) {
    if (count == 0) {
        return;
    }
    const SignalType& type = signal.type;
    const bool planar = type.layout == TimeLayout::FPT;
    const std::uint64_t planes = planar ? type.planes() : 1;
    const std::size_t bytes = static_cast<std::size_t>(run_length(type, count)) * sizeof(float);
    const std::uint64_t nchan = static_cast<std::uint64_t>(type.nchan);
    for (std::uint64_t plane = 0; plane < planes; ++plane) {
        const int chan = planar ? static_cast<int>(plane % nchan) : 0;
        const int pol = planar ? static_cast<int>(plane / nchan) : 0;
        std::memset(signal.sample(at, chan, pol), 0, bytes);
    }
    if (!signal.weights.empty()) {
        for (int pol = 0; pol < type.npol; ++pol) {
            for (int chan = 0; chan < type.nchan; ++chan) {
                std::memset(signal.weight(at, chan, pol), 0,
                            static_cast<std::size_t>(count) * sizeof(std::uint16_t));
            }
        }
    }
}

//! View of a stage's input window buffer: `lookback` slots of history ahead of the valid region.
Signal input_window(Plan::Stage& stage) {
    Signal signal;
    signal.type = stage.in_type;
    signal.history = stage.contract.lookback;
    signal.data = stage.in_data.ref();
    signal.plane_stride = stage.window_capacity * static_cast<std::uint64_t>(stage.in_type.ndim);
    signal.weight_stride = stage.window_capacity;
    return signal;
}

//! View of a stage's output buffer.
Signal output_window(Plan::Stage& stage) {
    Signal signal;
    signal.type = stage.out_type;
    signal.observation = &stage.out_observation;
    signal.data = stage.out_data.ref();
    signal.plane_stride = stage.span_capacity * static_cast<std::uint64_t>(stage.out_type.ndim);
    signal.weight_stride = stage.span_capacity;
    return signal;
}

//! Time at which the first valid output sample starts. Output j lines up with input j*q/p, and
//! the output of this stage lags its input by the delay of the stage.
Mjd output_epoch(const Signal& feed, const Plan::Stage& stage, std::uint64_t first_output) {
    const Rational& ratio = stage.contract.ratio;
    const std::uint64_t first_input = first_output * ratio.q / ratio.p;
    // The input already carries the delays of the stages before this one in its epoch.
    const double seconds =
        (static_cast<double>(first_input) - static_cast<double>(feed.window.begin)) /
            feed.sample_rate_hz() -
        stage.contract.delay;
    return feed.epoch.add_seconds(seconds);
}

//! The input window of a stage for this job: the new samples of `feed` behind the history
//! the stage asked for.
Signal stage_window(Plan::Stage& stage, const Signal& feed) {
    if (feed.type.dtype == DType::Packed) {
        // Raw data is read in place: the signal of the source is the whole window.
        return feed;
    }
    // The window always has `lookback` slots ahead of the new samples. Those hold the tail
    // of the previous window, or zeros with weight 0 before the stream has started.
    const std::int64_t lookback = static_cast<std::int64_t>(stage.contract.lookback);
    const std::int64_t history =
        static_cast<std::int64_t>(std::min(stage.contract.lookback, stage.consumed));
    Signal in = input_window(stage);
    in.epoch = feed.epoch;
    in.observation = feed.observation;
    // A stage that looks back, or one that weighs its outputs itself, gets an input that carries
    // weights even where the feed has none: the first outputs of the former depend on the zeros
    // before the start of the stream, and the latter has to say which outputs it could make of
    // what there was; neither may let what is not valid pass for valid.
    const bool weighed =
        !feed.weights.empty() ||
        ((lookback != 0 || stage.contract.weights == WeightRule::Recompute) &&
         stage.contract.weights != WeightRule::Drop);
    if (weighed) {
        in.weights = stage.in_weights.ref();
    }
    // Where the samples to keep sit now, counted from the valid region of the previous window.
    const std::int64_t kept_at = static_cast<std::int64_t>(stage.buffered) - lookback - history;
    copy_samples(in, -history, in, kept_at, static_cast<std::uint64_t>(history));
    if (weighed) {
        copy_weights(in, -history, in, kept_at, static_cast<std::uint64_t>(history));
    }
    zero_samples(in, -lookback, lookback - history);
    const std::uint64_t in_span = feed.window.size();
    copy_samples(in, 0, feed, 0, in_span);
    if (weighed) {
        if (feed.weights.empty()) {
            fill_weights(in, in_span);
        } else {
            copy_weights(in, 0, feed, 0, in_span);
        }
    }
    stage.buffered = stage.contract.lookback + in_span;
    in.window = Window{stage.consumed, stage.consumed + in_span};
    return in;
}

//! Derive the output weights from the input weights, as the contract says.
//! Recompute leaves them to the node, so there is nothing to do here for it.
void propagate_weights(const Plan::Stage& stage, const Signal& in, Signal& out) {
    const std::uint64_t out_span = out.window.size();
    switch (stage.contract.weights) {
        case WeightRule::Drop:
            out.weights = BufferRef{};
            return;
        case WeightRule::Recompute:
            return;
        case WeightRule::PassThrough:
            copy_weights(out, 0, in, 0, out_span);
            return;
        case WeightRule::Dilate:
            break;
    }
    // Output j depends on the input samples [j*q/p - lookback, j*q/p]; it is valid only if all of them are.
    const Rational& ratio = stage.contract.ratio;
    const std::int64_t lookback = static_cast<std::int64_t>(stage.contract.lookback);
    for (int pol = 0; pol < in.type.npol; ++pol) {
        for (int chan = 0; chan < in.type.nchan; ++chan) {
            const std::uint16_t* src = in.weight(0, chan, pol);
            std::uint16_t* dst = out.weight(0, chan, pol);
            for (std::uint64_t j = 0; j < out_span; ++j) {
                const std::int64_t last =
                    static_cast<std::int64_t>(j * ratio.q / ratio.p);
                std::uint16_t value = src[last];
                for (std::int64_t k = last - lookback; k < last; ++k) {
                    value = std::min(value, src[k]);
                }
                dst[j] = value;
            }
        }
    }
}

} // namespace

//! Every reduce node hands its results to the sink nodes that are fed by it.
void Runtime::connect_results() {
    std::vector<Plan::Stage>& stages = plan_.stages();
    for (std::size_t i = 0; i < stages.size(); ++i) {
        Plan::Stage& producer = stages[i];
        if (!producer.reduce) {
            continue;
        }
        std::vector<SinkNode*> sinks;
        for (Plan::Stage& stage : stages) {
            if (stage.sink && stage.upstream == static_cast<int>(i)) {
                sinks.push_back(static_cast<SinkNode*>(stage.node.get()));
            }
        }
        if (sinks.empty()) {
            continue;
        }
        static_cast<ReduceNode*>(producer.node.get())
            ->send_to([sinks](const Signal& result) {
                for (SinkNode* sink : sinks) {
                    sink->take(result);
                }
            });
    }
}

void Runtime::run(Source& source) {
    connect_results();
    const std::uint64_t total = source.total_samples();
    const std::uint64_t span = plan_.job_span();
    for (std::uint64_t seq = 0;; ++seq) {
        const std::uint64_t begin = seq * span;
        if (total != 0 && begin >= total) {
            break;
        }
        Signal head;
        head.type = source.info();
        head.observation = &source.observation();
        const std::uint64_t count = total == 0 ? span : std::min(span, total - begin);
        if (!source.read(begin, count, head)) {
            break;
        }
        run_job(head);
    }
    for (auto& stage : plan_.stages()) {
        stage.node->finish();
    }
}

void Runtime::run(Source& source, std::uint64_t sample_begin, std::uint64_t sample_end) {
    connect_results();
    const std::uint64_t span = plan_.job_span();
    const std::uint64_t total = source.total_samples();
    const std::uint64_t end = total == 0 ? sample_end : std::min(sample_end, total);

    // This worker's range is a stream of its own: every stage counter starts at zero, so the
    // source window is re-based to zero while the epoch keeps the absolute time of the first
    // sample of the range.  That keeps phase models and sub-integration boundaries global,
    // and avoids the overlap that reading from the enclosing job boundary would cause.
    std::uint64_t offset = 0;
    for (std::uint64_t at = sample_begin; at < end;) {
        const std::uint64_t count = std::min(span, end - at);
        Signal head;
        head.type = source.info();
        head.observation = &source.observation();
        if (!source.read(at, count, head)) break;
        head.window = Window{offset, offset + count};
        run_job(head);
        at += count;
        offset += count;
    }
    for (auto& stage : plan_.stages()) {
        stage.node->finish();
    }
}

void Runtime::run_job(const Signal& head) {
    // Every stage reads the output of its own upstream stage, so fan-outs need no special handling.
    std::vector<Signal> outputs(plan_.stages().size());
    for (std::size_t i = 0; i < plan_.stages().size(); ++i) {
        Plan::Stage& stage = plan_.stages()[i];
        if (stage.sink) {
            continue;   // Fed by a reduce node, through the connection made in connect_results().
        }
        const Signal& feed = stage.upstream < 0 ? head : outputs[static_cast<std::size_t>(stage.upstream)];
        if (stage.reduce) {
            stage.node->process(feed, outputs[i]);
            continue;
        }

        Signal in = stage_window(stage, feed);
        const std::uint64_t in_span = in.window.size();

        // Output j lines up with input j*q/p, so a short final window yields fewer outputs,
        // unless the node makes its outputs in blocks.
        const std::uint64_t out_span = stage.node->outputs_of(stage.contract, in_span);
        Signal out = output_window(stage);
        out.window = Window{stage.produced, stage.produced + out_span};
        out.epoch = output_epoch(feed, stage, stage.produced);
        if (!in.weights.empty() && stage.contract.weights != WeightRule::Drop) {
            out.weights = stage.out_weights.ref();
        }

        stage.node->process(in, out);
        if (!in.weights.empty()) {
            propagate_weights(stage, in, out);
        }

        stage.consumed += in_span;
        stage.produced += out_span;
        outputs[i] = out;
    }
}

} // namespace phasotron
