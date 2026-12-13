#pragma once
//
// Toy source and nodes for the flow tests.
//
// They stand in for the real ones (unpack, detect, fold) and are chosen so that every part of
// the window contract matters: a lookback (boxcar), a rational ratio with an alignment
// (downsample), a domain change (square), and a reduce with a schedule (histogram).
//

#include "phasotron/io/source.hpp"
#include "phasotron/ops/node.hpp"

#include <algorithm>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace toy {

//! A synthetic source that emits float32 directly, so no unpacking is needed.
//! Sample i of plane (pol, chan) has the value i + 100 * chan + 1000 * pol; the samples listed
//! in `invalid` get weight 0. `known_total = false` mimics a stream of unknown length, and
//! `weighed = false` a source that says nothing about which samples are valid.
class Ramp : public phasotron::Source {
public:
    Ramp(std::uint64_t count, phasotron::TimeLayout layout = phasotron::TimeLayout::FPT, int nchan = 1,
         int npol = 1, std::vector<std::uint64_t> invalid = {}, bool known_total = true, bool weighed = true)
        : type_(make_type(layout, nchan, npol)), count_(count), known_total_(known_total), weighed_(weighed) {
        const std::uint64_t planes = type_.planes();
        data_.resize(static_cast<std::size_t>(count * planes));
        weights_.assign(static_cast<std::size_t>(count * planes), 1);
        for (std::uint64_t sample = 0; sample < count; ++sample) {
            for (int pol = 0; pol < npol; ++pol) {
                for (int chan = 0; chan < nchan; ++chan) {
                    data_[static_cast<std::size_t>(index(sample, chan, pol))] =
                        static_cast<float>(static_cast<double>(sample) + 100.0 * chan + 1000.0 * pol);
                }
            }
        }
        for (const std::uint64_t sample : invalid) {
            if (sample >= count) {
                continue;
            }
            for (int pol = 0; pol < npol; ++pol) {
                for (int chan = 0; chan < nchan; ++chan) {
                    weights_[static_cast<std::size_t>(plane(sample, chan, pol))] = 0;
                }
            }
        }
    }

    const phasotron::SignalType& info() const override { return type_; }

    //! One sample per second, starting at MJD 58000.
    const phasotron::Observation& observation() const override { return observation_; }

    phasotron::SourceCaps caps() const override { return phasotron::SourceCaps{true, false, 1}; }

    std::uint64_t total_samples() const override { return known_total_ ? count_ : 0; }

    bool read(std::uint64_t sample, std::uint64_t count, phasotron::Signal& out) override {
        if (sample >= count_) {
            return false;
        }
        count = std::min(count, count_ - sample);
        out.type = type_;
        out.observation = &observation_;
        out.window = phasotron::Window{sample, sample + count};
        out.epoch = observation_.start_time.add_seconds(static_cast<double>(sample) / observation_.rate_hz);
        out.history = 0;
        const std::uint64_t planes = type_.planes();
        if (type_.layout == phasotron::TimeLayout::FPT) {
            // Planes are stored back to back, so shifting the base by `sample` addresses every plane at once.
            out.data = phasotron::BufferRef{data_.data() + static_cast<std::size_t>(sample),
                                            static_cast<std::size_t>(count * planes) * sizeof(float),
                                            phasotron::Space::Host};
        out.plane_stride = count_;
        if (weighed_) {
            out.weights = phasotron::BufferRef{weights_.data() + static_cast<std::size_t>(sample),
                                               static_cast<std::size_t>(count * planes) * sizeof(std::uint16_t),
                                               phasotron::Space::Host};
        }
    } else {
        const std::uint64_t frame = planes;
        out.data = phasotron::BufferRef{data_.data() + static_cast<std::size_t>(sample * frame),
                                        static_cast<std::size_t>(count * frame) * sizeof(float),
                                        phasotron::Space::Host};
        if (weighed_) {
            out.weights = phasotron::BufferRef{weights_.data() + static_cast<std::size_t>(sample),
                                               static_cast<std::size_t>(count) * sizeof(std::uint16_t),
                                               phasotron::Space::Host};
        }
    }
        out.weight_stride = count_;
        return true;
    }

    std::uint64_t count() const { return count_; }
    int nchan() const { return type_.nchan; }
    int npol() const { return type_.npol; }

    //! Whether sample `sample` carries a non-zero weight in every plane.
    bool valid(std::uint64_t sample) const {
        for (int pol = 0; pol < type_.npol; ++pol) {
            for (int chan = 0; chan < type_.nchan; ++chan) {
                if (weights_[static_cast<std::size_t>(plane(sample, chan, pol))] == 0) {
                    return false;
                }
            }
        }
        return true;
    }

private:
    static phasotron::SignalType make_type(phasotron::TimeLayout layout, int nchan, int npol) {
        phasotron::SignalType type;
        type.domain = phasotron::Domain::Baseband;
        type.dtype = phasotron::DType::Float32;
        type.layout = layout;
        type.nbit = 32;
        type.nchan = nchan;
        type.npol = npol;
        type.ndim = 1;
        return type;
    }

    static phasotron::Observation make_observation() {
        phasotron::Observation observation;
        observation.rate_hz = 1.0;
        observation.start_time = phasotron::Mjd(58000, 0, 0.0);
        return observation;
    }

    //! Element of a sample in the data, which follows the time layout.
    std::uint64_t index(std::uint64_t sample, int chan, int pol) const {
        const std::uint64_t chan_u = static_cast<std::uint64_t>(chan);
        const std::uint64_t pol_u = static_cast<std::uint64_t>(pol);
        const std::uint64_t nchan_u = static_cast<std::uint64_t>(type_.nchan);
        if (type_.layout == phasotron::TimeLayout::FPT) {
            return plane(sample, chan, pol);
        }
        return (sample * nchan_u + chan_u) * static_cast<std::uint64_t>(type_.npol) + pol_u;
    }

    //! Entry of a sample in the weights, which are always stored plane by plane.
    std::uint64_t plane(std::uint64_t sample, int chan, int pol) const {
        const std::uint64_t chan_u = static_cast<std::uint64_t>(chan);
        const std::uint64_t pol_u = static_cast<std::uint64_t>(pol);
        const std::uint64_t nchan_u = static_cast<std::uint64_t>(type_.nchan);
        return (pol_u * nchan_u + chan_u) * count_ + sample;
    }

    phasotron::SignalType type_;
    phasotron::Observation observation_ = make_observation();
    std::uint64_t count_;
    bool known_total_;
    bool weighed_;
    std::vector<float> data_;
    std::vector<std::uint16_t> weights_;
};

//! Causal moving average over n samples: the simplest node with a lookback.
class Boxcar : public phasotron::Node {
public:
    Boxcar(std::uint64_t n, std::uint64_t min_window) : n_(n), min_window_(min_window) {}

    phasotron::Contract contract(const phasotron::SignalType& in, phasotron::Observation&) const override {
        phasotron::require_float(in, "boxcar");
        phasotron::Contract contract;
        contract.out = in;
        contract.lookback = n_ - 1;
        contract.min_window = min_window_;
        contract.weights = phasotron::WeightRule::Dilate;
        return contract;
    }

    void process(const phasotron::Signal& in, phasotron::Signal& out) override {
        const std::int64_t n = static_cast<std::int64_t>(n_);
        for (int pol = 0; pol < in.type.npol; ++pol) {
            for (int chan = 0; chan < in.type.nchan; ++chan) {
                double sum = 0.0;
                for (std::int64_t k = 1 - n; k < 0; ++k) {
                    sum += *in.sample(k, chan, pol);
                }
                for (std::uint64_t j = 0; j < in.window.size(); ++j) {
                    const std::int64_t at = static_cast<std::int64_t>(j);
                    sum += *in.sample(at, chan, pol);
                    *out.sample(at, chan, pol) = static_cast<float>(sum);
                    sum -= *in.sample(at + 1 - n, chan, pol);
                }
            }
        }
    }

private:
    std::uint64_t n_;
    std::uint64_t min_window_;
};

//! Keep every q-th sample: the simplest node with a rational ratio and an alignment.
class Downsample : public phasotron::Node {
public:
    explicit Downsample(std::uint64_t q) : q_(q) {}

    phasotron::Contract contract(const phasotron::SignalType& in, phasotron::Observation&) const override {
        phasotron::require_float(in, "downsample");
        phasotron::Contract contract;
        contract.out = in;
        contract.out.rate = in.rate * phasotron::Rational{1, q_};
        contract.ratio = phasotron::Rational{1, q_};
        contract.alignment = q_;
        contract.weights = phasotron::WeightRule::Dilate;
        return contract;
    }

    void process(const phasotron::Signal& in, phasotron::Signal& out) override {
        for (std::uint64_t j = 0; j * q_ < in.window.size(); ++j) {
            for (int pol = 0; pol < in.type.npol; ++pol) {
                for (int chan = 0; chan < in.type.nchan; ++chan) {
                    *out.sample(static_cast<std::int64_t>(j), chan, pol) =
                        *in.sample(static_cast<std::int64_t>(j * q_), chan, pol);
                }
            }
        }
    }

private:
    std::uint64_t q_;
};

//! Square each sample and call the result detected: a stand-in for detect().
class Square : public phasotron::Node {
public:
    phasotron::Contract contract(const phasotron::SignalType& in, phasotron::Observation&) const override {
        if (in.domain != phasotron::Domain::Baseband) {
            throw phasotron::TypeMismatch(phasotron::Domain::Baseband, in, "square");
        }
        phasotron::require_float(in, "square");
        phasotron::Contract contract;
        contract.out = in;
        contract.out.domain = phasotron::Domain::Detected;
        return contract;
    }

    void process(const phasotron::Signal& in, phasotron::Signal& out) override {
        for (std::uint64_t j = 0; j < in.window.size(); ++j) {
            for (int pol = 0; pol < in.type.npol; ++pol) {
                for (int chan = 0; chan < in.type.nchan; ++chan) {
                    const float value = *in.sample(static_cast<std::int64_t>(j), chan, pol);
                    *out.sample(static_cast<std::int64_t>(j), chan, pol) = value * value;
                }
            }
        }
    }
};

//! Sum detected samples into bins by sample index modulo nbin, one result per `subint` samples:
//! a stand-in for fold() that shows reduce nodes are fed in stream order.
class Histogram : public phasotron::ReduceNode {
public:
    Histogram(std::uint64_t nbin, std::uint64_t subint) : nbin_(nbin), subint_(subint) {}

    phasotron::Contract contract(const phasotron::SignalType& in, phasotron::Observation&) const override {
        if (in.domain != phasotron::Domain::Detected) {
            throw phasotron::TypeMismatch(phasotron::Domain::Detected, in, "histogram");
        }
        phasotron::require_float(in, "histogram");
        phasotron::Contract contract;
        contract.out = in;
        contract.out.domain = phasotron::Domain::Folded;
        return contract;
    }

    void accumulate(const phasotron::Signal& in) override {
        for (std::uint64_t j = 0; j < in.window.size(); ++j) {
            const std::uint64_t at = in.window.begin + j;
            const std::size_t sub = static_cast<std::size_t>(at / subint_);
            while (sums_.size() <= sub) {
                sums_.emplace_back(nbin_, 0.0);
                hits_.emplace_back(nbin_, 0);
            }
            for (int pol = 0; pol < in.type.npol; ++pol) {
                for (int chan = 0; chan < in.type.nchan; ++chan) {
                    if (!in.weights.empty() && *in.weight(static_cast<std::int64_t>(j), chan, pol) == 0) {
                        continue;
                    }
                    const std::size_t bin = static_cast<std::size_t>(at % nbin_);
                    sums_[sub][bin] += *in.sample(static_cast<std::int64_t>(j), chan, pol);
                    ++hits_[sub][bin];
                }
            }
        }
    }

    const std::vector<std::vector<double>>& sums() const { return sums_; }
    const std::vector<std::vector<std::uint64_t>>& hits() const { return hits_; }

private:
    std::uint64_t nbin_;
    std::uint64_t subint_;
    std::vector<std::vector<double>> sums_;
    std::vector<std::vector<std::uint64_t>> hits_;
};

//! Register the toy nodes under the names the tests use in flows.
inline void register_all(phasotron::NodeRegistry& registry) {
    registry.add("boxcar", [](const phasotron::Params& params, const std::string& id) {
        const std::uint64_t min_window =
            params.count("min_window") != 0 ? phasotron::require_uint(params, "min_window", id) : 1;
        return std::unique_ptr<phasotron::Node>(new Boxcar(phasotron::require_uint(params, "n", id), min_window));
    });
    registry.add("downsample", [](const phasotron::Params& params, const std::string& id) {
        return std::unique_ptr<phasotron::Node>(new Downsample(phasotron::require_uint(params, "q", id)));
    });
    registry.add("square", [](const phasotron::Params&, const std::string&) {
        return std::unique_ptr<phasotron::Node>(new Square);
    });
    registry.add("histogram", [](const phasotron::Params& params, const std::string& id) {
        return std::unique_ptr<phasotron::Node>(
            new Histogram(phasotron::require_uint(params, "nbin", id), phasotron::require_uint(params, "subint", id)));
    });
}

} // namespace toy
