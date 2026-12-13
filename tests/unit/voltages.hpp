#pragma once
//
// Complex voltages to run through the nodes of the convolution family, and a node that keeps what
// comes out of a flow; for the tests of the convolution and of the filterbank.
//

#include "phasotron/io/source.hpp"
#include "phasotron/ops/node.hpp"
#include "phasotron/pipeline/plan.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <functional>
#include <string>
#include <utility>
#include <vector>

namespace testkit {

using phasotron::BufferRef;
using phasotron::Contract;
using phasotron::Error;
using phasotron::ErrorCode;
using phasotron::Mjd;
using phasotron::Node;
using phasotron::Observation;
using phasotron::Plan;
using phasotron::Signal;
using phasotron::SignalState;
using phasotron::SignalType;
using phasotron::Space;
using phasotron::TimeLayout;
using phasotron::Window;

using Complex = std::complex<double>;

constexpr double kPi = 3.14159265358979323846;

//! The start of the DADA fixture: 10800 s into MJD 58000, a whole second.
const Mjd kStart(58000, 10800, 0.0);
constexpr double kRate = 1e6;

//! The message of the Error thrown by `action`, or empty when it does not throw.
template <typename Action>
std::string thrown(Action action, ErrorCode* code = nullptr) {
    try {
        action();
    } catch (const Error& error) {
        if (code != nullptr) {
            *code = error.code();
        }
        return error.what();
    }
    return {};
}

//! Deterministic noise in [-1, 1), different for every sample, channel, polarization and part.
float noise(std::uint64_t sample, int chan, int pol, int part) {
    std::uint64_t state = sample * 0x9E3779B97F4A7C15ULL;
    state ^= static_cast<std::uint64_t>(chan + 1) * 0xC2B2AE3D27D4EB4FULL;
    state ^= static_cast<std::uint64_t>(pol + 1) * 0x165667B19E3779F9ULL;
    state ^= static_cast<std::uint64_t>(part + 1) * 0x27D4EB2F165667C5ULL;
    state *= 0xD6E8FEB86659FD93ULL;
    state ^= state >> 32;
    // The top 24 bits: a float holds them exactly.
    return static_cast<float>(static_cast<double>(state >> 40) / 16777216.0 * 2.0 - 1.0);
}

//! Complex voltages of `nchan` channels and `npol` polarizations at 1 MHz: noise, so that every
//! sample can be written down again, or whatever `value` makes of the sample. The band is
//! `bandwidth` MHz wide about `centre`, with its first channel the highest in frequency when the
//! bandwidth is negative, as in the DADA fixture. The samples in `invalid` get weight 0.
class Voltages : public phasotron::Source {
public:
    using Value = std::function<Complex(std::uint64_t i, int chan, int pol)>;

    Voltages(TimeLayout layout, int nchan, int npol, std::uint64_t count, std::vector<std::uint64_t> invalid = {},
             double bandwidth = -1.0, double centre = 1420.0, Value value = {})
        : type_(make_type(layout, nchan, npol)), count_(count),
          value_(value ? std::move(value) : Value([](std::uint64_t i, int chan, int pol) {
                    return Complex(noise(i, chan, pol, 0), noise(i, chan, pol, 1));
                })) {
        observation_.rate_hz = kRate;
        observation_.start_time = kStart;
        observation_.state = SignalState::Analytic;
        observation_.centre_frequency_mhz = centre;
        observation_.bandwidth_mhz = bandwidth;
        const std::uint64_t frame = type_.planes() * 2;
        data_.resize(static_cast<std::size_t>(count * frame));
        for (std::uint64_t i = 0; i < count; ++i) {
            for (int pol = 0; pol < npol; ++pol) {
                for (int chan = 0; chan < nchan; ++chan) {
                    const Complex sample = value_(i, chan, pol);
                    data_[static_cast<std::size_t>(index(i, chan, pol, 0))] =
                        static_cast<float>(sample.real());
                    data_[static_cast<std::size_t>(index(i, chan, pol, 1))] =
                        static_cast<float>(sample.imag());
                }
            }
        }
        weights_.assign(static_cast<std::size_t>(count * type_.planes()), 1);
        for (const std::uint64_t sample : invalid) {
            for (int pol = 0; pol < npol; ++pol) {
                for (int chan = 0; chan < nchan; ++chan) {
                    weights_[static_cast<std::size_t>(plane(sample, chan, pol))] = 0;
                }
            }
        }
    }

    const SignalType& info() const override { return type_; }
    const Observation& observation() const override { return observation_; }
    phasotron::SourceCaps caps() const override { return phasotron::SourceCaps{true, false, 1}; }
    std::uint64_t total_samples() const override { return count_; }

    bool read(std::uint64_t sample, std::uint64_t count, Signal& out) override {
        if (sample >= count_) {
            return false;
        }
        count = std::min(count, count_ - sample);
        const std::uint64_t frame = type_.planes() * 2;
        out.type = type_;
        out.observation = &observation_;
        out.window = Window{sample, sample + count};
        out.epoch = kStart.add_seconds(static_cast<double>(sample) / kRate);
        if (type_.layout == TimeLayout::FPT) {
            // Planes are stored back to back, so one base offset addresses every plane at once.
            out.data = BufferRef{data_.data() + static_cast<std::size_t>(2 * sample),
                                 static_cast<std::size_t>(count * frame) * sizeof(float), Space::Host};
            out.plane_stride = 2 * count_;
        } else {
            out.data = BufferRef{data_.data() + static_cast<std::size_t>(sample * frame),
                                 static_cast<std::size_t>(count * frame) * sizeof(float), Space::Host};
        }
        // Planes are stored back to back, so one base offset addresses every plane at once.
        if (!weights_.empty()) {
            out.weights = BufferRef{weights_.data() + static_cast<std::size_t>(sample),
                                    static_cast<std::size_t>(count * type_.planes()) * sizeof(std::uint16_t),
                                    Space::Host};
            out.weight_stride = count_;
        }
        return true;
    }

    //! Make the stream carry no weights from now on, as a source that has none does.
    void drop_weights() { weights_.clear(); }

    //! What the stream says of the observation, for a test that wants to see something else there.
    Observation& metadata() noexcept { return observation_; }

    std::uint64_t count() const { return count_; }
    int nchan() const { return type_.nchan; }
    int npol() const { return type_.npol; }

    //! Sample `i` of one channel and polarization, as it was generated.
    Complex value(std::uint64_t i, int chan, int pol) const { return value_(i, chan, pol); }

    //! Whether sample `i` is valid in every plane.
    bool valid(std::uint64_t i) const {
        for (int pol = 0; pol < type_.npol; ++pol) {
            for (int chan = 0; chan < type_.nchan; ++chan) {
                if (weights_[static_cast<std::size_t>(plane(i, chan, pol))] == 0) {
                    return false;
                }
            }
        }
        return true;
    }

private:
    static SignalType make_type(TimeLayout layout, int nchan, int npol) {
        SignalType type;
        type.domain = phasotron::Domain::Baseband;
        type.dtype = phasotron::DType::Float32;
        type.layout = layout;
        type.nbit = 32;
        type.nchan = nchan;
        type.npol = npol;
        type.ndim = 2;
        return type;
    }

    //! Where a part of a sample is stored, which follows the time layout.
    std::uint64_t index(std::uint64_t i, int chan, int pol, int part) const {
        const std::uint64_t uchan = static_cast<std::uint64_t>(chan);
        const std::uint64_t upol = static_cast<std::uint64_t>(pol);
        const std::uint64_t nchan_u = static_cast<std::uint64_t>(type_.nchan);
        if (type_.layout == TimeLayout::FPT) {
            return 2 * plane(i, chan, pol) + static_cast<std::uint64_t>(part);
        }
        return 2 * ((i * nchan_u + uchan) * static_cast<std::uint64_t>(type_.npol) + upol) +
               static_cast<std::uint64_t>(part);
    }

    //! Where the weight of a sample is stored; weights are always stored plane by plane.
    std::uint64_t plane(std::uint64_t i, int chan, int pol) const {
        return (static_cast<std::uint64_t>(pol) * static_cast<std::uint64_t>(type_.nchan) +
                static_cast<std::uint64_t>(chan)) *
                   count_ +
               i;
    }

    SignalType type_;
    Observation observation_;
    std::uint64_t count_;
    Value value_;
    std::vector<float> data_;
    std::vector<std::uint16_t> weights_;
};

//! Keeps what reaches the end of a flow: every sample with its weight, and when the first window
//! started.
class Recorder : public Node {
public:
    Contract contract(const SignalType& in, Observation&) const override {
        Contract contract;
        contract.out = in;
        return contract;
    }

    void process(const Signal& in, Signal&) override {
        if (data_.empty()) {
            type_ = in.type;
            data_.resize(static_cast<std::size_t>(in.type.planes()));
            weights_.resize(static_cast<std::size_t>(in.type.planes()));
            first_epoch_ = in.epoch;
        }
        for (int pol = 0; pol < in.type.npol; ++pol) {
            for (int chan = 0; chan < in.type.nchan; ++chan) {
                std::vector<float>& data = data_[plane(chan, pol)];
                std::vector<std::uint16_t>& weights = weights_[plane(chan, pol)];
                for (std::uint64_t j = 0; j < in.window.size(); ++j) {
                    const float* value = in.sample(static_cast<std::int64_t>(j), chan, pol);
                    for (int part = 0; part < type_.ndim; ++part) {
                        data.push_back(value[part]);
                    }
                    weights.push_back(in.weights.empty() ? 1 : *in.weight(static_cast<std::int64_t>(j), chan, pol));
                }
            }
        }
    }

    Complex sample(std::uint64_t i, int chan, int pol) const {
        const std::vector<float>& data = data_[plane(chan, pol)];
        return Complex(data[2 * i], data[2 * i + 1]);
    }
    std::uint16_t weight(std::uint64_t i, int chan, int pol) const { return weights_[plane(chan, pol)][i]; }
    const std::vector<std::uint16_t>& weights(int chan, int pol) const { return weights_[plane(chan, pol)]; }
    std::uint64_t count() const { return data_[0].size() / 2; }
    int nchan() const { return type_.nchan; }
    int npol() const { return type_.npol; }
    Mjd first_epoch() const { return first_epoch_; }
    const std::vector<float>& raw(int chan, int pol) const { return data_[plane(chan, pol)]; }

    //! Every recorded sample carries the weight that `valid` says, in every plane.
    bool weights_are(const std::vector<char>& valid) const {
        for (int pol = 0; pol < type_.npol; ++pol) {
            for (int chan = 0; chan < type_.nchan; ++chan) {
                const std::vector<std::uint16_t>& plane = weights_[this->plane(chan, pol)];
                for (std::size_t j = 0; j < valid.size(); ++j) {
                    if (plane[j] != (valid[j] ? 1 : 0)) {
                        return false;
                    }
                }
            }
        }
        return true;
    }

    //! The largest error of the recorded samples from `want` over the valid ones, and how many
    //! were looked at. The planes of `want` are (polarization, channel), `nchan` to a polarization,
    //! and output `j` is compared with the one `lag` samples before it.
    std::pair<double, std::uint64_t> worst(const std::vector<std::vector<Complex>>& want, int nchan,
                                           std::int64_t lag, const std::vector<char>& valid) const {
        double error = 0.0;
        std::uint64_t checked = 0;
        for (std::size_t plane = 0; plane < want.size(); ++plane) {
            const int chan = static_cast<int>(plane) % nchan;
            const int pol = static_cast<int>(plane) / nchan;
            for (std::size_t j = 0; j < valid.size(); ++j) {
                if (!valid[j]) {
                    continue;
                }
                error = std::max(error, std::abs(sample(j, chan, pol) -
                                                 want[plane][static_cast<std::size_t>(static_cast<std::int64_t>(j) - lag)]));
                ++checked;
            }
        }
        return std::make_pair(error, checked);
    }

private:
    std::size_t plane(int chan, int pol) const {
        return static_cast<std::size_t>(pol * type_.nchan + chan);
    }

    SignalType type_;
    std::vector<std::vector<float>> data_;
    std::vector<std::vector<std::uint16_t>> weights_;
    Mjd first_epoch_;
};

std::vector<std::vector<Complex>> input_of(const Voltages& source) {
    std::vector<std::vector<Complex>> input(static_cast<std::size_t>(source.nchan() * source.npol()),
                                            std::vector<Complex>(source.count()));
    for (int pol = 0; pol < source.npol(); ++pol) {
        for (int chan = 0; chan < source.nchan(); ++chan) {
            std::vector<Complex>& plane = input[static_cast<std::size_t>(pol * source.nchan() + chan)];
            for (std::uint64_t i = 0; i < source.count(); ++i) {
                plane[i] = source.value(i, chan, pol);
            }
        }
    }
    return input;
}

//! A flow run: the plan, and what its last node recorded. The plan owns the recorder.
struct Run {
    std::unique_ptr<Plan> plan;
    Recorder* recorder = nullptr;
};

} // namespace testkit
