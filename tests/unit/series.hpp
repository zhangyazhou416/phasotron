#pragma once
//
// A detected stream of float32 samples, for the tests of the nodes that reduce a stream: the
// fold and the archive writer.
//

#include "phasotron/io/source.hpp"

#include <algorithm>
#include <cstdint>
#include <functional>
#include <vector>

namespace testkit {

using phasotron::BufferRef;
using phasotron::Domain;
using phasotron::Mjd;
using phasotron::Observation;
using phasotron::Signal;
using phasotron::SignalState;
using phasotron::SignalType;
using phasotron::Space;
using phasotron::TimeLayout;
using phasotron::Window;

//! A detected stream of float32 samples: `value` everywhere, one per (pol, chan) and sample.
class Series : public phasotron::Source {
public:
    using Value = std::function<float(int chan, int pol, std::uint64_t i)>;
    using Weight = std::function<std::uint16_t(int chan, int pol, std::uint64_t i)>;

    Series(TimeLayout layout, int nchan, int npol, Mjd start, double rate, std::uint64_t count, Value value,
           Weight weight = {})
        : type_(make_type(layout, nchan, npol)), start_(start), rate_(rate), count_(count),
          value_(std::move(value)), weight_(std::move(weight)) {
        observation_.rate_hz = rate;
        observation_.start_time = start;
        observation_.state = npol == 1 ? SignalState::Intensity : SignalState::PPQQ;
        const std::uint64_t frame = type_.planes();
        data_.resize(static_cast<std::size_t>(count * frame));
        weights_.resize(static_cast<std::size_t>(count * frame), 1);
        for (std::uint64_t i = 0; i < count; ++i) {
            for (int pol = 0; pol < npol; ++pol) {
                for (int chan = 0; chan < nchan; ++chan) {
                    data_[static_cast<std::size_t>(index(i, chan, pol))] = value_(chan, pol, i);
                    if (weight_) {
                        weights_[static_cast<std::size_t>(plane(i, chan, pol))] = weight_(chan, pol, i);
                    }
                }
            }
        }
    }

    const SignalType& info() const override { return type_; }
    const Observation& observation() const override { return observation_; }

    //! What the stream will say of itself: fill in what the test wants to see written back.
    Observation& metadata() noexcept { return observation_; }
    phasotron::SourceCaps caps() const override { return phasotron::SourceCaps{true, false, 1}; }
    std::uint64_t total_samples() const override { return count_; }

    bool read(std::uint64_t sample, std::uint64_t count, Signal& out) override {
        if (sample >= count_) {
            return false;
        }
        count = std::min(count, count_ - sample);
        const std::uint64_t frame = type_.planes();
        out.type = type_;
        out.observation = &observation_;
        out.window = Window{sample, sample + count};
        out.epoch = start_.add_seconds(static_cast<double>(sample) / rate_);
        if (type_.layout == TimeLayout::FPT) {
            // Planes are stored back to back, so one base offset addresses every plane at once.
            out.data = BufferRef{data_.data() + static_cast<std::size_t>(sample),
                                 static_cast<std::size_t>(count * frame) * sizeof(float), Space::Host};
            out.plane_stride = count_;
        } else {
            out.data = BufferRef{data_.data() + static_cast<std::size_t>(sample * frame),
                                 static_cast<std::size_t>(count * frame) * sizeof(float), Space::Host};
        }
        if (weight_) {
            out.weights = BufferRef{weights_.data() + static_cast<std::size_t>(sample),
                                    static_cast<std::size_t>(count * frame) * sizeof(std::uint16_t), Space::Host};
            out.weight_stride = count_;
        }
        return true;
    }

    Mjd start() const { return start_; }
    double rate() const { return rate_; }
    int nchan() const { return type_.nchan; }
    int npol() const { return type_.npol; }
    float sample_value(std::uint64_t i, int chan, int pol) const { return value_(chan, pol, i); }
    std::uint16_t sample_weight(std::uint64_t i, int chan, int pol) const {
        return weight_ ? weights_[static_cast<std::size_t>(plane(i, chan, pol))] : 1;
    }

private:
    static SignalType make_type(TimeLayout layout, int nchan, int npol) {
        SignalType type;
        type.domain = Domain::Detected;
        type.dtype = phasotron::DType::Float32;
        type.layout = layout;
        type.nbit = 32;
        type.nchan = nchan;
        type.npol = npol;
        type.ndim = 1;
        return type;
    }

    //! Where a sample is stored: polarization by polarization and channel by channel in FPT,
    //! channel by channel and polarization by polarization within each sample in TFP.
    std::uint64_t index(std::uint64_t i, int chan, int pol) const {
        const std::uint64_t frame = type_.planes();
        const std::uint64_t uchan = static_cast<std::uint64_t>(chan);
        const std::uint64_t upol = static_cast<std::uint64_t>(pol);
        if (type_.layout == TimeLayout::FPT) {
            return (upol * static_cast<std::uint64_t>(type_.nchan) + uchan) * count_ + i;
        }
        return i * frame + uchan * static_cast<std::uint64_t>(type_.npol) + upol;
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
    Mjd start_;
    double rate_;
    std::uint64_t count_;
    Value value_;
    Weight weight_;
    std::vector<float> data_;
    std::vector<std::uint16_t> weights_;
};

} // namespace testkit
