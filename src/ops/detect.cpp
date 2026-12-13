#include "phasotron/ops/detect.hpp"

#include <algorithm>
#include <cstring>
#include <utility>

namespace phasotron {

namespace {

//! A detection mode and the name it goes by on the command line.
struct ModeName {
    DetectMode mode;
    const char* name;
};

constexpr ModeName kModes[] = {
    {DetectMode::Intensity, "intensity"}, {DetectMode::PPQQ, "ppqq"},
    {DetectMode::PP, "pp"},               {DetectMode::QQ, "qq"},
    {DetectMode::Power, "power"},         {DetectMode::Coherence, "coherence"},
    {DetectMode::Stokes, "stokes"},
};

//! Copy the valid region of `from` to `to`. Both carry the same type, weights included.
void copy_valid(const Signal& from, Signal& to) {
    const std::size_t count = static_cast<std::size_t>(from.window.size());
    if (from.type.layout == TimeLayout::TFP) {
        // Consecutive samples are contiguous.
        std::memcpy(to.sample(0), from.sample(0),
                    count * static_cast<std::size_t>(from.sample_stride()) * sizeof(float));
    } else {
        const std::size_t bytes = count * static_cast<std::size_t>(from.type.ndim) * sizeof(float);
        for (int pol = 0; pol < from.type.npol; ++pol) {
            for (int chan = 0; chan < from.type.nchan; ++chan) {
                std::memcpy(to.sample(0, chan, pol), from.sample(0, chan, pol), bytes);
            }
        }
    }
    if (!from.weights.empty()) {
        const std::size_t bytes = count * sizeof(std::uint16_t);
        for (int pol = 0; pol < from.type.npol; ++pol) {
            for (int chan = 0; chan < from.type.nchan; ++chan) {
                std::memcpy(to.weight(0, chan, pol), from.weight(0, chan, pol), bytes);
            }
        }
    }
}

} // namespace

std::string to_string(DetectMode mode) {
    for (const ModeName& entry : kModes) {
        if (entry.mode == mode) {
            return entry.name;
        }
    }
    return "unknown";
}

DetectMode detect_mode(const std::string& name) {
    for (const ModeName& entry : kModes) {
        if (name == entry.name) {
            return entry.mode;
        }
    }
    throw Error(ErrorCode::InvalidArgument, "unknown detection mode '" + name + "'");
}

Detect::Detect(DetectMode mode, std::string id) : mode_(mode), id_(std::move(id)) {}

Contract Detect::contract(const SignalType& in, Observation& meta) const {
    Contract contract;
    contract.out = in;
    if (in.domain == Domain::Detected) {
        // Nothing left to detect, whatever the mode asks for.
        return contract;
    }
    // Anything but baseband, raw data included, is reported as a type mismatch, so that the
    // planner can insert what is missing.
    if (in.domain != Domain::Baseband) {
        throw TypeMismatch(Domain::Baseband, in, id_);
    }
    require_float(in, id_);

    // One polarization has nothing to combine with: every mode gives its power.
    SignalState state = SignalState::PP;
    int npol = 1;
    if (in.npol != 1) {
        const bool pair = mode_ == DetectMode::PPQQ || mode_ == DetectMode::QQ ||
                          mode_ == DetectMode::Coherence || mode_ == DetectMode::Stokes;
        const bool polarimetry = mode_ == DetectMode::Coherence || mode_ == DetectMode::Stokes;
        if (pair && in.npol != 2) {
            throw Error(ErrorCode::InvalidArgument, id_ + ": mode '" + to_string(mode_) +
                                                        "' needs two polarizations, the input has " +
                                                        std::to_string(in.npol));
        }
        if (!pair && in.npol > 2) {
            throw Error(ErrorCode::InvalidArgument,
                        id_ + ": mode '" + to_string(mode_) + "' is defined for one or two polarizations, the input has " +
                            std::to_string(in.npol));
        }
        if (polarimetry && in.ndim != 2) {
            throw Error(ErrorCode::InvalidArgument,
                        id_ + ": mode '" + to_string(mode_) +
                            "' needs analytic input, two values per sample; the input has " + std::to_string(in.ndim));
        }
        switch (mode_) {
            case DetectMode::Intensity: state = SignalState::Intensity; break;
            case DetectMode::PPQQ:      state = SignalState::PPQQ; npol = 2; break;
            case DetectMode::PP:        break;
            case DetectMode::QQ:        state = SignalState::QQ; break;
            case DetectMode::Power:     state = SignalState::NthPower; break;
            case DetectMode::Coherence: state = SignalState::Coherence; npol = 4; break;
            case DetectMode::Stokes:    state = SignalState::Stokes; npol = 4; break;
        }
    }

    contract.out.domain = Domain::Detected;
    contract.out.npol = npol;
    contract.out.ndim = 1;
    // Weights need no more than a copy when each output has a polarization of its own.
    contract.weights = npol == in.npol ? WeightRule::PassThrough : WeightRule::Recompute;
    meta.state = state;
    return contract;
}

void Detect::process(const Signal& in, Signal& out) {
    if (in.type.domain == Domain::Detected) {
        copy_valid(in, out);
        return;
    }

    const std::int64_t count = static_cast<std::int64_t>(in.window.size());
    const int nchan = in.type.nchan;
    const int npol = in.type.npol;
    const int ndim = in.type.ndim;
    const std::int64_t stride = static_cast<std::int64_t>(in.sample_stride());
    const std::int64_t out_stride = static_cast<std::int64_t>(out.sample_stride());

    // Outside polarimetry every output is a sum of squares over some of the polarizations: all
    // of them, or the first polarization of this output (the second one for QQ, which is the only
    // one when there is just one polarization).
    const bool every = mode_ == DetectMode::Intensity || mode_ == DetectMode::Power;
    const int feeders = every ? npol : 1;
    const auto first_of = [this, npol](int output) {
        return mode_ == DetectMode::PPQQ ? output : mode_ == DetectMode::QQ && npol > 1 ? 1 : 0;
    };
    // With two complex polarizations, the products of one with the conjugate of the other can be
    // formed as well.
    const bool polarimetry = npol > 1 && (mode_ == DetectMode::Coherence || mode_ == DetectMode::Stokes);

    for (int chan = 0; chan < nchan; ++chan) {
        if (polarimetry) {
            // Two complex polarizations: the power of each, and the real and imaginary parts of
            // the product of one with the conjugate of the other.
            const float* p = in.sample(0, chan, 0);
            const float* q = in.sample(0, chan, 1);
            float* pp = out.sample(0, chan, 0);
            float* qq = out.sample(0, chan, 1);
            float* re = out.sample(0, chan, 2);
            float* im = out.sample(0, chan, 3);
            const bool stokes = mode_ == DetectMode::Stokes;
            for (std::int64_t s = 0; s < count;
                 ++s, p += stride, q += stride, pp += out_stride, qq += out_stride, re += out_stride, im += out_stride) {
                const float p_r = p[0];
                const float p_i = p[1];
                const float q_r = q[0];
                const float q_i = q[1];
                const float p_power = p_r * p_r + p_i * p_i;
                const float q_power = q_r * q_r + q_i * q_i;
                if (stokes) {
                    *pp = p_power + q_power;
                    *qq = p_power - q_power;
                } else {
                    *pp = p_power;
                    *qq = q_power;
                }
                *re = stokes ? 2.0f * (p_r * q_r + p_i * q_i) : p_r * q_r + p_i * q_i;
                *im = stokes ? 2.0f * (p_r * q_i - p_i * q_r) : p_r * q_i - p_i * q_r;
            }
            continue;
        }

        for (int o = 0; o < out.type.npol; ++o) {
            const int first = first_of(o);
            float* into = out.sample(0, chan, o);
            for (std::int64_t s = 0; s < count; ++s, into += out_stride) {
                float sum = 0.0f;
                for (int feeder = 0; feeder < feeders; ++feeder) {
                    const float* value = in.sample(s, chan, first + feeder);
                    for (int d = 0; d < ndim; ++d) {
                        sum += value[d] * value[d];
                    }
                }
                *into = mode_ == DetectMode::Power ? sum * sum : sum;
            }
        }
    }

    // An output formed from several polarizations is valid only where each of them is.
    if (out.type.npol != npol && !out.weights.empty()) {
        for (int o = 0; o < out.type.npol; ++o) {
            const int first = first_of(o);
            for (int chan = 0; chan < nchan; ++chan) {
                for (std::int64_t s = 0; s < count; ++s) {
                    std::uint16_t weight = *in.weight(s, chan, first);
                    for (int feeder = 1; feeder < feeders; ++feeder) {
                        weight = std::min(weight, *in.weight(s, chan, first + feeder));
                    }
                    *out.weight(s, chan, o) = weight;
                }
            }
        }
    }
}

} // namespace phasotron
