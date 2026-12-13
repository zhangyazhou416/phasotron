#include "phasotron/ops/convolve.hpp"

#include "internal/fft.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>

namespace phasotron {

namespace {

//! The largest FFT that is asked for: its two scratch buffers take 16 bytes a sample.
constexpr std::uint64_t kMaxNfft = 1u << 28;

//! What an FFT of `nfft` samples costs per sample of a long stream when `discarded` samples of
//! every transformed segment are thrown away: n log n over the n - discarded that are kept.
double cost_per_sample(double nfft, double discarded) {
    return nfft * std::log(nfft) / (nfft - discarded);
}

//! The power of two that costs the least, by the measure above. dspsr's rule (optimize_fft.c):
//! start with the shortest one that leaves a sample of each segment, and double for as long as
//! the cost does not go up.
std::uint64_t optimal_nfft(std::uint64_t discarded) {
    std::uint64_t nfft = 1;
    while (nfft <= discarded) {
        nfft *= 2;
    }
    double best = cost_per_sample(static_cast<double>(nfft), static_cast<double>(discarded));
    for (std::uint64_t n = 2 * nfft; n <= kMaxNfft; n *= 2) {
        const double cost = cost_per_sample(static_cast<double>(n), static_cast<double>(discarded));
        if (cost > best) {
            break;
        }
        nfft = n;
        best = cost;
    }
    return nfft;
}

//! How many steps before its block of outputs the segment of the block starts. One is enough
//! unless more of the impulse response follows its reference time than a step holds.
std::uint64_t segments_back(std::uint64_t step, std::uint64_t after) {
    std::uint64_t back = 1;
    while (after > back * step) {
        ++back;
    }
    return back;
}

//! Copy `count` complex samples that lie `stride` floats apart onto `count` adjacent ones.
void gather(const float* from, std::int64_t stride, float* to, std::int64_t count) {
    if (stride == 2) {
        std::memcpy(to, from, static_cast<std::size_t>(2 * count) * sizeof(float));
        return;
    }
    for (std::int64_t i = 0; i < count; ++i, from += stride, to += 2) {
        to[0] = from[0];
        to[1] = from[1];
    }
}

//! gather() the other way round.
void scatter(const float* from, float* to, std::int64_t stride, std::int64_t count) {
    if (stride == 2) {
        std::memcpy(to, from, static_cast<std::size_t>(2 * count) * sizeof(float));
        return;
    }
    for (std::int64_t i = 0; i < count; ++i, from += 2, to += stride) {
        to[0] = from[0];
        to[1] = from[1];
    }
}

//! Multiply the `nfft` complex values of `values` by those of `factors`, all interleaved floats.
void multiply(float* values, const float* factors, std::uint64_t nfft) {
    for (std::uint64_t k = 0; k < 2 * nfft; k += 2) {
        const float re = values[k];
        const float im = values[k + 1];
        values[k] = re * factors[k] - im * factors[k + 1];
        values[k + 1] = re * factors[k + 1] + im * factors[k];
    }
}

} // namespace

Convolve::Convolve(std::vector<std::shared_ptr<const Response>> responses, std::uint64_t nfft,
                   std::string id)
    : responses_(std::move(responses)), nfft_requested_(nfft), id_(std::move(id)) {
    if (responses_.empty()) {
        throw Error(ErrorCode::InvalidArgument, id_ + ": a convolution needs a response");
    }
}

Contract Convolve::contract(const SignalType& in, Observation& meta) const {
    if (in.domain != Domain::Baseband) {
        throw TypeMismatch(Domain::Baseband, in, id_);
    }
    require_float(in, id_);
    if (in.ndim != 2) {
        throw Error(ErrorCode::NotImplemented,
                    id_ + ": input of " + std::to_string(in.ndim) +
                        " values per sample is not supported yet; the convolution needs complex voltages, two");
    }

    const double rate = meta.rate_hz * static_cast<double>(in.rate.p) / static_cast<double>(in.rate.q);
    impulse_ = Impulse{};
    std::uint64_t fixed = 0;
    for (const auto& response : responses_) {
        const Impulse part = response->impulse(meta, in.nchan, rate);
        impulse_.before += part.before;
        impulse_.after += part.after;
        if (response->nfft() != 0 && response->nfft() != fixed) {
            if (fixed != 0) {
                throw Error(ErrorCode::InvalidArgument,
                            id_ + ": the responses are defined for different lengths of FFT, " +
                                std::to_string(fixed) + " and " + std::to_string(response->nfft()));
            }
            fixed = response->nfft();
        }
    }

    nfft_ = nfft_requested_ != 0   ? nfft_requested_
            : fixed != 0           ? fixed
                                   : optimal_nfft(impulse_.total());
    if (nfft_ > kMaxNfft) {
        throw Error(ErrorCode::InvalidArgument,
                    id_ + ": nfft=" + std::to_string(nfft_) + " is longer than the " +
                        std::to_string(kMaxNfft) + " supported");
    }
    if (fixed != 0 && fixed != nfft_) {
        throw Error(ErrorCode::InvalidArgument,
                    id_ + ": nfft=" + std::to_string(nfft_) + " does not suit the response, which is defined for " +
                        std::to_string(fixed));
    }
    if (nfft_ <= impulse_.total()) {
        throw Error(ErrorCode::InvalidArgument,
                    id_ + ": nfft=" + std::to_string(nfft_) +
                        " leaves no output of a segment: it has to be longer than the " +
                        std::to_string(impulse_.total()) + " samples the impulse response spreads over");
    }
    const std::uint64_t step = nfft_ - impulse_.total();
    const std::uint64_t back = segments_back(step, impulse_.after);

    // One factor per FFT bin per channel: the product of what each response makes of that
    // frequency.
    const double width = meta.bandwidth_mhz / static_cast<double>(in.nchan);
    kernel_.assign(static_cast<std::size_t>(in.nchan) * static_cast<std::size_t>(nfft_) * 2, 0.0f);
    std::vector<std::complex<double>> factors(static_cast<std::size_t>(nfft_), std::complex<double>(1.0, 0.0));
    for (int chan = 0; chan < in.nchan; ++chan) {
        std::fill(factors.begin(), factors.end(), std::complex<double>(1.0, 0.0));
        const Channel channel{chan, meta.frequency_mhz(chan, in.nchan), width};
        for (const auto& response : responses_) {
            response->build(meta, channel, nfft_, factors.data());
        }
        float* into = kernel_.data() + static_cast<std::size_t>(chan) * static_cast<std::size_t>(nfft_) * 2;
        for (std::uint64_t k = 0; k < nfft_; ++k) {
            into[2 * k] = static_cast<float>(factors[static_cast<std::size_t>(k)].real());
            into[2 * k + 1] = static_cast<float>(factors[static_cast<std::size_t>(k)].imag());
        }
    }
    for (const auto& response : responses_) {
        response->rewrite(meta);
    }

    Contract contract;
    contract.out = in;
    contract.lookback = back * step;
    contract.alignment = step;
    contract.delay = static_cast<double>(back * step - impulse_.after) / rate;
    // The runtime's rule that an output is valid where the last `lookback` inputs are does not
    // fit: an output reaches as far ahead of itself as its segment does.
    contract.weights = WeightRule::Recompute;
    return contract;
}

void Convolve::process(const Signal& in, Signal& out) {
    const std::int64_t count = static_cast<std::int64_t>(in.window.size());
    const std::int64_t nfft = static_cast<std::int64_t>(nfft_);
    const std::uint64_t span = static_cast<std::uint64_t>(nfft) - impulse_.total();
    const std::int64_t step = static_cast<std::int64_t>(span);
    const std::int64_t back = static_cast<std::int64_t>(segments_back(span, impulse_.after));
    const std::int64_t in_stride = static_cast<std::int64_t>(in.sample_stride());
    const std::int64_t out_stride = static_cast<std::int64_t>(out.sample_stride());
    const unsigned length = static_cast<unsigned>(nfft_);
    const std::size_t wide = static_cast<std::size_t>(2 * nfft);
    const std::size_t bins = static_cast<std::size_t>(nfft);

    // Scratch for one segment at a time, belonging to this call: process() may run on several
    // threads at once.
    std::vector<float> segment(wide), spectrum(wide);

    for (int chan = 0; chan < in.type.nchan; ++chan) {
        const float* response = kernel_.data() + 2 * static_cast<std::size_t>(chan) * bins;
        for (int pol = 0; pol < in.type.npol; ++pol) {
            // Every block of `step` outputs is cut from the cyclical convolution of the `nfft`
            // inputs that start `back` steps before the block; output j of the block is sample
            // `after` + j of it, which is the linear convolution there.
            for (std::int64_t first = 0; first < count; first += step) {
                const std::int64_t start = first - back * step;
                // What lies past the end of the stream is made zero, as the history before its
                // start is.
                const std::int64_t have = std::min(nfft, count - start);
                gather(in.sample(start, chan, pol), in_stride, segment.data(), have);
                std::fill(segment.begin() + 2 * static_cast<std::size_t>(have), segment.end(), 0.0f);
                fft::complex_to_complex(segment.data(), spectrum.data(), length);
                multiply(spectrum.data(), response, nfft_);
                fft::inverse_complex_to_complex(spectrum.data(), segment.data(), length);
                const std::int64_t kept = std::min(step, count - first);
                scatter(segment.data() + 2 * static_cast<std::int64_t>(impulse_.after),
                        out.sample(first, chan, pol), out_stride, kept);

                // The block is worth as much as its whole segment: nothing when the segment
                // reaches past the end of the stream, otherwise the least of its samples.
                if (!out.weights.empty()) {
                    std::uint16_t weight = have == nfft ? 1 : 0;
                    for (std::int64_t i = start; i < start + have && !in.weights.empty(); ++i) {
                        weight = std::min(weight, *in.weight(i, chan, pol));
                    }
                    std::fill_n(out.weight(first, chan, pol), static_cast<std::size_t>(kept), weight);
                }
            }
        }
    }
}

} // namespace phasotron
