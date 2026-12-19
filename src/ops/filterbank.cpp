#include "phasotron/ops/filterbank.hpp"

#include "internal/fft.hpp"
#include "internal/fft_length.hpp"
#include "internal/sample_copy.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <utility>
#include <vector>

namespace phasotron {

namespace {

using detail::gather;
using detail::multiply;
using detail::optimal_resolution;
using detail::scatter;
using detail::segments_back;

constexpr double kPi = 3.14159265358979323846;

//! The windows there are, by the names dspsr gives them. "none" and "top_hat" are no window.
constexpr const char* const kTapers[] = {"none", "top_hat", "hanning", "welch", "bartlett"};

//! The window of `length` samples that the taper `name` is, built as dspsr's Apodization builds
//! it; empty when there is none.
std::vector<float> taper(const std::string& name, std::uint64_t length) {
    if (name == "none" || name == "top_hat") {
        return {};
    }
    std::vector<float> window(static_cast<std::size_t>(length), 1.0f);
    // The window of a single sample could only be one.
    if (length < 2) {
        return window;
    }
    const double n = static_cast<double>(length);
    for (std::uint64_t i = 0; i < length; ++i) {
        const std::size_t at = static_cast<std::size_t>(i);
        if (name == "hanning") {
            window[at] = static_cast<float>(0.5 * (1.0 - std::cos(2.0 * kPi * static_cast<double>(i) / (n - 1.0))));
        } else {
            // Welch and Bartlett are worked out in float, as the window is applied.
            const float middle = static_cast<float>(0.5 * (n - 1.0));
            const float reach = static_cast<float>(0.5 * (name == "welch" ? n + 1.0 : n - 1.0));
            const float scaled = (static_cast<float>(i) - middle) / reach;
            window[at] =
                static_cast<float>(1.0 - static_cast<double>(name == "welch" ? scaled * scaled : std::fabs(scaled)));
        }
    }
    return window;
}

} // namespace

Filterbank::Filterbank(int nchan, std::string taper_name, std::string id)
    : Filterbank(nchan, {}, std::move(taper_name), 0, std::move(id)) {}

Filterbank::Filterbank(int nchan, std::vector<std::shared_ptr<const Response>> responses,
                       std::string taper_name, std::uint64_t nfft, std::string id)
    : nchan_(nchan), responses_(std::move(responses)), taper_(std::move(taper_name)),
      nfft_requested_(nfft), id_(std::move(id)) {
    for (const char* known : kTapers) {
        if (taper_ == known) {
            return;
        }
    }
    std::string list;
    for (const char* known : kTapers) {
        list += list.empty() ? "" : ", ";
        list += known;
    }
    throw Error(ErrorCode::InvalidArgument, id_ + ": taper '" + taper_ + "' is not one of " + list);
}

std::uint64_t Filterbank::outputs_of(const Contract& contract, std::uint64_t inputs) const {
    const std::uint64_t outputs = Node::outputs_of(contract, inputs);
    if (impulse_.total() == 0) {
        return outputs;
    }
    // The outputs of a block all come from the same segment, which ends no later than the block
    // does in the input: a block whose inputs the window holds is made whole, though the window
    // ends before the place its last outputs line up with.
    const std::uint64_t kept = nfft_ - impulse_.total();
    return (outputs + kept - 1) / kept * kept;
}

Contract Filterbank::contract(const SignalType& in, Observation& meta) const {
    if (in.domain != Domain::Baseband) {
        throw TypeMismatch(Domain::Baseband, in, id_);
    }
    require_float(in, id_);
    if (in.ndim != 1 && in.ndim != 2) {
        throw Error(ErrorCode::NotImplemented,
                    id_ + ": input of " + std::to_string(in.ndim) +
                        " values per sample is not supported; the filterbank takes real (1) or complex (2) voltages");
    }
    const bool nyquist = in.ndim == 1;
    if (nchan_ <= 0 || nchan_ % in.nchan != 0) {
        throw Error(ErrorCode::InvalidArgument,
                    id_ + ": n=" + std::to_string(nchan_) + " is not a positive multiple of the " +
                        std::to_string(in.nchan) + " input channels");
    }
    const std::uint64_t split = static_cast<std::uint64_t>(nchan_ / in.nchan);
    const double rate = meta.rate_hz * static_cast<double>(in.rate.p) / static_cast<double>(in.rate.q);
    // Real (Nyquist) input needs twice as many input samples per block: dspsr's forward
    // transform is a real-to-complex FFT of length 2 * split * nfft.
    const std::uint64_t factor = nyquist ? 2 : 1;

    // How far the responses spread over the channels the block is split into, at their rate. They
    // act on the band as a whole, whichever channel of the input a block is cut from.
    impulse_ = Impulse{};
    std::uint64_t fixed = 0;
    if (!responses_.empty()) {
        Observation band = meta;
        band.frequencies_mhz.clear();
        for (const auto& response : responses_) {
            const Impulse part =
                response->impulse(band, nchan_, rate / static_cast<double>(split * factor));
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
    }

    // Without a response one bin is a channel; with one, as many as cost the least per output,
    // for the sake of the extra transform of every channel.
    nfft_ = nfft_requested_ != 0   ? nfft_requested_
            : responses_.empty()   ? 1
            : fixed != 0           ? fixed
                                   : optimal_resolution(split, impulse_.total());
    if (nfft_ > detail::kMaxFft) {
        throw Error(ErrorCode::InvalidArgument,
                    id_ + ": nfft=" + std::to_string(nfft_) + " is longer than the " +
                        std::to_string(detail::kMaxFft) + " supported");
    }
    const std::uint64_t block = factor * split * nfft_;
    if (block > detail::kMaxFft) {
        throw Error(ErrorCode::InvalidArgument,
                    id_ + ": " + std::to_string(split) + " channels for each input channel, of " +
                        std::to_string(nfft_) + " bins each, take a FFT of " + std::to_string(block) +
                        " samples, more than the " + std::to_string(detail::kMaxFft) + " supported");
    }
    if (nfft_ <= impulse_.total()) {
        throw Error(ErrorCode::InvalidArgument,
                    id_ + ": nfft=" + std::to_string(nfft_) +
                        " leaves no output of a segment: it has to be longer than the " +
                        std::to_string(impulse_.total()) + " samples the impulse response spreads over");
    }
    window_ = taper(taper_, block);

    // Channel s of an input channel sits at the centre of its band, s - split/2 channel widths
    // along the band from where it starts.
    const double width = meta.bandwidth_mhz / in.nchan;
    const double step = width / static_cast<double>(split);
    const double below = static_cast<double>(split / 2) * step;
    const double shift = static_cast<double>(nfft_ / 2) / static_cast<double>(nfft_) * step;
    std::vector<double> frequencies(static_cast<std::size_t>(nchan_), 0.0);
    for (int chan = 0; chan < in.nchan; ++chan) {
        const double base = meta.frequency_mhz(chan, in.nchan) - below + shift;
        for (std::uint64_t s = 0; s < split; ++s) {
            frequencies[static_cast<std::size_t>(chan) * static_cast<std::size_t>(split) +
                        static_cast<std::size_t>(s)] = base + static_cast<double>(s) * step;
        }
    }
    meta.frequencies_mhz = std::move(frequencies);

    // One factor per bin of every output channel: the product of what each response makes of that
    // frequency.
    kernel_.clear();
    if (!responses_.empty()) {
        kernel_.assign(static_cast<std::size_t>(nchan_) * static_cast<std::size_t>(nfft_) * 2, 0.0f);
        std::vector<std::complex<double>> factors(static_cast<std::size_t>(nfft_), std::complex<double>(1.0, 0.0));
        for (int channel = 0; channel < nchan_; ++channel) {
            std::fill(factors.begin(), factors.end(), std::complex<double>(1.0, 0.0));
            // The bins of a channel run from its one edge to the other.
            const Channel band{channel, meta.frequencies_mhz[static_cast<std::size_t>(channel)], step, false};
            for (const auto& response : responses_) {
                response->build(meta, band, nfft_, factors.data());
            }
            float* into = kernel_.data() + static_cast<std::size_t>(channel) * static_cast<std::size_t>(nfft_) * 2;
            for (std::uint64_t k = 0; k < nfft_; ++k) {
                into[2 * k] = static_cast<float>(factors[static_cast<std::size_t>(k)].real());
                into[2 * k + 1] = static_cast<float>(factors[static_cast<std::size_t>(k)].imag());
            }
        }
    }
    for (const auto& response : responses_) {
        response->rewrite(meta);
    }

    const std::uint64_t kept = nfft_ - impulse_.total();
    const std::uint64_t stride = block - factor * impulse_.total() * split;
    // Without a response a block needs no more than its own samples, so the blocks are the blocks
    // of outputs and the output is not delayed.
    const std::uint64_t back = segments_back(kept, impulse_.total());
    Contract contract;
    contract.out = in;
    // Nyquist real input → complex (analytic) output, two values per sample.
    if (nyquist) {
        contract.out.ndim = 2;
        meta.state = SignalState::Analytic;
    }
    contract.out.nchan = nchan_;
    contract.ratio = make_rational(kept, stride);
    contract.out.rate = in.rate * contract.ratio;
    contract.alignment = stride;
    contract.min_window = stride;
    contract.lookback = back * stride;
    contract.delay = static_cast<double>(back * kept - impulse_.after) /
                     (rate * static_cast<double>(kept) / static_cast<double>(stride));
    // An output depends on its whole segment, on samples after its own place included, so the
    // rule that an output is worth what the `lookback` samples before it are does not fit.
    contract.weights = WeightRule::Recompute;
    return contract;
}

void Filterbank::process(const Signal& in, Signal& out) {
    const std::int64_t count = static_cast<std::int64_t>(in.window.size());
    const std::int64_t outputs = static_cast<std::int64_t>(out.window.size());
    const std::int64_t split = static_cast<std::int64_t>(nchan_ / in.type.nchan);
    const bool nyquist = in.type.ndim == 1;
    const std::int64_t factor = nyquist ? 2 : 1;
    const std::int64_t nfft = static_cast<std::int64_t>(nfft_);
    const std::int64_t block = factor * split * nfft;
    const std::int64_t spread = static_cast<std::int64_t>(impulse_.total());
    const std::int64_t kept = nfft - spread;
    const std::int64_t stride = block - factor * spread * split;
    const std::int64_t back = static_cast<std::int64_t>(segments_back(kept, impulse_.total()));
    const std::int64_t half = (split + 1) / 2;
    const std::int64_t in_stride = static_cast<std::int64_t>(in.sample_stride());
    const std::int64_t out_stride = static_cast<std::int64_t>(out.sample_stride());
    const unsigned length = static_cast<unsigned>(block);
    const std::size_t wide = static_cast<std::size_t>(2 * block);
    const std::size_t bins = static_cast<std::size_t>(nfft);
    // Dividing by the square root of the length keeps the power: that of the block for the one
    // sample a channel takes from a block of one bin, and that of the block and of the channel
    // together for the nfft samples it takes from a longer one.
    const float gain = static_cast<float>(1.0 / std::sqrt(static_cast<double>(block)));
    const float channel_gain =
        static_cast<float>(std::sqrt(static_cast<double>(nfft_) / static_cast<double>(block)));

    // Scratch for one block at a time, belonging to this call: process() may run on several
    // threads at once.
    std::vector<float> segment(wide), spectrum(wide), untransformed(2 * bins);

    for (int chan = 0; chan < in.type.nchan; ++chan) {
        const int first_channel = chan * static_cast<int>(split);
        for (int pol = 0; pol < in.type.npol; ++pol) {
            // The FFT of each block of split * nfft samples gives nfft samples of every channel
            // the input channel becomes. A block of kept outputs is cut from the block that starts
            // `back` steps before it; sample `after` on of a channel is the linear convolution
            // there.
            for (std::int64_t first = 0; first < outputs; first += kept) {
                const std::int64_t start = first * split * factor - back * stride;
                // What lies before the start of the stream or past its end is made zero.
                const std::int64_t have = std::min(block, count - start);
                if (nyquist) {
                    // Real input: gather `have` real samples, zero-pad to the FFT length and
                    // transform with a real-to-complex FFT (dspsr's frc1d of length 2*split*nfft).
                    const float* src = in.sample(start, chan, pol);
                    for (std::int64_t i = 0; i < have; ++i) {
                        segment[i] = src[i * in_stride];
                    }
                    std::fill(segment.begin() + have, segment.begin() + block, 0.0f);
                    for (std::size_t i = 0; i < window_.size(); ++i) {
                        segment[i] *= window_[i];
                    }
                    fft::real_to_complex(segment.data(), spectrum.data(), length);
                } else {
                    gather(in.sample(start, chan, pol), in_stride, segment.data(), have);
                    std::fill(segment.begin() + 2 * static_cast<std::size_t>(have), segment.end(), 0.0f);
                    for (std::size_t i = 0; i < window_.size(); ++i) {
                        segment[2 * i] *= window_[i];
                        segment[2 * i + 1] *= window_[i];
                    }
                    fft::complex_to_complex(segment.data(), spectrum.data(), length);
                }

                // The outputs of a block are worth as much as its segment: nothing when it lies
                // not wholly in the stream, otherwise the least of its samples.
                std::uint16_t weight = have == block ? 1 : 0;
                for (std::int64_t i = start; i < start + have && !in.weights.empty(); ++i) {
                    weight = std::min(weight, *in.weight(i, chan, pol));
                }
                const std::int64_t made = std::min(kept, outputs - first);
                for (std::int64_t s = 0; s < split; ++s) {
                    // Complex input: channel s takes the FFT bin group ((s + half) % split).
                    // Nyquist input: the real-to-complex FFT runs from one edge of the band to the
                    // other, so channel s takes consecutive groups s*nfft.
                    const std::int64_t group = nyquist ? s : ((s + half) % split);
                    float* values = spectrum.data() + 2 * static_cast<std::size_t>(group * nfft);
                    const int channel_index = first_channel + static_cast<int>(s);
                    if (!kernel_.empty()) {
                        multiply(values, kernel_.data() + 2 * static_cast<std::size_t>(channel_index) * bins, nfft);
                    }
                    float* into = out.sample(first, channel_index, pol);
                    std::uint16_t* worth = out.weights.empty() ? nullptr : out.weight(first, channel_index, pol);
                    if (nfft == 1) {
                        into[0] = gain * values[0];
                        into[1] = gain * values[1];
                        if (worth != nullptr) {
                            *worth = weight;
                        }
                        continue;
                    }
                    fft::inverse_complex_to_complex(values, untransformed.data(), static_cast<unsigned>(nfft_));
                    for (std::int64_t j = 0; j < made; ++j) {
                        // Scaled where it lies: the samples of a channel are not next to each
                        // other in every layout.
                        untransformed[2 * static_cast<std::size_t>(j + static_cast<std::int64_t>(impulse_.after))] *=
                            channel_gain;
                        untransformed[2 * static_cast<std::size_t>(j + static_cast<std::int64_t>(impulse_.after)) + 1] *=
                            channel_gain;
                    }
                    scatter(untransformed.data() + 2 * static_cast<std::size_t>(static_cast<std::int64_t>(impulse_.after)),
                            into, out_stride, made);
                    if (worth != nullptr) {
                        std::fill_n(worth, static_cast<std::size_t>(made), weight);
                    }
                }
            }
        }
    }
}

} // namespace phasotron
