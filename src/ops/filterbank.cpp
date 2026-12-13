#include "phasotron/ops/filterbank.hpp"

#include "internal/fft.hpp"
#include "internal/sample_copy.hpp"

#include <algorithm>
#include <cmath>

namespace phasotron {

namespace {

using detail::gather;

constexpr double kPi = 3.14159265358979323846;

//! The longest block that is asked for: its two scratch buffers take 16 bytes a sample.
constexpr std::uint64_t kMaxNfft = 1u << 28;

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
    : nchan_(nchan), taper_(std::move(taper_name)), id_(std::move(id)) {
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

Contract Filterbank::contract(const SignalType& in, Observation& meta) const {
    if (in.domain != Domain::Baseband) {
        throw TypeMismatch(Domain::Baseband, in, id_);
    }
    require_float(in, id_);
    if (in.ndim != 2) {
        throw Error(ErrorCode::NotImplemented,
                    id_ + ": input of " + std::to_string(in.ndim) +
                        " values per sample is not supported yet; the filterbank needs complex voltages, two");
    }
    if (nchan_ <= 0 || nchan_ % in.nchan != 0) {
        throw Error(ErrorCode::InvalidArgument,
                    id_ + ": n=" + std::to_string(nchan_) + " is not a positive multiple of the " +
                        std::to_string(in.nchan) + " input channels");
    }
    nfft_ = static_cast<std::uint64_t>(nchan_ / in.nchan);
    if (nfft_ > kMaxNfft) {
        throw Error(ErrorCode::InvalidArgument,
                    id_ + ": " + std::to_string(nfft_) + " channels for each input channel is more than the " +
                        std::to_string(kMaxNfft) + " supported");
    }
    window_ = taper(taper_, nfft_);

    // Channel s of an input channel sits at the centre, s - nfft/2 channel widths along the band.
    const double width = meta.bandwidth_mhz / in.nchan;
    const double step = width / static_cast<double>(nfft_);
    const double below = static_cast<double>(nfft_ / 2) * step;
    std::vector<double> frequencies(static_cast<std::size_t>(nchan_), 0.0);
    for (int chan = 0; chan < in.nchan; ++chan) {
        const double base = meta.frequency_mhz(chan, in.nchan) - below;
        for (std::uint64_t s = 0; s < nfft_; ++s) {
            frequencies[static_cast<std::size_t>(chan) * static_cast<std::size_t>(nfft_) +
                        static_cast<std::size_t>(s)] = base + static_cast<double>(s) * step;
        }
    }
    meta.frequencies_mhz = std::move(frequencies);

    Contract contract;
    contract.out = in;
    contract.out.nchan = nchan_;
    contract.ratio = make_rational(1, nfft_);
    contract.out.rate = in.rate * contract.ratio;
    contract.alignment = nfft_;
    contract.min_window = nfft_;
    // An output depends on its whole block, on samples after its own place included, so the rule
    // that an output is worth what the `lookback` samples before it are does not fit.
    contract.weights = WeightRule::Recompute;
    return contract;
}

void Filterbank::process(const Signal& in, Signal& out) {
    const std::int64_t count = static_cast<std::int64_t>(in.window.size());
    const std::int64_t nfft = static_cast<std::int64_t>(nfft_);
    const std::int64_t half = (nfft + 1) / 2;
    const std::int64_t in_stride = static_cast<std::int64_t>(in.sample_stride());
    const unsigned length = static_cast<unsigned>(nfft_);
    const std::size_t wide = static_cast<std::size_t>(2 * nfft);
    // Dividing by the square root of nfft before the detection keeps the power.
    const float gain = static_cast<float>(1.0 / std::sqrt(static_cast<double>(nfft_)));

    // Scratch for one block at a time, belonging to this call: process() may run on several
    // threads at once.
    std::vector<float> block(wide), spectrum(wide);

    for (int chan = 0; chan < in.type.nchan; ++chan) {
        const int first_channel = chan * static_cast<int>(nfft_);
        for (int pol = 0; pol < in.type.npol; ++pol) {
            // The FFT of each block of nfft samples gives one sample of every channel the input
            // channel becomes.
            for (std::int64_t first = 0; first < count; first += nfft) {
                // What lies past the end of the stream is made zero.
                const std::int64_t have = std::min(nfft, count - first);
                gather(in.sample(first, chan, pol), in_stride, block.data(), have);
                std::fill(block.begin() + 2 * static_cast<std::size_t>(have), block.end(), 0.0f);
                for (std::size_t i = 0; i < window_.size(); ++i) {
                    block[2 * i] *= window_[i];
                    block[2 * i + 1] *= window_[i];
                }
                fft::complex_to_complex(block.data(), spectrum.data(), length);

                // The outputs of a block are worth as much as the block: nothing when it reaches
                // past the end of the stream, otherwise the least of its samples.
                std::uint16_t weight = have == nfft ? 1 : 0;
                for (std::int64_t i = first; i < first + have && !in.weights.empty(); ++i) {
                    weight = std::min(weight, *in.weight(i, chan, pol));
                }
                const std::int64_t at = first / nfft;
                for (std::int64_t s = 0; s < nfft; ++s) {
                    const float* bin = spectrum.data() + 2 * static_cast<std::size_t>((s + half) % nfft);
                    float* into = out.sample(at, first_channel + static_cast<int>(s), pol);
                    into[0] = gain * bin[0];
                    into[1] = gain * bin[1];
                    if (!out.weights.empty()) {
                        *out.weight(at, first_channel + static_cast<int>(s), pol) = weight;
                    }
                }
            }
        }
    }
}

} // namespace phasotron
