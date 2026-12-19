#include "phasotron/ops/unpack.hpp"

#include <cmath>
#include <utility>

namespace phasotron {

namespace {

//! The levels of 2-bit data. Unlike the other widths they are not evenly spaced: dspsr favours
//! this non-linear scale for its signal-to-noise ratio, and it has no zero level of its own.
constexpr float kTwoBit[4] = {-2.0f, -0.5f, 0.5f, 2.0f};

//! How the values of one run are scaled.
struct Scaling {
    bool apply = false;
    float zero = 0.0f;    // The raw level that means zero.
    float scale = 1.0f;
    float offset = 0.0f;

    float of(float value) const { return apply ? std::fmaf(value, scale, offset) : value; }
};

//! Unpack `count` consecutive samples of one value of Raw data, `Nbit` bits wide.
//!
//! `bytes` is the first byte of the run, which is also where a value starts: every sample fills
//! a whole number of bytes, so each value sits at the same place in every sample. `values` is the
//! number of values in a sample and `index` the one unpacked here.
template <int Nbit>
void unpack_values(const unsigned char* bytes, std::int64_t count, std::int64_t values, std::int64_t index,
                   const RawPacking& packing, const Scaling& scaling, float* into, std::int64_t into_stride) {
    if constexpr (Nbit < 8) {
        const int shift = 8 - Nbit - static_cast<int>((index * Nbit) % 8);
        const unsigned mask = (1u << Nbit) - 1;
        const unsigned char* at = bytes + index * Nbit / 8;
        const std::int64_t step = values * Nbit / 8;
        for (; count > 0; --count, at += step, into += into_stride) {
            const unsigned raw = (*at >> shift) & mask;
            // A table of levels gives the value outright; otherwise it is counted from the zero level.
            const float value = packing.levels != nullptr ? packing.levels[raw]
                             : Nbit == 2               ? kTwoBit[raw]
                                                         : static_cast<float>(raw) - scaling.zero;
            *into = scaling.of(value);
        }
    } else if constexpr (Nbit == 8) {
        const unsigned char* at = bytes + index;
        for (; count > 0; --count, at += values, into += into_stride) {
            const float value = packing.levels != nullptr ? packing.levels[*at]
                                   : (packing.is_signed ? static_cast<float>(static_cast<signed char>(*at))
                                                        : static_cast<float>(*at)) -
                                     scaling.zero;
            *into = scaling.of(value);
        }
    } else {
        // FITS stores a 16-bit value most significant byte first; the zero level does not apply.
        const unsigned char* at = bytes + 2 * index;
        for (; count > 0; --count, at += 2 * values, into += into_stride) {
            const std::uint16_t raw = static_cast<std::uint16_t>(
                packing.big_endian ? (at[0] << 8) | at[1] : (at[1] << 8) | at[0]);
            const float value = packing.is_signed ? static_cast<float>(static_cast<std::int16_t>(raw))
                                                  : static_cast<float>(raw);
            *into = scaling.of(value);
        }
    }
}

//! Unpack CASPSR-style 8-bit data: blocks of 4 consecutive samples of pol 0,
//! then 4 of pol 1, repeated.  Two's complement.
void unpack_polblock_8bit(const unsigned char* bytes, std::int64_t count, std::int64_t npol,
                          const RawPacking& packing, const Scaling& scaling,
                          float* const* into, const std::int64_t* into_strides) {
    const std::int64_t block = 4 * npol;  // bytes per block: 4 samples × npol
    for (std::int64_t at = 0; at < count;) {
        const std::int64_t n = std::min<std::int64_t>(4, count - at);
        for (std::int64_t pol = 0; pol < npol; ++pol) {
            const unsigned char* src = bytes + pol * 4;
            float* dst = into[pol] + at * into_strides[pol];
            for (std::int64_t j = 0; j < n; ++j) {
                const float value = packing.levels != nullptr
                                        ? packing.levels[src[j]]
                                        : static_cast<float>(static_cast<signed char>(src[j]));
                dst[j * into_strides[pol]] = scaling.of(value);
            }
        }
        bytes += static_cast<std::size_t>(block);
        at += n;
    }
}

//! unpack_values for any supported sample width.
void unpack_run(int nbit, const unsigned char* bytes, std::int64_t count, std::int64_t values,
                std::int64_t index, const RawPacking& packing, const Scaling& scaling, float* into,
                std::int64_t into_stride) {
    switch (nbit) {
        case 1:
            unpack_values<1>(bytes, count, values, index, packing, scaling, into, into_stride);
            return;
        case 2:
            unpack_values<2>(bytes, count, values, index, packing, scaling, into, into_stride);
            return;
        case 4:
            unpack_values<4>(bytes, count, values, index, packing, scaling, into, into_stride);
            return;
        case 8:
            unpack_values<8>(bytes, count, values, index, packing, scaling, into, into_stride);
            return;
        case 16:
            unpack_values<16>(bytes, count, values, index, packing, scaling, into, into_stride);
            return;
        default:
            break;
    }
    throw Error(ErrorCode::NotImplemented, "unpack: samples of " + std::to_string(nbit) + " bits are not supported");
}

} // namespace

Unpack::Unpack(LayoutChoice layout, bool scale_offset, std::string id)
    : layout_(layout), scale_offset_(scale_offset), id_(std::move(id)) {}

Contract Unpack::contract(const SignalType& in, Observation& meta) const {
    if (in.domain != Domain::Raw) {
        throw TypeMismatch(Domain::Raw, in, id_);
    }
    if (in.layout != TimeLayout::TFP) {
        throw Error(ErrorCode::NotImplemented,
                    id_ + ": raw data stored plane by plane are not supported yet");
    }
    if (in.nbit != 1 && in.nbit != 2 && in.nbit != 4 && in.nbit != 8 && in.nbit != 16) {
        throw Error(ErrorCode::NotImplemented,
                    id_ + ": samples of " + std::to_string(in.nbit) + " bits are not supported yet");
    }
    if (in.nbit < 8 && (in.nchan * in.npol * in.ndim * in.nbit) % 8 != 0) {
        throw Error(ErrorCode::UnsupportedFormat,
                    id_ + ": a sample of " + std::to_string(in.nchan * in.npol * in.ndim) + " values of " +
                        std::to_string(in.nbit) + " bits does not fill a whole number of bytes");
    }

    const bool detected = is_detected(meta.state);
    Contract contract;
    contract.out = in;
    contract.out.domain = detected ? Domain::Detected : Domain::Baseband;
    contract.out.dtype = DType::Float32;
    contract.out.nbit = 32;
    contract.out.layout = layout_ == LayoutChoice::Tfp   ? TimeLayout::TFP
                          : layout_ == LayoutChoice::Fpt ? TimeLayout::FPT
                          : detected                     ? TimeLayout::TFP
                                                        : TimeLayout::FPT;
    return contract;
}

void Unpack::process(const Signal& in, Signal& out) {
    const SignalType& type = in.type;
    const RawPacking& packing = *in.raw;
    const std::int64_t nchan = type.nchan;
    const std::int64_t npol = type.npol;
    const std::int64_t ndim = type.ndim;
    const std::int64_t values = nchan * npol * ndim;
    const std::int64_t out_stride = static_cast<std::int64_t>(out.sample_stride());
    // Without digitizer scales there is nothing to apply.
    const bool scaled = scale_offset_ && packing.scales != nullptr && packing.offsets != nullptr;

    // CASPSR-style PolBlock layout: 4 consecutive samples of pol 0, then 4 of pol 1.
    if (packing.order == RawOrder::PolBlock) {
        if (type.nbit != 8 || ndim != 1 || nchan != 1) {
            throw Error(ErrorCode::NotImplemented,
                        id_ + ": PolBlock unpacking needs 8-bit single-channel single-dim data");
        }
        const std::int64_t count = static_cast<std::int64_t>(in.window.size());
        const unsigned char* bytes = static_cast<const unsigned char*>(in.data.data);
        Scaling scaling;   // CASPSR has no digitizer scales.
        float* into[2] = {out.sample(0, 0, 0), out.sample(0, 0, 1)};
        const std::int64_t strides[2] = {out_stride, out_stride};
        unpack_polblock_8bit(bytes, count, npol, packing, scaling, into, strides);
        return;
    }

    // Rows run back to back through the window, and each takes a whole number of bytes.
    const unsigned char* bytes = static_cast<const unsigned char*>(in.data.data);
    const std::size_t rows = packing.rows != 0 ? packing.rows : 1;
    std::int64_t at = 0;   // Samples of the window before the current row.
    for (std::size_t row = 0; row < rows; ++row) {
        const std::int64_t run = packing.rows != 0 ? static_cast<std::int64_t>(packing.row_counts[row])
                                                   : static_cast<std::int64_t>(in.window.size());
        for (std::int64_t pol = 0; pol < npol; ++pol) {
            for (std::int64_t chan = 0; chan < nchan; ++chan) {
                // Digitizer scales are listed polarization by polarization.
                const std::size_t entry = static_cast<std::size_t>((row * npol + pol) * nchan + chan);
                Scaling scaling;
                scaling.apply = scaled;
                if (scaled) {
                    scaling.zero = static_cast<float>(packing.zero_offset);
                    scaling.scale = packing.scales[entry];
                    scaling.offset = packing.offsets[entry];
                }
                const std::int64_t value =
                    (packing.order == RawOrder::PolChan ? pol * nchan + chan : chan * npol + pol) * ndim;
                for (std::int64_t dim = 0; dim < ndim; ++dim) {
                    unpack_run(type.nbit, bytes, run, values, value + dim, packing, scaling,
                               out.sample(at, static_cast<int>(chan), static_cast<int>(pol)) + dim, out_stride);
                }
            }
        }
        bytes +=
            static_cast<std::size_t>(run) * static_cast<std::size_t>(values) * static_cast<std::size_t>(type.nbit) / 8;
        at += run;
    }
}

} // namespace phasotron
