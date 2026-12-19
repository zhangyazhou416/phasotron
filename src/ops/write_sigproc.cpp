// WriteSigProc node: writes every window to a SIGPROC filterbank file, passing samples through.

#include "phasotron/ops/write_sigproc.hpp"
#include "phasotron/io/sigproc_writer.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>

namespace phasotron {

WriteSigProc::WriteSigProc(std::string path, int nbits, std::string command, std::string id)
    : path_(std::move(path)), id_(std::move(id)), nbits_(nbits), command_(std::move(command)) {
    if (nbits_ != 8 && nbits_ != 16 && nbits_ != 32) {
        throw Error(ErrorCode::InvalidArgument,
                    id_ + ": nbits must be 8, 16 or 32, got " + std::to_string(nbits_));
    }
}

Contract WriteSigProc::contract(const SignalType& in, Observation& /*meta*/) const {
    if (in.dtype != DType::Float32) {
        // Throw TypeMismatch rather than Error so the planner inserts unpack automatically.
        throw TypeMismatch(Domain::Detected, in, id_);
    }
    Contract c;
    c.out = in;
    c.space = Space::Host;
    return c;
}

void WriteSigProc::process(const Signal& in, Signal& out) {
    if (!header_written_) {
        writer_ = std::make_unique<io::SigProcWriter>(path_);
        // Write header with the user's nbits, not the input signal's nbit (which is 32 for float32).
        SignalType header_type = in.type;
        header_type.nbit = nbits_;
        writer_->write_header(header_type, *in.observation, command_);
        type_ = in.type;
        header_written_ = true;
    }

    // Pass input through to output without copying (zero-copy pass-through).
    // The runtime keeps the input buffer valid during the process call.
    out.type = in.type;
    out.observation = in.observation;
    out.window = in.window;
    out.epoch = in.epoch;
    out.history = 0;
    out.data = in.data;
    out.weights = in.weights;
    out.plane_stride = in.plane_stride;
    out.weight_stride = in.weight_stride;

    // Write in TFP (ChanPol) order — the SIGPROC convention.
    const std::uint64_t count = in.window.size();
    const int nchan = type_.nchan;
    const int npol = type_.npol;
    const int ndim = type_.ndim;
    const std::uint64_t frame = static_cast<std::uint64_t>(nchan) * static_cast<std::uint64_t>(npol) *
                                static_cast<std::uint64_t>(ndim);
    const std::uint64_t total = count * frame;

    if (nbits_ == 32) {
        // float32: assemble TFP data in a temp buffer and write.
        buffer_.resize(static_cast<std::size_t>(total));
        float* dst = buffer_.data();
        for (std::uint64_t i = 0; i < count; ++i) {
            for (int pol = 0; pol < npol; ++pol) {
                for (int chan = 0; chan < nchan; ++chan) {
                    for (int dim = 0; dim < ndim; ++dim) {
                        *dst++ = in.sample(static_cast<std::int64_t>(i), chan, pol)[dim];
                    }
                }
            }
        }
        writer_->write_data(buffer_.data(), buffer_.size() * sizeof(float));
    } else if (nbits_ == 16) {
        buffer_.resize(static_cast<std::size_t>(total));
        std::vector<std::int16_t> packed(static_cast<std::size_t>(total));
        float* src = buffer_.data();
        for (std::uint64_t i = 0; i < count; ++i) {
            for (int pol = 0; pol < npol; ++pol) {
                for (int chan = 0; chan < nchan; ++chan) {
                    for (int dim = 0; dim < ndim; ++dim) {
                        *src++ = in.sample(static_cast<std::int64_t>(i), chan, pol)[dim];
                    }
                }
            }
        }
        for (std::size_t k = 0; k < static_cast<std::size_t>(total); ++k) {
            float v = buffer_[k];
            v = std::max(v, -32768.0f);
            v = std::min(v, 32767.0f);
            packed[k] = static_cast<std::int16_t>(std::lrintf(v));
        }
        writer_->write_data(packed.data(), packed.size() * sizeof(std::int16_t));
    } else {
        // 8-bit: quantize float to uint8.
        std::vector<std::uint8_t> packed(static_cast<std::size_t>(total));
        std::size_t idx = 0;
        for (std::uint64_t i = 0; i < count; ++i) {
            for (int pol = 0; pol < npol; ++pol) {
                for (int chan = 0; chan < nchan; ++chan) {
                    for (int dim = 0; dim < ndim; ++dim) {
                        float v = *in.sample(static_cast<std::int64_t>(i), chan, pol) + dim;
                        v = std::max(v, 0.0f);
                        v = std::min(v, 255.0f);
                        packed[idx++] = static_cast<std::uint8_t>(std::lrintf(v));
                    }
                }
            }
        }
        writer_->write_data(packed.data(), packed.size());
    }
}

void WriteSigProc::finish() {
    writer_.reset();
}

} // namespace phasotron