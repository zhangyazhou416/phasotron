#pragma once

#include "phasotron/ops/node.hpp"

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace phasotron::io {
class SigProcWriter;
}

namespace phasotron {

//! Writes detected float32 samples to a SIGPROC filterbank file, passing them through unchanged.
class WriteSigProc : public Node {
public:
    explicit WriteSigProc(std::string path, int nbits, std::string command = {},
                          std::string id = "write_sigproc");

    Contract contract(const SignalType& in, Observation& meta) const override;
    void process(const Signal& in, Signal& out) override;
    void finish() override;

private:
    std::unique_ptr<io::SigProcWriter> writer_;
    std::string path_;
    std::string id_;
    int nbits_;
    std::string command_;
    bool header_written_ = false;
    SignalType type_;
    std::vector<float> buffer_;
};

} // namespace phasotron