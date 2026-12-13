#pragma once

#include "phasotron/ops/node.hpp"

#include <cstdint>
#include <string>

namespace phasotron {

//! What a Detect node forms of the polarizations.
enum class DetectMode : std::uint8_t {
    Intensity,  // PP + QQ
    PPQQ,       // PP and QQ
    PP,         // PP only
    QQ,         // QQ only
    Power,      // (PP + QQ)^2, dspsr's NthPower
    Coherence,  // PP, QQ, Re(PQ), Im(PQ)
    Stokes,     // I, Q, U, V
};

std::string to_string(DetectMode mode);
//! The mode called `name` on the command line. Throws InvalidArgument for any other name.
DetectMode detect_mode(const std::string& name);

//! Detects voltages: turns baseband into powers, the way dspsr's Detection does.
//!
//! Every output sample is formed in float32 with the operations of dspsr, so the results agree to
//! the bit. Coherence and Stokes need analytic input; with a single input polarization the other
//! modes all give its power. Detected input passes through unchanged, whatever the mode, so a flow
//! written for baseband data also runs on data that were detected before they were recorded.
class Detect : public Node {
public:
    explicit Detect(DetectMode mode = DetectMode::Stokes, std::string id = "detect");

    Contract contract(const SignalType& in, Observation& meta) const override;
    void process(const Signal& in, Signal& out) override;

private:
    DetectMode mode_;
    std::string id_;
};

} // namespace phasotron
