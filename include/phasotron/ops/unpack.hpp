#pragma once

#include "phasotron/ops/node.hpp"

#include <cstdint>
#include <string>

namespace phasotron {

//! The layout asked of an Unpack node.
enum class LayoutChoice : std::uint8_t {
    Auto,  // TFP for detected data, FPT otherwise: what suits each best.
    Fpt,
    Tfp,
};

//! Turns packed samples into float32 samples, the way dspsr's FITSUnpacker does.
//!
//! The input is read in place, so an unpack node has to be the head of a flow. Values narrower
//! than a byte are taken most significant bits first, and 2-bit values go through the non-linear
//! levels -2, -0.5, 0.5, 2, which give a better signal-to-noise ratio. Without `scale_offset`
//! the output holds the raw integer values, as dspsr does by default; with it every value is
//! scaled by the digitizer scale and offset of its row (dspsr -scloffs).
class Unpack : public Node {
public:
    explicit Unpack(LayoutChoice layout = LayoutChoice::Auto, bool scale_offset = false,
                    std::string id = "unpack");

    Contract contract(const SignalType& in, Observation& meta) const override;
    void process(const Signal& in, Signal& out) override;

private:
    LayoutChoice layout_;
    bool scale_offset_;
    std::string id_;
};

} // namespace phasotron
