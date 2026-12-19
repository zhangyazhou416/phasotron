// Tests for the SampleDelay node (dspsr -K): contract geometry and the causal per-channel
// lookback applied by process().

#include "check.hpp"
#include "phasotron/ops/sample_delay.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

int main() {
    using namespace phasotron;

    // Two channels at 1025 and 975 MHz around 1000 MHz, DM 1, rate 24000 Hz.
    // dspsr's delays are floor(dispersion * (1/ref^2 - 1/f^2) * rate + 0.5):
    //   1025 MHz -> +5 samples, 975 MHz -> -5 samples.
    Observation obs;
    obs.rate_hz = 24000.0;
    obs.centre_frequency_mhz = 1000.0;
    obs.bandwidth_mhz = -100.0;

    SignalType type;
    type.domain = Domain::Baseband;
    type.dtype = DType::Float32;
    type.layout = TimeLayout::FPT;
    type.nchan = 2;
    type.npol = 1;
    type.ndim = 2;
    type.rate = Rational{1, 1};

    SampleDelay node(1.0, "sample_delay");
    Observation meta = obs;
    const Contract contract = node.contract(type, meta);

    // Largest delay +5, smallest -5: spread 10 samples of lookback.  The highest-frequency
    // channel (+5) waits 10 samples; the lowest-frequency channel (-5) waits none.  dspsr's
    // zero_delay = 5 shifts the epoch by (zero_delay - total_delay) = -5 samples.
    CHECK(contract.lookback == 10);
    CHECK(contract.ratio == (Rational{1, 1}));
    CHECK(contract.min_window == 11);
    CHECK(contract.weights == WeightRule::Recompute);
    CHECK(std::fabs(contract.delay - 5.0 / 24000.0) < 1e-15);

    // Process a short window: history slots are zero with weight 0, valid samples 0..19 carry
    // markers.  Channel 0 (10 samples of lookback) starts valid at output sample 10; channel 1
    // lines up with its input sample by sample.
    const std::uint64_t history = contract.lookback;
    const std::uint64_t count = 20;
    const std::uint64_t capacity = history + count;
    std::vector<float> in_data(type.planes() * capacity * static_cast<std::uint64_t>(type.ndim), 0.0f);
    std::vector<std::uint16_t> in_weights(type.planes() * capacity, 0);
    std::vector<float> out_data(type.planes() * count * static_cast<std::uint64_t>(type.ndim), 0.0f);
    std::vector<std::uint16_t> out_weights(type.planes() * count, 0);

    Signal in;
    in.type = type;
    in.window = Window{0, count};
    in.history = history;
    in.observation = &obs;
    in.data = BufferRef{in_data.data(), in_data.size() * sizeof(float), Space::Host};
    in.weights = BufferRef{in_weights.data(), in_weights.size() * sizeof(std::uint16_t), Space::Host};
    in.plane_stride = capacity * static_cast<std::uint64_t>(type.ndim);
    in.weight_stride = capacity;

    Signal out;
    out.type = type;
    out.window = Window{0, count};
    out.observation = &obs;
    out.data = BufferRef{out_data.data(), out_data.size() * sizeof(float), Space::Host};
    out.weights = BufferRef{out_weights.data(), out_weights.size() * sizeof(std::uint16_t), Space::Host};
    out.plane_stride = count * static_cast<std::uint64_t>(type.ndim);
    out.weight_stride = count;

    for (std::int64_t n = 0; n < static_cast<std::int64_t>(count); ++n) {
        for (int chan = 0; chan < 2; ++chan) {
            const float value = static_cast<float>(100 * (chan + 1) + n);
            in.sample(n, chan, 0)[0] = value;
            in.sample(n, chan, 0)[1] = -value;
            *in.weight(n, chan, 0) = 1;
        }
    }

    node.process(in, out);

    for (std::int64_t j = 0; j < static_cast<std::int64_t>(count); ++j) {
        // Channel 0 (high frequency, +5 delay): output j reads input j - 10.
        const std::uint16_t w0 = *out.weight(j, 0, 0);
        if (j >= 10) {
            const float expected0 = 100.0f + static_cast<float>(j - 10);
            CHECK(out.sample(j, 0, 0)[0] == expected0);
            CHECK(out.sample(j, 0, 0)[1] == -expected0);
            CHECK(w0 == 1);
        } else {
            CHECK(out.sample(j, 0, 0)[0] == 0.0f);
            CHECK(out.sample(j, 0, 0)[1] == 0.0f);
            CHECK(w0 == 0);
        }
        // Channel 1 (low frequency, -5 delay): no lookback.
        const float expected1 = 200.0f + static_cast<float>(j);
        CHECK(out.sample(j, 1, 0)[0] == expected1);
        CHECK(out.sample(j, 1, 0)[1] == -expected1);
        CHECK(*out.weight(j, 1, 0) == 1);
    }

    std::printf("sample_delay test passed\n");
    return 0;
}
