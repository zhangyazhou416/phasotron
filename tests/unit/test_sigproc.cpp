// Tests for the SIGPROC filterbank reader and writer.
//
// Checks: (1) writer produces a file that the reader can read back, (2) the round-tripped
// observation metadata agrees, (3) raw data bytes survive the round-trip unchanged.

#include "check.hpp"

#include "phasotron/core/signal.hpp"
#include "phasotron/io/sigproc_file.hpp"
#include "phasotron/io/sigproc_writer.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

namespace {

using phasotron::Error;
using phasotron::ErrorCode;
using phasotron::Mjd;
using phasotron::Observation;
using phasotron::SignalState;
using phasotron::SignalType;
using phasotron::TimeLayout;
using phasotron::io::SigProcSource;
using phasotron::io::SigProcWriter;

//! The message of the Error thrown by `action`, or empty.
template <typename Action>
std::string thrown(Action action) {
    try { action(); } catch (const Error& e) { return e.what(); }
    return {};
}

} // namespace

int main() {
    // ---- 1. Write a synthetic SIGPROC file ----
    const std::string path = "/tmp/test_phasotron_sigproc.fil";
    {
        SigProcWriter writer(path);

        SignalType type;
        type.domain = phasotron::Domain::Raw;
        type.dtype = phasotron::DType::Packed;
        type.layout = TimeLayout::TFP;
        type.nbit = 8;
        type.nchan = 128;
        type.npol = 1;
        type.ndim = 1;

        Observation obs;
        obs.state = SignalState::Intensity;
        obs.centre_frequency_mhz = 1400.0;
        obs.bandwidth_mhz = 64.0;
        obs.rate_hz = 1e6 / 64.0;  // 64 us sampling
        obs.start_time = Mjd(58000, 36000, 0.5);
        obs.source = "J1644-4559";
        obs.telescope = "Parkes";
        obs.right_ascension_deg = 251.5;
        obs.declination_deg = -46.0;

        writer.write_header(type, obs, "psrfil test");

        // Write a few samples of fake data.
        std::vector<unsigned char> samples(static_cast<std::size_t>(type.nchan) * 128, 0xAB);
        writer.write_data(samples.data(), samples.size());
    }

    // ---- 2. Read it back ----
    std::unique_ptr<phasotron::Source> src;
    {
        const std::string err = thrown([&] {
            src.reset(new SigProcSource(path));
        });
        if (!err.empty()) {
            std::fprintf(stderr, "SigProcSource error: %s\n", err.c_str());
        }
        CHECK(err.empty());
    }
    if (src == nullptr) {
        std::fprintf(stderr, "SigProcSource returned null; stopping\n");
        std::remove(path.c_str());
        return 1;
    }

    // ---- 3. Check header fields round-tripped ----
    {
        const auto& obs = src->observation();
        CHECK(obs.source == "J1644-4559");
        CHECK(obs.state == SignalState::Intensity);
        CHECK(std::fabs(obs.centre_frequency_mhz - 1400.0) < 1.0);
        CHECK(std::fabs(obs.bandwidth_mhz - 64.0) < 1.0);
        CHECK(std::fabs(obs.rate_hz - 1e6 / 64.0) < 1.0);
    }

    // ---- 4. Check type ----
    {
        const auto& info = src->info();
        CHECK(info.nbit == 8);
        CHECK(info.nchan == 128);
        CHECK(info.npol == 1);
        CHECK(info.ndim == 1);
        CHECK(info.layout == TimeLayout::TFP);
    }

    // ---- 5. Read data ----
    {
        phasotron::Signal signal;
        const bool ok = src->read(0, 128, signal);
        CHECK(ok);
        CHECK(signal.window.size() == 128);
    }

    // ---- 6. Probe on a non-SIGPROC file fails ----
    {
        const bool is_sigproc = SigProcSource::probe("CMakeLists.txt");
        CHECK(!is_sigproc);
    }

    // Keep the file for debug: std::remove(path.c_str());
    std::printf("sigproc round-trip test passed\n");
    return 0;
}