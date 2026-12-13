// Tests for the FFT: what each transform means, checked against the sums written out directly,
// and each inverse against its forward. The lengths are powers of two and others, since nothing
// in the convolution family promises a smooth number. The same test runs on PocketFFT and, when
// the build asks for it, on FFTW3f.

#include "check.hpp"

#include "internal/fft.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <complex>
#include <cstdint>
#include <string>
#include <thread>
#include <vector>

namespace {

using phasotron::fft::backend;
using phasotron::fft::complex_to_complex;
using phasotron::fft::complex_to_real;
using phasotron::fft::inverse_complex_to_complex;
using phasotron::fft::real_to_complex;

using Complex = std::complex<double>;

constexpr double kPi = 3.14159265358979323846;

//! The forward transform as defined: the plain sum at frequency `k`.
Complex sum_at(const std::vector<Complex>& samples, std::size_t k) {
    const double n = static_cast<double>(samples.size());
    Complex sum = 0.0;
    for (std::size_t i = 0; i < samples.size(); ++i) {
        sum += samples[i] * std::polar(1.0, -2.0 * kPi * static_cast<double>(k * i) / n);
    }
    return sum;
}

//! The largest distance between the complex values in `got` and `want`, as a fraction of the
//! largest of the latter.
double worst(const std::vector<float>& got, const std::vector<Complex>& want) {
    double scale = 0.0, error = 0.0;
    for (const Complex& value : want) {
        scale = std::max(scale, std::abs(value));
    }
    for (std::size_t k = 0; k < want.size(); ++k) {
        error = std::max(error, std::abs(Complex(got[2 * k], got[2 * k + 1]) - want[k]));
    }
    return scale > 0.0 ? error / scale : error;
}

//! Deterministic noise in [-1, 1).
double noise(std::uint64_t& state) {
    state = state * 6364136223846793005ULL + 1442695040888963407ULL;
    return static_cast<double>(state >> 40) / 549755813888.0 - 1.0;
}

std::vector<Complex> noisy(std::size_t count, std::uint64_t& state) {
    std::vector<Complex> values(count);
    for (Complex& value : values) {
        value = Complex(noise(state), noise(state));
    }
    return values;
}

std::vector<float> interleaved(const std::vector<Complex>& values) {
    std::vector<float> flat(2 * values.size());
    for (std::size_t k = 0; k < values.size(); ++k) {
        flat[2 * k] = static_cast<float>(values[k].real());
        flat[2 * k + 1] = static_cast<float>(values[k].imag());
    }
    return flat;
}

void test_meaning() {
    testkit::section("fft: what the transforms mean");
    // A single one at the start: every frequency is one.
    std::vector<Complex> impulse(8, Complex(0.0, 0.0));
    impulse[0] = Complex(1.0, 0.0);
    std::vector<float> got(16);
    complex_to_complex(interleaved(impulse).data(), got.data(), 8);
    CHECK(worst(got, std::vector<Complex>(8, Complex(1.0, 0.0))) < 1e-7);

    // Three cycles in eight samples is frequency 3; three the other way is frequency -3, which
    // is the index 8 - 3.
    std::vector<Complex> tone(8), tone_back(8);
    std::vector<Complex> want_tone(8, Complex(0.0, 0.0)), want_back = want_tone;
    for (std::size_t i = 0; i < 8; ++i) {
        tone[i] = std::polar(1.0, 2.0 * kPi * 3 * i / 8);
        tone_back[i] = std::polar(1.0, -2.0 * kPi * 3 * i / 8);
    }
    want_tone[3] = Complex(8.0, 0.0);
    want_back[5] = Complex(8.0, 0.0);
    complex_to_complex(interleaved(tone).data(), got.data(), 8);
    CHECK(worst(got, want_tone) < 1e-7);
    complex_to_complex(interleaved(tone_back).data(), got.data(), 8);
    CHECK(worst(got, want_back) < 1e-7);

    // A real cosine of two cycles in eight samples is split evenly between the frequencies 2 and
    // -2, and only the five non-negative frequencies come out.
    std::vector<float> cosine(8);
    for (std::size_t i = 0; i < 8; ++i) {
        cosine[i] = static_cast<float>(std::cos(2.0 * kPi * 2 * i / 8));
    }
    std::vector<float> half(10);
    real_to_complex(cosine.data(), half.data(), 8);
    std::vector<Complex> want_half(5, Complex(0.0, 0.0));
    want_half[2] = Complex(4.0, 0.0);
    CHECK(worst(half, want_half) < 1e-7);

    // Zero frequency and the Nyquist frequency are real: a constant and an alternation.
    for (std::size_t i = 0; i < 8; ++i) {
        cosine[i] = i % 2 == 0 ? 2.0f : 0.0f;
    }
    real_to_complex(cosine.data(), half.data(), 8);
    CHECK(std::fabs(half[0] - 8.0f) < 1e-5f && std::fabs(half[1]) < 1e-6f);
    CHECK(std::fabs(half[8] - 8.0f) < 1e-5f && std::fabs(half[9]) < 1e-6f);
    for (std::size_t i = 0; i < 8; ++i) {
        cosine[i] = i % 2 == 0 ? 3.0f : -3.0f;
    }
    real_to_complex(cosine.data(), half.data(), 8);
    CHECK(std::fabs(half[0]) < 1e-6f && std::fabs(half[1]) < 1e-6f);
    CHECK(std::fabs(half[8] - 24.0f) < 1e-5f && std::fabs(half[9]) < 1e-6f);

    // An inverse undoes a forward: it is scaled by 1/n.
    complex_to_complex(interleaved(impulse).data(), got.data(), 8);
    std::vector<float> back(16);
    inverse_complex_to_complex(got.data(), back.data(), 8);
    CHECK(worst(back, impulse) < 1e-7);
    std::vector<float> samples(8);
    real_to_complex(cosine.data(), half.data(), 8);
    complex_to_real(half.data(), samples.data(), 8);
    double error = 0.0;
    for (std::size_t i = 0; i < 8; ++i) {
        error = std::max(error, static_cast<double>(std::fabs(samples[i] - cosine[i])));
    }
    CHECK(error < 1e-5);
}

void test_against_sums() {
    testkit::section("fft: against the sums written out directly");
    for (const unsigned n : {2u, 3u, 4u, 5u, 7u, 8u, 9u, 12u, 16u, 60u, 100u, 128u}) {
        std::uint64_t state = n;
        const std::vector<Complex> samples = noisy(n, state);
        std::vector<Complex> want(n);
        for (std::size_t k = 0; k < n; ++k) {
            want[k] = sum_at(samples, k);
        }
        std::vector<float> got(2 * n);
        complex_to_complex(interleaved(samples).data(), got.data(), n);
        // The roundings of float32 add up with n; a generous bound, as the cases above are exact.
        CHECK(worst(got, want) < 5e-6 * n);

        std::vector<float> reals(n);
        std::vector<Complex> real_samples(n);
        for (std::size_t i = 0; i < n; ++i) {
            reals[i] = static_cast<float>(samples[i].real());
            real_samples[i] = Complex(reals[i], 0.0);
        }
        std::vector<Complex> want_half(n / 2 + 1);
        for (std::size_t k = 0; k < want_half.size(); ++k) {
            want_half[k] = sum_at(real_samples, k);
        }
        got.assign(n + 2, 0.0f);
        real_to_complex(reals.data(), got.data(), n);
        CHECK(worst(got, want_half) < 5e-6 * n);
    }
}

void test_round_trips() {
    testkit::section("fft: each inverse undoes a forward");
    for (const unsigned n : {1u, 2u, 3u, 1000u, 1024u, 756u, 4096u, 65536u}) {
        std::uint64_t state = n;
        const std::vector<Complex> samples = noisy(n, state);
        std::vector<float> spectrum(2 * n), back(2 * n);
        complex_to_complex(interleaved(samples).data(), spectrum.data(), n);
        inverse_complex_to_complex(spectrum.data(), back.data(), n);
        CHECK(worst(back, samples) < 1e-5);

        std::vector<float> reals(n);
        for (std::size_t i = 0; i < n; ++i) {
            reals[i] = static_cast<float>(samples[i].real());
        }
        std::vector<float> half(n + 2), real_back(n);
        real_to_complex(reals.data(), half.data(), n);
        complex_to_real(half.data(), real_back.data(), n);
        double error = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            error = std::max(error, static_cast<double>(std::fabs(real_back[i] - reals[i])));
        }
        CHECK(error < 1e-5);
    }
}

void test_threads() {
    testkit::section("fft: from several threads at once");
    const std::vector<unsigned> lengths{16, 100, 1000, 1024};
    const unsigned count = static_cast<unsigned>(lengths.size());
    std::vector<std::vector<float>> input(count), alone(count);
    for (unsigned k = 0; k < count; ++k) {
        std::uint64_t state = 7 + k;
        input[k] = interleaved(noisy(lengths[k], state));
        alone[k].resize(2 * lengths[k]);
        complex_to_complex(input[k].data(), alone[k].data(), lengths[k]);
    }
    // Four threads, each running every transform many times over. A forward transform comes out
    // to the bit as it does on one thread, and each inverse brings its input back.
    std::atomic<bool> same{true};
    const auto keep = [&same](bool ok) {
        if (!ok) {
            same = false;
        }
    };
    const auto work = [&]() {
        for (unsigned repeat = 0; repeat < 40; ++repeat) {
            for (unsigned k = 0; k < count; ++k) {
                const unsigned n = lengths[k];
                std::vector<float> out(2 * n), half(n + 2), reals(n);
                complex_to_complex(input[k].data(), out.data(), n);
                keep(out == alone[k]);
                inverse_complex_to_complex(alone[k].data(), out.data(), n);
                for (unsigned i = 0; i < 2 * n; ++i) {
                    keep(std::fabs(out[i] - input[k][i]) < 1e-5f);
                }
                real_to_complex(input[k].data(), half.data(), n);
                complex_to_real(half.data(), reals.data(), n);
                for (unsigned i = 0; i < n; ++i) {
                    keep(std::fabs(reals[i] - input[k][i]) < 1e-5f);
                }
            }
        }
    };
    std::vector<std::thread> threads;
    for (unsigned t = 0; t < 4; ++t) {
        threads.emplace_back(work);
    }
    for (std::thread& thread : threads) {
        thread.join();
    }
    CHECK(same);
}

void test_backend() {
    testkit::section("fft: which library");
#if defined(PHASOTRON_HAVE_FFTW3)
    CHECK(std::string(backend()) == "fftw3");
#else
    CHECK(std::string(backend()) == "pocketfft");
#endif
}

} // namespace

int main() {
    test_backend();
    test_meaning();
    test_against_sums();
    test_round_trips();
    test_threads();
    return testkit::report("fft");
}
