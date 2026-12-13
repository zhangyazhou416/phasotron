#include "internal/fft.hpp"

#if defined(PHASOTRON_HAVE_FFTW3)

#include "phasotron/core/error.hpp"

#include <fftw3.h>

#include <map>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

namespace phasotron::fft {

namespace {

enum class Kind : unsigned char { Real, InverseReal, Complex, InverseComplex };

using Key = std::pair<Kind, unsigned>;

//! FFTW computes a transform with a plan made for its length. One plan is kept per length and
//! kind, and run on whatever arrays are passed; that is safe from several threads at once, as
//! long as only one of them makes the plans.
class Plans {
public:
    ~Plans() {
        for (const auto& plan : plans_) {
            fftwf_destroy_plan(plan.second);
        }
    }

    fftwf_plan get(Kind kind, unsigned n) {
        const std::lock_guard<std::mutex> guard(mutex_);
        const auto found = plans_.find(Key(kind, n));
        if (found != plans_.end()) {
            return found->second;
        }
        // The arrays a plan is made with only set its length; it is told to take any alignment.
        const int flags = FFTW_ESTIMATE | FFTW_UNALIGNED;
        std::vector<float> from(2 * n + 2), to(2 * n + 2);
        fftwf_plan plan = nullptr;
        switch (kind) {
            case Kind::Real:
                plan = fftwf_plan_dft_r2c_1d(static_cast<int>(n), from.data(),
                                             reinterpret_cast<fftwf_complex*>(to.data()), flags);
                break;
            case Kind::InverseReal:
                plan = fftwf_plan_dft_c2r_1d(static_cast<int>(n),
                                             reinterpret_cast<fftwf_complex*>(from.data()), to.data(), flags);
                break;
            case Kind::Complex:
            case Kind::InverseComplex:
                plan = fftwf_plan_dft_1d(static_cast<int>(n), reinterpret_cast<fftwf_complex*>(from.data()),
                                         reinterpret_cast<fftwf_complex*>(to.data()),
                                         kind == Kind::Complex ? FFTW_FORWARD : FFTW_BACKWARD, flags);
                break;
        }
        if (plan == nullptr) {
            throw Error(ErrorCode::InvalidState, "fftw3: cannot plan a transform of " + std::to_string(n) + " values");
        }
        plans_.emplace(Key(kind, n), plan);
        return plan;
    }

private:
    std::mutex mutex_;
    std::map<Key, fftwf_plan> plans_;
};

Plans& plans() {
    static Plans plans;
    return plans;
}

//! The transforms of FFTW are plain sums; an inverse one is scaled by 1/n here, over `count`
//! values (twice as many as n when they are complex).
void divide(float* data, unsigned count, unsigned n) {
    const float factor = 1.0f / static_cast<float>(n);
    for (unsigned i = 0; i < count; ++i) {
        data[i] *= factor;
    }
}

} // namespace

const char* backend() noexcept {
    return "fftw3";
}

void real_to_complex(const float* in, float* out, unsigned n) {
    fftwf_execute_dft_r2c(plans().get(Kind::Real, n), const_cast<float*>(in),
                          reinterpret_cast<fftwf_complex*>(out));
}

void complex_to_real(const float* in, float* out, unsigned n) {
    // FFTW may write over the input of a complex-to-real transform, so it is given a copy.
    thread_local std::vector<float> copy;
    copy.assign(in, in + 2 * (n / 2 + 1));
    fftwf_execute_dft_c2r(plans().get(Kind::InverseReal, n),
                          reinterpret_cast<fftwf_complex*>(copy.data()), out);
    divide(out, n, n);
}

void complex_to_complex(const float* in, float* out, unsigned n) {
    fftwf_execute_dft(plans().get(Kind::Complex, n),
                      reinterpret_cast<fftwf_complex*>(const_cast<float*>(in)),
                      reinterpret_cast<fftwf_complex*>(out));
}

void inverse_complex_to_complex(const float* in, float* out, unsigned n) {
    fftwf_execute_dft(plans().get(Kind::InverseComplex, n),
                      reinterpret_cast<fftwf_complex*>(const_cast<float*>(in)),
                      reinterpret_cast<fftwf_complex*>(out));
    divide(out, 2 * n, n);
}

} // namespace phasotron::fft

#else // PocketFFT

#include <pocketfft_hdronly.h>

namespace phasotron::fft {

namespace {

using pocketfft::shape_t;
using pocketfft::stride_t;

using pocketfft::c2c;
using pocketfft::c2r;
using pocketfft::r2c;

//! The n values of a one-dimensional transform, adjacent in memory, along their one axis, as
//! reals or as complex numbers.
struct Line {
    Line(unsigned n)
        : shape(1, static_cast<std::size_t>(n)), real(1, sizeof(float)),
          complex(1, 2 * sizeof(float)), axes(1, 0) {}
    shape_t shape;
    stride_t real;
    stride_t complex;
    shape_t axes;
};

} // namespace

const char* backend() noexcept {
    return "pocketfft";
}

void real_to_complex(const float* in, float* out, unsigned n) {
    const Line line(n);
    r2c(line.shape, line.real, line.complex, 0, pocketfft::FORWARD, in,
        reinterpret_cast<std::complex<float>*>(out), 1.0f);
}

void complex_to_real(const float* in, float* out, unsigned n) {
    const Line line(n);
    c2r(line.shape, line.complex, line.real, 0, pocketfft::BACKWARD,
        reinterpret_cast<const std::complex<float>*>(in), out, 1.0f / static_cast<float>(n));
}

void complex_to_complex(const float* in, float* out, unsigned n) {
    const Line line(n);
    c2c(line.shape, line.complex, line.complex, line.axes, pocketfft::FORWARD,
        reinterpret_cast<const std::complex<float>*>(in), reinterpret_cast<std::complex<float>*>(out), 1.0f);
}

void inverse_complex_to_complex(const float* in, float* out, unsigned n) {
    const Line line(n);
    c2c(line.shape, line.complex, line.complex, line.axes, pocketfft::BACKWARD,
        reinterpret_cast<const std::complex<float>*>(in), reinterpret_cast<std::complex<float>*>(out),
        1.0f / static_cast<float>(n));
}

} // namespace phasotron::fft

#endif
