// One-dimensional FFTs of float data, in the conventions the convolution family works in.
// PocketFFT computes them, or FFTW3f when PHASOTRON_WITH_FFTW3 is on; nothing else knows which.
#pragma once

namespace phasotron::fft {

//! The library that computes the transforms: "pocketfft" or "fftw3".
const char* backend() noexcept;

// A complex number is two floats, real part then imaginary. A forward transform is the plain sum
// over the samples, and an inverse transform is scaled by 1/n, so that an inverse undoes a forward
// whichever library computes them. `in` and `out` do not overlap, and need no alignment.

//! The n real samples in `in` as the n/2 + 1 complex values of its non-negative frequencies.
void real_to_complex(const float* in, float* out, unsigned n);

//! The n/2 + 1 complex values of the non-negative frequencies in `in`, the negative ones being
//! their conjugates, as n real samples.
void complex_to_real(const float* in, float* out, unsigned n);

//! The n complex samples in `in` as n complex values: the one at index k is of frequency k/n
//! cycles per sample up to k = n/2 - 1, and of (k - n)/n from n/2 on.
void complex_to_complex(const float* in, float* out, unsigned n);

//! Its inverse.
void inverse_complex_to_complex(const float* in, float* out, unsigned n);

} // namespace phasotron::fft
