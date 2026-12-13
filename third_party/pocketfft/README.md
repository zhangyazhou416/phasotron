# PocketFFT

`pocketfft_hdronly.h` is vendored unchanged from <https://github.com/mreineck/pocketfft>, the
head of its `cpp` branch at commit `2b80f5e8f323e5c5f5aa8f4f579265d9c364728d`
(sha256 `c24d4e4ad1bc3a4b58fe658b90f3675588d5cb73787fb728e439fa1135c1fe5d`), under the BSD
3-clause licence at the top of the file. It is the default FFT of `phasotron_ops`, included by
`src/ops/fft.cpp` only and compiled with `POCKETFFT_NO_MULTITHREADING`: Phasotron runs jobs in
parallel, not the inside of a transform. With `-DPHASOTRON_WITH_FFTW3=ON` the system FFTW3f takes
its place and this directory is not used.

To update: download the file from the commit to move to, replace it here, and change the commit
and checksum above.
