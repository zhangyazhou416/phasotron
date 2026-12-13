# DADA baseband fixtures

A DADA file of a made-up pulsar, and what old dspsr folds out of it, for the tests of the DADA
reader and of the closed loop on baseband data:

```sh
python3 make_baseband.py baseband_2pol.dada
dspsr -D 0 -b 64 -c 0.002048 -cepoch start -L 1 -Lmin 0.01 -A -a psrfits -O dspsr_baseband_2pol baseband_2pol.dada
```

`baseband_2pol.dada` holds 65536 samples of one channel of two complex polarizations, 8 bits two's
complement, at 1 MHz: 65.536 ms, 32 periods of 2.048 ms, with the pulse in phase in both
polarizations. A period, and each of 64 bins, is a whole number of samples (2048 and 32), and the
data start at a whole second, MJD 58000.125. The generator needs numpy.

dspsr reads such a file with its generic eight-bit unpacker and, told that nothing is to be
dedispersed (`-D 0`), detects it into its default coherency products before folding. The test of
the archive writer folds the file the same way, with the unpacking and the detection left to the
planner, and compares every value with dspsr's archive: the four profiles come out the same to the
last of the 16 bits, the scales and offsets the same to the bit, and the length of the
sub-integration the same.

`-cepoch start` puts phase zero at the start of the data in both programs. It matters here:
with dspsr's default, phase zero at MJD 0, dspsr works the phase out from a single double of the
seconds since MJD 0, which is good to about a microsecond, and a microsecond is a sample at 1 MHz.
Every edge between two bins then falls about a sample away from where Phasotron puts it, and the
profiles differ by 1% to 8% at the steepest parts of the pulse. On data sampled at tens of
kilohertz, such as the PSRFITS search files, the difference is below the 16 bits, and the default
configuration of the two agrees value for value. See `docs/PROCESSING_FLOW.md`, section 1.3.

The time stamps differ where the middle of a sub-integration falls exactly on a start of phase
zero, as it does here: Phasotron stamps it there, 0.032768 s after the start; dspsr works the
phase of the middle out from MJD 0 and shifts it once more by the reference phase, and stamps
0.0317435 s.
