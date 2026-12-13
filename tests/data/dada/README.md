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

## Coherently dedispersed

What old dspsr makes of the file with its dispersion taken out coherently, for the tests of the
convolution:

```sh
# its dedispersed voltages, one sample in eight kept
dspsr -D 10 -L 1 -Lmin 0.01 -A -a psrfits -O ref baseband_2pol.dada -dump Detection   # writes pre_Detection.dump
head -c $((4096 + 65184 * 4)) baseband_2pol.dada > dm10_cut.dada
dspsr -D 10 -b 64 -c 0.002048 -cepoch start -L 1 -Lmin 0.01 -A -a psrfits -O dspsr_dedispersed_dm10 dm10_cut.dada
head -c $((4096 + 64512 * 4)) baseband_2pol.dada > dm40_cut.dada
dspsr -D 40 -b 64 -c 0.002048 -cepoch start -L 1 -Lmin 0.01 -A -a psrfits -O dspsr_dedispersed_dm40 dm40_cut.dada
```

- The dump is a 4096-byte header followed by float32 `[time][pol][re, im]`. `dspsr_dedispersed_dm10.f32`
  is it without the header, keeping the samples whose index is 0 or 15 modulo 16: both ends of every
  segment of 224 outputs, and a pair of neighbours every sixteen samples, 8176 in all. The last
  twelve lie past the end of what Phasotron makes of the whole file, so the test does not compare
  them. dspsr's dedispersion scales the voltages by the square root of its FFT length, 16 here.
- `dspsr_dedispersed_dm10.ar` and `dspsr_dedispersed_dm40.ar` are what dspsr folds out of the first
  65184 and the first 64512 samples of the file, header included. The cuts are a whole number of
  the convolution's segments: 224 outputs of a 256-point FFT at a dispersion measure of 10, and 896
  outputs of a 1024-point FFT at 40. Both programs then fold exactly the same samples, and their
  archives agree: the profiles to within a step of the 16 bits, the length of the sub-integration
  exactly. The scales differ by the FFT length, which undoes dspsr's extra factor; the time stamps
  are worked out as described above; dspsr's stream begins 16 us and 64 us into the file, where
  the first valid output is, so its sub-integration holds no invalid sample and weighs 1, where
  Phasotron's spans the whole file and weighs the valid share.

## Split into channels

What old dspsr makes of the file with its band split into eight channels, for the tests of the
filterbank:

```sh
# its voltages before the detection, in the order of the FFT bins
dspsr -F 8 -D 0 -L 1 -Lmin 0.01 -A -a psrfits -O ref baseband_2pol.dada -dump Detection   # writes pre_Detection.dump
dspsr -F 8 -t-taper hanning -D 0 -L 1 -Lmin 0.01 -A -a psrfits -O ref baseband_2pol.dada -dump Detection
dspsr -F 8 -D 0 -b 64 -c 0.002048 -cepoch start -L 1 -Lmin 0.01 -A -a psrfits -O dspsr_filterbank_8 baseband_2pol.dada
dspsr -F 8 -t-taper hanning -D 0 -b 64 -c 0.002048 -cepoch start -L 1 -Lmin 0.01 -A -a psrfits -O dspsr_filterbank_8_hanning baseband_2pol.dada
head -c $((4096 + 4 * 65530)) baseband_2pol.dada > cut.dada
dspsr -F 8 -D 0 -b 64 -c 0.002048 -cepoch start -L 1 -Lmin 0.01 -A -a psrfits -O dspsr_filterbank_8_cut cut.dada

# with the dedispersion inside the filterbank
dspsr -F 8:D -D 10 -L 1 -Lmin 0.01 -A -a psrfits -O ref baseband_2pol.dada -dump Detection
dspsr -F 8:D -D 10 -b 64 -c 0.002048 -cepoch start -L 1 -Lmin 0.01 -A -a psrfits -O dspsr_filterbank_8_dm10 baseband_2pol.dada
```

- `-F 8` divides the 1 MHz band into eight channels of 125 kHz and keeps one sample of eight: 65536
  samples become 8192. Each is the FFT of its block of eight samples, divided by the square root of
  eight, as Phasotron's filterbank makes it.
- The dumps are a 4096-byte header followed by float32 `[time][channel][pol][re, im]`, with the
  channels in the order of the FFT bins: channel k holds bin k. `dspsr_filterbank_8.f32` and
  `dspsr_filterbank_8_hanning.f32` are the dumps without the header, keeping the first 64 samples,
  every 64th from there, and the last 64: 254 in all.
- dspsr's stream keeps the order of the FFT, and swaps the channels when the archive is written: its
  archive channel j holds stream channel (j + 4) mod 8, and `DAT_FREQ` counts from the top edge of
  the band, 1420.5, by -0.125 MHz a channel. Phasotron's filterbank turns out its channels in the
  order of the band to begin with, so its channel (k + 4) mod 8 is compared with dump channel k, and
  its `DAT_FREQ` is dspsr's to the bit.
- The archives agree: the profiles to within one step of the 16 bits (5 of 2048 values, 2 with the
  Hanning taper), the scales to within 4e-7, the length of the sub-integration exactly. dspsr's
  voltages are the same size as Phasotron's here, and its stream begins where the file does, so
  every channel weighs 1 in both.
- `cut.dada` holds the first 65530 samples of the file, 8191 whole blocks and six samples of
  another. dspsr's stream holds whole blocks only: its sub-integration lasts 0.065528 s and weighs
  1. Phasotron's spans the cut as it is, 8192 samples of which the last is worth nothing, so its
  sub-integration lasts the same 0.065528 s and weighs 8191/8192.
- `-F 8:D` multiplies the dedispersion into the FFT of the filterbank, over eight bins to a channel:
  blocks of 64 samples every 48, six outputs of eight kept, so 8190 samples to a channel, and the
  last block ends with the file. `dspsr_filterbank_8_dm10.f32` is its dump without the header,
  keeping the first 64 samples, every 64th from there, and the last 64: 254 in all, in the order of
  the FFT bins as above. Its sample m is output m + 6 of Phasotron, the first six outputs of which
  are cut from before the start of the stream. The voltages agree to 1.4e-7 of the largest.
- `dspsr_filterbank_8_dm10.ar` is its archive, which agrees as the plain ones do: 22 of 2048 values
  one step apart (two FFTs in each sample here), the scales to within 6e-7, the length of the
  sub-integration exactly. dspsr's stream begins at its first output, 8 us in, and weighs 1;
  Phasotron's spans the six outputs before that, worth nothing, and weighs 8190/8191. Each channel
  is eight bins wide and sits in the middle of its band, half a channel further in than with one
  bin to a channel: `DAT_FREQ` counts from 1420.4375 by -0.125 MHz, the same in both.
- Not kept: what dspsr makes of `-F 8 -D 10`, the dedispersion after the filterbank. This dspsr
  turns the dedispersion kernel by half a channel there (see `docs/DETAILED_DESIGN.md`, section
  5.4), where Phasotron keeps it in the order of the data. Its fold does not shift the channels by
  the dispersion measure: the archive above agrees without that.
