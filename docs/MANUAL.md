# Phasotron — User Manual

Phasotron is a modern C++17 pulsar baseband / voltage → folded archive DSP engine. It reads PSRFITS search-mode data, SIGPROC filterbank files, or DADA baseband files, optionally dedisperses and channels them, and writes PSRFITS folded archives. The command-line interface follows dspsr as closely as possible.

## Table of Contents

1. [Installation](#1-installation)
2. [Quick Start](#2-quick-start)
3. [psrfold — Folding Pulsar Data](#3-psrfold--folding-pulsar-data)
4. [psrfil — Writing Filterbank Files](#4-psrfil--writing-filterbank-files)
5. [Input Formats](#5-input-formats)
6. [Processing Model](#6-processing-model)
7. [Performance Tuning](#7-performance-tuning)
8. [Troubleshooting](#8-troubleshooting)
9. [Node Reference](#9-node-reference)

---

## 1. Installation

### Prerequisites

- CMake ≥ 3.18
- C++17 compiler (GCC 9+, Clang 10+, Apple Clang)
- **CFITSIO** (the only required system dependency)

```bash
# Debian / Ubuntu
sudo apt install cmake g++ pkg-config libcfitsio-dev

# macOS (Homebrew)
brew install cmake cfitsio
```

### Build

```bash
git clone https://github.com/zhangyazhou416/phasotron.git
cd phasotron
cmake --preset release
cmake --build --preset release -j
ctest --preset release --output-on-failure
```

Presets: `debug`, `release`, `asan` (AddressSanitizer + UBSan).

Optional features:

| Flag | Default | Description |
|------|---------|-------------|
| `PHASOTRON_WITH_FFTW3` | OFF | Use FFTW3f instead of bundled PocketFFT |
| `PHASOTRON_WITH_OPENMP` | ON | Enable OpenMP parallelization |
| `PHASOTRON_WITH_CUDA` | OFF | CUDA GPU acceleration |
| `PHASOTRON_WITH_JUE` | auto | DADA ring buffer input |
| `PHASOTRON_ENABLE_SANITIZERS` | OFF | ASan + UBSan |

---

## 2. Quick Start

### Fold a search-mode PSRFITS file

```bash
# The simplest fold: 64 phase bins, 0.1 s period, 10 s sub-integrations
psrfold -b 64 -c 0.1 -L 10 -o out.ar search.fits
```

### Fold with a predictor

```bash
# Polyco predictor (Tempo1 format)
psrfold -b 256 -P polyco.dat -L 30 -o out.ar search.fits

# T2PREDICT file (Tempo2 ChebyModelSet format) — same -P option, auto-detected
psrfold -b 256 -P t2predict.txt -L 30 -o out.ar search.fits
```

### Coherent dedispersion + filterbank

```bash
# Dedisperse at DM=12.5, split into 512 channels, fold
psrfold -D 12.5 -F 512 -b 128 -c 0.005 -L 10 -o out.ar baseband.dada

# Dedispersion inside the filterbank (dspsr -F N:D)
psrfold -D 12.5 -F 512:D -b 128 -c 0.005 -L 10 -o out.ar baseband.dada

# Dedispersion before the filterbank (dspsr -F N:B)
psrfold -D 12.5 -F 512:B -b 128 -c 0.005 -L 10 -o out.ar baseband.dada
```

### Inter-channel delay removal (-K)

```bash
# Remove dispersive delays between channels (incoherent)
psrfold -D 20 -K -b 64 -c 0.1 -L 10 -o out.ar search.fits
```

### Multi-core folding

```bash
# Use 4 CPU threads; result is identical to single-thread
psrfold --threads 4 -b 64 -c 0.1 -L 10 -o out.ar search.fits
```

### Convert to filterbank file (psrfil)

```bash
# Write an 8-bit SIGPROC filterbank file
psrfil -b 8 -o out.fil search.fits

# Write a 32-bit float filterbank file
psrfil --float32 -o out.fil baseband.dada
```

### Inspect the plan

```bash
# See the processing pipeline before running it
psrfold -b 64 -c 0.1 -D 10 -F 512 -L 10 -o out.ar baseband.dada --print-plan
```

---

## 3. psrfold — Folding Pulsar Data

`psrfold` reads raw data and writes a PSRFITS folded archive.

### Usage

```
psrfold -b NBIN [-c PERIOD | -P PREDICTOR] [-o ARCHIVE] [options] FILE
```

### Folding Options

| Option | Description |
|--------|-------------|
| `-b NBIN` | Phase bins per period (**required**) |
| `-c PERIOD` | Constant folding period in seconds |
| `-P FILE` | Polyco (.polyco) or T2PREDICT predictor file |
| `-p PHASE` | Reference phase of bin zero in turns |
| `--cepoch MJD` | Epoch of phase zero (MJD, or "start") |
| `-E FILE` | Ephemeris file (.par) — not implemented; use -P |

### Dispersion / Channelisation

| Option | Description |
|--------|-------------|
| `-D DM` | Coherent dispersion measure (pc/cm³); 0 for none |
| `-K` | Remove inter-channel dispersion delays (incoherent); automatic with `-F` and `-D` |
| `-F N[:D\|:B]` | Split into N channels; :D = inside filterbank, :B = before |
| `--t-taper NAME` | Window function: hanning, welch, bartlett, top_hat |

With `-F N:D -D DM` the filterbank response corrects only the phase within each channel,
as in dspsr.  psrfold adds the inter-channel sample delays automatically in that case (and
when a filterbank is followed by `-D`); giving `-K` explicitly is accepted and does not add
them twice.  For a long integration with a binary pulsar, also supply an accurate period
(enough digits for the integration length) or a predictor via `-P`, otherwise the pulse
smears in phase.

### Sub-integration

| Option | Description |
|--------|-------------|
| `-L SECONDS` | Sub-integration length (default 60) |
| `--Lepoch MJD` | Epoch of first sub-integration (MJD or "start") |
| `--Lmin SECONDS` | Discard shorter sub-integrations |
| `--turns N` | Sub-integration length in turns |
| `-s` | Single-pulse (--turns 1) |
| `-y` | Output partial sub-integrations |
| `-A` | All sub-integrations in one file |

### Output

| Option | Description |
|--------|-------------|
| `-o FILE` | Output archive path (default: m<MJD>.ar) |
| `-O` | Overwrite existing file |
| `-e EXT` | Filename extension (default .ar) |
| `-a CLASS` | Archive class (PSRFITS only) |
| `--float32` | Store float32 instead of int16 profiles |

### Performance

| Option | Description |
|--------|-------------|
| `--threads N` | CPU threads (0 = auto-detect) |
| `-U MB\|minX` | RAM limit |
| `-Z LIB` | FFT library (pocketfft, fftw3f, help) |

### Pipeline Control

| Option | Description |
|--------|-------------|
| `--flow TEXT` | Declare processing flow explicitly |
| `--print-plan` | Print compiled plan and exit |
| `--list-nodes` | List available node kinds |

---

## 4. psrfil — Writing Filterbank Files

`psrfil` reads any supported input and writes a SIGPROC filterbank file.

### Usage

```
psrfil [-b NBITS] [-o FILE] [options] INPUT
```

### Options

| Option | Description |
|--------|-------------|
| `-b N` | Output bits per sample (8, 16, 32; default 8) |
| `-o FILE` | Output file (default: <input>.fil) |
| `-D DM` | Coherent dedispersion |
| `-F N[:D\|:B]` | Split into N channels |
| `-d MODE` | Detection mode |
| `--float32` | Write 32-bit float (sets -b 32) |
| `--flow TEXT` | Declare processing flow explicitly |

---

## 5. Input Formats

| Format | Extension | Auto-detected | Bits | State |
|--------|-----------|---------------|------|-------|
| PSRFITS search | `.fits` | Yes | 1,2,4,8,16 | any |
| SIGPROC filterbank | `.fil` | Yes | 1,2,4,8,16,32 | detected |
| DADA baseband | `.dada` | Yes | 4,8 | any |

Format detection is automatic based on file contents. Use `--format` to force a specific format.

---

## 6. Processing Model

Phasotron's processing model has three layers:

### Flow (declarative)

A `Flow` describes *what* to do. It is a chain of nodes connected by `|`:

```
unpack | detect | dedisperse(dm=10) | filterbank(n=512) | fold(nbin=64,period=0.1,subint=10) | write(file=out.ar)
```

Use `--flow` to write a flow explicitly, or let `psrfold` build one from its options.

### Plan (compiled)

The `Planner` compiles a `Flow` into a `Plan`:

- Checks types and inserts converters (`unpack`, `detect`, `fold`) automatically
- Fuses adjacent operations (e.g. two `dedisperse` → one with summed DM)
- Computes window geometry: job span, lookback, alignment

Use `--print-plan` to see the compiled plan.

### Runtime (execution)

The `Runtime` executes a `Plan`:

- Single-threaded: processes jobs (windows) sequentially, feeds reduce nodes in stream order
- Multi-threaded (`--threads N`): partitions total samples among N workers, each with its own Source and Plan; sub-integration boundaries are deterministic

---

## 7. Performance Tuning

### CPU Threads

```bash
# Auto-detect cores
psrfold --threads 0 -b 64 -c 0.1 -L 10 -o out.ar search.fits

# Explicit count
psrfold --threads 4 -b 64 -c 0.1 -L 10 -o out.ar search.fits
```

The output is identical regardless of thread count (same sub-integration boundaries).

### RAM Limit

```bash
# Limit to 256 MB per worker
psrfold -U 256 -b 64 -c 0.1 -L 10 -o out.ar search.fits

# Limit to 1 GB
psrfold -U 1024 -b 64 -c 0.1 -L 10 -o out.ar search.fits
```

### FFT Backend

```bash
# List available FFT libraries
psrfold -Z help

# Use FFTW3f (if built with PHASOTRON_WITH_FFTW3)
psrfold -Z fftw3f -b 64 -c 0.1 -L 10 -o out.ar search.fits
```

---

## 8. Troubleshooting

### "cannot read file: it is neither PSRFITS, DADA nor SIGPROC"

The file format was not recognised. Verify the file type:

```bash
# Check PSRFITS headers
fitsheader search.fits | grep FITSTYPE

# Check SIGPROC header
head -c 16 filterbank.fil | od -A x -t d4   # first int32 should be 12 (= len("HEADER_START"))
```

### "-D needs voltages, got detected samples"

Coherent dedispersion requires baseband (Nyquist/Analytic) data. For detected (filterbank) data, use `-K` for inter-channel delay removal:

```bash
psrfold -D 20 -K -b 64 -c 0.1 -L 10 -o out.ar filterbank.fits
```

### "MJD ... is not covered by any ChebyModel segment"

The observation time is outside the T2PREDICT file's TIME_RANGE. Regenerate the predictor with a wider time window using tempo2:

```bash
tempo2 -gr predictor -f parfile.par -start <obs_start> -end <obs_end>
```

### Unexpected phase / bin alignment

Phasotron's phase alignment follows dspsr exactly. Check:

- `--cepoch start` uses the observation start time as phase zero
- Without `--cepoch`, MJD 0 is the phase reference (same as dspsr without -cepoch)
- The first bin of the profile corresponds to the reference phase (0 turns by default, changed with `-p`)

---

## 9. Node Reference

Built-in node kinds (use `--list-nodes` to see available nodes):

| Node | Parameters | Description |
|------|-----------|-------------|
| `unpack` | `layout` (auto/fpt/tfp), `scloffs` (0/1) | Convert packed bits to float32 |
| `detect` | `mode` (intensity/ppqq/pp/qq/power/coherence/stokes) | Form detected powers from voltages |
| `dedisperse` | `dm` (pc/cm³), `nfft` (optional) | Coherent dedispersion via FFT overlap-save |
| `filterbank` | `n` (channels), `taper`, `nfft`, `dm` | Split each input channel into n output channels |
| `sample_delay` | `dm` | Inter-channel delay removal (dspsr -K) |
| `fold` | `nbin`, `period` or `polyco`, `subint` or `turns`, `epoch`, `subint_epoch`, `phase` | Fold detected samples into phase bins |
| `write` | `file`, `command`, `float32` (0/1), `overwrite` (0/1), `Lmin` | Write PSRFITS folded archive |
| `write_sigproc` | `file`, `nbits` (8/16/32), `command` | Write SIGPROC filterbank file |