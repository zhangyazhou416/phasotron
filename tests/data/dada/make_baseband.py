#!/usr/bin/env python3
"""Write the DADA baseband fixture: a block of ASCII header, then TFP samples of a made-up pulsar.

usage: make_baseband.py OUT [NSAMPLES]

One channel of two complex polarizations, 8 bits two's complement, which is what dspsr's generic
unpackers read when the header says nothing of the encoding. The noise is Gaussian with a sigma
of 32, next to the 33.8 that the levels of 8 bits are spaced for. The pulse is Gaussian, 60 high
and a tenth of the period wide, and arrives in phase in every value. A period is 2048 samples at
1 MHz, so that it, and each of 64 bins, is a whole number of samples; the data start at a whole
second. The default 65536 samples are 32 periods, 65.536 ms.
"""
import sys
import numpy as np

PERIOD_SAMPLES = 2048


def main():
    out = sys.argv[1]
    nsample = int(sys.argv[2]) if len(sys.argv) > 2 else 65536

    rng = np.random.default_rng(20170904)
    noise = rng.normal(0.0, 32.0, size=(nsample, 1, 2, 2))   # [time][chan][pol][real, imag]
    phase = (np.arange(nsample) % PERIOD_SAMPLES) / PERIOD_SAMPLES
    pulse = 60.0 * np.exp(-0.5 * ((phase - 0.5) / 0.1) ** 2)
    values = np.clip(np.rint(noise + pulse[:, None, None, None]), -128, 127).astype(np.int8)

    keys = [
        ("HDR_VERSION", "1.0"), ("HDR_SIZE", "4096"), ("INSTRUMENT", "PHSTEST"),
        ("TELESCOPE", "Parkes"), ("RECEIVER", "MB-10"), ("SOURCE", "J0437-4715"), ("MODE", "PSR"),
        ("RA", "04:37:15.896"), ("DEC", "-47:15:09.32"),
        ("FREQ", "1420.0"), ("BW", "-1.0"), ("NCHAN", "1"), ("NPOL", "2"), ("NBIT", "8"), ("NDIM", "2"),
        ("TSAMP", "1"), ("UTC_START", "2017-09-04-03:00:00"), ("OBS_OFFSET", "0"),
        ("RESOLUTION", "4"), ("FILE_SIZE", str(4096 + values.nbytes)),
    ]
    text = "".join("%-32s %s\n" % (k, v) for k, v in keys).encode()
    with open(out, "wb") as file:
        file.write(text + b"\0" * (4096 - len(text)))
        file.write(values.tobytes())
    print("wrote %s: %d samples, %d bytes" % (out, nsample, 4096 + values.nbytes))


if __name__ == "__main__":
    main()
