# PSRFITS search-mode fixtures

Small files made with PSRCHIVE tools from synthetic filterbank data, for the tests of the
PSRFITS reader and of the fold:

```sh
fake -period 100 -dm 2.0 -nbits 8 -nchans 8 -tsamp 80 -tobs 1 -tstart 58000.123456789 \
     -nifs 1 -fch1 433.968 -foff 0.062 -seed 11 > f1.fil
digifits -q -b 8 -nsblk 1024 -o search_8bit_1pol f1.fil        # likewise -b 2 and -b 1
digifits -q -b 4 -c -nsblk 512 -o search_4bit_1pol_const f1.fil
mv search_8bit_1pol search_8bit_1pol.fits                        # digifits adds no extension
```

`search_8bit_2pol.fits` and `search_2bit_2pol.fits` were made the same way from `-nifs 2 -seed 12`
data. Their two polarizations hold independent noise, which is what tells the order of the
values inside a sample apart: PSRFITS lists them polarization by polarization, channel fastest,
and this is how dspsr reads them.
`fold_mode.ar` is what `dspsr -b 64 -c 0.1 -L 10 -A` folds out of a larger 64-channel version of the
same signal; it stands for a file that is PSRFITS but not search mode.

Each search file holds 1 s of 8 channels at 12500 Hz: 12 rows of 1024 samples (the 4-bit one:
25 rows of 512). The pulsar has a period of 0.1 s.
