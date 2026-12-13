# Polyco fixtures

`synthetic.polyco`: two polynomial sets three hours apart for a 10 Hz pulsar (period 0.1 s)
slowing down at -1e-10 Hz/s, starting at MJD 58000.0000. It covers MJD 58000 from 00:00 to 04:39,
which includes the search-mode fixtures in `../psrfits/` (MJD 58000.1234), and has the same
period as their pulsar. The coefficients were made from the description above; the same text is
parsed in `tests/unit/test_predict.cpp`.
