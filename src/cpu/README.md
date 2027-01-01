# CPU Search Engines

Start with [v40](README_v40.md) for either kind of Cunningham chain. The
[CPU engine](cc_gmp_v40.c) uses GMP and POSIX threads. It can sweep a range
with checkpoints or sample random work units. Both modes select a primorial
lattice from the search range.

The [test suite](tests/v40/run_tests.sh) compares sweeps with an independent
[reference enumerator](tests/v40/cc_ref.c), checks known roots and tests
recovery after interruption. The [CUDA version](../cuda/README_v40.md)
uses the same host checks.

## Earlier engines

**Coverage warning.** The archived v33 and v34 engines can skip the top of
a search interval. Both print `SEARCH COMPLETE` while missing the known
88-bit CC18a in windows of 4,096, 4 and 2 integers. The [v40 comparison
tests](tests/v40/compare_ref.sh) check all three windows against an
independent reference. Use a fresh v40 sweep to cover intervals previously
searched with v33 or v34.

- `cc_gmp_v33_03.c`
  Legacy baseline engine from the March 2026 public release. The December
  2026 update records the run parameters and resumes at the unfinished
  part of each batch after a stop. See FIX-23 and FIX-24 in the file header.

- `cc_gmp_v34_bit-vector_10.c`
  Experimental CPU engine based on John Armitage's bit-vector L2 filter plus
  additional optimizations for wide searches such as 153-bit CC15+. The
  [v34 guide](README_v34_bit-vector.md) covers checkpointing, the faster
  default sieve and the optional `--deep-sieve N` setting.
