# CPU Search Engines

This folder contains the CPU/GMP search engines.

## Files

- `cc_gmp_v33_03.c`
  Legacy baseline engine from the March 2026 public release. Use this as the
  reference implementation for correctness and comparisons. December 2026:
  the same checkpoint fix as v34 (resuming after Ctrl+C, a kill or a crash no
  longer skips the unfinished part of each thread's batch, and a third
  checkpoint line records the run parameters), plus a clear message for
  `--target 6` or lower. Chains found are unchanged; see FIX-23 and FIX-24 in
  the file header.

- `cc_gmp_v34_bit-vector_10.c`
  Experimental CPU engine based on John Armitage's bit-vector L2 filter plus
  additional optimizations. Tuned for high-bit searches (notably 153-bit CC15+)
  where GPU wide-mode buffering makes GPU runs slower, so the CPU path can
  dominate. December 2026: checkpoint/resume no longer skips work after a
  stop, a faster default sieve, and an optional `--deep-sieve N`; see
  `README_v34_bit-vector.md`.

- `README_v34_bit-vector.md`
  Focused documentation for the v34 bit-vector engine.
