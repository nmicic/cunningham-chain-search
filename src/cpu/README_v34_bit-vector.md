# cc_gmp_v34_bit-vector_10: CPU Cunningham Chain Search (Bit-Vector L2)

> **Coverage warning for the archived v34 engine.** A sweep can skip the
> upper end of a range and still print `SEARCH COMPLETE`. In particular, it
> misses `0xb149165114f43bf4f72249` in the 4,096-, 4- and 2-integer prefix
> windows in [compare_ref.sh](tests/v40/compare_ref.sh). Both the independent
> reference and [v40](README_v40.md) find the CC18a in all three. Use a fresh
> v40 sweep when complete interval coverage matters.

Experimental CPU search engine for long first-kind Cunningham chains.
Built on `cc_gmp_v33_03.c` with John Armitage's bit-vector L2 filter and a
small set of additional optimizations. Intended use is high-bit CPU searches
(notably 153-bit CC15+) where GPU wide-mode buffering makes GPU runs slower,
so the CPU path can dominate.

## Build

```bash
gcc -O3 -march=native -flto -o cc_v34_bit-vector_10 \
    cc_gmp_v34_bit-vector_10.c -lgmp -lpthread -lm
```

Requires: GCC with `__builtin_ctzll`, GMP, pthreads.

Add `-DLEGACY_SIEVE` to build the line sieve and kill-table layout used before
December 2026 (for comparisons). The checkpoint fixes apply to both builds.

## Quick Start

```bash
# Run self-tests
./cc_v34_bit-vector_10 --test

# 153-bit CC15 search (intended use case)
./cc_v34_bit-vector_10 --prefix 0b1 --sequential \
    --bits 153 --target 15 --log 15 --threads 16

# Sieve-only throughput (no proving)
./cc_v34_bit-vector_10 --prefix 0b1 --sequential \
    --bits 89 --target 13 --threads 4 --log 50000 --sieve-only

# Baseline comparison (disable bit-vector filter)
./cc_v34_bit-vector_10 --no-bitvec --prefix 0b1 --sequential \
    --bits 89 --target 13 --threads 4 --log 50000
```

## Key Flags

| Flag | Purpose |
|------|---------|
| `--bits N` | Bit-size of candidate roots |
| `--target N` | Minimum chain length to report |
| `--log N` | Minimum chain length to log (set = target for reverse-prove gain) |
| `--threads N` | Worker threads |
| `--prefix 0bXXX` | Binary prefix for sequential search |
| `--sequential` | Sequential prefix scan (vs random chunks) |
| `--no-bitvec` | Disable bit-vector L2 filter (fallback to v33 behavior) |
| `--no-ext2` | Disable OPT-G super-ext-L2 filter |
| `--ext2` | Force-enable OPT-G (overrides auto-tune at low bits) |
| `--sieve-only` | Run sieve filters only (no proving), for throughput checks |
| `--line-depth N` | Line sieve over chain positions 0..N (default 17; use 14 for CC15) |
| `--deep-sieve N` | Also sieve line-sieve survivors with primes 865..N (off by default; 865 ≤ N ≤ 100000) |
| `--checkpoint FILE` | Write a checkpoint to FILE (sequential mode) |
| `--resume` | Resume from the checkpoint file |
| `--screen-primes N` | Number of chain screening primes (default 132) |

## What’s New vs v33_03

Short summary of the effective changes:

- Bit-vector L2 filter (John Armitage) for 64 candidates at once.
- OPT-A: incremental `tile_M_line` update.
- OPT-B: `ctzll` survivor iteration.
- OPT-E: reverse-prove at top chain position.
- OPT-I: birth-certificate root detection when `n == 1 (mod q)`.
- OPT-G: super-ext-L2 bitmask for 101–127.
- OPT-C: packed L1 line-sieve kill table.

The primary benchmark summary is included in the header of
`cc_gmp_v34_bit-vector_10.c`.

## Fixes and changes, December 2026

- **Checkpoint and resume.** The checkpoint saved the next tile not yet handed
  to a thread, and the last one was written before the threads stopped. A
  resume after Ctrl+C, a kill or a crash therefore skipped the unsearched part
  of up to one 500-tile batch per thread. The checkpoint now holds the first
  tile not yet searched of the lowest batch in flight, and the last one is
  written after the threads have stopped. In a 52-bit, target-11 sweep stopped
  after a few seconds and resumed, the old build lost 3 and 2 of the 90 chains
  (two trials), the fixed build none (three trials).
- **Checkpoint parameters.** A third checkpoint line records target, line
  depth, bits and prefix (older builds ignore it). Resuming with other values,
  or from a tile outside the `--bits`/`--prefix` range, stops with FATAL.
- **Short targets.** `--target 6` or lower gives more than 16384 CRT base
  classes. The run stopped with a misleading "No valid CRT bases found"; it
  now names the class limit as the cause.
- **Line sieve at position 0.** The line sieve also covers the root itself, so
  the per-candidate trial division of the root is skipped: about 32% fewer
  line-sieve survivors, same chains.
- **Kill-table layout.** The bit-vector kill tables keep the block index
  innermost.
- **`--deep-sieve N`** (off by default) sieves line-sieve survivors with the
  primes 865..N at the same chain positions, so far fewer candidates reach the
  primality tests. For candidates reached by the legacy range iterator, the
  extra sieve preserves chains longer than the line depth. Shorter chains
  and chains found through a later term can be lost. The range limitation
  above also applies when the extra sieve is disabled.

Same range, 16 threads, wall time:

| Run | Before | Now | `--deep-sieve 3000` |
|-----|-------:|----:|--------------------:|
| 89 bits, target 18, sieve only | 18.1 s | 14.2 s | 14.2 s |
| 89 bits, target 18 | 18.1–19.1 s | 14.2 s | 14.2 s (prime tests 549804 → 32753) |
| 153 bits, target 15, line depth 14 | 14.4 s | 7.8 s | 6.7 s (prime tests 372684 → 36427) |

Before and now run the same number of primality tests and find the same
chains.

Historical checks of the archived build — `--test` passes (19 of 19). A 52-bit, target-11
sweep gives the same 90 chains as before, including all 77 roots of a
brute-force reference. All 266 known roots in the root test are found with
the correct length (also with `--deep-sieve 3000`).

## Correctness

Compatibility checks against `cc_gmp_v33_03.c` are included in the source
header and in the built-in `--test` suite.

## Credits

- Nenad Micic — base engine `cc_gmp_v33_03.c` and infrastructure
- John Armitage — bit-vector L2 filter algorithm (Oxford, 2021)

Apache 2.0. See LICENSE in the main repo.
