# `src/cuda/` — CUDA search engines

[CUDA v40](README_v40.md) supports both kinds of Cunningham chain. The
[engine](cc_cuda_v40.cu) runs the sieve and base-2 Fermat filters on the GPU
and checks candidates with GMP on the host. Use `--sequential` for a
checkpointed sweep or the default hunt mode for random sampling.

In a [measured 88-bit sweep](README_v40.md#measured) over 2^66 integers at
depth 18, v40 took 5.00 s and v15 took 500.98 s on an RTX 5090. Both found
the same CC18a. See the [benchmark method](../../docs/v40/performance.md)
for this window and its limits.

## Earlier engines

### `cc18_filter_cuda_CpC_v13.cu` — campaign engine, first-kind
Reference engine for the first-kind search. The [19 March dataset](https://github.com/nmicic/cunningham-chain-data/releases/tag/v2026-03-19-snapshot)
contains 1,551,489 distinct roots, including the [two CC18s](../../README.md#verify-both-cc18s).
The aggregate CSV does not identify which kernel found each root.
Three-stage modular-depth filter:
CRT base residues mod {5,7,11,13,17,19} → packed kmod sieves for
inner primes → wheel-lattice candidate enumeration. Steady ~57–65 G
candidates/sec on RTX 4090 / 5090 at depth 20. See
[`docs/SEARCH_PIPELINE.md`](../../docs/SEARCH_PIPELINE.md) for the
full pipeline description.

### `cc18_filter_cuda_CpC_v13b.cu` — second-kind specialization
Same architecture as v13, retargeted to **second-kind** chains
(`p_{k+1} = 2·p_k − 1`). The candidate generation and CRT layer carry
over almost unchanged; the prove path flips the recursion direction.
Found a handful of small CC16 second-kind entries. The bit-window
sweep runner is [`tools/run_cc17b_sequential.sh`](../../tools/run_cc17b_sequential.sh).

### `cc18_filter_cuda_CpC_v15.cu` — throughput-optimized first-kind
Same three-stage filter shape as v13, but the hot path is rebuilt for
Blackwell-era cache hierarchies: interleaved `kmod` tables for the L2
and ext-L2 stages, constant-memory ext-L2 bitmasks, packed line-sieve
kill masks, and cooperative per-prime residue setup inside the filter
kernel. Its speed depends mostly on the sieve depth (`--depth`, which
v15 caps at `--target`). On an RTX 5090 before the December 2026 fixes
it sieved about 97 billion candidates per second at depth 18 and
**over 100 billion** at depth 19 and 20 (105 and 112); the fixes cost
it about 4–6% at those depths ([measurements](#speed-after-the-fixes)).
Treat it as an optimization branch — the published campaign baseline
is still v13.

### `cc18_filter_cuda_CpC_v15b.cu` — throughput-optimized second-kind
v15 retargeted to second-kind chains with the same changes v13b makes
to v13, plus one more for the reverse prove order (chain term
`n·2^k − (2^k − 1)`). Supports `--prove-order forward|reverse` like v15.
At 69 bits, target 16, depth 16 on RTX 5090 it sieves about 33% more
candidates per second than v13b (77.8 vs 58.5 billion); on the test
suite below it finds the same chains as v13b and a brute-force reference.

### `experimental/` — fingerprint-pool Q-iteration (v16)
A different sampling strategy. Instead of one CRT shape per run, v16
iterates Q-values across ~4,200 small-prime fingerprint shapes drawn
from the **empirical distribution of real CC10+ chain roots** in
[`cunningham-chain-data`](https://github.com/nmicic/cunningham-chain-data).
Targets CC20/CC21 scale. Methodology is the contribution; records, if
any, would be a bonus. At depth 21 with reverse-prove and ~32 CPU
prove threads it has crossed **~145 G (Q,V)/s** in favorable configs
(note: `(Q, variant)` pairs/sec, not raw Q rate — divide by active
variants for per-Q throughput). See
[`experimental/README.md`](experimental/README.md) for the elevator
pitch and [`experimental/DESIGN.md`](experimental/DESIGN.md) for the
architecture deep-dive vs v15.

## Fixes of December 2026 (v13, v13b, v15, v15b)

Each engine's header has the full list. The ones that change results:

- **Base cap.** `MAX_BASES` was 64. Targets 18 and up have 36 CRT bases,
  but target 17 has 72 and target 16 has 108, and the bases past the
  64th were dropped without a message: 8 of 72 and 44 of 108 residue
  classes were never sieved. `MAX_BASES` is now 256 and a list that
  does not fit stops the run. To cover what an old sequential sweep
  missed, repeat it with the same `--target --depth --bits --prefix` and
  `--base-skip 64`; that run sieves only the bases the old one skipped.
  Random-mode runs cannot be repeated this way.
- **Buffer overflow.** A batch whose survivors or chain results did not
  fit lost the rest with only a `WARNING`. The buffer now grows and the
  batch is run again.
- **Checkpoint.** A hard kill lost the batch in flight on resume, and
  the periodic save only ran with the `--report` output, so
  `--report 600` saved every 10 minutes. The checkpoint now holds the
  batch in flight and is written every 60 s.
- **GPU prove width.** GPU prove works on 128-bit integers. When
  `--bits` + `--target` − 1 reached 128 the chain follow was cut short
  after a `WARNING` and chains were missed (a 117-bit CC16 from the
  HCC16 list among them). Such runs now prove on the CPU with GMP and
  print a `NOTE`.
- **Line sieve** now screens n itself as well as the later terms:
  about 32% fewer survivors reach the prover, with the same chains.
- **v13b self-tests** checked first-kind properties and 6 of 39 failed;
  they now test second-kind ones, and all pass.

Smaller ones: `--tiles N` covers exactly N tiles, CPU prove no longer
drops log lines past 256 per worker per batch, and `--verify-root`
applies the depth sieve too and says which prime rejects a root.

### Speed after the fixes

The sieve depth sets the speed: a deeper line sieve rejects more
candidates in the first stage, so each batch finishes sooner. Bit size
and prove order hardly matter: at depth 19 and 20, runs at 89, 98 and
107 bits, with forward or reverse proving, gave the same rates. The v15
figures below are from an isolated RTX 5090 benchmark with CPU
proving on 16 threads (`--prove-threads 16`), batch 524288 (131072 at
69 bits) and 16 blocks per SM, with the target equal to the depth.
Rates are billion candidates per second, each the mean of two to four
30-second runs.

| Bits | Depth | Before the fixes | After the fixes | Change |
|---:|---:|---:|---:|---:|
| 69 | 16 | 77.6 | 78.6 | +1.3% |
| 89 | 18 | 96.8 | 93.3 | −3.6% |
| 89 | 19 | 105.3 | 100.5 | −4.5% |
| 89 | 20 | 111.8 | 104.9 | −6.2% |

v13 and v13b got faster with the fixes: on another RTX 5090 host, v13
sieves 2.4% more candidates per second at 89 bits, depth 18, and v13b
4% more at 69 bits, depth 16.

Two of the fixes pull v15 in opposite directions. The buffer-overflow
fix makes it 6–8% slower at every depth: so that the survivor buffer
can grow, the sieve kernel now reads the buffer's size from an argument
instead of a constant fixed at compile time, and with that change the
compiler generates different code for v15's kernel. The new code uses
the same 40 registers and does no extra work per candidate, but it runs
slower. The line sieve's check of n makes v15 faster, by about 3% at
depth 18 and by less at greater depth, where fewer candidates survive
the sieve. Test builds that make one change at a time show the split
(89 bits):

| Build | Line sieve checks n | Survivor buffer size in the kernel | Depth 18 | Depth 19 | Depth 20 |
|---|---|---|---:|---:|---:|
| before the fixes | no | compile-time constant | 96.8 | 105.3 | 111.8 |
| after the fixes | yes | argument | 93.3 | 100.5 | 104.9 |
| test build | no | argument | 90.5 | 98.3 | 103.2 |
| test build | yes | compile-time constant | 99.5 | 106.8 | 112.0 |

At each depth all four find the same number of primes per candidate:
the check of n removes only survivors where n is not prime.

## A note on sampling: single seed, multi-seed, 4K seeds

The engines above sit at different points on a single-vs-multi-seed
spectrum, and that choice affects both throughput and how multiple
concurrent campaigns interact:

- **Single seed (v13 / v13b / v15 / v15b)** — one CRT shape per run; deterministic
  sequential coverage of one A-range. Best when you want a precise,
  reproducible sweep with no overlap risk between runs (each campaign is
  literally a different sieve shape).
- **Multi-seed, focused (v16 with `known_fingerprints_top10.txt` etc.)** —
  ~10 high-frequency fingerprints in one run; aggregate throughput is
  similar but per-variant Q-rate stays high.
- **Multi-seed, broad (v16 with `known_fingerprints_exp_d.txt`)** —
  ~4,248 fingerprints from the empirical CC10+ catalog; broadest
  coverage at the cost of thinner per-variant Q-rate.

**Recommended default for v16: single-seed sequential.** Put one
fingerprint in your pool file and run `--q-order sequential` — the
single variant gets the full GPU bandwidth (~160 G(Q,V)/s on RTX 5090,
measured), the walk is deterministic and resumable, and you can launch
many parallel campaigns (each on a different fingerprint) with zero
overlap. This is the v13 / v15 mental model applied to v16.

For **multi-seed broad campaigns**, use `--q-order random` (default,
`--q-seed 0` auto-seeds from `/dev/urandom`) — independent Q-sequences
make cross-run duplication probabilistically negligible. Avoid
`--q-order sequential` or `--q-band-mode exhaustive` on multi-seed
pools unless you are running a single campaign per pool, or the pools
are disjoint — those modes are deterministic and *will* re-cover the
same A-range if two runs share variants. The engine emits a startup
`WARNING` whenever deterministic Q coverage is active across multiple
variants. See
[`experimental/CONFIGURATION.md`](experimental/CONFIGURATION.md#running-multiple-campaigns-concurrently)
for the detailed table.

## Build

Each engine ships with a recommended `-arch` line and external deps
(`libgmp`, `pthread`). Quick reference for Blackwell / RTX 5090:

```bash
# v40 (both kinds, Blackwell)
nvcc -O3 -arch=sm_120 -std=c++17 -Xcompiler -O3,-march=native \
     src/cuda/cc_cuda_v40.cu -o cc_cuda_v40 -lgmp -lpthread

# v13 (Ada / sm_89 — adjust for Blackwell)
nvcc -O3 -arch=sm_89 src/cuda/cc18_filter_cuda_CpC_v13.cu \
     -o cc18_filter -lgmp -lpthread

# v13b (second-kind)
nvcc -O3 -arch=sm_89 src/cuda/cc18_filter_cuda_CpC_v13b.cu \
     -o cc18_filterb -lgmp -lpthread

# v15 (Blackwell)
nvcc -O3 -arch=sm_120 src/cuda/cc18_filter_cuda_CpC_v15.cu \
     -o cc18_filter_v15 -lgmp -lpthread

# v15b (second-kind, Blackwell)
nvcc -O3 -arch=sm_120 src/cuda/cc18_filter_cuda_CpC_v15b.cu \
     -o cc18_filter_v15b -lgmp -lpthread

# experimental v16 — uses its own Makefile
cd src/cuda/experimental && make -j
```
