# cc_cuda_v40 — Cunningham chain search, generation 40 (CUDA)

[`cc_cuda_v40.cu`](cc_cuda_v40.cu) searches both kinds of Cunningham chain. The GPU sieves work units and filters survivors with base-2 Fermat tests. Host threads reconstruct each candidate and repeat the [CPU engine's chain checks](../cpu/README_v40.md#how-it-works) before writing a find. The final GMP checks establish probable primality. Prove a chain independently before publication.

A sweep (`--sequential`) processes one interval and can save checkpoints. A hunt samples units with replacement. See the [common options](../cpu/README_v40.md#options), [coverage limits](../cpu/README_v40.md#limits) and [CUDA walkthrough](../../docs/v40/cuda.md).

## Build and first run

From the repository root on a CUDA host, use Bash, `nvcc`, a C++17 host compiler, POSIX threads and GMP development files. The reported tests used CUDA 13.5 on an RTX 5090 (`sm_120`). Choose an architecture supported by your GPU and toolkit if you use different hardware.

```bash
work=$(mktemp -d)
nvcc -O3 -arch=sm_120 -std=c++17 -Xcompiler -O3,-march=native \
  -o "$work/cc_cuda_v40" src/cuda/cc_cuda_v40.cu -lgmp -lpthread
"$work/cc_cuda_v40" --test

# Sweep the 88-bit CC18a window from the first measurement below.
"$work/cc_cuda_v40" --kind 1 --bits 88 --prefix 0b1011000101001001000101 \
  --target 18 --depth 18 --log 18 --threads 8 --sequential -o "$work/sweep.txt"

# Hunt second-kind CC16 in two bands for ten seconds.
"$work/cc_cuda_v40" --kind 2 --bits-min 69 --bits-max 70 --target 16 \
  --log 16 --time 10 -o "$work/hunt.txt"
```

The sweep should write `CC18a 0xb149165114f43bf4f72249` and end with `SEARCH COMPLETE`. For the [timing and verification procedure](../../docs/v40/performance.md), use a fresh output file per run.

## Differences from the CPU engine

| option | CUDA engine |
|---|---|
| `--threads N` | host threads that check the chains the GPU passes on (default 4) |
| `--device N` | select the CUDA device for this process (default 0) |
| `--deep-sieve S` | The default is 4000 above 128 bits. For smaller bands, use 2500 at depth ≤ 13 or at depth ≤ 16 for 97–128 bits, and 1500 otherwise. For multiple bands, the largest determines the default. |
| limits | `--deep-sieve` and `--stamp-limit` at most 20000 and `--seg-words` at most 2048 (CPU limits of 100000, 100000 and 65536 respectively) |

Use `--device N` to select the CUDA device. Assign disjoint prefix windows to concurrent sweeps and keep their output files and checkpoints separate. See [Long campaigns](#long-campaigns).

## How it works

The host sends work units to the GPU in batches of about 2^33 positions. Two CUDA streams let the host collect one batch and prepare the next while the GPU processes another batch.

**Sieve (`k_sieve`).** One block of 1024 threads stays on each SM for the whole batch and takes up to 32 lines of one unit at a time. Warp 0 sets up the lines, all threads compute where each sieve prime starts on each line, and the 32 warps then take chunks of 4096 positions from a shared counter. For each chunk the warp performs three steps.

1. Apply the masks of stamped primes through `--stamp-limit`. Shared memory holds their periodic bit patterns, read two primes per step.
2. Keep the words that still have a live bit.
3. Sieve those words with the remaining primes, reading each prime’s bitmap of forbidden residues through the L1 cache. Drop empty words after every pass.

In a typical measured depth-18 run, one or two positions per 4096 remained after step 1. Stamping dominated the sieve time. The survivors are written as (unit, line, position) records.

**Filters.** `k_prp` keeps the survivors that pass a base-2 Fermat test (Montgomery multiplication on 32-bit limbs, up to 320 bits). `k_chain` counts the Fermat-prime links from each back towards the root and forward, and keeps those whose chain can reach the report length (`--log`).

**Check.** The host runs a strong base-2 test and checks qualifying chains with `mpz_probab_prime_p(n, 25)`. The host can reject a false positive from the GPU. It cannot recover a candidate the GPU dropped. The reference sweeps below test for omissions in specific intervals.

The sieve reduces x mod q by multiplying with ceil(2^32/q). This is exact for every q and x the kernels use (q < 20000, x < q + 2^17), and compile-time checks guard both bounds.

## Limits

The [shared limits](../cpu/README_v40.md#limits) apply. The GPU uses ten 32-bit limbs for chain terms. Both engines accept candidates up to 256 bits. Whole-band hunts work through 183 bits. Sweeps must fit below 2^62 units, which generally limits whole bands to about 105 bits at depth 12 or 110 bits at depth 18 with the default settings. Use `--prefix` for wider bands.

The sieve kernel uses shared memory per block. The RTX 5090 provides 99 KB. With less memory the engine can stamp fewer primes before passing the remaining primes to the next sieve stage.

## Tests

From the repository root, use the [shared test suite](../cpu/README_v40.md#tests) with `ENGINE=cuda`. This also requires a C compiler and Python 3 for the reference and test scripts. The default `ARCH` is `sm_120`.

```bash
ENGINE=cuda ARCH=sm_120 src/cpu/tests/v40/run_tests.sh
```

This builds the CUDA engine and runs its self-tests, 25 comparisons with brute-force sweeps, the 29 public roots, recovery tests and hunt checks. The recovery tests use a 60-bit sweep on CUDA to leave time for interruptions.

## Measured

The benchmark platform used NVIDIA RTX 5090 hardware (170 SMs, CUDA 13.5) and an AMD Ryzen 9 7950X.

**Complete sweeps.** Each run used the same depth, target and log threshold for its row. The three programs reported the same in-range roots. The reference checked the records after conversion of legacy output to the find format. Matching records alone cannot demonstrate full coverage. Wall times include program startup, about 0.35 s for CUDA v40.

The older v15 and v15b ran with `--prefix-mode sequential --blocks-per-sm 16 --prove-threads 16` and batch sizes 524288 and 131072 respectively. CPU v40 used 30 threads. CUDA v40 used `--threads 8`.

| window | depth | v15/v15b, RTX 5090 | v40, Ryzen 9 7950X | v40 CUDA, RTX 5090 | roots |
|---|---:|---:|---:|---:|---|
| kind 1, 88 bits, 2^66 numbers (prefix 0b1011000101001001000101) | 18 | 500.98 s | 86.30 s | 5.00 s | 1 (CC18a `0xb149165114f43bf4f72249`) |
| kind 1, 88 bits, 2^62 numbers (prefix 0b10110001010010010001011001) | 18 | 31.18 s | 8.48 s | 0.77 s | 1 (same CC18a) |
| kind 2, 69 bits, 2^60 numbers (prefix 0b100111111) | 16 | 32.42 s | 10.79 s | 0.76 s | 1 (CC16b `0x13f270a58a653628c3`) |
| kind 1, 64 bits, 2^58 numbers (prefix 0b110010) | 12 | 164.91 s | 42.85 s | 1.44 s | 51 (42 CC12, 8 CC13, 1 CC14) |
| kind 2, 64 bits, 2^58 numbers (prefix 0b110010) | 12 | 175.59 s | 42.93 s | 1.44 s | 40 (37 CC12, 3 CC13) |

For this 2^66 window the elapsed-time ratios were 100.2× against v15 and 17.3× against CPU v40. Units of work differ between engines. Compare times for the same interval and thresholds.

**Hunt rates** (15 s hunts over a whole band, `--threads 8`, default sieve limit). A position is one candidate on one lattice line. Equivalent integers/s scales the position rate by the ratio of the lattice modulus to its allowed lines. The rate counts every visit, including repeats.

| kind | bits | depth | sieve limit | positions/s | equivalent integers/s |
|---|---:|---:|---:|---:|---:|
| 1 | 89 | 18 | 1500 | 2.26·10^12 | 2^65.85 |
| 2 | 69 | 16 | 1500 | 2.04·10^12 | 2^61.80 |
| 1 | 64 | 12 | 2500 | 8.71·10^11 | 2^57.92 |
| 2 | 100 | 18 | 1500 | 1.57·10^12 | 2^66.28 |
| 1 | 120 | 16 | 2500 | 7.09·10^11 | 2^63.56 |
| 1 | 140 | 15 | 4000 | 3.99·10^11 | 2^62.58 |

Repeated 15 s runs on the same card at 89 bits and depth 18 gave 2.13 to 2.15·10^12 positions/s, roughly 5–6% below the run in the table.

**By size.** These first-kind hunts ran for 15 s with `--log` equal to depth and the default sieve limits. CUDA v40 used eight host threads and CPU v40 used 30 threads on the 7950X. Above 160 bits the prefix left a 2^160 window. The table shows equivalent integers/s and the GPU-to-CPU ratio at each depth.

| bits | depth 12, GPU | depth 12, CPU | GPU / CPU | depth 16, GPU | depth 16, CPU | GPU / CPU |
|---:|---:|---:|---:|---:|---:|---:|
| 89 | 2^58.50 | 2^53.11 | 42× | 2^62.83 | 2^57.96 | 29× |
| 128 | 2^58.79 | 2^53.52 | 39× | 2^63.67 | 2^58.47 | 37× |
| 160 | 2^58.87 | 2^53.61 | 38× | 2^63.82 | 2^58.59 | 37× |
| 192 | 2^58.64 | 2^53.60 | 33× | 2^63.74 | 2^58.59 | 35× |
| 224 | 2^58.37 | 2^53.53 | 29× | 2^63.63 | 2^58.58 | 33× |
| 256 | 2^58.09 | 2^53.50 | 24× | 2^63.54 | 2^58.57 | 31× |

Positions per second fall with the size (at depth 12, 4.3·10^11 at 89 bits and 8.6·10^10 at 256 bits), because each Fermat test costs more. In these runs the larger ranges got larger lattices, which offset part of that. For fixed 2^80 windows on a 53# lattice, depth 12 gave 4.61·10^11, 3.91·10^11 and 2.79·10^11 positions/s at 89, 160 and 256 bits. That is a 39% drop from first to last. The GPU-to-CPU ratio was 26.5× at 256 bits. The GPU had batches in flight 99–100% of the time in every run, so the host threads kept up.

## Long campaigns

- For a complete sweep, use `--sequential` and partition the interval with `--prefix`. Check that the windows cover the intended range without gaps or overlaps.
- Prefix length affects the lattice choice. Benchmark a representative window before selecting a partition.
- A hunt samples units with replacement. Distinct seeds cannot guarantee disjoint coverage.
- Set `--log` to the shortest length needed in the output. For example, `--log 18` keeps CC18 and longer chains when the depth is at most 18.
- Resume a stopped sweep with its own valid checkpoint and output file. A write failure returns exit status 3. Check for `SEARCH COMPLETE` before counting a sweep as finished.

## Tuning notes

These measurements used an RTX 5090, mostly at 89 bits and depth 18.

| Change | Measured gain |
|---|---|
| Load the parameters of two stamped primes in one 128-bit access | 7–11% |
| Assign line chunks with a shared counter | 4.5% |
| Select the sieve limit by size and depth | 16% at 100 bits and depth 18 (limit 1500), 29% at 64 bits and depth 12 (limit 2500), both relative to 4000 |
| Draw the next hunt batch before waiting for the GPU | 7% at 69 bits and depth 16, where the GPU had been idle 10% of the time |

Four listed primes per pass and four words per lane performed best in these tests. Reducing the block size to 512 or 768 threads or increasing unrolling showed no benefit. The sieve kernel used 64 registers per thread with 1024 threads. A `--stamp-limit` of 300 was at or near the best measured setting.
