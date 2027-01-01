# cc_gmp_v40 — Cunningham chain search, generation 40 (CPU)

[`cc_gmp_v40.c`](cc_gmp_v40.c) searches for both kinds of Cunningham chain. A root is the first prime of the chain, with no prime predecessor under the chosen rule.

| kind | chain | report letter |
|---|---|---|
| `--kind 1` (first kind) | p, 2p+1, 4p+3, … | `CC<n>a` |
| `--kind 2` (second kind) | p, 2p−1, 4p−3, … | `CC<n>b` |

**Sweep** (`--sequential`) divides a range into work units and optionally saves checkpoints. A completed sweep reports each in-range root of length at least `max(--log, --depth)` once, subject to the [chain check and limits](#limits). The unit order differs from numeric order.

**Hunt** (the default) draws random work units with replacement from one or more bit bands until `--time` expires or the process receives a stop signal. Units and finds can repeat.

Each find has the form `CC<len><a|b> 0x<root in hex>`. The program uses GMP probable-prime checks. Use an independent primality proof before publishing a chain.

## Build and first run

From the repository root, use Bash, a 64-bit GCC or Clang toolchain with C11 atomics and `unsigned __int128`, POSIX threads, GMP development files and `pkg-config`. If your compiler already finds GMP, you can replace `$(pkg-config --cflags --libs gmp)` with `-lgmp`.

```bash
work=$(mktemp -d)
cc -O3 -march=native -Wall -Wextra -o "$work/cc_gmp_v40" src/cpu/cc_gmp_v40.c \
  $(pkg-config --cflags --libs gmp) -lpthread -lm
"$work/cc_gmp_v40" --test
"$work/cc_gmp_v40" --kind 1 --bits 21 --target 7 --log 7 --sequential
```

The self-tests compare Montgomery arithmetic with GMP, verify the forbidden residues and eight sieve configurations, and recover five public roots. The short sweep reports `CC7a 0x112163` and ends with `SEARCH COMPLETE`. See the [worked example](../../docs/v40/cpu.md) for the calculation.

For a resumable sweep, use the same output file, checkpoint and search settings for both commands. The first command asks the engine to stop after one second. The second runs any remaining units.

```bash
sweep=(--kind 2 --bits 56 --prefix 0b1011 --target 11 --log 11 --sequential
       --checkpoint "$work/sweep.ck" -o "$work/sweep.txt")
"$work/cc_gmp_v40" "${sweep[@]}" --time 1
"$work/cc_gmp_v40" "${sweep[@]}" --resume
```

For a short hunt across several bands, run

```bash
"$work/cc_gmp_v40" --kind 2 --bits-min 70 --bits-max 72 --target 16 --log 16 \
  --time 10 -o "$work/hunt.txt"
```

## Options

| option | meaning | default |
|---|---|---|
| `--kind 1\|2` | chain kind | 1 |
| `--bits N` | band [2^(N−1), 2^N − 1] | 89 |
| `--prefix, -p 0b1…` | only numbers of the band whose top bits are this prefix (same rule as v34) | — |
| `--bits-min A --bits-max B` | hunt over the bands A..B (picked in proportion to their size, or uniformly with `--uniform-bands`) | — |
| `--target T` | length of a target find (`*** CRITICAL FIND` on stderr) | 18 |
| `--depth D` | sieve the first D terms for small prime factors, with D ≤ T | T |
| `--line-depth L` | equivalent to `--depth L+1` | — |
| `--log, -l R` | report chains of at least R terms | 6, or the target if lower |
| `--sequential, -s` | sweep mode (see above) | hunt |
| `--checkpoint FILE`, `--resume` | save or resume a sweep with the same `--output` file | — |
| `--ckpt-interval SECS` | checkpoint period (at least 0.1) | 60 |
| `--time SECS` | request a clean stop after SECS in either mode. A checkpointed sweep can resume | — |
| `--seed N` | decimal hunt seed without a leading zero, printed in the banner and file header | from the system's random source |
| `--output, -o FILE` | append finds, with a `#` header line per run and a `#` done line | — |
| `--report, -r SECS` | status line period, 0 = off | 10 |
| `--quiet` | no banner and no status lines (the summary is still printed) | — |
| `--threads N` | worker threads | all CPUs |
| `--deep-sieve S` | sieve primes up to S (128..100000) | 20000 |
| `--stamp-limit X` | primes up to X are applied as periodic masks | 300 |
| `--seg-words W` | segment length in 64-bit words (64..65536) | 2048 |
| `--lattice-max-prime P` | largest prime allowed in the lattice (2..97) | 97 |
| `--min-line-bits B` | prefer a lattice with at least 2^B positions per line | 14 |
| `--sieve-only` | count survivors without testing them. Ends with `SIEVE-ONLY RUN COMPLETE` and disallows `--checkpoint` | — |
| `--test`, `--version`, `--help` | | |

Standard output includes the banner, status lines, finds (`[T<thread>] CC…`) and summary. The final `SEARCH COMPLETE` line marks a finished sweep. A timed stop can also return exit status zero. Target finds go to standard error as well. The `-o` file contains find records and `#` comments.

**Choosing depth.** A deeper sieve can remove more candidates and costs more per prime.
- With `--depth` equal to `--target` and `--log` at most `--target` (both the defaults), the sweep is complete for every chain of the target length. A higher `--log` hides shorter chains, which triggers a warning.
- Lowering the depth lets more candidates reach the probable-prime test. At any depth, chains with `--log` ≤ length < `--depth` can be missed or reported repeatedly.

## How it works

**Chains and the sieve.** For a starting prime p, term i is `2^i (p+1) − 1` for the first kind and `2^i (p−1) + 1` for the second kind. For an odd prime q the corresponding forbidden starting residues are `2^(−i) − 1` and `1 − 2^(−i)` modulo q. The negative exponent uses the modular inverse of 2. At depth D the sieve tests the first D terms against primes through S. Since the range starts above S, each such divisor is a proper factor. A chain of length at least D survives.

**Lattice.** M = 2·3·5·…·P is a primorial with P ≤ 97. Every candidate is written

    p = P0 + a + Q·M,   P0 = floor(lo / M)·M,   0 ≤ a < M,   Q ≥ 0,

where a has an allowed (non-forbidden) residue modulo every lattice prime.
- Each allowed a is a *line*, and Q is the position on that line.
- The residues of a form mixed-radix digits, one digit per lattice prime.
- The digit with the most residues is the *inner* digit. The lines that share all other digits form a *group*.
- The lattice chooser prefers the largest feasible primorial that leaves at least 2^14 positions per line (`--min-line-bits`). If none meets this preference, it uses the smallest feasible primorial. For example, a 2^42 range at depth 7 uses 23#, with 11,520 groups of 16 lines and about 19,715 positions per line.
- A larger P removes more positions, but every line costs a fixed setup (the start offset of each sieve prime). In the sweeps measured, lines of 2^14 positions or more kept that setup small, and shorter lines were slower. So small ranges get a smaller lattice than wide ones.

**Work units.** Each unit covers all lines of group g over the positions of segment s. A segment holds at most `--seg-words` words of 64 positions each. The unit number is `g·nseg + s`. A sweep hands out units in order. Its checkpoint records the next unit to resume. All earlier units are complete.

**Output and checkpoints.**

- A checkpointed sweep needs `--output` pointing to a regular file with a distinct path. Symbolic links are refused. The run locks the output and the checkpoint (through a `.lock` file next to it), so only one run uses them at a time.
- A sweep writes its finds in unit order. Each unit waits for earlier ones to finish. A stop by `--time` or SIGINT first finishes the units already started, so every chain the run reports is in the file, with or without a checkpoint. The summary gives the number of records written.
- A checkpoint is saved only after the finds of all units below it are written and synced to the disk. It records that unit, the size of the output and a hash of its contents, and ends with a check line over all its lines. It is written to a new file that replaces the old one by rename, and the directory is synced where supported.
- `--resume` needs the same output file. The checkpoint must be intact (its check line), and the part of the output it vouches for must be unchanged (its hash). What the stopped run wrote after the checkpoint (finds of units that run again, or a line cut off by a crash) is moved to `<output>.after-checkpoint-<time>`, and the run continues from the checkpoint. After a crash or SIGKILL, a valid checkpoint lets the sweep restart without counting that tail twice. Any other line after the checkpoint, a damaged checkpoint or a changed output stops the resume before anything is written.
- A failed write, sync or close stops the run with exit status 3 and without `SEARCH COMPLETE`. The final checkpoint is written only after the output is closed without error, so the checkpoint always keeps the last state whose finds are safe.
- Hunts write each find at once and have no checkpoint.
- A hunt draws the group digits and a segment at random. It can revisit units in ranges of any size. The banner warns about repeated units when a range has fewer than 2^32 units.

**Sieving a line.** Let `Qb = floor(lo / M)`. For each sieve prime q above P and at most S, a position Q is forbidden when `(Qb + Q + a·M^−1) mod q` is in that prime’s scaled set of at most D residues. Up to `--stamp-limit`, the engine applies precomputed periodic masks, one pattern of q words per prime. The remaining primes clear bits only in words that are still nonzero.

**Survivors.** Each surviving p gets a base-2 strong probable-prime test. The engine uses 128-bit Montgomery arithmetic below 2^127 and GMP for larger integers. If p passes, it follows the chain in both directions. Once the provisional chain reaches `--log`, the engine repeats the walks with `mpz_probab_prime_p(n, 25)`. Primality proofs require a separate check, such as [the PARI/GP verification of the two CC18 chains](../../README.md#verify-both-cc18s).

**Exactly once in a sweep.** A sweep reports a chain from its root. If the hit is a later member, v40 suppresses the report when either condition holds.

- The root is in the range and the full chain has at least D terms.
- The predecessor is in the range and the suffix from that predecessor has at least D terms.

A hit can also reveal a root below the lower bound. Use `cc_ref --verify` with the same range options to select only the in-range roots.

## Limits

- `--bits` accepts 20 to 256. `--target`, `--depth` and `--log` each accept 1 to 64.
- The forward walk counts up to 64 terms including the candidate. The backward walk follows up to 64 predecessors. The once-per-root statement assumes the chain fits these bounds, the probable-prime decisions are correct and the sweep finishes without errors.
- The range must start above the sieve limit (`--deep-sieve`, default 20000).
- Both positions per line and numbered sweep units must be below 2^62. The lattice chooser uses a conservative estimate for sweeps. Whole-band hunts work through 183 bits with 97#. For larger bands or rejected sweeps, narrow the interval with `--prefix`.
- Candidates below 2^127 use 128-bit arithmetic. Larger candidates (up to `--bits 256`) use GMP and are slower.
- `--depth` ≤ `--target`.

## Tests

From the repository root with Bash, Python 3.7 or newer and the CPU build dependencies, run

```bash
src/cpu/tests/v40/run_tests.sh
```

The [test runner](tests/v40/run_tests.sh) builds the engine and reference program in a temporary directory. It uses `pkg-config` when available and otherwise links with `-lgmp`. Set `THREADS` to control the worker count or `CC` to select a compiler. To test the GPU version, see the [CUDA instructions](../cuda/README_v40.md#tests).

| Test | What it checks |
|---|---|
| [`cc_ref.c`](tests/v40/cc_ref.c) | Independently enumerates intervals up to 128 bits using a wheel through 19, trial division through 997 and GMP probable-prime checks. `--verify FILE` also handles wider roots, validates each record and emits the distinct in-range roots. Convert legacy output to the find format first. |
| [`compare_ref.sh`](tests/v40/compare_ref.sh) | Compares 25 completed sweeps of both kinds from 36 to 128 bits with the reference. Cases include the native-to-GMP transition, altered sieve settings and 4,096-, 4- and 2-integer windows containing the 88-bit CC18a. |
| [`known_roots.py`](tests/v40/known_roots.py) | Requires exactly one report of the correct length and kind for each of the 29 public roots in [`pzk_table.txt`](tests/v40/pzk_table.txt). |
| [`resume_check.sh`](tests/v40/resume_check.sh) | Compares recovered files with an uninterrupted sweep after timed stops, SIGINT, SIGKILL and a size-limited write. It tests damaged checkpoints, changed output, file locking and incompatible options. The `/dev/full` check runs where available. |
| [`hunt_check.sh`](tests/v40/hunt_check.sh) | Checks a known CC16b, sampling in 40–44-bit bands, whole-band hunts at 89 and 160 bits, sieve-only mode and seed handling. |

You can pass extra text files to `run_tests.sh`. Use one `CC18a 0xb149165114f43bf4f72249` style record per line, or the root-list format described in `known_roots.py`. The [19 March snapshot](https://github.com/nmicic/cunningham-chain-data) is a compressed CSV of starting primes. Some entries are suffixes of longer chains. Convert the selected rows to text and exclude suffixes when testing roots.

The bundled table uses the [December 2026 public listings](https://www.pzktupel.de/CC/cc.php). It omits two entries that are second terms of longer listed chains. The smallest CC19b follows the CC20b root, and the largest CC16a follows the largest CC17a root.

The optional [v34 comparison](tests/v40/bench_vs_v34.sh) runs separately. Continue in the shell from [Build and first run](#build-and-first-run).

```bash
cc -O3 -march=native -flto -o "$work/cc_v34" src/cpu/cc_gmp_v34_bit-vector_10.c \
  $(pkg-config --cflags --libs gmp) -lpthread -lm
cc -O2 -Wall -Wextra -o "$work/cc_ref" src/cpu/tests/v40/cc_ref.c \
  $(pkg-config --cflags --libs gmp) -lpthread
REPEAT=3 src/cpu/tests/v40/bench_vs_v34.sh "$work/cc_v34" "$work/cc_gmp_v40" "$work/cc_ref"
```

## Measured

These historical timings compare runs requested with the same interval and target. The programs reported the same sets of in-range roots in each row. `cc_ref --verify` checks recorded finds after removing legacy formatting. The separate brute-force comparisons also check for omissions in their test windows.

**Against v34.** The measurements used an AMD Ryzen 7 7700 with 16 threads and GCC 13.3. Each time is the median of three runs. The v34 deep column uses `--deep-sieve 20000`, the default sieve limit of v40. The reported speedups use the faster v34 median and are rounded separately from the times.

The [archived v34 engine](README.md#earlier-engines) can skip the upper end of an interval, so matching reports in these benchmarks do not establish equal coverage. Use the independent comparisons above to test correctness.

| case | range | depth | v34 s | v34 deep s | v40 s | speedup | roots |
|---|---|---:|---:|---:|---:|---:|---:|
| 52-bit-full | the whole 52-bit band | 11 | 15.98 | 11.22 | 2.97 | 3.78x | 77 |
| 89-bit-CC18 | the first 2^59 numbers of the 89-bit band | 18 | 14.16 | 14.16 | 2.23 | 6.36x | 0 |
| 153-bit-CC15 | the first 2^54 numbers of the 153-bit band | 15 | 8.69 | 6.68 | 0.92 | 7.26x | 0 |
| 88-bit-CC18a | 2^58 numbers around the public CC18a 0xb149165114f43bf4f72249 | 18 | 7.16 | 7.16 | 1.23 | 5.84x | 1 |
| 135-bit-CC15a | 2^54 numbers around the public CC15a 0x5062b474874cd337fe0f061aaef7c442d1 | 15 | 8.68 | 6.69 | 0.92 | 7.23x | 1 |

A larger window, the first 2^61 numbers of the 89-bit band (`--prefix 0b1` followed by 27 zeros, depth 18), took 54.2 s with v34 and 8.6 s with v40 (6.3x).

**Against the GPU engines v15 and v15b.** The first-kind v15 and second-kind v15b ran on an NVIDIA RTX 5090 with `--prefix-mode sequential --blocks-per-sm 16 --prove-threads 16` and batch sizes of 524288 and 131072, respectively. CPU v40 used 30 threads on the AMD Ryzen 9 7950X in the same machine. The [CUDA measurements](../cuda/README_v40.md#measured) add GPU v40 to each comparison.

| window | depth | v15/v15b, RTX 5090 | v40, Ryzen 9 7950X | v40 faster by | roots |
|---|---:|---:|---:|---:|---|
| kind 1, 88 bits, 2^62 numbers (prefix 0b10110001010010010001011001) | 18 | 31.18 s | 8.48 s | 3.68x | 1 (CC18a `0xb149165114f43bf4f72249`) |
| kind 2, 69 bits, 2^60 numbers (prefix 0b100111111) | 16 | 32.42 s | 10.79 s | 3.01x | 1 (CC16b `0x13f270a58a653628c3`) |
| kind 1, 64 bits, 2^58 numbers (prefix 0b110010) | 12 | 164.91 s | 42.85 s | 3.85x | 51 (42 CC12, 8 CC13, 1 CC14) |
| kind 2, 64 bits, 2^58 numbers (prefix 0b110010) | 12 | 175.59 s | 42.93 s | 4.09x | 40 (37 CC12, 3 CC13) |

On the first window v15 reported 92.2 billion candidates/s. Dividing the interval width by the elapsed time gives 5.4·10^17 integers/s for CPU v40 and 1.5·10^17 for v15. The engines count candidates at different stages.
