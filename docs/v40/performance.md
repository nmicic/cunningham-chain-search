[Guide](README.md) · [Mathematics](math.md) · [CPU](cpu.md) · [CUDA](cuda.md) · [Interactive comparison](https://nmicic.github.io/cunningham-chain-search/visualizations/v40/#speed)

# Accounting for the speed of v40

For one 88-bit CC18a window, the [reported end-to-end times](../../src/cuda/README_v40.md#measured) are 500.98 s for the fixed v15 and 5.00 s for CUDA v40. The measured ratio is **100.196**. How much work vanished, how much got cheaper, and how do we know the faster program searched the same interval?

## 1. Count before timing

Fix the first 22 bits of the 88-bit number to `0b1011000101001001000101`. Search all $2^{66}$ suffixes, first kind, with `--depth 18 --target 18 --log 18 --sequential`. A prefix defines a set of possible starts. A sieve proves whole classes of starts impossible without constructing them.

| Stage | Count | What the count means |
|---|---:|---|
| Integers in the interval | 73,786,976,294,838,206,464 | Width, including the two endpoints |
| v15 reported candidates | 45,455,256,372,240 | Tile count times average wheel occupancy |
| Exact positions through prime 31 | 45,455,256,363,144 | Independent in-range count using the residue constraints |
| v40 positions through prime 41 | 13,094,230,080,242 | Independently counted and equal to the v40 position counter |
| Survive v40 GPU sieve through 1,500 | 88,046,441 | Approximately 6.72 per million lattice positions |
| Pass first base-2 Fermat test | 19,002,263 | 21.58% of sieve survivors |
| Confirmed in-range CC18a roots reported | 1 | `0xb149165114f43bf4f72249` |

The v15 row and the v40 row are alternatives. The last three rows continue only the v40 path. The GPU chain-filter count is separate from the 19,002,263 first Fermat passes. The host checks the records emitted by that later filter. The measured single output line does not tell us the size of that queue.

### Why there are 3.47 times fewer positions

v15 combines a CRT base, a wheel and a modulo-6 restriction. Through prime 31 these can be compared with the same set of simultaneous residue constraints. Its [counter](../../src/cuda/cc18_filter_cuda_CpC_v15.cu#L4672-L4677) averages across tile phases. A rounded tile boundary explains why a reported total need not be the exact number of positions in a clipped interval. Here the difference is 9,096 positions out of 45 trillion.

v40 makes a different trade. It chooses the lattice for the size of the interval. This window allows `41#` while retaining enough positions on each line to pay for setup. At depth 18 both 37 and 41 forbid 18 distinct residues. The fraction still eligible after moving these tests into the lattice is

$$
\frac{19}{37}\frac{23}{41}\approx 0.2881.
$$

Its reciprocal is 3.4714. This density calculation is exact over a complete period. Run the [independent CRT count](math.md#reproduce-the-position-count-with-python-38-or-newer) to account for both partial periods in this particular window.

### Why the remaining positions cost less

Let $N$ be the reported position count, $T$ external elapsed time and $R=N/T$. Then the following identity uses the same clocks in every term.

$$
\frac{T_{15}}{T_{40}}=
\frac{N_{15}}{N_{40}}\frac{R_{40}}{R_{15}}
\approx 3.4714 \times 28.8633 \approx 100.2.
$$

| End-to-end measure | v15 | CUDA v40 |
|---|---:|---:|
| Positions per second | 90.73 billion | 2.619 trillion |
| Whole window time | 500.98 s | 5.00 s |

This decomposition is accounting. The 28.86× factor includes changed work per position, batching, filtering, transfers, host work and startup. It does **not** isolate the cost of a single instruction or kernel. A value closer to 30× can result from using internal engine timers instead. Keep both definitions visible. For a five-second process a roughly 0.35 s startup already matters.

### Counter provenance and an independent replay

The [wall times](../../src/cuda/README_v40.md#measured) and the counters below come from separate runs of the same window on an RTX 5090. The 27 December counter run used the corrected first-kind v15 and a v40 test build preceding the final checkpoint changes. The counters describe the arithmetic in this window. Startup time and throughput depend on the machine and build.

```text
v15    Candidates: 45455256372240 (45455.26 B)
v40    Lattice 41#    2076624 groups × 26 lines
       242522 positions/line    2 segments of 121280    4153248 units
       48 stamped (to 283), 178 listed    18 lines/piece
       Positions: 13094230080242 | survivors: 88046441 | base-2 PRP: 19002263
       Chains reported: 1
```

The [warp replay](https://nmicic.github.io/cunningham-chain-search/visualizations/v40/#cuda) independently computes the bit pattern for one chunk containing the root. Take $Q=140464$. Subtract 121,280 for segment 1 and $4\times4096$ for chunk 4. Local bit 2,800 is bit 16 of word 87. The stamping map $87=23+32\cdot2$ puts it in lane 23, register 2.

| Last prime included | Bits left | Nonempty 32-bit words | Interpretation |
|---:|---:|---:|---|
| 41 | 4,096 | 128 | Valid lattice positions in this full chunk |
| 97 | 113 | 73 | After 12 stamped primes |
| 283 | 7 | 7 | All 48 stamps complete. Word 87 packs into slot 2. |
| 389 | 3 | 3 | Four lanes per word processed the next 16 listed primes |
| 599 | 1 | 1 | Eight lanes per word processed 32 more primes |
| 1,499 | 1 | 1 | Last prime through the limit. The root still occupies bit 16. |

A chunk selected because it contains a known chain is a biased sample. Use the whole-window counts for rates. To check the replay run `node visualizations/v40/check.cjs` from the repository root. It tests the optimized teaching model against direct divisibility of the full integers at every displayed sieve step.

## 2. Which changes matter?

The older CUDA path tests many **candidate records** against further primes. Its [three stages](../SEARCH_PIPELINE.md#phase-4-gpu-filter-kernel) reuse tables but still have substantial work per surviving candidate. v40 reorganizes the work around a line of positions.

| Change | Resource saved | Where the trade can reverse |
|---|---|---|
| Move more prime constraints into CRT digits | Fewer position bits to visit | Too few positions per line to amortize offset setup |
| Share the outer digits across nearby lines | Fewer modular operations per line | Larger tables and less locality with many digits |
| Combine periodic masks word by word | Many divisibility decisions per instruction | Large patterns put pressure on CPU caches or GPU shared memory |
| Compact nonempty words and retain original indices | Skip dead words and avoid reconstructing large numbers early | Compaction costs time while almost every word is still live |
| Reassign a warp from many words to multiple primes per word | Keep lanes productive on short live lists | Extra shuffles, synchronization and partially filled groups |
| Keep Fermat and chain filters on the GPU | Less host traffic and fewer large host tests | Wide modular products increase register pressure and arithmetic cost |
| Use two device slots and limit unfinished jobs | Overlap preparation, execution and verification | One slow host can still delay subsequent launches |

The [GPU tuning notes](../../src/cuda/README_v40.md#tuning-notes) report 7–11% for paired stamps and 4.5% for dynamic chunk assignment. Changing the sieve policy helped by 16% at 100 bits and depth 18, and 29% at 64 bits and depth 12. These measurements came from different conditions. Multiplying the percentages together would overstate what those individual experiments establish. Even unsuccessful experiments matter. More words per lane and more unrolling increased pressure on limited resources without improving these runs.

### CPU v34 versus v40

The v34 timings below apply to the measured windows. In [three narrow prefixes](../../src/cpu/README.md#earlier-engines), v34 missed a known CC18. Use the independent reference for small intervals.

The [CPU comparison](../../src/cpu/README_v40.md#measured) uses a Ryzen 7 7700 with 16 threads, three runs and the faster of two v34 sieve settings. CPU v40 moved the same algebra into line-based 64-bit masks, reused group offsets and delayed large-number work until a bit survived. v34 already used bit vectors for some filters. The new representation extends across the search and changes which bits are processed in the first place.

| Workload | Faster v34 | CPU v40 | Reported ratio |
|---|---:|---:|---:|
| Whole 52-bit band, depth 11 | 11.22 s | 2.97 s | 3.78× |
| First $2^{59}$ of the 89-bit band, depth 18 | 14.16 s | 2.23 s | 6.36× |
| First $2^{54}$ of the 153-bit band, depth 15 | 6.68 s | 0.92 s | 7.26× |
| Public CC18a in $2^{58}$ integers | 7.16 s | 1.23 s | 5.84× |
| Public CC15a in $2^{54}$ integers | 6.69 s | 0.92 s | 7.23× |

Ratios come from the original measurements before rounding displayed times. These rows compare two CPU engines. The 100× result compares two CUDA generations. In the 88-bit $2^{66}$ case **CUDA v40 versus CPU v40** on the 7950X is $86.30/5.00=17.26$ times, a third question.

## 3. Rates, coverage and scaling

Let $R_\ell$ be the number of allowed lines modulo $M$. A rate of $v$ positions/s corresponds to $vM/R_\ell$ equivalent integers/s over long intervals. This conversion measures search work. For a finished sweep use actual width divided by wall time, which accounts for clipping. For a hunt, repeated units all contribute to the counter.

The [size measurements](../../src/cuda/README_v40.md#measured) use first-kind hunts. At depth 12, 89-bit and 256-bit positions/s differ by about a factor of five across those settings. Larger windows can afford a larger lattice. That changes the equivalence factor. A controlled comparison holds the width at $2^{80}$ and uses the same `53#` lattice. The 89-, 160- and 256-bit GPU rates were 461, 391 and 279 billion positions/s respectively. The decline from 89 to 256 bits is **39%**. The GPU still substantially outperformed the CPU.

For one uniformly sampled band of $U$ units and $k$ independent draws with replacement, the expected fraction of distinct units seen is $1-(1-1/U)^k$. At $k=U$ this approaches 63.2%. A different seed changes the sample. It cannot certify disjoint coverage. See the [interactive coverage model](https://nmicic.github.io/cunningham-chain-search/visualizations/v40/#schedule).

**Partitioning work between CPU and CUDA.** For complete coverage, assign nonoverlapping binary prefixes with a common bit width. Give each sweep its own output file and checkpoint. CPU v40 can take additional prefixes. If CPU workers are slower, assign smaller intervals to them. Lengthening the binary prefix shrinks each interval and can change the selected lattice. Measure each job shape. Reserve host threads for the CUDA driver and the analysts that check candidates. Tune the allocation for the processor and workload.

Measure GPU alone, CPU alone and both concurrently. With equal job types and disjoint intervals, a concurrent run helps only if the extra CPU coverage exceeds the GPU coverage lost to contention. Monitor completed widths per elapsed second, CPU time, memory bandwidth and the GPU batch counter. A batch in flight for 99% of wall time does not imply 99% occupancy or ideal use of every lane.

## 4. Reproduce the comparison

### Start with a correctness control

From the repository root use Bash with GCC or Clang, GMP, `pkg-config` and Python 3. Set `THREADS` to suit the machine. The following self-contained control runs without a GPU.

```bash
set -euo pipefail
work=$(mktemp -d)
cc -O3 -march=native -o "$work/cpu" src/cpu/cc_gmp_v40.c \
  $(pkg-config --cflags --libs gmp) -lpthread -lm
cc -O2 -o "$work/ref" src/cpu/tests/v40/cc_ref.c \
  $(pkg-config --cflags --libs gmp) -lpthread
"$work/cpu" --test
THREADS=6 src/cpu/tests/v40/compare_ref.sh "$work/cpu" "$work/ref"
```

The [25 comparison cases](../../src/cpu/tests/v40/compare_ref.sh) include both signs, arithmetic-width transitions, altered segment and stamp limits, and 4,096-, four- and two-integer prefixes containing CC18a. The reference enumerator has its own wheel and trial division and uses GMP. It enumerates up to 128-bit intervals. Its verifier handles wider input. Verification checks the records it was given. A complete independent enumeration can also reveal omissions. A known positive control is especially useful when two large searches both return zero roots.

### Time one actual sweep

On a CUDA host, continue in the same shell after the control. This build targets an RTX 5090. Set the architecture for other devices. The example uses one new file per process and includes process startup in the time. Recreate `work` for a fresh experiment.

```bash
nvcc -O3 -arch=sm_120 -std=c++17 -Xcompiler -O3,-march=native \
  -o "$work/gpu" src/cuda/cc_cuda_v40.cu -lgmp -lpthread
"$work/gpu" --test
window=(--kind 1 --bits 88 --prefix 0b1011000101001001000101 --target 18)
for engine in gpu cpu
do
  threads=8
  if [[ $engine == cpu ]]; then threads=30; fi
  time "$work/$engine" "${window[@]}" --depth 18 --log 18 --threads "$threads" \
    --sequential -o "$work/$engine.txt" >"$work/$engine.log" 2>&1
  grep -Fx 'SEARCH COMPLETE' "$work/$engine.log"
  "$work/ref" --verify "$work/$engine.txt" "${window[@]}" >"$work/$engine.roots"
  grep '^CC' "$work/$engine.txt" >"$work/$engine.raw"
  grep -Fxi 'CC18a 0xb149165114f43bf4f72249' "$work/$engine.roots"
  test "$(wc -l < "$work/$engine.raw")" -eq 1
done
cmp "$work/cpu.roots" "$work/gpu.roots"
```

The single-record assertion applies to this known window with `--log 18`. In general compare the sorted, in-range sets and separately test raw record multiplicity. For the older v15 comparison preserve the [documented legacy settings](../../src/cuda/README_v40.md#measured), including prefix mode and proving threads. Its historical output syntax needs explicit conversion before `cc_ref --verify`. Do not mix an earlier build with known coverage defects into a speed baseline.

For the full suite use [run_tests.sh](../../src/cpu/tests/v40/run_tests.sh) with `ENGINE=cpu` or `ENGINE=cuda`. [bench_vs_v34.sh](../../src/cpu/tests/v40/bench_vs_v34.sh) runs the CPU benchmark with record checks. Record source revision, compiler flags, GMP version, driver, GPU model, power and thermal limits, host thread availability, prefix, all thresholds, work modes, run order and raw output. Run each timing at least three times, alternate order, and report individual times plus the median and range. A reported speedup without equivalent results is not evidence of faster correct search.

## 5. Experiments worth repeating

| Hypothesis | Change one variable | Observe | A result that would challenge the hypothesis |
|---|---|---|---|
| Additional lattice primes help on wide intervals | Cap `--lattice-max-prime` at 31, 37, then 41 for the fixed CC18a sweep | Chosen prime, exact positions, units and wall time | The larger lattice removes positions but raises time because line setup dominates |
| Stamps help until storage pressure dominates | Vary `--stamp-limit` with fixed depth and `--deep-sieve` | Actual stamped prime count, cache behavior, kernel duration | The device stamps fewer primes than requested, or more stamps increase traffic |
| Fewer host workers can sustain a given GPU | Vary CUDA `--threads` at fixed `--log` | Batch busy fraction, verification queue, total elapsed time | Work queues grow or the device waits for the host |
| Longer arithmetic rewards deeper sieving | Vary `--deep-sieve` at fixed width and operand size | Sieve work, survivors, Fermat passes and end-to-end time | The reduction in survivors fails to pay for the extra passes |

Compare full root sets after each change. `--sieve-only` can isolate a stage but cannot certify a search. Profile only after validating the result. NVIDIA’s [Best Practices Guide](https://docs.nvidia.com/cuda/cuda-c-best-practices-guide/index.html) explains occupancy, transfer overlap and profiling caveats.

**Check your interpretation.** If the CPU contributes 3% of the original GPU rate while the concurrent GPU loses 5%, what happens? Total throughput becomes $0.95+0.03=0.98$ of the original rate, a 2% loss. If a counter reports twice as many positions per second after reducing the lattice cap, has the search accelerated? You need the new $M/R_\ell$ factor and the measured wall time for the same finished window.
