# Inside v40 · How a Cunningham chain search works

**How can CUDA v40 search a window of $2^{66}$ integers in five seconds?** For the 88-bit CC18a sweep, arithmetic ruled out all but about one integer in 5.64 million before the main sieve even started. The remaining possibilities fit into regular lines. Each bit in a machine word then represented one possible start. Only 88 million of the 13 trillion positions survived to the first GPU primality filter.

This guide follows the [CPU](../../src/cpu/cc_gmp_v40.c) and [CUDA](../../src/cuda/cc_cuda_v40.cu) sources in this edition. It separates the guarantees of the mathematics from the behavior of a particular implementation and the speed measured on particular hardware. The [campaign pipeline](../SEARCH_PIPELINE.md) describes the earlier engines used for the published searches.

**[Open the interactive lessons](https://nmicic.github.io/cunningham-chain-search/visualizations/v40/)** · [Local instructions](../../visualizations/v40/README.md) · [Measured results and methods](performance.md) · [CC10+ statistics](statistics.md) · [PDF](https://nmicic.github.io/cunningham-chain-search/docs/v40/Inside-v40.pdf) · [Engine checksums](SHA256SUMS)

For offline use, open `visualizations/v40/index.html` from a local checkout. The seven lessons run offline with no build, dependencies or GPU. The Markdown chapters below can be read independently.

![Both engines combine allowed residues into lattice lines and sieve their bits. CUDA also filters possible chains on the GPU. The host checks and reports results on both paths.](pipeline.svg)

## Choose a route

| If your question is… | Start here | Try this in the interactive lessons |
|---|---|---|
| How does a search skip numbers without missing a chain? | [Mathematics, from the recurrence to a coverage proof](math.md) | [Residue lattice](https://nmicic.github.io/cunningham-chain-search/visualizations/v40/#lattice) · Set depth 4 and prime 5. Why does only one starting remainder work? |
| How can one instruction eliminate many candidates? | [CPU words, sparse lists and native arithmetic](cpu.md) | [CPU bit masks](https://nmicic.github.io/cunningham-chain-search/visualizations/v40/#cpu) · Inspect bits 0, 1 and 2. Increase depth to 6 and the last prime to 59. |
| How do I write a fast first CUDA kernel? | [CUDA mapping, memory, compaction and asynchronous work](cuda.md) | [CUDA warp](https://nmicic.github.io/cunningham-chain-search/visualizations/v40/#cuda) · Locate lane 23, then step from 48 stamps to the final pass. |
| How do we trust a result? | [Survival and reporting](math.md#6-what-survives-and-what-gets-reported) and [independent checks](performance.md#4-reproduce-the-comparison) | [Chain checks](https://nmicic.github.io/cunningham-chain-search/visualizations/v40/#checks) · Compare 341 and 2,047, then start a walk at 179. |
| Why does a busy GPU still need host threads? | [Two streams and a driver](cuda.md#8-keep-the-gpu-fed-without-losing-work) and [CPU ordering](cpu.md#6-threads-ordering-and-crash-recovery) | [Scheduling](https://nmicic.github.io/cunningham-chain-search/visualizations/v40/#schedule) · Finish the missing unit 1 and watch the checkpoint jump. |
| What did v40 improve, and how should I benchmark it? | [Measurements, limits and experiments](performance.md) | [Speedup](https://nmicic.github.io/cunningham-chain-search/visualizations/v40/#speed) · Change the window, then hold width fixed as the integers grow. |

## A first search on paper

Take a first-kind chain. Each new term is twice the previous term plus one. We want four prime terms beginning at some $p$ between 80 and 204 inclusive.

1. **Look ahead.** An odd $p$ is necessary. A starting remainder of 0 or 1 modulo 3 makes the first or second term divisible by 3. This leaves 2. Modulo 5 the first four terms together rule out 0, 1, 2 and 3. This leaves 4.
2. **Combine the choices.** Every possible start must be 29 modulo 30. The 125 integers shrink to four positions.
3. **Clear a bit when any required term has a small factor.** Write positions left to right with the low bit first. For example, 149 is prime but $2\cdot149+1=299=13\cdot23$.

```text
candidate p        89   119   149   179
position Q          0     1     2     3
keep for  7         1     0     1     1
keep for 11         1     1     0     1
keep for 13         1     1     0     1
bitwise AND         1     0     0     1
                     │                 │
                     └── one chain ────┘
```

4. **Recover the root.** Starting at 89 gives $89,179,359,719,1439,2879$. Its predecessor is $44$ and the next term is $5759=13\cdot443$. Both boundaries are composite. Starting at 179 leads back to 89. A sweep that covers 89 can suppress this second report. The later terms can extend beyond 204 because the range constrains the start.

This example deliberately uses smaller values than the production command line accepts. The [math chapter](math.md) derives the masks and explains why discarding every starting residue with a zero is safe only when the terms exceed the sieve primes.

## One candidate, two machine representations

For a runnable example use the 21-bit band, first kind, depth and report length 7, and `--seg-words 64`. The [CPU chapter](cpu.md#1-reproduce-the-trace) and [CUDA chapter](cuda.md#2-locate-one-candidate) track the same `CC7a 0x112163` record. They choose different sieve limits to expose different stages.

| Coordinate | CPU | CUDA |
|---|---|---|
| Start | $1{,}048{,}560+29+30\cdot2469=1{,}122{,}659$ | Same integer |
| Bit index in segment 0 | $2469=38\cdot64+37$ | $2469=77\cdot32+5$ |
| Owner | A worker visiting word 38, bit 37 | A warp visiting word 77, lane 13, register 2, bit 5 |
| After removing empty words | List entry still refers to original word 38 | The compacted slot changes, and `si` retains 77 |
| First number test | Strong base-2 test on the CPU | Base-2 Fermat test on the GPU |
| Final decision | Host chain walk and GMP checks | The same reporting policy on the host |

**The transferable idea is to preserve identity as the representation changes.** A compacted array index says where a word lives now. Reconstruct the original position from the retained coordinate. Losing it can produce a plausible-looking root for the wrong bit.

## Reading the program

| Symbol or option | Meaning |
|---|---|
| $t_i$, $p$, $\sigma$ | Term with zero-based index $i$, candidate start, sign. A first-kind step adds 1 and a second-kind step subtracts 1. |
| $D$, `--depth` | Number of required terms screened by the small primes. |
| `--target`, `--log` | Alert length and minimum reported length. For comparisons use the same value for both and for depth. |
| $P$, `M = P#` | Last prime in the lattice and the product of primes through $P$. |
| $P_0$, $a$, $Q$ | Aligned origin, line residue and position on the line. Reconstruct $p=P_0+a+QM$. |
| $S$, `--deep-sieve` | Sieve primes after the lattice run through this limit. `--stamp-limit` chooses which masks to precompute as word patterns. |
| Line, group, segment, unit | A line is an arithmetic progression. Lines sharing all digits except one form a group. A segment is a slice of positions. A unit pairs a group with a segment. |
| PRP, GMP | Probable prime and the GNU Multiple Precision Arithmetic Library. A passing test is evidence. Use an independent primality proof before publishing a record. |
| Lane, warp, block, SM | One thread’s index within a warp, 32 threads, a cooperating set of warps, and the streaming multiprocessor that executes a block. |

**Sweep** with `--sequential` when the question concerns every eligible start. **Hunt** when random samples suffice. A hunt can revisit work and has no checkpoint. A sweep with a checkpoint needs a separate regular output file. See the [CPU options and recovery contract](../../src/cpu/README_v40.md) and [CUDA limits](../../src/cuda/README_v40.md#limits).

## A seminar in three sessions

1. **Prove the sieve.** Derive both signs, explain repeated forbidden residues modulo 7 and reconstruct the two endpoints of a line. Run the independent Python count in [mathematics](math.md). A useful submission is a proof plus an example where a missing endpoint changes the answer.
2. **Trace the bit.** Assemble the 21-bit trace with a partner. One person follows the CPU code, the other the CUDA code. Reconcile the original positions, sieve limits, representations and report. Check the worked answers in the two implementation chapters.
3. **Defend a performance claim.** Predict how the peak lattice prime changes the number of positions. Pick an experiment in [measurement](performance.md), write down what stays fixed and state which result would disprove the prediction. Report time alongside the root-set check.

## Sources and further reading

The implementation links point to the source files in this checkout. Symbol names accompany line ranges so readers can find the relevant loops as the code evolves. The independent enumeration and counters in these notes concern v40. The earlier discovery dates and checks are documented in the [project history](../../README.md#campaign-history).

- NVIDIA’s [SIMT kernel guide](https://docs.nvidia.com/cuda/cuda-programming-guide/02-basics/writing-cuda-kernels.html) explains thread organization and warp operations. The [CUDA Best Practices Guide](https://docs.nvidia.com/cuda/cuda-c-best-practices-guide/index.html) covers memory, occupancy, overlap and profiling.
- The [GMP number-theoretic functions manual](https://gmplib.org/manual/Number-Theoretic-Functions.html) gives the return values and version-specific meaning of `mpz_probab_prime_p`. In GMP 6.3 the argument 25 does not mean 25 Miller–Rabin rounds.
- For a concrete proof workflow, see [verifying the two public CC18s](../../README.md#verify-both-cc18s). The [citation instructions](../../citation.md) describe the software and data archives. Record the actual source revision when citing a v40 experiment.
