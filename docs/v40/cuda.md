[Guide](README.md) · [Mathematics](math.md) · [CPU](cpu.md) · [Interactive lesson](https://nmicic.github.io/cunningham-chain-search/visualizations/v40/#cuda)

# How CUDA v40 turns a bit into a Cunningham chain record

A single warp starts with 4,096 possible starting positions. By the time the CPU sees anything, most warps have produced no records at all. The interesting design question is **how to keep 32 lanes busy as the amount of work shrinks**. The answer changes three times. Lanes begin by processing words of bits. They then cooperate on the few remaining words. Finally the program launches fresh grids to give each surviving number its own thread.

This chapter follows [`cc_cuda_v40.cu`](../../src/cuda/cc_cuda_v40.cu) in this edition. We'll trace the first-kind chain beginning at `0x112163` through all three kernels. The example is small enough to check independently with Python.

## 1. What crosses the bus?

The **host** is the CPU program. The **device** is the GPU. A **kernel** is a function launched on the device across a grid of threads. The host prepares a compact description of the search and sends batches of work to the GPU. The two middle lists in this diagram stay in device memory.

```text
Host       interval, lattice, small-prime tables, batch of units
                                                     |
Device                                               v
           k_sieve     many positions in parallel, one bit each
                       | surv[]   passed all small-prime screens
                       v
           k_prp       base-2 Fermat test on p
                       | prim[]   passed on p
                       v
           k_chain     enough Fermat passes to reach --log
                       | cand[]   coordinates of possible chains
                       v
Host       stronger tests, find both ends, decide whether to report
```

Each list stores **eight bytes per entry**, even at 256 bits. The host and GPU share enough information to rebuild the number from its coordinates. This saves both space and traffic. If four million positions survive the sieve, `surv` uses 32 MB in decimal units. Sending that entire list to the CPU for testing would cost 32 MB per such batch before accounting for any CPU work. Here the host reads seven counters and then only the used part of `cand`.

[Record and table definitions](../../src/cuda/cc_cuda_v40.cu#L1938-L2044) · [Launch sequence](../../src/cuda/cc_cuda_v40.cu#L2944-L2980) · [Collection](../../src/cuda/cc_cuda_v40.cu#L3032-L3066)

### Three different lengths

- `--depth D` requires the first $D$ terms starting at a candidate $p$ to avoid every prime through the sieve limit $S$. We assume the interval begins above $S$, as the code requires.
- `--log` gives the minimum length $h$ to report, counting terms on both sides of $p$ and $p$ itself. This threshold controls the GPU chain filter.
- `--target` sets the alert length. It supplies the default depth. The default $h$ is the smaller of 6 and the target.

A complete sweep covers roots in the requested interval for chains of length at least $\max(D,h)$, subject to the primality tests and supported limits. When $h<D$, some shorter chains happen to survive. Their first composite term may have no small factors. The program can report these chains, sometimes more than once. A hunt samples units with replacement, so a hunt has no such coverage guarantee.

[Options](../../src/cuda/cc_cuda_v40.cu#L3877-L3914) · [Checks](../../src/cuda/cc_cuda_v40.cu#L4012-L4033) · [Reporting rules](../../src/cuda/cc_cuda_v40.cu#L1196-L1238)

## 2. Locate one candidate

Let $P$ be the selected lattice prime, bounded by `--lattice-max-prime`, and let `M = P#` be the product of primes through $P$. The Chinese remainder theorem (CRT) gives the admissible residues $a$ modulo $M$. A **line** fixes $a$ and varies an integer position $Q$. For inclusive endpoints $lo,hi$, define

$$
Q_b=\lfloor lo/M\rfloor,\quad P_0=M Q_b,\quad
n_q=\lfloor hi/M\rfloor-Q_b+1.
$$

For a segment of length $T$ (`segq`), segment number $s$ and local position $x$,

$$
Q=sT+x,\qquad p=P_0+a+MQ.
$$

One CRT digit, chosen for having the most allowed values, varies fastest. Its index is $k$. Fixing the other digits gives a **group** of lines. A **unit** selects a group and a segment. A sweep numbers these units by `group * nseg + s`. A **batch** contains multiple units, indexed locally by `bu`.

[CRT construction](../../src/cuda/cc_cuda_v40.cu#L552-L629) · [Range and segment sizes](../../src/cuda/cc_cuda_v40.cu#L763-L804) · [Lattice choice](../../src/cuda/cc_cuda_v40.cu#L869-L910)

### A 21-bit sweep you can trace by hand

This is the same chain as in the [CPU trace](cpu.md). Here we lower the sieve limit to 128 to leave enough work to see both GPU filters in action. The CPU trace uses 20,000. The final chain should agree, while intermediate counts will differ.

To reproduce the example on an RTX 5090, start at the repository root with `nvcc`, a C++17 host compiler and GMP installed. For other GPU models choose the appropriate architecture for `-arch`. See the [build notes](../../src/cuda/README_v40.md#build-and-first-run). A fresh directory keeps the example separate from earlier output.

```bash
work=$(mktemp -d)
nvcc -O3 -arch=sm_120 -std=c++17 -Xcompiler -O3,-march=native \
  -o "$work/cc_cuda_v40" src/cuda/cc_cuda_v40.cu -lgmp -lpthread
"$work/cc_cuda_v40" --bits 21 --sequential --kind 1 \
  --target 7 --depth 7 --log 7 --lattice-max-prime 5 \
  --seg-words 64 --deep-sieve 128 --stamp-limit 11 -o "$work/finds.txt"
grep '^CC' "$work/finds.txt"
```

The first-kind terms are $(p+1)2^i-1$. At this depth the only allowed residue for each of $2,3,5$ is $-1$ modulo that prime. Thus $M=30$, $a=29$, and there is one group with a single line.

| Quantity | Value | How to get it |
| --- | ---: | --- |
| $lo$, $hi$ | 1,048,576 and 2,097,151 | All 21-bit integers |
| $Q_b$, $P_0$ | 34,952 and 1,048,560 | Divide $lo$ by 30, then multiply the quotient by 30 |
| $n_q$ | 34,954 | Quotient of $hi$ is 69,905 |
| Valid positions | 34,953 | $a=29$ exceeds $hi\bmod 30=1$, so exclude the last position |
| Segment length $T$ | 3,904 | Split $n_q$ into 9 parts of at most $64\times64$ positions, round the part size up to a multiple of 64 |
| $p$ | 1,122,659 | Hexadecimal `0x112163` |
| $Q$, $s$, $x$ | 2,469, 0, 2,469 | $(p-P_0-a)/M=2469$, in the first segment |

Why clip a line individually? At $Q=0$, a residue smaller than $lo\bmod M$ gives a number below the band. At $Q=n_q-1$, a residue larger than $hi\bmod M$ gives one above it. The implementation uses a half-open interval of positions

$$
[\,\mathbf{1}_{a<lo\bmod M},\quad n_q-\mathbf{1}_{a>hi\bmod M}\,).
$$

Intersect this interval with $[sT,(s+1)T)$ and subtract $sT$ to obtain `[fx,tx)`. Equality at either original endpoint is valid. In a narrow window the intersection can be empty, even when the neighboring line has work.

[Per-line clipping](../../src/cuda/cc_cuda_v40.cu#L2383-L2416) · [Partial-word masks](../../src/cuda/cc_cuda_v40.cu#L2192-L2199)

## 3. Map the search to CUDA

CUDA groups threads into **blocks**. Threads in the same block can exchange data through shared memory and meet at a block barrier. A streaming multiprocessor (**SM**) executes a block in groups of 32 threads called **warps**. The index of a thread within its warp is its **lane**. Threads in a warp run the same instructions together where possible. If lanes take different branches, some lanes may sit idle while others finish.

The sieve launches `G.sms` blocks of 1,024 threads, where `G.sms` is the SM count. CUDA decides where blocks run. Each block contains 32 warps. The scheduler in the code distributes work at two scales.

```text
Grid        block b handles pieces b, b + gridDim.x, b + 2*gridDim.x, ...
              |
Block         one piece = up to 32 lines of one unit
              build line bounds, offsets and chunk counts together
              |
Warps         0          1          2            ...         31
              +----------+----------+-------------------------+
                           take the next free task
                                      |
Task                     one line, one chunk of 4,096 bits
                                      |
Lane L                   words L, L+32, L+64, L+96 in that chunk
```

A **piece** splits a unit into a bounded number of lines so that its offsets fit in the block's shared memory. For `lpp` lines per piece and `n_inner` lines per group, there are `ppu = ceil(n_inner / lpp)` pieces per unit. Piece `pc` belongs to `bu = pc / ppu` by integer division. Its first line is `(pc % ppu) * lpp`.

### Scheduling one piece

```text
stage the shared prime patterns once per block
for each piece assigned to this block:
    block barrier
    warp 0 computes line bounds and chunk counts, one lane per line
    block barrier
    distribute primes among threads to compute offsets for all lines
    thread 0 builds prefix sums of chunk counts and resets next_task
    block barrier
    each warp repeats:
        lane 0 takes a task number by atomic increment of next_task
        broadcast that number to the warp
        leave the loop if the number is past the end
        locate its line and chunk using the prefix sums
        sieve this chunk together
```

Suppose three lines need $[2,0,3]$ chunks. Their prefix sums are $[0,2,2,5]$. Task 2 belongs to the third line, at its first chunk. The repeated boundary skips the empty line. Each warp's task numbers increase, so it can continue from its previous line index. A warp that finishes early can claim more tasks. This helps because some chunks empty quickly and others require every prime.

An **atomic** increment gives each requester a distinct old value even if requests overlap. Here the counter is shared within one block. A second kind of atomic later reserves output space across the whole grid.

[Read the complete `k_sieve` loop](../../src/cuda/cc_cuda_v40.cu#L2358-L2468)

### Find the exact lane and bit

A chunk $c$ begins at word $w_0=128c$. In the initial representation, lane $\ell$ holds four 32-bit masks `acc[j]`. For $0\le j<4$ and $0\le b<32$, bit $b$ represents

$$
w=w_0+\ell+32j,\qquad x=32w+b.
$$

At fixed $j$, adjacent lanes read adjacent words. For $x=2469$, we have $c=0$, $w=77$, $\ell=13$, $j=2$, $b=5$. Follow **bit 5 of `acc[2]` in lane 13**. In the first segment only 3,904 of 4,096 bits are valid. `g_clip` clears the final six words before the first prime runs.

The CPU stores 64 bits per word, so the very same position is bit 37 of word 38 there. The way to compare engines is to reconstruct $x=38\cdot64+37=77\cdot32+5$.

## 4. Turn divisibility into a mask lookup

For a sieve prime $P<q\le S$, let $F_q$ be the set of forbidden starting residues. Solving for a zero in term $i$, with $0\le i<D$, gives

| Chain | Term $i$ | Forbidden starting residue modulo $q$ |
| --- | --- | --- |
| First kind | $(p+1)2^i-1$ | $2^{-i}-1$ |
| Second kind | $(p-1)2^i+1$ | $1-2^{-i}$ |

Repeated residues count once. Because $q$ does not divide $M$, multiply $p\bmod q$ by $M^{-1}$ and define

$$
G_q=\{ f M^{-1}\bmod q:f\in F_q\},\qquad
o=(Q_b+sT+aM^{-1})\bmod q.
$$

**Bit $x$ must be cleared exactly when $(o+x)\bmod q\in G_q$.** The stride in $x$ is now one. The table for $q$ can serve every line. Only $o$ changes.

The host precomputes the contributions of CRT digits multiplied by $M^{-1}$ modulo $q$. The block adds these contributions and the range and segment shifts. Each time the sum forming $a$ had to subtract $M$, the offset must subtract **one**, since $MM^{-1}=1\bmod q$. The fields `U->wraps` and `ln[l].wrap` account for the group and the inner digit respectively.

[Host tables](../../src/cuda/cc_cuda_v40.cu#L2742-L2820) · [Unit preparation](../../src/cuda/cc_cuda_v40.cu#L2923-L2942) · [Offset computation](../../src/cuda/cc_cuda_v40.cu#L2417-L2439)

### Small primes use precomputed words called stamps

A stamp stores a 32-bit **keep** mask for every word phase $m$ modulo $q$. Bit $b$ of the mask is one when $(32m+b)\bmod q$ lies outside $G_q$. To start the word at the right phase, set $k_0=o\,32^{-1}\bmod q$. Word $w$ then uses stamp $(k_0+w)\bmod q$, since

$$
32(k_0+w)+b\equiv o+32w+b\pmod q.
$$

The GPU reduces the starting phase once per chunk and prime, then reads 128 consecutive words. The table has 128 extra words of periodic continuation so a read crossing the end stays valid. `g_sieve_chunk` processes primes in pairs, loading two 16-bit phase offsets together and ANDing two masks into each accumulator.

**Trace at $q=7$.** The forbidden set is $\{0,1,3\}$. Here $M^{-1}=4\bmod 7$, so $G_7=\{0,4,5\}$ and $o=(34952+29\cdot4)\bmod7=5$. Since $32^{-1}=2\bmod7$, $k_0=3$. Word 77 uses phase $(3+77)\bmod7=3$, giving the keep mask `0xa74e9d3a`. Bit 5 is set. Independently, $(5+2469)\bmod7=3$ is outside $G_7$.

[Stamp construction](../../src/cuda/cc_cuda_v40.cu#L2760-L2786) · [Paired stamp reads](../../src/cuda/cc_cuda_v40.cu#L2279-L2299)

### Larger primes use a packed bitmap

For a listed prime, the table stores one **reject** bit per residue plus enough periodic continuation to read across the boundary. The first bit of word $w$ starts at $r=(o+32w)\bmod q$. Two adjacent 32-bit loads and `__funnelshift_r` extract the 32-bit window starting at bit $r\bmod32$ of the first word. The code complements it before ANDing. Confusing the two polarities would reverse the sieve.

| Representation | Storage for one prime, excluding metadata | Work per word |
| --- | ---: | --- |
| Stamp in block shared memory | $4(q+128)$ bytes | Read a ready-made keep mask |
| Packed bitmap in device global memory | $4(\lceil q/32\rceil+1)$ bytes | Find bit offset, load twice, shift and complement |

The setup fills the remaining shared memory with a prefix of primes up to `--stamp-limit` and rounds its count down to an even number. Raising that limit can have no effect when the space is already used. Check the GPU setup's actual stamp count.

### Why the fast remainder is exact

In the hot loop `__umulhi(z, magic)` returns the high 32 bits of an unsigned product. Put $A=2^{32}$ and $m=\lceil A/q\rceil$. The expression computes $\lfloor zm/A\rfloor$. Its argument differs from $z/q$ by

$$
0\le \frac{zm}{A}-\frac zq=\frac{z(mq-A)}{qA}
\le\frac{z(q-1)}{qA}.
$$

If $z(q-1)<A$, that error is strictly smaller than $1/q$. The fractional part of $z/q$ is at most $1-1/q$, so the floor is unchanged. Subtracting the quotient times $q$ gives the exact remainder. The [compile-time bound](../../src/cuda/cc_cuda_v40.cu#L1984-L1994) uses $q\le20000$ and $z<q+2^{17}$. Extending either limit requires revisiting this proof.

## 5. Compact twice, at two different scales

After the stamps, `acc` holds masks with zeros in most positions. Two kinds of sparsity matter. A word can be entirely empty, or it can have just a few surviving bits. v40 removes empty words **before** processing the listed primes. It expands individual bits into records **after** the last prime.

### First compaction keeps words and their identities

A ballot (`__ballot_sync`) collects one Boolean from every lane into a 32-bit mask. Population count (`__popc`) counts set bits. If lanes 1, 4 and 7 hold nonzero words in one stripe, the ballot is `0x92`.

```text
lane                0   1   2   3   4   5   6   7   ...
word nonempty       .   Y   .   .   Y   .   .   Y
rank among live         0           1           2
write index             n           n+1         n+2
```

Here $n$ counts words saved from earlier stripes. The rank equals the population count of `live & ((1u << lane) - 1)`. Every live lane writes the mask into `sv` and its original chunk-relative word number into `si` at the same index. The latter is essential. After compaction our word 77 may move to any earlier slot, yet its bit 5 must still decode to $x=2469$.

Each warp gets its own pair of arrays in shared memory. A warp barrier (`__syncwarp`) lets the next step read another lane's writes safely. At the block level, `__syncthreads` protects the common line and offset tables. Moving the block barrier inside the loop that takes a variable number of tasks would risk deadlock. A warp that finishes early still has to meet the others at the next block barrier.

[Ballot and compaction](../../src/cuda/cc_cuda_v40.cu#L2300-L2322)

### Keep lanes useful as the list shrinks

- **More than 16 live words.** Each lane takes up to four slots spaced 32 apart. Each pass applies up to four listed primes to all live words and compacts again.
- **One to 16 live words.** Round $n$ up to the next power of two $n'$, including $n$ when already a power of two. Form groups of $g=32/n'$ lanes. Give every lane of a group the same word and different primes. Each lane handles up to four primes, so one pass can cover $4g$ primes per word. XOR shuffles exchange partial masks at distances $1,2,4,\ldots,g/2$. Repeated ANDs give each lane the intersection. Only group leaders save nonzero words.
- **Zero live words.** Finish this chunk immediately.

For $n=3$, $n'=4$ and $g=8$. Lanes 0–7 handle word A, 8–15 handle B, 16–23 handle C, and 24–31 hold a zero placeholder. Within the first group lane 2 handles relative prime indices 2, 10, 18 and 26 if all 32 primes remain. Even the placeholder lanes participate in the full-warp shuffle and ballot. A lane-local early return would violate the full participation mask `G_FULL`.

[Wide pass](../../src/cuda/cc_cuda_v40.cu#L2203-L2242) · [Narrow pass](../../src/cuda/cc_cuda_v40.cu#L2244-L2275)

### Watch word 77 move through the first chunk

We can reconstruct the compacted list by checking the first 3,904 positions directly after each group of primes. The slot is zero-based. The first wide pass leaves our word with exactly one bit, `0x00000020`. Its slot then changes four more times, even though its identity stays fixed.

| Pass | Primes in this pass | Live bits | Live words | Slot holding word 77 |
| --- | --- | ---: | ---: | ---: |
| Stamp | 7, 11 | 811 | 122 | 77 |
| Wide | 13, 17, 19, 23 | 90 | 67 | 45 |
| Wide | 29, 31, 37, 41 | 37 | 35 | 21 |
| Wide | 43, 47, 53, 59 | 19 | 19 | 11 |
| Wide | 61, 67, 71, 73 | 11 | 11 | 8 |
| Narrow | 79, 83, 89, 97, 101, 103, 107, 109 | 3 | 3 | 2 |
| Narrow | 113, 127 | 3 | 3 | 2 |

This tiny sweep shows the change in parallelism. Eleven live words trigger groups of two lanes, able to handle eight primes each. Three live words trigger groups of eight lanes. By then only two primes remain.

### Second compaction emits coordinates

Each lane counts all remaining bits in its assigned words. Five rounds of shuffle-up and addition give each lane an inclusive prefix sum of the 32 counts. Lane 31 now has the total. It reserves a contiguous range in `surv` with **one global atomic addition for the whole nonempty chunk**. Broadcasting the old counter value gives every lane the base address.

```text
counts per lane          2    0    3    1    0 ...
inclusive prefix         2    2    5    6    6 ...
start relative to base   0    2    2    5    6 ...    (prefix minus own count)
slots written           0,1   -   2–4   5    -
```

Within each word, `__ffs(v) - 1` locates the lowest set bit. Clearing it with `v &= v - 1` repeats the loop once per survivor. The packed record is `(u64(bu) << 40) | (u64(k) << 20) | x`.

```text
63                     40 39                 20 19                  0
+------------------------+---------------------+---------------------+
| batch-local unit (24)  | inner line k (20)   | position x (20)     |
+------------------------+---------------------+---------------------+
```

Our example has `bu=0`, `k=0` and `x=2469`. The record is `0x9a5`. The same 64-bit value in another batch can describe a different integer. The unit table must remain available until the host has decoded all returned records. Atomic reservations prevent collisions, but the order across warps depends on scheduling.

[Emission](../../src/cuda/cc_cuda_v40.cu#L2323-L2348) · [Reconstruction in `g_build`](../../src/cuda/cc_cuda_v40.cu#L2151-L2179)

## 6. Switch to one thread per number

The sieve warp had lanes sharing a chunk. The next two kernels launch four times the SM count in blocks of 256 threads each. A thread starts at `blockIdx.x * blockDim.x + threadIdx.x` and advances by the total number of threads in the grid. This **grid-stride loop** handles lists of arbitrary length within the buffer limits. Each iteration reconstructs one number in little-endian 32-bit words called **limbs**. Limb 0 contains the least significant bits.

Splitting the tests into two kernels has a cost. The GPU stores and rereads a list and builds $p$ twice for candidates that pass. The benefit is that the second launch repacks successful threads into fresh warps. Otherwise lanes that fail on $p$ could sit idle while a few neighbors walk long chains.

### `k_prp` tests a necessary condition

For an odd prime $n$, Fermat's little theorem implies $2^{n-1}\equiv1\pmod n$. Failure proves compositeness for the odd inputs here. Success admits false positives. For example $341=11\cdot31$ and $2^{10}\equiv1\bmod341$, so $2^{340}\equiv1\bmod341$. This illustrates the test in isolation. The small-prime sieve would already have rejected 341.

`g_fermat` uses binary exponentiation. With a fixed base of two, multiplying by the base is a modular doubling. The expensive step is squaring. For $n=13$, the exponent is $12=(1100)_2$. In ordinary residues, start at 2 for the leading 1, then process the trailing bits.

| Next bit | Square modulo 13 | Double if bit is 1 | Exponent represented |
| --- | ---: | ---: | ---: |
| 1 | 4 | 8 | 3 |
| 0 | 12 | 12 | 6 |
| 0 | 1 | 1 | 12 |

**How to square without dividing by a many-limb modulus.** Set $\beta=2^{32}$, $R=\beta^{NL}$ and represent $y$ by $yR\bmod n$. Squaring this representation gives $y^2R^2$. Montgomery reduction removes one factor $R$ modulo $n$. Because $n$ is odd, $n'=-n^{-1}\bmod\beta$ exists. At each reduction step take the current low word $t_0$ and choose $m=t_0 n'\bmod\beta$. Then $t+mn$ has low word zero. Discarding that word divides exactly by $\beta$. Repeating $NL$ times divides by $R$ modulo $n$. The code interleaves these steps with the rows of the product and conditionally subtracts $n$ at the end.

```text
r = R mod n                       # encoded 1
x = double_mod(r, n)              # encoded 2
for each lower bit of n-1, most significant first:
    x = montgomery_square(x, n)
    if the bit is 1:
        x = double_mod(x, n)
accept if x equals r
```

Since $n$ is odd, forming $n-1$ only changes the final bit to zero. The loop can read all higher bits directly from $n$. Comparing with the encoded 1 saves a conversion back to ordinary residues.

[Modular arithmetic](../../src/cuda/cc_cuda_v40.cu#L2049-L2149) · [First filter](../../src/cuda/cc_cuda_v40.cu#L2472-L2489)

### `k_chain` asks whether the reporting threshold is reachable

A surviving $p$ may sit in the middle of a chain. First try odd predecessors. For the first kind $(p-1)/2$ is odd only when $p\equiv3\bmod4$. For the second kind $(p+1)/2$ is odd only when $p\equiv1\bmod4$. Each successful backwards Fermat test adds one link. Then reset to $p$ and count forwards from length one, using $2p+1$ or $2p-1$.

```text
back = number of successive eligible predecessors passing Fermat, capped at h
forward = 1
x = p
while back + forward < h:
    x = next term after x
    if Fermat fails on x:
        reject this record
    forward += 1
send this record to cand[]
```

The parity shortcut skips the even prime 2. This is safe in the supported ranges. A first-kind walk from 2 reaches 2, 5, 11, 23, 47, then 95. The second kind reaches 2, 3, 5, then 9. Both 95 and 9 fail the base-2 Fermat test. Neither route can connect 2 to a candidate in even the smallest supported band.

The GPU can stop at $h$ because the host will measure the full chain. For a maximum starting width $B$, the two kernels use $\lceil B/32\rceil$ and $\lceil(B+h-1)/32\rceil$ limbs respectively. A forward step adds at most one bit. At $B=88$ and $h=18$, the first kernel needs three limbs and the second needs four. Each width is a separate template instantiation so the compiler knows the loop bounds.

For `0x112163`, the predecessor 561,329 is composite. The seven prime terms are

```text
1,122,659 → 2,245,319 → 4,490,639 → 8,981,279
          → 17,962,559 → 35,925,119 → 71,850,239
```

The next term 143,700,479 is composite. At `--log 7` the GPU can emit the coordinate after the seventh term. The host checks both endpoints to determine that the length is exactly seven.

[Chain filter](../../src/cuda/cc_cuda_v40.cu#L2490-L2530) · [Width selection](../../src/cuda/cc_cuda_v40.cu#L2697-L2706)

## 7. Check the pipeline independently

The following Python 3 code uses direct integer division, modular exponentiation and trial division. It avoids the GPU's transformed residues, bit masks and Montgomery implementation. It predicts the counts for the 21-bit sweep in section 2. The [terminal summary](../../src/cuda/cc_cuda_v40.cu#L1857-L1878) shows the first three counts as `Positions`, `survivors` and `base-2 PRP`. The fourth is internal. It may exceed the number of records written after the host checks.

```python
from math import isqrt

def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))

def fermat(n):
    return n >= 3 and n % 2 == 1 and pow(2, n - 1, n) == 1

def term(p, i):
    return ((p + 1) << i) - 1

def enough(p):
    back, x = 0, p
    while back < 7 and x % 4 == 3 and fermat((x - 1) // 2):
        x = (x - 1) // 2
        back += 1
    return all(fermat(term(p, i)) for i in range(1, 7 - back))

qs = [q for q in range(7, 129) if prime(q)]
positions = range(1048560 + 29, 1 << 21, 30)
surv = [p for p in positions if all(term(p, i) % q for q in qs for i in range(7))]
prim = [p for p in surv if fermat(p)]
cand = [p for p in prim if enough(p)]
assert [len(v) for v in (positions, surv, prim, cand)] == [34953, 66, 41, 1]
assert cand == [0x112163]
p = cand[0]
assert not prime((p - 1) // 2)
assert all(prime(term(p, i)) for i in range(7))
assert not prime(term(p, 7))
```

To reproduce the table for word 77, continue in the same Python session. Count the distinct surviving word numbers lower than 77 to find its slot.

```python
live = range(3904)
for bound in (11, 23, 41, 59, 73, 109, 127):
    live = [x for x in live if all(term(positions[x], i) % q
                                  for q in qs if q <= bound for i in range(7))]
    words = sorted({x // 32 for x in live})
    print(bound, len(live), len(words), words.index(77))
```

For comparison, these are the predicted counters across **all nine** segments.

| Counter | Counts | Expected total |
| --- | --- | ---: |
| `cnt[3]` | In-range positions on the allowed line | 34,953 |
| `cnt[0]` | Sieve survivors | 66 |
| `cnt[1]` | Base-2 Fermat passes on $p$ | 41 |
| `cnt[2]` | Records reaching the host | 1 |

The expected output record is `CC7a 0x112163`. Repeat in a fresh directory with `--stamp-limit 0` to force all primes above 5 onto the listed path. The counts and result should agree. For broader checks, `"$work/cc_cuda_v40" --test` includes [Fermat comparisons against GMP](../../src/cuda/cc_cuda_v40.cu#L3666-L3744) and [CPU versus device sieve comparisons](../../src/cuda/cc_cuda_v40.cu#L3746-L3824). Comparing sorted survivor coordinates detects mistakes even when both implementations return zero complete chains.

## 8. Keep the GPU fed without losing work

### Budget memory at three levels

| Location | Typical contents | What limits the design |
| --- | --- | --- |
| Per-thread registers | Four sieve accumulators or arithmetic limbs and carries | Wider arithmetic increases register pressure and can cause spills into device memory |
| Per-block shared memory | Stamp patterns, line descriptors, offsets, task counter and per-warp scratch | The block has to fit on an SM |
| Device global memory | Range and unit tables, packed bitmaps, digit tables, intermediate lists and counters | Traffic, access patterns and buffer capacity |

The two scratch arrays alone take $32\times128\times(4+1)=20{,}480$ bytes per sieve block. Every line needs a 16-bit offset for each sieve prime, with the prime count rounded up to a multiple of eight. Setup aims for about 512 line/chunk tasks per piece. It caps the line count at 32 and at the available inner lines, then reduces it to keep offsets within 24,576 bytes. Stamps use the remaining budget after other tables and alignment.

[Shared memory layout](../../src/cuda/cc_cuda_v40.cu#L2707-L2740)

### Size batches by expected survivor count

For a uniform position over a complete period of the sieve primes, CRT gives the surviving fraction

$$
\rho=\prod_{P<q\le S,\ q\text{ prime}}\left(1-\frac{|G_q|}{q}\right).
$$

A finite batch need not cover that period. The planner aims for $\min(8.6\cdot10^9,4\cdot10^6/\rho)$ positions. Divide by the maximum positions per unit, round down, then constrain the result to at least one unit, at most $2^{18}$ units, and the available range where applicable.

The estimate affects allocation. **The counters protect correctness.** Each stage counts every output even after exhausting its storage, and guards writes by capacity. Downstream kernels only read the stored prefix. After the completion event, the host checks all three counts. On overflow it grows buffers and relaunches the same batch before accepting results. If the overflow path sees over a billion sieve survivors, it stops with an error. Consuming a partial list would silently skip work.

[Batch sizing and allocations](../../src/cuda/cc_cuda_v40.cu#L2840-L2872) · [Overflow handling](../../src/cuda/cc_cuda_v40.cu#L2983-L3005)

### Two streams, two slots, one driver

A **stream** is an ordered queue of GPU operations. An **event** marks a point in a stream that the host can wait for. Each of the two reusable slots owns a stream, an event and separate buffers. The host uses pinned memory, whose pages stay resident during transfers. Within one slot the order is fixed.

```text
upload units → clear counters → sieve → prp → chain → copy counters → event
                                                                      |
host waits for event → check capacities → copy cand → decode → enqueue jobs
```

The final candidate copy is synchronous and sized from the completed count. As soon as the records have been decoded into a job, the slot can be reused while CPU workers analyze that job. In a hunt a third host buffer lets the driver draw new random units while the GPU works.

```text
Possible overlap, time moving right. Lengths are illustrative.

slot A    [ GPU batch 0 ] [collect] [ GPU batch 2 ] [collect]
slot B         [ GPU batch 1 ] [collect] [ GPU batch 3 ] ...
CPU workers                        [check 0] [check 1] [check 2] ...
```

Separate streams permit overlap. Actual overlap depends on the resources consumed by the kernels and transfers. In particular a 1,024-thread sieve block using most of an SM's shared memory leaves little room for a second block.

The host splits candidates into pieces of up to 16. The last worker to decrement a job's outstanding count marks it done. If two collected batches still await analysis, the driver helps process work before launching more. This **backpressure** bounds the queue and makes the cost of a slow host visible in end-to-end throughput. On a stop request the driver stops submitting fresh work and drains the launched batches.

[Driver loop](../../src/cuda/cc_cuda_v40.cu#L3073-L3168) · [Collection and worker completion](../../src/cuda/cc_cuda_v40.cu#L3024-L3066)

### A finished kernel is only one part of a finished sweep

The host rebuilds $p$, checks a **strong** base-2 probable-prime condition, follows the chain in both directions and confirms with `mpz_probab_prime_p(..., 25)`. Every odd strong base-2 probable prime satisfies the weaker Fermat congruence, so the GPU screen preserves candidates that would pass the host's base-2 test. GMP's probable-prime check still leaves a distinction between a reported chain and a formal primality proof.

If $p$ was an interior term, the actual root can lie below the interval. In sweep mode the host suppresses a duplicate when an earlier in-range member is guaranteed to report the chain. For a sweep with an output file the program buffers records by unit, using discovery order within a unit. Console messages can appear sooner. Compare sorted records when checking independent runs.

Suppose units 0–99 have launched, units 0–49 have finished, and unit 50 still awaits host checks. Even if every later unit has completed, the safe resume boundary is 50. The driver tracks the oldest outstanding batch conservatively, so its boundary can be earlier. The checkpoint uses the minimum of the next unassigned unit and the workers' in-flight boundaries. It commits finds below that boundary and synchronizes the output before publishing checkpoint progress. On resume into the same file the code checks the saved prefix and preserves a compatible extra tail in an `.after-checkpoint-…` file before removing it from the active output.

A hunt writes finds as they arrive. A `--sieve-only` benchmark skips both Fermat kernels, forbids checkpoints and cannot certify a completed search.

[Host checks](../../src/cuda/cc_cuda_v40.cu#L3008-L3023) · [Chain and duplicate decisions](../../src/cuda/cc_cuda_v40.cu#L1196-L1238) · [Ordered output](../../src/cuda/cc_cuda_v40.cu#L1111-L1133) · [Safe boundary](../../src/cuda/cc_cuda_v40.cu#L1394-L1404) · [Checkpoint publication](../../src/cuda/cc_cuda_v40.cu#L1514-L1574) · [Output recovery](../../src/cuda/cc_cuda_v40.cu#L1689-L1791)

## 9. Diagnose the bottleneck

A useful first model for device work is

$$
W\approx N\,c_{\rm sieve}+N_0\,c_{\rm Fermat}+N_1\,c_{\rm chain},
$$

where $N$ counts valid positions, $N_0$ counts sieve survivors and $N_1$ counts initial Fermat passes. Each $c$ is an average cost for this workload. Host analysis adds work proportional to the number and lengths of returned chains. Overlap, setup and uneven batch sizes keep this model from predicting wall time directly.

| Observation | Mechanism to investigate | Controlled experiment |
| --- | --- | --- |
| Few units or very short lines | Some blocks receive little useful work and setup dominates | Enlarge a fixed-width band's prefix window and compare steady-state rates |
| Many survivors per position | The first Fermat kernel receives more work | Raise `--deep-sieve` at fixed depth, interval and report length. Compare total time and survivor fraction |
| Sieve time dominates | Table access, offsets or repeated compaction may cost more than additional rejected candidates save | Vary `--stamp-limit` at fixed $S$. Check actual stamp counts and identical survivor sets |
| Rate changes at a limb boundary | More multiply-adds, carries and register storage per test | Track both limb counts and compare profiles with similar survivor counts |
| GPU has gaps between batches | Host analysis, output, or preparation may be limiting throughput | Vary `--threads` at fixed logging and check how much time the driver spends waiting |
| Very high GPU busy percentage | A batch is usually in progress | Inspect per-kernel timings, active warps and memory traffic before attributing the cost to any one resource |

The automatic sieve limit encodes a measured tradeoff. It chooses 4,000 with at least five initial limbs, 2,500 at depth at most 13 or at depth at most 16 with four limbs, and 1,500 otherwise. Increasing $S$ buys fewer Fermat tests at the cost of more sieve work. The break-even point depends on the GPU and chain parameters.

The program's busy-time estimate combines batch spans from device timestamps. A span can include idle lanes and gaps between kernels. A high percentage alone says little about arithmetic utilization. Also distinguish positions per second from integers covered per second. A larger lattice can represent more integers per position while arithmetic on each surviving integer becomes more expensive. For comparable throughput, hold the search definition fixed and verify equal results before comparing elapsed times.

[Automatic sieve policy](../../src/cuda/cc_cuda_v40.cu#L2673-L2684) · [Busy-time accounting](../../src/cuda/cc_cuda_v40.cu#L2983-L2997)

## 10. Exercises with answers

**1. Decode a bit.** In chunk 1, lane 6 holds a set bit 19 in `acc[3]`. What are the original word, the saved `si` value and $x$?

<details>
<summary>Answer</summary>

The original word is $128+6+96=230$. The saved byte is $6+96=102$. The position is $32\cdot230+19=7379$. Compaction may change the slot in `sv`, but the paired `si` value must remain 102.

</details>

**2. Predict the last segment.** In the 21-bit example, how many positions are valid in segment 8, and what is the final local index?

<details>
<summary>Answer</summary>

The first eight segments use $8\cdot3904=31{,}232$ valid positions. The final segment has $34{,}953-31{,}232=3{,}721$. Its half-open local interval is $[0,3721)$ and the last index is 3720. The discarded upper quotient would put the next integer at $30\cdot69905+29=2{,}097{,}179$, above the band.

</details>

**3. Choose the narrow pass.** Five live words and 19 listed primes remain. How many lanes cooperate on each word, and how many passes are needed if no word dies?

<details>
<summary>Answer</summary>

Round five up to eight, giving four lanes per group. One pass handles at most 16 primes per word. Two passes cover 16 and then 3 primes. Three groups carry zero placeholders and participate in warp operations.

</details>

**4. Check a capacity failure.** The sieve counts 1,100 survivors with space for 1,000. The final kernel returns zero records. Is it safe to record a completed batch?

<details>
<summary>Answer</summary>

No. The first Fermat kernel could read only the stored prefix. Any of the missing 100 survivors could start a chain. The driver must grow storage and repeat the same units before advancing the sweep.

</details>

**5. Explain a surprising result.** A sweep at $D=18$ and $h=6$ reports a chain of length 7. Does that mean it found every length-7 chain in the interval?

<details>
<summary>Answer</summary>

No. This candidate happened to avoid all small factors in its first 18 terms (indices 0 through 17), including the composite ones. Another seven-term chain might have an eighth term divisible by a sieve prime. To cover length-7 roots, use depth and report threshold at most 7 and sweep the entire interval.

</details>
