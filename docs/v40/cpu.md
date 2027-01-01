[Guide](README.md) · [Mathematics](math.md) · [CUDA](cuda.md) · [Interactive lesson](https://nmicic.github.io/cunningham-chain-search/visualizations/v40/#cpu)

# How CPU v40 follows one bit to a Cunningham chain

In the first segment of a small sweep, bit 37 of word 38 survives 2,259 prime filters. Only then does the CPU construct the integer 1,122,659. It turns out to start a chain of seven primes.

This chapter traces that bit through [`cc_gmp_v40.c`](../../src/cpu/cc_gmp_v40.c) in this edition. The main idea is to change the representation as the search gets smaller. A residue describes a whole line of candidates. A machine word represents 64 positions on that line. A short list identifies the words still worth reading. Only the last few candidates need arithmetic on full integers.

## 1. Reproduce the trace

From the repository root, use a 64-bit C compiler with `unsigned __int128`, POSIX threads and GMP. These commands use `pkg-config` for the local GMP installation. The output file goes into a fresh directory because the engine appends to existing files.

```sh
work=$(mktemp -d)
cc -O3 -march=native -Wall -Wextra -o "$work/cc_gmp_v40" \
  src/cpu/cc_gmp_v40.c $(pkg-config --cflags --libs gmp) -lpthread -lm
"$work/cc_gmp_v40" --kind 1 --bits 21 --target 7 --log 7 \
  --sequential --threads 1 --seg-words 64 -o "$work/finds.txt"
grep '^CC' "$work/finds.txt"
```

The record is `CC7a 0x112163`. The suffix `a` means first kind, where the next term is $2p+1$. For the second kind, suffix `b`, the next term is $2p-1$. The search starts with a **candidate** $p$. A backward walk will determine whether it is the **root**, the earliest prime in the chain.

```text
1,048,576 integers in the 21-bit band
    │  keep p ≡ 29 (mod 30) and clip the endpoints
 34,953 positions on one line, divided among 9 segments
    │  stamp 59 masks per segment, through q = 293
     27 bits in 27 words across all segments
    │  visit live words for the remaining 2,200 sieve primes
      1 survivor at Q = 2,469
    │  base-2 strong probable-prime test, then chain walks
      1 confirmed record under the engine's probable-prime criterion
```

The middle count of 27 comes from applying the residue conditions directly. To see it in the program, repeat the sweep with `--deep-sieve 293 --sieve-only` and omit `-o`. The summary counts **positions** after the lattice, **survivors** after the sieve and **base-2 PRP** passes for starting candidates. The last counter stays zero in a sieve-only run.

The [CUDA chapter](cuda.md) uses the same root with a smaller sieve limit. To compare the two implementations, repeat the CPU command with `--deep-sieve 128 --stamp-limit 11` and omit `-o`. You should get 66 survivors, 41 base-2 passes and the same chain. The survivor counts are directly comparable at equal sieve settings. CPU v40 uses a stronger base-2 test than the GPU's Fermat filter, so their pass counts can differ.

## 2. From an interval to a bit address

The depth $D$ is the number of terms the sieve protects, here 7. The default sieve limit $S$ is 20,000. For each prime $q\le S$, let $F_q$ contain the residues of $p$ that would make one of those terms divisible by $q$. Because the [range starts above $S$](../../src/cpu/cc_gmp_v40.c#L720-L768), every such divisor is strictly smaller than the affected term. This is the reason the filter preserves every true chain of length at least $D$.

The [lattice chooser](../../src/cpu/cc_gmp_v40.c#L836-L864) picks a prime $P$ within the configured cap. It prefers the largest feasible primorial `M = P#` that leaves roughly $2^{14}$ or more positions per line by default. Larger $M$ removes more work upfront but shortens each line, spreading the cost of preparing offsets over fewer positions. In this example $2^{20}/30$ exceeds $2^{14}$ and $2^{20}/210$ falls short. Thus $P=5$ and $M=30$.

For $q=2,3,5$ the only allowed residues are respectively 1, 2 and 4. Their common solution is $a=29\bmod 30$. All candidates on this line have the form

$$
p=P_0+a+QM,\qquad Q_b=\lfloor\mathrm{lo}/M\rfloor,\qquad P_0=Q_bM.
$$

Use inclusive endpoints for the integer range. The [range setup](../../src/cpu/cc_gmp_v40.c#L734-L765) and [inner loop](../../src/cpu/cc_gmp_v40.c#L1393-L1409) convert them to a half-open interval of positions.

| Quantity | Value in the trace |
|---|---:|
| `lo` = $34{,}952\cdot30+16$ | 1,048,576 |
| `hi` = $69{,}905\cdot30+1$ | 2,097,151 |
| $P_0$ | 1,048,560 |
| `nq` = $69{,}905-34{,}952+1$ | 34,954 |
| First valid $Q$ | 0 |
| Last valid $Q$ | 34,952 |

Why does the banner show 34,954 positions per line and the summary show 34,953? The banner counts blocks of size $M$ touched by the interval. Within the first block $29\ge16$, so the candidate fits. Within the last block $29>1$, so it falls beyond `hi`. In general the interval for a line is

```text
first = 1 if a < lo mod M else 0
end   = nq - (1 if a > hi mod M else 0)
visit [first, end) intersected with this segment, skipping empty intervals
```

Both comparisons are strict. A candidate equal to either endpoint must survive clipping. This also handles a very narrow prefix that falls entirely inside one block.

`--seg-words 64` sets a **ceiling** of $64\cdot64=4{,}096$ positions. Dividing 34,954 slots into nine segments, then rounding the per-segment size up to a multiple of 64, gives `segq = 3904`. The trace lands here, with every index starting at zero.

```text
s = 0                         segment 0 covers Q in [0, 3904)
j = 38                        word 38 covers Q in [2432, 2496)
b = 37                        bit 0 is the least significant bit

Q = s × segq + 64 × j + b  = 2,469
p = 1,048,560 + 29 + 30 × Q = 1,122,659 = 0x112163
```

## 3. Sharing offset calculations across lines

In a large search many residues $a$ are allowed. Storing all lines could take space proportional to the **product** of the allowed counts. Instead, [`engine_init`](../../src/cpu/cc_gmp_v40.c#L524-L589) builds one row per digit choice using the Chinese remainder theorem (CRT). A digit selects one allowed residue at one lattice prime. Its contribution equals that residue at its own prime and zero at all the others. Add the contributions modulo $M$ to obtain $a$.

The digit with the most choices becomes the **inner digit**. A **group** fixes all the others, folding single-choice contributions into `Dconst`. With digit counts 1, 3, 5 and 7, there would be 15 groups of 7 lines each. The 3-choice and 5-choice digits need only $3+5$ variable rows. [Mixed-radix decoding](../../src/cpu/cc_gmp_v40.c#L663-L690) obtains their indices from the group number by successive remainder and division.

For each remaining prime $P<q\le S$, $M$ has a modular inverse. Multiply the bad residues by that inverse once at setup. For local position $x=64j+b$ in segment $s$, the sieve clears a bit exactly when

$$
(\mathrm{off}+x)\bmod q\in G_q,\qquad
G_q=\{f M^{-1}\bmod q\mid f\in F_q\},\qquad
\mathrm{off}=(Q_b+s\,\mathrm{segq}+aM^{-1})\bmod q.
$$

The [tables](../../src/cpu/cc_gmp_v40.c#L618-L658) store each CRT contribution already multiplied by $M^{-1}$ modulo each sieve prime. Consecutive entries of a row correspond to consecutive primes. This layout lets the CPU stream through arrays of 32-bit residues as it combines rows.

| Reuse interval | What the worker computes, modulo each $q$ |
|---|---|
| [Group](../../src/cpu/cc_gmp_v40.c#L1298-L1331) | `cpref` holds the scaled sum of fixed digits, corrected for reductions modulo $M$. |
| [Segment](../../src/cpu/cc_gmp_v40.c#L1333-L1354) | `qs` holds $Q_b+s\,\mathrm{segq}$. For the next segment add `segq_mod` and subtract $q$ once if needed. |
| [Group and segment](../../src/cpu/cc_gmp_v40.c#L1376-L1408) | `c0 = cpref + qs` and `c1 = c0 - 1`. Each inner choice uses one of these plus its own scaled row. |

**Why subtract one?** Each time the unscaled sum wraps, the code subtracts $M$. In the scaled coordinates that correction is $MM^{-1}=1\bmod q$. Omitting it shifts the sieve by one position. For instance, with $M=210$ a prefix of 119 plus an inner contribution of 180 gives $299-210=89$. Modulo 11, $210\equiv1$, so the scaled sum must be corrected from $299\bmod11=2$ to $89\bmod11=1$. The final addition can wrap at most once, which is why the two precomputed rows suffice.

## 4. The two passes over the bit array

[`sieve_line`](../../src/cpu/cc_gmp_v40.c#L1219-L1296) starts with dense, consecutive writes and switches to sparse, indexed accesses. The two tables have opposite bit conventions.

| Phase | Table for one prime $q$ | Update |
|---|---|---|
| Stamp | $q$ words of **keep** bits | `alive[j] &= keep` |
| List | $\lceil q/64\rceil+1$ words of periodic **bad** bits | `alive[j] &= ~window` |

### Stamp a periodic pattern

Since $q$ is odd, advancing one word adds 64 modulo $q$ and returns to the same phase after $q$ words. The first table index is $k_0=\mathrm{off}\cdot64^{-1}\bmod q$. Pattern word $(k_0+j)\bmod q$ therefore puts bit $b$ at precisely the residue $\mathrm{off}+64j+b$ modulo $q$.

For $q=7$ in the trace, $F_7=\{0,1,3\}$. Because $30^{-1}\equiv4\bmod7$, $G_7=\{0,4,5\}$ and `off` is $(34{,}952+29\cdot4)\bmod7=5$. Here $64\equiv1\bmod7$, so word 38 reads pattern word $(5+38)\bmod7=1$. Its value is `0xa74e9d3a74e9d3a7`. Bit 37 corresponds to $(1+37)\bmod7=3$, outside $G_7$. It stays set.

The implementation copies the first prime's pattern directly. For later primes it ANDs contiguous runs up to the end of each pattern, then restarts at word zero. This removes a remainder operation per word. The `restrict` pointers tell the compiler that the destination and pattern storage do not overlap, allowing vectorization. If stamping is disabled, it initializes the words to all ones. It then masks the two ends of the requested interval.

### Visit only nonempty words

After stamping through 293, the first segment has just two nonempty words out of 61. Word 38 is now `0x0000002000000000`. Each remaining prime can skip the other 59 empty words immediately.

```text
list = indices j for which alive[j] is nonzero
for each remaining q while list is nonempty
    m = 0
    for each j in the current list
        r = (off + 64*j) mod q
        window = 64 consecutive bad bits starting at r
        alive[j] = alive[j] AND (complement of window)
        list[m] = j
        m += 1 if alive[j] is nonzero, otherwise 0
    retain the first m indices
```

This compacts the list in place. The number retained never exceeds the number read, so a write cannot clobber an unread index. The cost of the sparse pass scales with the sum of **nonempty word counts** before each prime. With 64 live bits, the list could have anywhere from one to 64 entries.

For $q=307$ the offset is 88 and $r=(88+64\cdot38)\bmod307=64$. The 64-bit window begins exactly on a word boundary. It has only bit 14 set, so bit 37 survives. For $q=311$, $r=179$, and the window straddles two words.

```text
bad[2] covers residues 128..191    bad[3] covers 192..255
                         179..191 | 192..242
                          13 bits | 51 bits    → one 64-bit window
```

The extra table word provides room for windows crossing the end of the period. For `sh = r & 63` the [C expression](../../src/cpu/cc_gmp_v40.c#L1283-L1292) shifts the second word left by 1, then by `63 - sh`. A single shift by `64 - sh` would have undefined behavior in C at `sh = 0`, precisely the $q=307$ case.

The [survivor loop](../../src/cpu/cc_gmp_v40.c#L1410-L1418) calls `__builtin_ctzll(v)` to count trailing zeroes in a **nonzero** word. That gives the next set bit's index. The operation `v &= v - 1` clears just that bit. Each iteration now constructs one candidate.

### Why the small remainder uses two multiplications

The sparse pass needs a remainder for each live word. [`fastmod_u32`](../../src/cpu/cc_gmp_v40.c#L196-L202) precomputes $f=\lceil B/q\rceil$ once per prime, with $B=2^{64}$. For a 32-bit input $z$, it computes

$$
\ell=(fz)\bmod B,\qquad \mathrm{result}=\lfloor\ell q/B\rfloor.
$$

Write $fq=B+e$ with $0\le e<q$ and $z=uq+r$ with $0\le r<q$. Then $fz=uB+(rB+ze)/q$. Here $ze<B$ since $z<2^{32}$ and $q\le100{,}000$. The last fraction is below $B$, so it is exactly $\ell$. Multiplying back gives $\ell q=rB+ze$, whose high half is $r$.

The first multiplication intentionally wraps in 64 bits. The second widens **before** multiplying to retain the high half. The stamp phase [uses a wider fallback](../../src/cpu/cc_gmp_v40.c#L1248-L1254) for $q\ge65{,}536$, where `off * inv64` could exceed the 32-bit input bound.

## 5. From one survivor to a reported root

[`test_candidate`](../../src/cpu/cc_gmp_v40.c#L1199-L1215) selects its arithmetic using the upper endpoint of the range. If `hi` is below $2^{127}$, it computes $p$ in `unsigned __int128` and converts to GMP only after a base-2 pass. Otherwise it builds $p$ in a GMP integer using `mpz_addmul_ui` for $QM$ and adds $P_0$. During the chain walk, [`is_prp2`](../../src/cpu/cc_gmp_v40.c#L356-L370) chooses again for **each term**. A chain can grow past the native threshold.

### The strong probable-prime test

For an odd $n>3$, write $n-1=2^h d$ with $d$ odd. Both implementations follow this procedure in ordinary residue notation.

```text
x = 2^d mod n
if x is 1 or n-1, pass
repeat h-1 times
    x = x² mod n
    if x is n-1, pass
    if x is 1, reject
reject
```

For prime $n$, repeated squaring must end at $2^{n-1}\equiv1$. The only square roots of 1 in a prime field are $1$ and $-1$. Thus if the first value differs from 1, the sequence must encounter $-1$ before its first 1. In our example $h=1$, $d=561{,}329$ and $2^d\bmod p=1{,}122{,}658=p-1$. The first comparison passes.

### Two machine words and a spare bit

The [native implementation](../../src/cpu/cc_gmp_v40.c#L264-L331) represents a residue $y$ as $yR\bmod n$, with $R=B^2=2^{128}$. This is Montgomery form. A **limb** is one base-$B$ digit, here a 64-bit word. Squaring the encoded value introduces an extra factor of $R$. Montgomery reduction removes it using two exact divisions by $B$, each implemented by dropping a zero limb.

1. Split the input into $a_0+Ba_1$. Compute $a_0^2$, $2a_0a_1$ and $a_1^2$, propagating carries to obtain the four-limb square $T$. Since $a_1<2^{63}$, the doubled cross product fits into 128 bits.
2. Precompute $v=-n^{-1}\bmod B$. Twice choose $m=(T\bmod B)v\bmod B$ and replace $T$ by $(T+mn)/B$. The low limb vanishes because $1+vn\equiv0\bmod B$.
3. The combined numerator is the original square plus $kn$ with $0\le k<R$. The square is below $nR$, so the quotient is below $2n<R$. One conditional subtraction normalizes it.

The bound $n<2^{127}$ also makes doubling safe. Exponentiation scans the bits of $d$ from the most significant end. Each new bit squares the running value. A set bit calls for multiplication by 2, just a doubling and at most one subtraction. Both comparisons use encoded constants, $R\bmod n$ and $n-(R\bmod n)$.

The [GMP path](../../src/cpu/cc_gmp_v40.c#L333-L354) finds $h$ with `mpz_scan1`, shifts to form $d$, calls `mpz_powm` and uses `mpz_mul` with `mpz_mod` for further squares. Three scratch integers live for the worker's lifetime, so each candidate can reuse their storage.

### Walk, confirm and suppress duplicates

Passing one base is insufficient evidence of primality. For instance $2047=23\cdot89$ passes this base-2 test. [`analyze_candidate`](../../src/cpu/cc_gmp_v40.c#L1168-L1197) walks forward and backward with the fast test. If the combined length reaches `--log`, it checks the start and recomputes both walks with `mpz_probab_prime_p(n, 25) > 0`. This remains a probable-prime criterion. The argument 25 is a GMP parameter, and the engine emits no primality certificate.

```text
561,329 = 83 × 6,763             predecessor is composite
    ↓
1,122,659 → 2,245,319 → 4,490,639 → 8,981,279
                                         ↓
             71,850,239 ← 35,925,119 ← 17,962,559
                  ↓
            143,700,479 = 13 × 11,053,883
```

The [walks](../../src/cpu/cc_gmp_v40.c#L378-L421) count the start once in forward length $L$ and add $k$ prime predecessors. Each direction has a 64-step bound. For the trace $L=7$ and $k=0$. A later term encountered during a sweep suppresses its report if its in-range root already qualifies for depth $D$. When the root is below the lower bound, an in-range predecessor with $L+1\ge D$ also takes precedence.

Within the walk limits and subject to the primality checks, a complete sweep reports each in-range root of length at least $\max(D,\text{log threshold})$ once. A smaller `--log` can expose shorter chains incidentally. Recovering a root below the interval is also possible. Neither observation establishes exhaustive coverage of those other chains.

## 6. Threads, ordering and crash recovery

The [worker allocation](../../src/cpu/cc_gmp_v40.c#L933-L989) keeps writable scratch private. At the default 2,048 words, `alive` takes 16 KiB and `list` takes 8 KiB per worker. Four arrays of 32-bit offsets add 16 bytes per sieve prime. These buffers are 64-byte aligned. The CRT and pattern tables are shared read-only. Enlarging segments reduces preparation work per position, but also increases the working set each thread repeatedly touches.

One [sweep unit](../../src/cpu/cc_gmp_v40.c#L1424-L1461) is a group and segment pair. Unit $u$ gives group $\lfloor u/\mathrm{nseg}\rfloor$ and segment $u\bmod\mathrm{nseg}$. A worker atomically claims a batch of consecutive units. [Batch sizing](../../src/cpu/cc_gmp_v40.c#L2093-L2105) aims for about $2^{22}$ positions and reduces the batch size when necessary to spread work across threads. After a stop request, workers finish their claimed batches. A [hunt](../../src/cpu/cc_gmp_v40.c#L1463-L1486) samples digits and segments with replacement, so its work can overlap.

The important distinction for a sweep is between claiming work and finishing it. Suppose the next unclaimed unit is 8.

```text
unit            0   1   2   3   4   5   6   7   8
worker A        ✓   ✓   …   ·
worker B                        ✓   ✓   ✓   ✓
                        ↑                       ↑
                 first unfinished          next unclaimed

Safe checkpoint = 2. Units 4–7 must wait for the gap to close.
```

Before claiming work, each thread publishes a conservative lower bound in `inflight`. It then publishes the actual start and advances the bound after every unit. This closes the race where a monitor could observe an advanced allocation counter before learning which worker claimed the batch. The minimum of the allocation counter, all those bounds and the total unit count gives a safe prefix. Statistics published with relaxed atomics are suitable for progress displays. The checkpoint uses the prefix calculation.

1. [Queue records](../../src/cpu/cc_gmp_v40.c#L1069-L1153) for `-o` under a mutex. The monitor writes records below the safe boundary in unit order and sequence order within each unit. Console messages can appear sooner. Numeric root order can differ from unit order.
2. [Save progress](../../src/cpu/cc_gmp_v40.c#L1583-L1648) by flushing and syncing the output, checking its size, then writing and syncing a temporary checkpoint. Rename it in the same directory and sync that directory where supported. The checkpoint associates the next unit with a particular output path, byte count and prefix checksum.
3. [On resume](../../src/cpu/cc_gmp_v40.c#L1762-L1864), verify the output path and committed prefix. A recognized extra tail is saved to `.after-checkpoint-<timestamp>` before truncating to the safe byte count. Resume redoes the work beyond the checkpoint. A changed prefix or an unrecognized complete line causes a refusal. The FNV-1a checksums guard against accidental damage.

Use a distinct regular output file and checkpoint path per sweep. To continue, pass the same search settings, `-o` and `--checkpoint` paths plus `--resume`. A new run can be interrupted before its first periodic checkpoint. A [clean stop](../../src/cpu/cc_gmp_v40.c#L1965-L2035) saves progress on exit. Exit status zero alone can mean a timed stop. Look for `SEARCH COMPLETE` for a finished search. A detected write failure withholds it and returns status 3. [Sieve-only runs](../../src/cpu/cc_gmp_v40.c#L2662-L2667) cannot checkpoint.

## 7. Exercises with answers

1. **Check a boundary.** If the upper endpoint in the trace changed from 2,097,151 to 2,097,179, would another position fit?

   **Answer.** Yes. The last block is still block 69,905, but its final allowed residue is now 29. The strict comparison `a > hrem` is false. Position 34,953 becomes valid.

2. **Change the representation.** Repeat the trace with `--stamp-limit 0`, then `--stamp-limit 20000`. Which counters can change?

   **Answer.** The stamp/list split changes from 0/2,259 to 2,259/0. Both runs still process 34,953 positions and yield one survivor, one base-2 pass and the same record. Timing and memory use can change substantially. Use separate output files when comparing records.

3. **Explain the inverse loop.** In [`prp2_u128`](../../src/cpu/cc_gmp_v40.c#L300-L307), why are five updates of `inv *= 2 - n0 * inv` enough?

   **Answer.** Every odd $n_0$ satisfies $n_0^2\equiv1\bmod8$. Starting at `inv = n0` therefore gives three correct bits. The new error is $1-n_0v(2-n_0v)=(1-n_0v)^2$, so each iteration doubles the number of correct low bits until the 64-bit word is full. Five doublings from three are sufficient.

4. **Recover from a crash.** In the worker diagram, assume the checkpoint at 2 has reached disk. Worker A finishes, all eight units' records reach the output, and power fails before the next checkpoint. Where should the engine restart?

   **Answer.** It validates the saved prefix, preserves the recognized extra records in a side file, shortens the output and restarts at unit 2. Restarting at 8 would require evidence that the entire later prefix was durable.

For additional checks, run `"$work/cc_gmp_v40" --test`. The [built-in tests](../../src/cpu/cc_gmp_v40.c#L2478-L2505) compare native and GMP arithmetic, check the sieve against direct residue tests and run end-to-end searches around known roots. The [CPU reference](../../src/cpu/README_v40.md) describes the larger test suite.
