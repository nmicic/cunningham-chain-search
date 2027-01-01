[Guide](README.md) · [CPU](cpu.md) · [CUDA](cuda.md) · [Interactive lesson](https://nmicic.github.io/cunningham-chain-search/visualizations/v40/#lattice)

# The mathematics of a v40 search

Suppose we want all four numbers below to be prime.

$$
p,\quad 2p+1,\quad 4p+3,\quad 8p+7.
$$

Before testing even one large number for primality, we can prove that every possible start $p>5$ has remainder **29 on division by 30**. We can then use one bit per remaining start to eliminate many more. This chapter follows the [CPU](../../src/cpu/cc_gmp_v40.c) and [CUDA](../../src/cuda/cc_cuda_v40.cu) engines in this edition. We will derive both steps, show why they preserve every qualifying chain, and follow the survivors back to their roots.

We will use a small first-kind example throughout. Take depth $D=4$, lattice cap $P=5$, lattice modulus `M = 5# = 30`, sieve limit $S=13$, and the inclusive interval $[80,204]$. These are classroom values chosen for hand calculation. The v40 command line starts at 20 bits and a sieve limit of 128. A second example uses the actual 88-bit CC18a window.

## 1. Which number are we looking for?

In a **Cunningham chain**, every term is prime and every term after the first is twice its predecessor plus a fixed sign. Set $\sigma=+1$ for the first kind (`a` in the output), or $\sigma=-1$ for the second (`b`). Let $p$ be a candidate, possibly composite. Construct its terms by

$$
t_0=p,\qquad t_{i+1}=2t_i+\sigma.
$$

Add $\sigma$ to both sides. Since $t_{i+1}+\sigma=2(t_i+\sigma)$, the shifted terms double at every step. This gives a closed formula and a unique possible predecessor of any term $x$.

$$
\boxed{t_i=2^i(p+\sigma)-\sigma}
\qquad
\operatorname{pred}(x)=\frac{x-\sigma}{2}.
$$

A **root** is a prime with no prime predecessor. A **member** may have a prime predecessor. Starting at a member, we can recover the root by walking backwards as long as the predecessor is an integer and prime. The walk terminates because each predecessor is smaller. Going forwards from the root to the first composite gives the maximal chain.

```text
                     first four terms from p = 89
                  ┌─────────────────────────────┐
      44          89 ───► 179 ───► 359 ───► 719 ───► 1439 ───► 2879      5759
   composite      ↑        └───────────────────────────┘               13 × 443
                 root        first four terms from p = 179
```

The six primes can be checked by trial division through 53, since $54^2>2879$. Both 89 and 179 pass a four-term search. The complete result is `CC6a 0x59`, where hexadecimal `59` means decimal 89. The requested interval constrains the candidate $p$. Later terms are free to exceed its upper bound.

Three thresholds have different jobs in [the argument parser](../../src/cpu/cc_gmp_v40.c#L2606-L2614) and [the final option checks](../../src/cpu/cc_gmp_v40.c#L2651-L2671).

| Option | Mathematical role |
|---|---|
| `--depth D` | Check the first $D$ terms for small factors, counting $p$ as term zero. The older spelling `--line-depth d` sets $D=d+1$. |
| `--target T` | Flag a find of at least $T$ terms. The default depth is $T$ and v40 requires $D\le T$. |
| `--log L` | Report a chain when its full length reaches $L$. The default is $\min(6,T)$. |

## 2. A small factor anywhere in the chain

Write $x\equiv y\pmod q$ when $x-y$ is divisible by $q$. For an odd prime $q$, multiplying by 2 permutes the remainders modulo $q$. Its inverse is $(q+1)/2$, since twice that integer has remainder 1. We can therefore solve the divisibility condition for the *start*.

$$
\begin{aligned}
q\mid t_i
&\iff 2^i(p+\sigma)\equiv\sigma\pmod q\\
&\iff p\equiv\sigma(2^{-i}-1)\pmod q.
\end{aligned}
$$

Here $2^{-i}$ means the $i$th power of the modular inverse. Define $F_q$ to be the **set** of forbidden remainders on the right as $i$ runs from 0 to $D-1$. Define $A_q$ to be the allowed remainders, the complement of $F_q$ in $0,\ldots,q-1$. For $q=2$, only an even $p$ is forbidden because every later term is odd.

**Why divisibility is decisive.** A prime can divide a prime when they are equal. For example, $p=5$ gives four prime terms $5,11,23,47$ despite being divisible by 5. Their chain begins one step earlier at 2. The [range constructor](../../src/cpu/cc_gmp_v40.c#L721-L733) requires $\mathrm{lo}>S$. Both recurrences strictly increase for $p>1$. Every term under consideration therefore exceeds every sieve prime, so each detected divisor is proper.

### Repetition matters

For $q=7$ the inverse of 2 is 4. Successive inverse powers are $1,4,2,1,\ldots$ modulo 7. Subtracting 1 gives $0,3,1,0,\ldots$ for the first kind. Terms 0 and 3 impose the **same restriction**. If $p=119$, both $119$ and $959$ are divisible by 7.

| $q$ | First-kind forbidden remainders in term order, $D=4$ | Allowed remainders $A_q$ |
|---:|---|---|
| 2 | 0 at term zero | 1 |
| 3 | 0, 1, 0, 1 | 2 |
| 5 | 0, 2, 3, 1 | 4 |
| 7 | 0, 3, 1, 0 | 2, 4, 5, 6 |
| 11 | 0, 5, 2, 6 | 1, 3, 4, 7, 8, 9, 10 |
| 13 | 0, 6, 9, 4 | 1, 2, 3, 5, 7, 8, 10, 11, 12 |

For odd $q$, let $h_q=\operatorname{ord}_q(2)$, the least positive $h$ with $2^h\equiv1\pmod q$. Such an $h$ exists because the powers lie in a finite set of invertible residues. For $j>i$, two forbidden values coincide precisely when $2^{j-i}\equiv1\pmod q$. Division of $j-i$ by $h_q$ shows this happens precisely at multiples of $h_q$. Thus

$$
\nu_q=|F_q|=\min(D,h_q),\qquad c_q=|A_q|=q-\nu_q.
$$

Set $\nu_2=c_2=1$. Changing the kind negates the forbidden residues and preserves all counts. The residue $-\sigma$ is always allowed since it makes every term congruent to $-\sigma$. In particular no prime can block *all* starts.

[`forbidden_residues`](../../src/cpu/cc_gmp_v40.c#L426-L443) generates the powers by repeated multiplication and marks each forbidden value once. It needs no separate order calculation. The repetition is a property of powers **modulo a prime**. Testing divisibility by higher prime powers adds no eliminations once divisibility by the prime is known.

## 3. Turn allowed remainders into lines

The engine picks a largest lattice prime $P$ within the cap set by `--lattice-max-prime`. This value splits the primes into two sets. For $q\le P$, v40 constructs only allowed starts. For $P<q\le S$, it clears bits on these starts. Both operations enforce exactly the same divisibility rule.

The **primorial** `M = P#` is the product $M=\prod_{q\le P}q$ over primes. A line consists of the integers with one fixed remainder $a$ modulo $M$. Its step is $M$. The lattice in this engine is a union of such arithmetic progressions.

In the example, the first three rows of the table require $p\equiv1,2,4$ modulo $2,3,5$ respectively. All three are $-1$ in their own moduli. Thus $p+1$ is divisible by 30. The only possible remainder is $a=29$.

### Constructing every line exactly once

The Chinese remainder theorem (CRT) lets us take one allowed value $r_q$ from each $A_q$ and combine them. Put

$$
m_q=M/q,\qquad e_q=m_q\,(m_q^{-1}\bmod q),\qquad
a=\left(\sum_{q\le P}r_q e_q\right)\bmod M.
$$

Each $e_q$ equals 1 modulo its own prime and 0 modulo every other lattice prime. Reducing the sum modulo any one prime recovers the chosen digit $r_q$. Two answers with the same digits differ by a multiple of every prime dividing $M$, hence by a multiple of $M$. Restricting $0\le a<M$ makes that answer unique. This proves both existence and uniqueness.

For $M=30$, the basis elements for 2, 3 and 5 are 15, 10 and 6. The sum $1\cdot15+2\cdot10+4\cdot6=59$ reduces to 29. In general the number of lines is the product

$$
R=\prod_{q\le P}c_q.
$$

### Groups and mixed radix

Increase the example's cap to $P=11$ while keeping $D=4$. The primes through 5 still give one choice each. Modulo 7 we have four choices, modulo 11 seven. The [table builder](../../src/cpu/cc_gmp_v40.c#L524-L589) chooses the digit with the most choices as the **inner digit**, breaking ties in favor of the larger prime. A **group** fixes the other digits and varies the inner one.

```text
                           inner choice modulo 11
                         1    3    4    7    8    9   10
                      ┌────┬────┬────┬────┬────┬────┬────┐
              2       │ •  │ •  │ •  │ •  │ •  │ •  │ •  │  group 0
    choice    4       │ •  │ •  │ •  │ •  │ •  │ •  │ •  │  group 1
   modulo 7   5       │ •  │ •  │ •  │ •  │ •  │ •  │ •  │  group 2
              6       │ •  │ •  │ •  │ •  │ •  │ •  │ •  │  group 3
                      └────┴────┴────┴────┴────┴────┴────┘
                  Each dot is a whole line of step 2310.
```

If the inner digit has $I$ choices, there are $G=R/I$ groups. The remaining variable digits have radices $b_1,\ldots,b_v$, their numbers of allowed choices. A sweep decodes the integer $0\le g<G$ by repeatedly taking `g % radix` and then dividing `g` by that radix with the remainder discarded. The remainder is the index into a sorted list of allowed residues. For example, zero-based index 2 in the list for 7 picks residue 5. Successive Euclidean divisions give a bijection between group numbers and digit tuples.

The engine [stores contributions](../../src/cpu/cc_gmp_v40.c#L464-L479) $r_qe_q\bmod M$. It folds fixed digits into `Dconst`, stores other choices in `Dvar` and `Dinner`, then [adds only the selected contributions](../../src/cpu/cc_gmp_v40.c#L663-L690). These field names refer to digit contributions. The sieve depth $D$ is a separate quantity. The table grows with a **sum** of choice counts even when the **product** $R$ is enormous.

## 4. Count positions without losing either endpoint

For a $b$-bit search, the full band is $[2^{b-1},2^b-1]$. A binary prefix of length $m$ and integer value $v$ leaves $b-m$ bits free. [`band_bounds`](../../src/cpu/cc_gmp_v40.c#L771-L821) gives the inclusive interval

$$
[\mathrm{lo},\mathrm{hi}]=[v2^{b-m},(v+1)2^{b-m}-1].
$$

For any such interval, write the endpoints by Euclidean division.

$$
\begin{aligned}
\mathrm{lo}&=Q_b M+r_{\rm lo},&\mathrm{hi}&=H_b M+r_{\rm hi},\\
P_0&=Q_b M,&n_Q&=H_b-Q_b+1.
\end{aligned}
$$

The code calls $P_0$ `P0`. It is the left edge of the first block of $M$ integers that touches the interval. Each integer in the interval has unique coordinates

$$
\boxed{p=P_0+a+QM},\qquad 0\le a<M,\quad 0\le Q<n_Q.
$$

Here $a$ tells us **which line**, and $Q$ tells us **how far along it**. Only the first and last blocks can contain positions beyond the endpoints. Write $\mathbf{1}[C]$ for 1 when condition $C$ holds and 0 otherwise. The valid positions on line $a$ obey

$$
\mathbf{1}[a<r_{\rm lo}]\ \le Q <
n_Q-\mathbf{1}[a>r_{\rm hi}].
$$

The right bound is exclusive. Equality $a=r_{\rm hi}$ keeps the last position. When $n_Q=1$, both tests apply to the same block.

Return to $P=5$ and $[80,204]$. We have $Q_b=2$, $P_0=60$, $H_b=6$, $n_Q=5$, $r_{\rm lo}=20$ and $r_{\rm hi}=24$. Since $a=29$, the admissible positions are $0\le Q<4$.

```text
       Q          0           1           2           3           4
   block       60–89       90–119     120–149     150–179     180–209
   a = 29         89 ─────► 119 ─────► 149 ─────► 179          209
                  └───────── inside [80,204] ───────┘           out
```

A segment has nominal length $B$ (`segq`), a multiple of 64. Segment $s$ intersects the line's valid interval with $[sB,(s+1)B)$. Empty intersections contribute zero positions. Each **work unit** consists of a group and a segment. A [sweep](../../src/cpu/cc_gmp_v40.c#L1424-L1446) assigns it number $u=g\,n_{\rm seg}+s$, where $n_{\rm seg}=\lceil n_Q/B\rceil$. Quotient and remainder recover $g$ and $s$ uniquely.

Compare [range setup](../../src/cpu/cc_gmp_v40.c#L734-L766), [CPU clipping](../../src/cpu/cc_gmp_v40.c#L1393-L1409) and [CUDA clipping](../../src/cuda/cc_cuda_v40.cu#L2385-L2414). They use the same half-open interval.

## 5. Turn divisibility into a bit mask

Take a sieve prime $P<q\le S$. Its absence from the product $M$ guarantees that $M$ has a modular inverse modulo $q$. On a line,

$$
p=(Q_b+Q)M+a.
$$

Multiplying by $M^{-1}$ converts a stride of $M$ integers to a stride of **one position**. Let $G_q$ be the set of transformed forbidden residues $fM^{-1}\bmod q$ for $f\in F_q$. For local index $x$ in segment $s$, put $Q=sB+x$. Then

$$
\begin{aligned}
o_q&=(Q_b+sB+aM^{-1})\bmod q,\\
p\bmod q\in F_q &\iff (o_q+x)\bmod q\in G_q.
\end{aligned}
$$

For each prime we need one periodic pattern, shared by every line. Only the starting offset $o_q$ changes. Take the first segment of the example, with $Q_b=2$, $a=29$, $M=30$. All entries in each row are reduced modulo the prime in that row.

| $q$ | $M^{-1}$ | $G_q$ | $o_q$ | Values of $o_q+x$ for $x=0,1,2,3$ | Positions to clear |
|---:|---:|---|---:|---|---|
| 7 | 4 | 0, 4, 5 | 6 | 6, **0**, 1, 2 | 1 |
| 11 | 7 | 0, 2, 3, 9 | 7 | 7, 8, **9**, 10 | 2 |
| 13 | 10 | 0, 1, 8, 12 | 6 | 6, 7, **8**, 9 | 2 |

For example, $30\cdot4\equiv1\pmod7$ and $o_7=(2+29\cdot4)\bmod7=6$. Advancing once gives remainder 0, eliminating $119=7\cdot17$. At 149 the start itself is prime. Its second term is $299=13\cdot23$ and its fourth is $1199=11\cdot109$. Two different sieve primes clear the same bit.

```text
   position Q         0      1      2      3       1 means keep
   candidate         89    119    149    179
                    ─────────────────────────
   q =  7             1      0      1      1
   q = 11             1      1      0      1
   q = 13             1      1      0      1
                    ─────────────────────────
   bitwise AND        1      0      0      1
                      │                    │
                      └── root 89 ◄────────┘  member 179
```

### Two details worth checking in a port

**Reduction of a CRT sum.** Suppose the chosen table contributions sum to $A$ before reduction, and the engine subtracts $M$ a total of $w$ times to obtain $a=A-wM$. Then

$$
aM^{-1}\equiv AM^{-1}-w\pmod q.
$$

Each wrap subtracts one from the offset. In the example the raw basis sum was 59. Using $59\cdot4$ instead of $29\cdot4$ would move the pattern by one position modulo 7. [`group_offsets`](../../src/cpu/cc_gmp_v40.c#L1298-L1331) counts only the wraps incurred when adding the already reduced table entries. The last inner digit may cause one more wrap, so the [CPU prepares two bases](../../src/cpu/cc_gmp_v40.c#L1376-L1406) and [CUDA chooses between the two](../../src/cuda/cc_cuda_v40.cu#L2420-L2439).

**Packing bits into words.** For a word of $W$ bits, pattern word $k$ represents residues $Wk,\ldots,Wk+W-1$ modulo $q$. To start at offset $o_q$, choose $k_0=o_q W^{-1}\bmod q$. Word $j$ uses pattern word $(k_0+j)\bmod q$, since its bit $b$ then tests $o_q+Wj+b$ modulo $q$. The inverse exists because $q$ is odd and $W$ is a power of two. This rule works for both the [64-bit CPU patterns](../../src/cpu/cc_gmp_v40.c#L621-L659) and [32-bit CUDA patterns](../../src/cuda/cc_cuda_v40.cu#L2752-L2784). Both represent the same forbidden positions.

## 6. What survives, and what gets reported?

A survivor has no prime divisor through $S$ in its first $D$ terms. A product of two primes larger than $S$ has no small divisor either. v40 uses progressively more expensive tests on the survivors.

1. **CUDA prefilter.** For odd $n>2$, test $2^{n-1}\equiv1\pmod n$. Fermat's little theorem guarantees this for primes. For a quick proof, multiplication by 2 permutes the nonzero residues modulo a prime. Multiplying all the residues before and after the permutation and cancelling their product gives the identity. The converse fails even at $341=11\cdot31$, since $2^{10}\equiv1\pmod{341}$. This demonstrates the limitation of the test in isolation. The sieve would already have rejected 341. The GPU [walks both ways](../../src/cuda/cc_cuda_v40.cu#L2470-L2527) to see whether enough terms can reach the logging threshold.
2. **Strong base-2 test.** Both engines use this on the host. Write $n-1=2^e d$ with $d$ odd. Accept if $2^d\equiv1$ or if $2^{2^j d}\equiv-1$ for some $0\le j<e$, all modulo $n$. For $n$ prime, repeated squaring must reach 1 by step $e$. If it starts elsewhere, the value just before the first 1 must be $-1$, because a prime dividing $(x-1)(x+1)$ must divide one of its factors. Conversely every strong pass implies a Fermat pass by further squaring. This explains why the GPU can use the cheaper test first.
3. **Host confirmation.** For a sufficiently long provisional chain, [`analyze_candidate`](../../src/cpu/cc_gmp_v40.c#L1168-L1197) checks $p$ again and repeats the forward and backward walks with [`mpz_probab_prime_p(n, 25)`](../../src/cpu/cc_gmp_v40.c#L365-L370). The [CUDA host](../../src/cuda/cc_cuda_v40.cu#L3007-L3023) also reconstructs $p$ and runs the strong test before this analysis. A reported large chain is a probable-prime result. A proof of primality for every term is a separate task.

### Precisely what a sweep covers

**Claim.** With correct arithmetic, a completed `--sequential` search processes every in-range root of a chain of length at least $D$ as a sieve survivor. Assuming correct primality decisions and chains within the implementation's walk limits, each such root gives exactly one record if its chain has at least $\max(D,L)$ terms.

**Proof.** Take a qualifying root $r$. Its first $D$ terms are primes larger than $S$. No $F_q$ can contain $r\bmod q$ for $q\le S$. Its lattice digits therefore exist and determine one line. Euclidean division and clipping put $r$ in exactly one position of exactly one work unit. The sieve preserves its bit, and the prime tests pass. The root has zero backward steps, so the non-root suppression rule cannot apply. If a later member of this chain is also processed, its backward walk reaches $r$. Since $r$ lies in range and the full length reaches $D$, [the sweep suppresses that second report](../../src/cpu/cc_gmp_v40.c#L1191-L1196). This argument does not depend on which worker finishes first.

The first assertion is an exact property of the sieve. The second uses assumptions about the later tests, [the 64-step limits](../../src/cpu/cc_gmp_v40.c#L398-L421), and successful completion including output. A `--sieve-only` run stops before testing survivors.

A few consequences matter when comparing files.

- A member may lead back to a root **below** the interval. Searching only $[150,204]$ in the example still reaches 89 from 179. Two disjoint windows can therefore report the same root. For a census, keep roots in their assigned interval.
- When $L<D$, shorter chains may appear opportunistically. A composite following the chain might survive the sieve or might have a small divisor. There is no completeness or uniqueness guarantee for those shorter chains.
- The [hunt loop](../../src/cpu/cc_gmp_v40.c#L1463-L1486) samples units with replacement. It may miss a unit or process it many times. A hunt can also report different members of the same chain.

## 7. Exact counts, density and cost

Let $N=\mathrm{hi}-\mathrm{lo}+1$. Over a full period $M$ the lattice keeps exactly $R$ positions. Over a full period of the product of **all** primes through $S$ the sieve keeps the fraction

$$
\delta_S=\prod_{q\le S}\left(1-\frac{\nu_q}{q}\right).
$$

This is CRT counting. Taking all residue tuples once gives an exact product across distinct primes. For a fixed prime the terms can be heavily dependent, as the repetition modulo 7 showed. The density of sieve survivors says nothing by itself about the probability that a survivor starts a prime chain.

Among lattice positions the full-period surviving fraction is $\delta_S/\delta_P$, where $\delta_P=R/M$. In our example it equals

$$
\frac47\cdot\frac7{11}\cdot\frac9{13}=\frac{36}{143}.
$$

The four actual positions in our interval yielded two survivors. The difference is expected in a short slice of a periodic pattern. For a finite interval, each lattice line contributes either $\lfloor N/M\rfloor$ or $\lceil N/M\rceil$ positions. Consequently the lattice count $X$ differs from $NR/M$ by less than $R$. The [rate display](../../src/cpu/cc_gmp_v40.c#L1887-L1891) scales positions per second by $M/R$ to estimate equivalent integers per second.

### A real window, with an exact answer

Use the [documented CC18a sweep](../../src/cuda/README_v40.md#measured) with 88 bits, prefix `0b1011000101001001000101`, first kind and $D=18$. The 22 fixed bits leave $N=2^{66}$ integers. With the default minimum line length, the [lattice chooser](../../src/cpu/cc_gmp_v40.c#L823-L864) picks $P=41$. Here are two possible choices of lattice for the same interval.

| Quantity | $P=31$ | $P=41$ |
|---|---:|---:|
| $M$ | 200,560,490,130 | 304,250,263,527,210 |
| $R$ | 123,552 | 53,992,224 |
| $I$ | 26 | 26 |
| $G$ | 4,752 | 2,076,624 |
| $n_Q$ | 367,903,850 | 242,522 |
| Exact clipped positions $X$ | 45,455,256,363,144 | 13,094,230,080,242 |

Why do **more lines** cost fewer positions? Adding primes 37 and 41 multiplies the number of lines by $19\cdot23$ and the step by $37\cdot41$. The density therefore drops by a factor of $(37\cdot41)/(19\cdot23)\approx3.47$. The remaining primes through $S$ would have enforced these two restrictions later anyway. For fixed $S$ and $D$, moving the split changes the work and preserves the final sieve survivors.

At $P=41$, the digit for 31 has the most choices. The first power of 2 congruent to 1 modulo 31 is $2^5$, so $31-5=26$ residues remain. The default maximum segment size is $64\cdot2048$ positions. Balancing two segments and rounding up to a multiple of 64 gives $B=121280$. The published root `0xb149165114f43bf4f72249` has $a=48\,601\,248\,700\,289$ and $Q=140464$. It belongs to the second segment, at local index $19184$.

### Reproduce the position count with Python 3.8 or newer

The two partial blocks are the only complication. Let $C(t)$ count the line residues $a<t$. Summing the endpoint corrections from section 4 gives

$$
X=(n_Q-1)R+C(r_{\rm hi}+1)-C(r_{\rm lo}).
$$

We could enumerate all 53,992,224 residues. Instead, split the CRT rows into two sets and form two short lists of partial sums modulo $M$. For a fixed sum $x$ from the first list, the second list contributes $y$ with either $x+y<t$ or $M\le x+y<M+t$. Binary search counts both intervals. This is an independent way to check the engine's position counter without sieving a single segment.

```python
from bisect import bisect_left
from itertools import product
from math import prod

def count_positions(P):
    primes = [q for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
              if q <= P]
    M = prod(primes)
    rows = []
    for q in primes:
        m = M // q
        e = m * pow(m, -1, q)
        # Test the original terms directly, including q = 2.
        rows.append([r * e % M for r in range(q)
                     if all((2**i * (r + 1) - 1) % q for i in range(18))])

    halves = [[], []]
    for row in sorted(rows, key=len, reverse=True):
        smaller = min(halves, key=lambda h: prod(map(len, h)))
        smaller.append(row)
    X, Y = [sorted(sum(d) % M for d in product(*h)) for h in halves]

    def C(t):
        return sum(bisect_left(Y, t - x)
                   + bisect_left(Y, M + t - x) - bisect_left(Y, M - x)
                   for x in X)

    lo = 0b1011000101001001000101 << 66
    hi = lo + 2**66 - 1
    qb, rem = divmod(lo, M)
    hb, hrem = divmod(hi, M)
    return (hb - qb) * len(X) * len(Y) + C(hrem + 1) - C(rem)

assert count_positions(31) == 45_455_256_363_144
assert count_positions(41) == 13_094_230_080_242
```

### What determines the cost?

Let $K$ count the primes $q$ with $P<q\le S$ and let $W$ be the word size in bits. Stamped primes apply a periodic mask to a whole segment. Listed primes operate on the words still carrying live bits.

- **Table space.** The scaled CRT tables hold on the order of $K(1+I+\sum_{j=1}^v b_j)$ entries. A stamped prime uses a period of $q$ words. [CUDA](../../src/cuda/cc_cuda_v40.cu#L2765-L2774) stores 128 extra words per stamped prime so a chunk can read across the end of the period. A listed prime needs about $\lceil q/W\rceil$ words plus padding. The [CPU](../../src/cpu/cc_gmp_v40.c#L959-L969) reserves `--seg-words` words and the same number of indices per worker, plus four arrays of $K$ offsets.
- **Sieve work.** For a full segment on one line each stamped prime touches $\lceil B/W\rceil$ words. For the listed primes the CPU touches $\sum_q z_q$ words, where $z_q$ counts nonzero words just before that prime. This sum is at most $K\lceil B/W\rceil$ and often far smaller. CUDA groups several listed primes between compactions. Setup of offsets also costs work per prime, shared in part across the inner digit.
- **Testing survivors.** Binary exponentiation for a base-2 test of a $b$-bit candidate takes $O(b)$ modular squarings and multiplications. The cost of each operation grows with the number of limbs. Further tests depend on how long the walks continue. A rate in positions per second alone cannot predict this cost across bit sizes.

Increasing $P$ usually shortens lines and increases the relative cost of setup. In the real window `N / 41#` is about $2^{17.89}$, while `N / 43#` is about $2^{12.46}$. The default `--min-line-bits 14` favors the first. The chooser also checks range and unit-count limits, and falls back to the smallest valid lattice when no valid choice reaches the preferred length.

### Sampling and unique coverage

For a single range with $U=G\,n_{\rm seg}$ units, model the hunt as independent uniform draws. The probability of missing a particular unit in $m$ draws is $(1-1/U)^m$. By summing the indicators for visited units, the expected fraction visited is

$$
1-(1-1/U)^m\ \approx\ 1-e^{-m/U}\quad\text{for large }U\text{ with }m/U\text{ fixed}.
$$

After $U$ draws this is about 63.2%. This is a model of *units* visited. Real hunts use a pseudorandom generator, units have different clipped lengths, and [multiple bands receive weights](../../src/cpu/cc_gmp_v40.c#L2067-L2082). A sweep enumerates all $U$ units once. To partition a band, choose a prefix length and enumerate all prefixes of that length beginning with a binary 1. Each integer in the band belongs to exactly one window. The windows can run in any order.

## 8. Exercises with answers

1. **Change the sign.** At depth 4 and $P=5$, which line remains for the second kind? What are the forbidden residues modulo 7? Test $p=1531$ by hand.
2. **Check a boundary.** With $M=30$, $a=29$ and interval $[90,179]$, what values of $Q$ remain? What changes if the upper endpoint becomes 178?
3. **Move a prime.** Keep $D=4$ and $S=13$ but move 7 into the lattice. List all lines modulo 210. Which starts still need the remaining sieve in $[80,204]$?
4. **Read a hunt rate.** Under the independent uniform model, how many draws give 95% expected unit coverage for large $U$? Does that guarantee a particular root?

**Answers**

1. Negate the first-kind residues. The line is $-29\equiv1\pmod{30}$. The forbidden residues modulo 7 are $0,4,6$. Here $1531\bmod30=1$ and $1531\bmod7=5$. The predecessor 766 is composite. The five primes $1531,3061,6121,12241,24481$ are followed by $48961=11\cdot4451$.
2. $P_0=90$, $n_Q=3$ and $r_{\rm hi}=29$. All of $Q=0,1,2$ remain, giving 119, 149, 179. At 178 the high remainder drops to 28 and removes only $Q=2$.
3. Evaluate $29+30j$ for $0\le j<7$. Modulo 7 this is $1+2j$. Reject $j=0,1,3$ and retain the lines $89,149,179,209$. Clipping leaves 89, 149 and 179. The primes 11 and 13 remove 149, exactly as before.
4. Solve $e^{-m/U}=0.05$ to get $m\approx U\ln20\approx3U$. The root's own unit still has about a 5% chance of being missed. A member can sometimes reveal the root from another unit.

The [CPU](cpu.md) and [CUDA](cuda.md) chapters trace a real 21-bit sweep. Both start on the same line $a=29$ modulo 30 and follow $Q=2469$ to the root 1,122,659.
