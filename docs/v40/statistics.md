# CC10+ statistics

[Inside v40](README.md) · [December explorer](https://nmicic.github.io/cunningham-chain-search/visualizations/december-2026/) · [Data behind the figures (CSV)](cc10-statistics.csv) · [Counting rules and sources](#counting-rules-and-sources)

The first seven figures describe the December 2026 campaign. The final figure treats the first-kind snapshot of 19 March separately. Each figure links the observed counts to a decision in the search. The lattice comparison fixes the largest lattice prime at 19 for illustration.

## How many chains reached each length?

The December search recorded **33,292,915** distinct maximal chains of length 10 or more. A maximal chain has no prime predecessor or successor. A run of 20 primes counts once, even though its last 10 primes also form a chain.

![December counts by kind and exact length. There are 1,598 exact CC16s and 1,939 chains of length at least 16.](../../visualizations/v40/print/statistics/counts.svg)

**Verification differs by length.** The campaign used Baillie–PSW probable-prime checks for 32,056,059 CC10 and CC11 records. PARI/GP proved the terms prime for the 1,236,856 chains of length 12 through 20. Both groups had their ends checked.

**Read the CC16 row.** The two kinds contribute 723 + 875 = 1,598 chains of exactly 16 primes. Another 341 continue past term 16. The CC16+ total is 1,939. The plot compares the two kinds at each exact length.

## Where the chains start

The starting primes span 54 to 148 bits. Widths of 87 to 90 bits account for **22,490,326 starts (67.55%)**. The first kind peaks at 88 bits and the second at 90. The two kinds were searched over different intervals.

![Percentages by starting bit length for each kind and length. The 87, 88, 89 and 90 bit columns account for just over two thirds of all starts.](../../visualizations/v40/print/statistics/widths.svg)

**Read across a row.** Each row uses its own exact count as the denominator. The letters a and b identify the first and second kinds. Percentages are rounded independently. A dash means no observations. The last column gives the actual extremes in bits.

**Which term sets the width?** Doubling an odd b-bit prime and adding or subtracting one gives a (b + 1)-bit term. An 88-bit start reaches 105 bits at term 18. The archive assigns the entire chain to the width of its maximal start, even if a later term led to the discovery.

## When the search found them

On 29 December the search recorded **15,161,549** distinct maximal chains, 45.54% of the entire December file. The first CC16+ entry is dated 25 December. The shorter chains extend the timeline back to 22 December.

![Starts by earliest recorded date, split by kind and grouped into CC10–11, CC12–15 and CC16–20. Counts peak on 29 December.](../../visualizations/v40/print/statistics/days.svg)

**Which day counts?** Each kind and start keeps its earliest UTC day. For some CC10–15 runs that crossed midnight, the day was estimated from record order and output rate. The archive excludes tests, training runs, earlier credits and first-kind chains containing a March start.

**Why did the bars rise?** The records alone cannot separate time spent searching from changes in depth, logging threshold or range. Comparing engine speed requires equal work. Comparing chain densities also requires the number of eligible starts tested in each range.

## Counting factors of two

For a start p, take **C = p + 1** for the first kind and **C = p − 1** for the second. Write C as an odd number times a power of two. Its exponent, v₂(C), counts trailing zeros in binary. The December mean is **1.953**.

![Distribution of the number of factors of two in C. Exactly one factor occurs in 17,428,359 starts, or 52.35 percent.](../../visualizations/v40/print/statistics/twos.svg)

**Follow one chain.** The shifted value doubles at every step. Its odd part stays fixed and the exponent rises by one. For the example starting at 89, the first two shifted values are 90 = 45 × 2 and 180 = 45 × 4. Their exponents are 1 and 2.

**Check the predecessor.** When v₂(C) = 1, the predecessor is even for either kind (C/2 − 1 or C/2 + 1). It exceeds 2 here, so it is composite. This settles the left boundary for 17,428,359 starts. An odd predecessor still needs a primality check.

## Which small primes cannot divide a term?

If q divides C, every term is congruent to either −1 or +1 modulo q. The chain is then **immune** to q. All December starts have C divisible by 3, 5 and 11. The table shows ten more primes, with the size of each group at right.

![Percentages for which the shifted start C is divisible by each prime. Every CC12+ has the factor 13 and every CC18+ has the factor 19.](../../visualizations/v40/print/statistics/immunity.svg)

**Why do entire columns turn dark?** Powers of two visit all nonzero residues in 12 steps modulo 13 and in 18 steps modulo 19. All starts exceed 43, so those lengths force the corresponding factor in C. The 39,926 exceptions for 13 all occur at CC10 or CC11.

**Why does 7 behave differently?** Powers of two modulo 7 repeat after 1, 2, 4. For a first-kind chain with C congruent to 3, the shifted residues cycle through 3, 6, 5. Subtracting one never gives zero. A sieve that required 7 to divide C would discard this whole allowed class.

## When a deeper filter loses shorter chains

For **1,254,785** December starts, 19 does not divide C. Continue the recurrence on paper, even beyond the first composite. Every such sequence reaches a multiple of 19 by term 18. In each case that multiple lies beyond the recorded primes.

![Triangular table of exact chain lengths and first multiples of 19. For CC16 there are 19 at term 17 and 40 at term 18. For CC17 there are five at term 18.](../../visualizations/v40/print/statistics/mod19.svg)

**Read the diagonal.** Orange cells count 7,564 chains whose very next term is divisible by 19. Green cells locate a multiple farther along, after the chain already ended. A later multiple says nothing about which factor stopped the chain.

**Set the depth to match the question.** A test requiring all 18 terms to avoid 19 would remove 59 exact CC16s and five exact CC17s. Those 64 belong in a CC16+ result. At depth 16, the sieve tests the first 16 terms and lets the verifier measure the full length.

## From lattice lines to recorded chains

Fix the largest lattice prime at 19. Each line contributes one position per 9,699,690 integers. At depth 10 there are 972 lines. At depth 18 there are 36. That cuts the number of positions by a **factor of 27** before sieving with larger primes.

![For a lattice through 19, 972 lines survive at depth 10 and 36 at depth 18. At depth 10 only one ninth of lines have 19 dividing C, compared with 96.16 percent of the recorded CC10s.](../../visualizations/v40/print/statistics/lattice.svg)

**Rebuild the first row.** The primes 2, 3, 5 and 11 each allow one residue. The primes 7 and 17 allow four and nine. At depth 10, the primes 13 and 19 allow three and nine. The Chinese remainder theorem gives 4 × 9 × 3 × 9 = 972 lines for either kind.

**Compare the denominators.** At depth 10, one of nine allowed residues modulo 19 has 19 dividing C. Among exact CC10s, that share is 25,813,290 out of 26,842,965 (96.16%). The archive combines searches with different settings. The reduction in lines alone cannot predict elapsed time.

## When two starts share a last prime

The **19 March 2026** snapshot lists 1,551,489 distinct first-kind starts. It includes 2,118 rows that begin inside a longer listed chain. Grouping by the last prime leaves **1,549,371 families**. The December totals exclude this snapshot.

![First-kind March starts by length and size. Among 1,549,371 families, 1,750 have two or more listed starts.](../../visualizations/v40/print/statistics/march.svg)

**Count once per endpoint.** For a first-kind start p of length L, the last prime is (p + 1) × 2<sup>L−1</sup> − 1. Moving to 2p + 1 doubles the shifted start and reduces L by one, leaving the endpoint unchanged. Each of the 1,750 families with multiple rows illustrates this identity.

**Check the difference.** The extra rows total 1,444 + 2 × 252 + 3 × 46 + 4 × 8 = 2,118. The March archive used GMP probable-prime tests for all lengths and PARI/GP proofs for the two CC18s. Its counts remain separate from December.

## Counting rules and sources

The [aggregate CSV](cc10-statistics.csv) contains 22 December rows and nine March rows. Each row represents one dataset, kind and exact length. No individual starting primes are included. The December records describe the campaign across engines and configurations. They cannot establish an unbiased distribution or complete coverage.

- **December 2026.** Nenad Mićić, *Prime search records, December 2026*, Cunningham chains and accompanying short-chain files, closed 30 December at 11:00 UTC. The [December archive](https://github.com/nmicic/cunningham-chain-data) distributes CC10–11 in twelve parts. The checksum below covers the decompressed CSV in manifest order, with only the first header retained. Counts agree with the campaign tables for each length and kind.
- **March 2026.** Nenad Mićić, [*First-kind Cunningham chain roots, CC10–CC18*](https://doi.org/10.5281/zenodo.25172957), 19 March snapshot. A listed suffix has an immediate predecessor in the snapshot. Grouping uses the last prime, independent of how many starts are listed for it.
- **Verification.** Primality status comes from each archive. The statistics pass checks the input hashes, group counts and arithmetic identities. It does not repeat the primality tests.

### Reading the CSV

- `count` counts exact lengths. `at_least_this_length` sums that row and longer lengths of the same kind within the same dataset.
- `bits` and `digits` refer to the starting prime. Endpoints of named bit ranges are inclusive. `bits_0_79` means below 80 bits and `bits_100_999` groups all widths of 100 bits or more in these files.
- `twos` measures the exponent of 2 in C. `twos_1` through `twos_24` and `twos_25plus` are counts. A median averages the two central observations for even sample sizes.
- `divisible_q` counts starts with q dividing C. The remaining starts for q = 13 and 19 are partitioned by `first_q_term_j`, where j counts from 1. Solve 2<sup>j−1</sup>C ≡ σ (mod q) with σ = +1 for kind 1 and −1 for kind 2. Because all lengths are at least ten, the first possible column is 11.
- `day_YYYY-MM-DD` refers to December UTC dates. Some CC10–15 dates were estimated for runs crossing midnight. `listed_suffixes` applies to March. Blanks indicate inapplicable fields. Counts are integers and means are rounded to eight decimal places.

### Input fingerprints

| File | SHA-256 |
|---|---|
| `CC10–11 combined CSV (uncompressed)` | `4eedfab3f0f0b792db451e8b105dc2613e2e8ef61402626a161578dcc31da7b4` |
| `CC-2026-12-cc12-cc15.csv.gz` | `5829e46913ef3d04dd2626645834bf11932c56d702d62c64a181bad08118c913` |
| `CC-2026-12.csv` | `2707d10e8403d4e2cd7163a3bfd0ae08ca8cbf50256bf8b044ffdd184b591f70` |
| `cc10plus_roots_snapshot_2026-03-19.csv.gz` | `eb52d19ed39acb1c3eb0e10e9918cd5cf2cdc518184a9d73ea3169d5d5c18a44` |
