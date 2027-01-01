# Cunningham chain search

**Zenodo** · v1.1.0 · [DOI 10.5281/zenodo.25879227](https://doi.org/10.5281/zenodo.25879227) · [All versions](https://doi.org/10.5281/zenodo.25173019)

[CPU v40](src/cpu/cc_gmp_v40.c) · [CUDA v40](src/cuda/cc_cuda_v40.cu) · [Inside v40 (PDF)](https://nmicic.github.io/cunningham-chain-search/docs/v40/Inside-v40.pdf) · [December explorer](https://nmicic.github.io/cunningham-chain-search/visualizations/december-2026/) · [Full data](https://github.com/nmicic/cunningham-chain-data) · [Cite](citation.md)

I used the original CUDA search in this repository to find two first-kind CC18s in March 2026. In December I used **the CPU and CUDA versions of v40** to search both kinds. The December campaign recorded **33,292,915 maximal chains** of length 10 or more, including 1,939 of length 16 or more, three CC19s and three CC20s.

Given a prime `p`, the first kind continues with `2p + 1` and the second with `2p − 1`. The length includes `p`. A maximal chain stops in both directions. An exact CC16 has 16 prime terms. CC16+ includes longer chains.

## What changed in v40

In the RTX 5090 benchmark, CUDA v40 completed the 88-bit CC18 sweep **100.2× faster** than the corrected v15. Both found the 16 March chain. The comparison covers all 2<sup>66</sup> integers in one first-kind window at depth 18, including startup.

| Engine | Hardware | Wall time |
|---|---|---:|
| CUDA v15, December fixes | RTX 5090 | 500.98 s |
| CPU v40 | Ryzen 9 7950X, 30 threads | 86.30 s |
| CUDA v40 | RTX 5090 | 5.00 s |

v40 combines more small-prime constraints before the sieve. That reduced the candidate count by a factor of 3.47 in this window. The remaining positions passed through the full program at 28.86 times the previous rate. The ratio depends on depth, interval and hardware. [Five measured windows](src/cuda/README_v40.md#measured) · [Counter derivation and reproduction](docs/v40/performance.md)

## December 2026 results

The table gives the **largest starting prime at each exact length** in the campaign. Later starts inside longer chains are excluded.

| Length | First kind · largest start | Second kind · largest start |
|---|---:|---:|
| CC20 | `1199494373571461702091464249` | `890744580686837011279003861` |
| CC19 | `274924283576963923653537929` | `526209635892139185457764151` |
| CC18 | `1170894232307401338879576719` | `2407871392117167756225749161` |
| CC17 | `147600082423396460626209886078919` | `940026086042476512360699157741` |
| CC16 | `79859175116233173916645739743679` | `313357574397904252427232646254209581` |

The December starts exceeded the previous listed maximum in each of these ten categories. In all, 43 chains exceeded their category's earlier value. The [comparison table](visualizations/december-2026/CC-2026-12-records.csv) includes those values and the separate maxima if suffixes count. Comparisons use the [Cunningham tables](https://www.pzktupel.de/CC/cc.php) as recorded for the campaign.

Verify the ten chains and both ends of each with Python 3 and PARI/GP from this checkout.

```sh
python3 tools/verify_december_chains.py visualizations/december-2026/CC-2026-12-records.csv
```

### CC10+ statistics

| Exact length | First kind | Second kind | Both | At least this length |
|---|---:|---:|---:|---:|
| CC10 | 13,987,476 | 12,855,489 | 26,842,965 | 33,292,915 |
| CC11 | 2,713,231 | 2,499,863 | 5,213,094 | 6,449,950 |
| CC12 | 516,683 | 481,673 | 998,356 | 1,236,856 |
| CC13 | 99,986 | 93,256 | 193,242 | 238,500 |
| CC14 | 18,768 | 17,775 | 36,543 | 45,258 |
| CC15 | 3,550 | 3,226 | 6,776 | 8,715 |
| CC16 | 723 | 875 | 1,598 | 1,939 |
| CC17 | 119 | 151 | 270 | 341 |
| CC18 | 34 | 31 | 65 | 71 |
| CC19 | 2 | 1 | 3 | 6 |
| CC20 | 2 | 1 | 3 | 3 |
| **All** | **17,340,574** | **15,952,341** | **33,292,915** | |

The campaign closed at 11:00 UTC on 30 December. It counted each pair of kind and maximal starting prime once. Some CC10–15 dates are estimates for runs crossing midnight. The starting primes span 54–148 bits. Of these, 22,490,326 (67.55%) have 87–90 bits. Depth, logging threshold and search time varied by interval, so these counts cannot estimate chain densities.

CC10–11 passed Baillie–PSW probable-prime checks. PARI/GP proved the terms of CC12–20 prime. The archive records checks on both ends. The separate [data repository](https://github.com/nmicic/cunningham-chain-data) contains the full December files and the original March snapshot. The March snapshot includes some starts inside longer chains.

[Explore by kind and length](https://nmicic.github.io/cunningham-chain-search/visualizations/december-2026/) · [Eight figures and methods](docs/v40/statistics.md) · [Aggregate CSV](docs/v40/cc10-statistics.csv)

## Build and test v40

Both engines use GMP and POSIX threads. The commands below run from the repository root on Linux. For CUDA, set the architecture to match the GPU. The example uses an RTX 5090.

```sh
cc -O3 -march=native src/cpu/cc_gmp_v40.c -o cc_gmp_v40 -lgmp -lpthread -lm
./cc_gmp_v40 --test
```

```sh
nvcc -O3 -arch=sm_120 -std=c++17 -Xcompiler -O3,-march=native \
  src/cuda/cc_cuda_v40.cu -o cc_cuda_v40 -lgmp -lpthread
./cc_cuda_v40 --test
```

To reproduce the v40 window above, use a fresh output file. Substitute `./cc_gmp_v40` and `--threads 30` for the CPU run.

```sh
./cc_cuda_v40 --kind 1 --bits 88 --prefix 0b1011000101001001000101 \
  --target 18 --depth 18 --log 18 --threads 8 --sequential -o cc18.txt
```

The expected record is `CC18a 0xb149165114f43bf4f72249`. A sweep visits every eligible position. A timed hunt samples units and can revisit them. The host checks reported terms with probable-prime tests. Use a separate proof for publication.

| Task | Reference |
|---|---|
| CPU options, sweeps and recovery | [CPU manual](src/cpu/README_v40.md) |
| CUDA kernels, device limits and tuning | [CUDA manual](src/cuda/README_v40.md) |
| Compare complete sweeps with brute force | [Test suite](src/cpu/tests/v40/run_tests.sh) · [Reference](src/cpu/tests/v40/cc_ref.c) |
| Follow a candidate through both engines | [Guide](docs/v40/README.md) · [Offline lessons](visualizations/v40/README.md) |
| Check the source files against the book | [SHA-256](docs/v40/SHA256SUMS) · [Source index](https://nmicic.github.io/cunningham-chain-search/docs/v40/Inside-v40.pdf#page=82) |

Run `bash src/cpu/tests/v40/run_tests.sh` for CPU or `ENGINE=cuda bash src/cpu/tests/v40/run_tests.sh` for CUDA. For new sweeps use v40. The historical CPU v33 and v34 programs can miss a start at the upper end of a narrow prefix.

## March 2026 discoveries

The original campaign used the [v13 generation](src/cuda/README.md#earlier-engines). The two first-kind chains below have 18 prime terms and composite boundaries.

| Discovery | Starting prime | Hexadecimal |
|---|---:|---|
| 14 March 2026 | `106103983461039119546815109` | `0x57C4647809417BF1819285` |
| 16 March 2026 | `214325014495971624590189129` | `0xB149165114F43BF4F72249` |

Before the December campaign, on 14 December 2026, the [record table](https://www.pzktupel.de/CC/cc.php) listed the 16 March root as the **largest starting prime for a first-kind CC18**. The [CC18 history](https://www.pzktupel.de/CC/HCC18.php) credits both March discoveries to Nenad Mićić and an earlier first-kind CC18 to John Armitage in 2021. Longer chains exist.

[Explore the visualizations](https://nmicic.github.io/cunningham-chain-search/visualizations/) · [Get the 19 March snapshot](https://github.com/nmicic/cunningham-chain-data/releases/tag/v2026-03-19-snapshot) · [Cite the software and data](citation.md)

## Verify both CC18s

To prove the two March chains offline, use Python 3.8+ and PARI/GP (`gp` on the path).

```sh
python3 tools/verify_cc18.py --roots-only
```

To also check their membership in the original March snapshot, supply its gzip instead. If needed, download it from the historical release.

```sh
file=cc10plus_roots_snapshot_2026-03-19.csv.gz
mkdir -p .release_assets
curl -fL -o ".release_assets/$file" "https://github.com/nmicic/cunningham-chain-data/releases/download/v2026-03-19-snapshot/$file"
python3 tools/verify_cc18.py ".release_assets/$file"
```

If you already have the data archive, pass the path to its `data/cc10plus_roots_snapshot_2026-03-19.csv.gz` instead. Keep the original compressed bytes.

[The verifier](tools/verify_cc18.py) checks the gzip's SHA-256, reads both CC18 rows and runs PARI/GP `isprime` on each term. It also checks that `(p − 1) / 2` before the starting prime and `2q + 1` after the last prime `q` are composite. A successful run ends with `Verified both CC18s. 36 primes and 4 composite boundaries.`

The command exits with status 0 only if both chains pass. The proof covers these two CC18s. The [March dataset checks](https://github.com/nmicic/cunningham-chain-data/blob/v2026-03-19-archive.1/SNAPSHOTS.md) also cover the CSV structure and all 1,551,489 lengths using GMP probable-prime tests. The older [GP batch checker](tools/validate_chains.gp) uses `ispseudoprime` for probable-prime testing.

## Campaign history

The [11 March software baseline](https://github.com/nmicic/cunningham-chain-search/blob/0a24e8b60b82cba7806e91d7423144b867db44a6/README.md) predates both CC18s. The [local data](data/) and [analysis](analysis/) refer to the [12 March snapshot](https://github.com/nmicic/cunningham-chain-data/releases/tag/v2026-03-12-snapshot). Its [manifest](data/dataset_manifest.json) counts 929,574 CC10+ rows including 44 labeled CC16 and one labeled CC17. This historical snapshot mixes first-kind and second-kind chains and includes a duplicate. The 19 March aggregate covers first-kind roots only.

The public histories list my [CC16 on 3 March](https://www.pzktupel.de/CC/HCC16.php) and [CC17 on 5 March](https://www.pzktupel.de/CC/HCC17.php). Both tables now list larger starting primes. The longest chains found in March had 18 terms.

In December 2026 a second-kind CC16 search with a different method found `367957782368873752771`, a chain my earlier GPU runs had missed: the earlier GPU engines kept only the first 64 CRT base classes, so runs below target 18 skipped some residue classes. [The fixes](src/cuda/README.md#fixes-of-december-2026-v13-v13b-v15-v15b) remove that limit; [v15 runs about 4–6% slower with them at sieve depth 18 to 20](src/cuda/README.md#speed-after-the-fixes).

## Repository map

| What | Where |
|------|-------|
| GPU filter engine (CUDA) | [`src/cuda/`](src/cuda/) |
| CPU search engine (GMP) | [`src/cpu/`](src/cpu/) |
| PARI/GP library and MCP server | [`gp/`](gp/) |
| Interactive visualizations | [`visualizations/`](visualizations/) |
| Analysis notes | [`analysis/notes/`](analysis/notes/) |
| Analysis scripts | [`analysis/scripts/`](analysis/scripts/) |
| Campaign dataset | [cunningham-chain-data](https://github.com/nmicic/cunningham-chain-data) (separate repo) |
| March baseline analyses | [`data/`](data/) |
| Failed experiments (17 approaches) | [`experiments/failed/`](experiments/failed/) |
| Repo map | [`docs/REPO_MAP.md`](docs/REPO_MAP.md) |
| Search pipeline overview | [`docs/SEARCH_PIPELINE.md`](docs/SEARCH_PIPELINE.md) |

## Historical search pipeline

1. **Generate candidates.** For each small prime, find which remainders would make a chain term divisible by that prime. Combine the allowed remainders with the Chinese remainder theorem (CRT) and a wheel sieve.
2. **Filter on the GPU.** The [v13 CUDA baseline](src/cuda/cc18_filter_cuda_CpC_v13.cu) tests candidates against more small primes in three stages. [v13b](src/cuda/cc18_filter_cuda_CpC_v13b.cu) covers the second kind (`2p − 1`). [v15](src/cuda/cc18_filter_cuda_CpC_v15.cu) explores faster filtering, and [v15b](src/cuda/cc18_filter_cuda_CpC_v15b.cu) is its second-kind version. Runs below target 18 with builds before December 2026 skipped some residue classes; see [the fixes](src/cuda/README.md#fixes-of-december-2026-v13-v13b-v15-v15b).
3. **Check survivors on the CPU.** The CPU uses GMP probable-prime tests and follows chains backward to their starting primes and forward to measure their lengths. The [standalone CPU engines](src/cpu/) include the v33 baseline and an experimental v34 based on John Armitage’s bit-vector filter.

The [experimental v16 engine](src/cuda/experimental/) samples across thousands of small-prime factor patterns observed in the March dataset. The [design notes](src/cuda/experimental/DESIGN.md) explain how this changes the search for CC20 and CC21.

> **Concurrent searches.** Partition the search space to avoid duplicate work. For v16 runs with overlapping pools, `--q-order random` reduces the risk of repeating the same search. Run deterministic modes one campaign at a time or with disjoint pools. See the [configuration guide](src/cuda/experimental/CONFIGURATION.md#running-multiple-campaigns-concurrently).

I later reused the CRT calculation in [integer-only language model inference](https://doi.org/10.5281/zenodo.25172497). In the prime search it combines allowed remainders into possible starting values. In TinyLlama it reconstructs an exact integer dot product from small modular products.

See [`docs/SEARCH_PIPELINE.md`](docs/SEARCH_PIPELINE.md) for details.

## Interactive Visualizations

The [December explorer](https://nmicic.github.io/cunningham-chain-search/visualizations/december-2026/) and [v40 lessons](https://nmicic.github.io/cunningham-chain-search/visualizations/v40/) also run offline. See the [local instructions](visualizations/README.md).

- [Cunningham Chain Mesh](https://nmicic.github.io/cunningham-chain-search/visualizations/chain-mesh/) — 2-adic square-perimeter map with CC1/CC2 edges
- [2-Adic Tree Explorer](https://nmicic.github.io/cunningham-chain-search/visualizations/2adic-tree/) — inspectable tree with local chain structure
- [3D Fold](https://nmicic.github.io/cunningham-chain-search/visualizations/3d-fold/) — shell structure across levels
- [p+1 Analysis](https://nmicic.github.io/cunningham-chain-search/visualizations/p1-analysis/) — factor coloring and mod-p views
- [Chain Analyzer](https://nmicic.github.io/cunningham-chain-search/visualizations/chain-analyzer/) — single-chain analysis and breaker autopsy
- [Campaign Dashboard](https://nmicic.github.io/cunningham-chain-search/visualizations/campaign-dashboard/) — campaign tracking
- [Immunization Dashboard](https://nmicic.github.io/cunningham-chain-search/visualizations/immunization-dashboard/) — residue immunity analysis

## PARI/GP Library

```bash
gp -q
\r gp/cc_lib_v10.gp
```

Self-tests (37) run automatically on load.

See [`gp/HOWTO_cc_lib_v10.md`](gp/HOWTO_cc_lib_v10.md) for usage.

## External Links

- [Cunningham chain tables (pzktupel.de)](https://www.pzktupel.de/CC/cc.php)
- [CC16 history](https://www.pzktupel.de/CC/HCC16.php)
- [CC17 history](https://www.pzktupel.de/CC/HCC17.php)
- [CC18 history](https://www.pzktupel.de/CC/HCC18.php)
- [CC19 history](https://www.pzktupel.de/CC/HCC19.php)
- [CC20 history](https://www.pzktupel.de/CC/HCC20.php)

## Author

Nenad Mićić, Belgium · [ORCID](https://orcid.org/0009-0005-6816-8621) · [LinkedIn](https://be.linkedin.com/in/nenadmicic) · [Citation metadata](CITATION.cff)

## License

Copyright (c) 2026 Nenad Mićić · [Apache-2.0](LICENSE)
