# Cunningham chain search

[Software DOI (v1.0.0)](https://doi.org/10.5281/zenodo.25173020) · [Dataset DOI (v2026-03-19-archive.1)](https://doi.org/10.5281/zenodo.25172957)

In March 2026 I found two first-kind Cunningham chains of length 18 (CC18). Each chain starts at a prime `p`. Double the prime and add one to get the next term. All 18 terms are prime, and the chain cannot extend in either direction.

| Discovery | Starting prime | Hexadecimal |
|---|---:|---|
| 14 March 2026 | `106103983461039119546815109` | `0x57C4647809417BF1819285` |
| 16 March 2026 | `214325014495971624590189129` | `0xB149165114F43BF4F72249` |

On 14 December 2026 the [record table](https://www.pzktupel.de/CC/cc.php) listed the 16 March root as the **largest starting prime for a first-kind CC18**. The [CC18 history](https://www.pzktupel.de/CC/HCC18.php) credits both March discoveries to Nenad Mićić and an earlier first-kind CC18 to John Armitage in 2021. Longer chains exist.

[Explore the visualizations](https://nmicic.github.io/cunningham-chain-search/visualizations/) · [Get the 19 March snapshot](https://github.com/nmicic/cunningham-chain-data/releases/tag/v2026-03-19-snapshot) · [Cite the software and data](citation.md)

## Verify both CC18s

Run this from the repository root with Python 3.8+ and PARI/GP (`gp` on your path, tested with 2.17.3). No GPU or new search is needed.

```sh
file=cc10plus_roots_snapshot_2026-03-19.csv.gz
mkdir -p .release_assets
curl -fL -o ".release_assets/$file" "https://github.com/nmicic/cunningham-chain-data/releases/download/v2026-03-19-snapshot/$file"
python3 tools/verify_cc18.py ".release_assets/$file"
```

If you already have the data archive, pass the path to its `data/cc10plus_roots_snapshot_2026-03-19.csv.gz` instead. Keep the original compressed bytes.

[The verifier](tools/verify_cc18.py) checks the gzip's SHA-256, reads both CC18 rows and runs PARI/GP `isprime` on each term. It also checks that `(p − 1) / 2` before the starting prime and `2q + 1` after the last prime `q` are composite. A successful run ends with `Verified both CC18s. 36 primes and 4 composite boundaries.`

The command exits with status 0 only if both chains pass. The proof covers these two CC18s. The [dataset checks](https://github.com/nmicic/cunningham-chain-data/blob/v2026-03-19-archive.1/SNAPSHOTS.md) also cover the CSV structure and all 1,551,489 lengths using GMP probable-prime tests. The older [GP batch checker](tools/validate_chains.gp) uses `ispseudoprime` for probable-prime testing.

## Which archive to cite

- **Search software v1.0.0** covers the CPU and CUDA engines, analysis tools, visualizations and CC18 verifier. See [citation details and BibTeX](citation.md).
- **[19 March 2026 dataset](https://github.com/nmicic/cunningham-chain-data)** contains 1,551,489 distinct first-kind roots from CC10 to CC18. The archive `v2026-03-19-archive.1` preserves the [original March gzip](https://github.com/nmicic/cunningham-chain-data/releases/tag/v2026-03-19-snapshot) byte for byte. Cite the dataset for the roots and both works for an analysis that uses the software.

## Campaign history

The [11 March software baseline](https://github.com/nmicic/cunningham-chain-search/blob/0a24e8b60b82cba7806e91d7423144b867db44a6/README.md) predates both CC18s. The [local data](data/) and [analysis](analysis/) refer to the [12 March snapshot](https://github.com/nmicic/cunningham-chain-data/releases/tag/v2026-03-12-snapshot). Its [manifest](data/dataset_manifest.json) counts 929,574 CC10+ rows including 44 labeled CC16 and one labeled CC17. This historical snapshot mixes first-kind and second-kind chains and includes a duplicate. The 19 March aggregate covers first-kind roots only.

The public histories list my [CC16 on 3 March](https://www.pzktupel.de/CC/HCC16.php) and [CC17 on 5 March](https://www.pzktupel.de/CC/HCC17.php). Both tables now list larger starting primes. My search ended when the available GPU time ran out, after reaching CC18 and before finding a CC19.

In December 2026 a second-kind CC16 search with a different method found `367957782368873752771`, a chain my earlier GPU runs had missed: the GPU engines kept only the first 64 CRT base classes, so runs below target 18 skipped some residue classes. [The fixes](src/cuda/README.md#fixes-of-december-2026-v13-v13b-v15-v15b) remove that limit; [v15 runs about 4–6% slower with them at sieve depth 18 to 20](src/cuda/README.md#speed-after-the-fixes).

## Quick Links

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

## Search Pipeline

1. **Generate candidates.** For each small prime, find which remainders would make a chain term divisible by that prime. Combine the allowed remainders with the Chinese remainder theorem (CRT) and a wheel sieve.
2. **Filter on the GPU.** The [v13 CUDA baseline](src/cuda/cc18_filter_cuda_CpC_v13.cu) tests candidates against more small primes in three stages. [v13b](src/cuda/cc18_filter_cuda_CpC_v13b.cu) covers the second kind (`2p − 1`). [v15](src/cuda/cc18_filter_cuda_CpC_v15.cu) explores faster filtering, and [v15b](src/cuda/cc18_filter_cuda_CpC_v15b.cu) is its second-kind version. Runs below target 18 with builds before December 2026 skipped some residue classes; see [the fixes](src/cuda/README.md#fixes-of-december-2026-v13-v13b-v15-v15b).
3. **Check survivors on the CPU.** The CPU uses GMP probable-prime tests and follows chains backward to their starting primes and forward to measure their lengths. The [standalone CPU engines](src/cpu/) include the v33 baseline and an experimental v34 based on John Armitage’s bit-vector filter.

The [experimental v16 engine](src/cuda/experimental/) samples across thousands of small-prime factor patterns observed in the March dataset. The [design notes](src/cuda/experimental/DESIGN.md) explain how this changes the search for CC20 and CC21.

> **Concurrent searches.** Partition the search space to avoid duplicate work. For v16 runs with overlapping pools, `--q-order random` reduces the risk of repeating the same search. Run deterministic modes one campaign at a time or with disjoint pools. See the [configuration guide](src/cuda/experimental/CONFIGURATION.md#running-multiple-campaigns-concurrently).

I later reused the CRT calculation in [integer-only language model inference](https://doi.org/10.5281/zenodo.25172497). In the prime search it combines allowed remainders into possible starting values. In TinyLlama it reconstructs an exact integer dot product from small modular products.

See [`docs/SEARCH_PIPELINE.md`](docs/SEARCH_PIPELINE.md) for details.

## Interactive Visualizations

Standalone HTML/JS tools that shaped the search design. Try them live on GitHub Pages:

- [Cunningham Chain Mesh](https://nmicic.github.io/cunningham-chain-search/visualizations/chain-mesh/) — 2-adic square-perimeter map with CC1/CC2 edges
- [2-Adic Tree Explorer](https://nmicic.github.io/cunningham-chain-search/visualizations/2adic-tree/) — inspectable tree with local chain structure
- [3D Fold](https://nmicic.github.io/cunningham-chain-search/visualizations/3d-fold/) — shell structure across levels
- [p+1 Analysis](https://nmicic.github.io/cunningham-chain-search/visualizations/p1-analysis/) — factor coloring and mod-p views
- [Chain Analyzer](https://nmicic.github.io/cunningham-chain-search/visualizations/chain-analyzer/) — single-chain analysis and breaker autopsy
- [Campaign Dashboard](https://nmicic.github.io/cunningham-chain-search/visualizations/campaign-dashboard/) — campaign tracking
- [Immunization Dashboard](https://nmicic.github.io/cunningham-chain-search/visualizations/immunization-dashboard/) — residue immunity analysis

## Build

```bash
# GPU engine (requires CUDA toolkit + GMP)
# Adjust -arch=sm_XX for your GPU / CUDA toolchain
# Example: Ada may use sm_89; some setups may still require sm_86
nvcc -O3 -arch=sm_89 src/cuda/cc18_filter_cuda_CpC_v13.cu -o cc18_filter -lgmp -lpthread

# CPU engine (requires GMP)
gcc -O3 -march=native -flto src/cpu/cc_gmp_v33_03.c -o cc_search -lgmp -lpthread -lm

# Run tests
./cc_search --test
```

## PARI/GP Library

```bash
gp -q
\r gp/cc_lib_v10.gp
```

Self-tests (37) run automatically on load.

See [`gp/HOWTO_cc_lib_v10.md`](gp/HOWTO_cc_lib_v10.md) for usage.

## Project Stack

- **Search:** CUDA filtering, GMP probable-prime tests, prefix sharding, checkpointing
- **Visualization:** standalone HTML/JS tools
- **Analysis:** Python + HTML for autopsy and fingerprinting
- **AI-assisted:** LLMs used for coding iteration; math direction and search decisions are human-driven
- **Extra:** PARI/GP library and MCP server for interactive analysis

## External Links

- [Cunningham chain tables (pzktupel.de)](https://www.pzktupel.de/CC/cc.php)
- [CC16 history](https://www.pzktupel.de/CC/HCC16.php)
- [CC17 history](https://www.pzktupel.de/CC/HCC17.php)
- [CC18 history](https://www.pzktupel.de/CC/HCC18.php)

## Author

Nenad Mićić, Belgium · [ORCID](https://orcid.org/0009-0005-6816-8621) · [LinkedIn](https://be.linkedin.com/in/nenadmicic) · [Citation metadata](CITATION.cff)

## License

Copyright (c) 2026 Nenad Mićić · [Apache-2.0](LICENSE)
