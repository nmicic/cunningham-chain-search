# Cunningham chains in December 2026

[Open the campaign explorer](https://nmicic.github.io/cunningham-chain-search/visualizations/december-2026/) or open [index.html](index.html) locally. It contains the data for every chart and works offline. Keep the two CSV files beside it for the download links.

Select **Exact** or **At least** and choose a chain length. Clicking a point in the logarithmic chart selects an exact length. Filter by kind, then compare starting widths, first recorded UTC days, divisors of the shifted start, or the first multiple of 19. Select a largest start to expand the entire chain. All ten starting primes are stored as decimal strings and the browser computes their terms with `BigInt`.

## Data and interpretation

- [Group statistics](cc10-statistics.csv) supplies the 22 rows labelled `2026-12-maximal`. The March comparison rows are excluded. The 33,292,915 December chains are grouped by exact length and kind. Cumulative rows overlap.
- [Largest starts](CC-2026-12-records.csv) supplies the ten exact-length maxima for CC16–20. Starting inside a longer chain would give a different comparison. The explorer uses `largest_exact_start`.
- Let *p* be the first prime. For the first kind *C* = *p* + 1 and for the second *C* = *p* − 1. Divisor rows overlap because several primes can divide *C*. The **Mod 19** percentages use only starts where 19 does not divide *C*. Continuing the recurrence then reaches a multiple by term 18, counting *p* as term 1.
- The archive closed at 11:00 UTC on 30 December. Some CC10–15 days were estimated from record order in runs crossing midnight. Coverage and logging thresholds varied. These are counts of recorded discoveries.

## Refresh or verify

From this directory, run `python3 refresh.py --check` to validate the two source tables against the embedded data. Run `python3 refresh.py` to regenerate the data block after a source correction. Both commands use the Python standard library. The checks cover group totals, cumulative counts, width bins, observation days, mod 19 counts and the ten record categories. No raw CC10–15 starts are needed.
