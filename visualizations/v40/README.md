# Inside v40 · Interactive lessons

Open [index.html](index.html) locally in a modern browser. Keep `index.html`, `style.css`, `model.js` and `lab.js` together. No build, server, GPU, external libraries or network connection is required. The chapter links point to the [study guide](../../docs/v40/README.md) in this checkout. GitHub’s repository file viewer shows the source of HTML files. Open the local copy to run it.

For the December campaign and March snapshot, see the [eight CC10+ figures](../../docs/v40/statistics.md) and [aggregate counts](../../docs/v40/cc10-statistics.csv). The [printable SVGs](print/statistics/) also open offline.

| Lesson | Experiment | Evidence |
|---|---|---|
| [01 · Search path](index.html#search) | Select stages in the log-scale funnel. Expand the public chain to see all 18 terms. | Recorded 88-bit sweep counts |
| [02 · Residue lattice](index.html#lattice) | Change the sign, depth and prime. Identify columns containing zero. | Computed modular arithmetic |
| [03 · CPU masks](index.html#cpu) | Select bit 2 and explain which terms rule out 149. Increase depth to see words disappear. | Small teaching line with 64-bit words |
| [04 · CUDA warp](index.html#cuda) | Inspect word 87 and move from stamping to narrow passes. Trace the ballot and the compacted slot. | Recomputed positions for the CC18a chunk |
| [05 · Chain checks](index.html#checks) | Compare two pseudoprimes. Change the lower bound while starting at a later chain member. | Repeated squaring and a small-chain example |
| [06 · Scheduling](index.html#schedule) | Move the stream cursor, close a gap in the sweep and compare random sampling with a sweep. | Illustrative schedule and expected coverage |
| [07 · Speedup](index.html#speed) | Change workloads and compare fixed-width and expanding-window measurements. | [Engine benchmarks](../../src/cuda/README_v40.md#measured) |

Each lesson has a URL fragment, so you can bookmark a chart for class. Use the sidebar or the lesson selector on small screens. With a keyboard, use Tab to move between controls, arrow keys on sliders and bit grids and Enter or Space on buttons. Print a lesson to capture its current settings.

## Reproduce the calculations

From the repository root with Node.js 18 or newer, run

```sh
node visualizations/v40/check.cjs
```

The check uses Node’s standard library. It tests allowed residues against the closed form, verifies the small CPU masks, compares each of 4,096 bits at all 29 warp states against direct full-integer divisibility tests and checks the ten timing rows against the CPU and CUDA READMEs. The [model](model.js) reconstructs coordinates with `BigInt`, then steps through small remainders. The checks use a separate direct calculation. The model runs in a browser and cannot time CUDA instructions. See the [experiment guide](../../docs/v40/performance.md) to benchmark a machine.
