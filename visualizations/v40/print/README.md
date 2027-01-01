# One chain, five views

These five figures follow the first-kind Cunningham chain 89, 179, 359, 719, 1,439, 2,879. Select a diagram to open the interactive tool online. The SVGs are self-contained and also work offline.

## Why the gap halves

Start at 89 and double, then add one. The six primes approach a column of exact doubles. A final step lands on 5,759, where the chain ends.

[![A five-row tree above a 13-row detail. Six prime steps approach a column of exact doubles. The last, dotted step is composite.](2adic-tree.svg)](https://nmicic.github.io/cunningham-chain-search/visualizations/2adic-tree/)

**Read the tree.** Row b holds the b-bit numbers. To position n in a tree of h rows, double it h − b times, then subtract 2<sup>h−1</sup>. This counts columns from zero. The top diagram draws selected prime links through cell centres.

**Try the first two rows of B.** The bottom representatives of 89 and 179 are 5,696 and 5,728. Subtract 4,096 to get columns 1,600 and 1,632. The green line is column 1,664, where 90, 180 and every following double align. The gap halves as each new binary digit appears.

## Fold the columns into a square

Wrap the 4,096 columns of the 13-row tree into 64 rows of 64. Each bit length becomes a separate plane. The seven planes here share a front edge at z = 25.

[![The same 64 positions are folded onto the z=25 slice. A sloping chain of primes and a vertical column of doubles traverse seven projected levels.](3d-fold.svg)](https://nmicic.github.io/cunningham-chain-search/visualizations/3d-fold/)

**Read the coordinates.** Divide column c by 64. The quotient is z and the remainder is x. For 359, column 1,648 gives z = 25 and x = 48. Each dot marks an occupied position on the front edge. The grids behind it show the orientation of the planes.

**Why the path bends.** The blue line doubles 89 at (x, z) = (0, 25). Doubling preserves both coordinates. The extra one in the chain advances x by 32, then 16, 8, 4, 2 and 1. The next column, 1,664, wraps to x = 0 on the adjacent row z = 26.

## Three choices on the next square

Lay the integers of each bit length clockwise around a square of radius R, starting at its upper-left corner. Each new bit doubles R. Dark dots mark primes. C(n) gives the coordinates of n.

[![Integers from 2 to 255 follow concentric square perimeters. An inset separates 177, 178 and 179, the three neighbours of twice 89.](chain-mesh.svg)](https://nmicic.github.io/cunningham-chain-search/visualizations/chain-mesh/)

**Locate 89.** Here R = 64. Walk 8 × (89 − 64) = 200 units around the perimeter, ending at (64, −8). Exact doubling scales both coordinates by two. At 178 you are on the next square at (128, −16). Positive y points upward.

**Follow the turn.** Moving back one step gives the second-kind candidate 177, divisible by 3. Moving forward gives the first-kind prime 179. The coloured segments in B show the three possible moves. Only one continues a prime chain.

## Why the same two squares light up

Look straight down at the folded grid. Each tile represents the top number in a column of doubles. Its nine small squares show which listed primes divide the tested value.

[![An eight-by-eight crop of a 64 by 64 map, with a key for the nine divisors. Prime tiles test the successor, composite tiles test the value itself.](p1-analysis.svg)](https://nmicic.github.io/cunningham-chain-search/visualizations/p1-analysis/)

**Read row 25.** Four outlined tiles at x = 56, 60, 62 and 63 hold 719, 1,439, 2,879 and 5,759. The larger tiles below show the entire path in order. A dark square means the corresponding divisor is absent. Multiplicities are hidden.

**Watch the rule change.** For each of the six primes, the tile tests p + 1 = 90 × 2<sup>i</sup>. Both 3 and 5 divide it. At 5,759 the tile tests the composite itself and lights up 13. The other factor, 443, is outside the nine-square key.

## Why the seventh term fails

Enter 179. Counting forward gives five primes. Walking backward first recovers 89, so the complete chain has six. The next predecessor, 44, is composite.

[![Walking backward finds the root 89. Binary suffixes grow by one bit at each step. Remainders modulo 13 explain the composite endpoint.](chain-analyzer.svg)](https://nmicic.github.io/cunningham-chain-search/visualizations/chain-analyzer/)

**The bits explain the stable rows.** Each step appends a binary one. Adding one to the term converts that growing suffix into zeros. The odd part stays 45, so the remainders modulo 3 and 5 stay at −1. A fixed remainder protects against only that divisor.

**Connect this to the sieve.** Counting from 89 at index 0, the first zero modulo 13 is at index 6. Indeed, 5,759 = 13 × 443. A depth-6 test on 89 checks indices 0 through 5. A depth-7 test that includes 13 rejects the start, exactly as it should.
