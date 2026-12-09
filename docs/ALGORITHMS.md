# Algorithms

Exact recurrences as implemented. `n` = number of taxa (or active clusters).

## Site counting and distances (`DistanceModel`)

For a pair of aligned sequences, sites where either side is a gap, `N`, or
an IUPAC ambiguity code are skipped (pairwise deletion). Over the remaining
`compared` sites:

- `p` = differences / compared → **p-distance** = `p`.
- **Jukes–Cantor**: `d = -3/4 ln(1 - 4p/3)`, undefined for `p >= 0.75`.
- **Kimura 2-parameter**: `P` = transitions / compared,
  `Q` = transversions / compared,
  `K = -1/2 ln((1 - 2P - Q) * sqrt(1 - 2Q))`,
  undefined when `1 - 2P - Q <= 0` or `1 - 2Q <= 0`.

Transitions are A↔G and C↔T; all other differences are transversions.

## UPGMA (`Upgma`)

Repeat until one cluster remains:

1. Join the two clusters `a`, `b` with smallest distance `d(a,b)`.
2. New node height `h = d(a,b)/2`; branch lengths `h - height(a)` and
   `h - height(b)` (leaves start at height 0).
3. Distance to any other cluster `k`:
   `d(u,k) = (|a| d(a,k) + |b| d(b,k)) / (|a| + |b|)`.

The result is rooted and ultrametric: every root-to-tip path has the same
length (checked by `TreeStats.isUltrametric`).

## Neighbor-joining (`NeighborJoining`)

Repeat while more than 3 nodes remain, with `m` active nodes:

1. Row sums `r(i) = sum_j d(i,j)`.
2. Join the pair minimising `Q(i,j) = (m-2) d(i,j) - r(i) - r(j)`.
3. Limb lengths: `d(i,u) = d(i,j)/2 + (r(i) - r(j)) / (2(m-2))`,
   `d(j,u) = d(i,j) - d(i,u)`.
4. Distance to the new node: `d(u,k) = (d(i,k) + d(j,k) - d(i,j)) / 2`.

The final three nodes are joined at a trifurcating root with the exact
three-taxon limb lengths, e.g. `d(a) = (d(a,b) + d(a,c) - d(b,c)) / 2`.
Two taxa split their distance evenly; one taxon is its own tree.
Negative limb lengths are kept as computed.

## Diagnostics (`TreeStats`)

- **Patristic distance**: sum of branch lengths on the path between two
  leaves (via their lowest common ancestor).
- **Cophenetic correlation**: Pearson correlation between the input
  distances and the patristic distances over all pairs. 1.0 means the tree
  reproduces the matrix exactly (guaranteed for UPGMA on ultrametric input
  and for NJ on additive input; both are asserted in the tests).
- **Max |input − patristic|**: worst pair-wise misfit.
- **Ultrametric check**: max root-to-tip distance minus min, within a
  tolerance.

## Complexity

Distance matrix: O(n² · sites). UPGMA and NJ as implemented: O(n³) time,
O(n²) memory (full matrix scan per join). Suitable for small-to-moderate
alignments and teaching; not optimised for thousands of taxa.
