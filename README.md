# phylo-tree-builder

Distance-based phylogenetic tree building from an aligned FASTA file, in
plain Java 21 with no external dependencies. It computes pairwise
evolutionary distances under three models, builds trees with UPGMA and
neighbor-joining, and reports Newick, an ASCII cladogram, and fit
diagnostics (cophenetic correlation, worst patristic error, ultrametricity).

## Background

Given a multiple sequence alignment, a classic first look at evolutionary
relationships is: (1) estimate a pairwise distance between every pair of
taxa, correcting the observed fraction of differing sites for unobserved
multiple substitutions, then (2) fit a tree to that distance matrix.

Distance models implemented (`DistanceModel.java`):

- **p-distance** — the raw fraction of differing sites.
- **Jukes–Cantor (1969)** — assumes equal base frequencies and equal
  substitution rates: `d = -3/4 ln(1 - 4p/3)`. Undefined at `p >= 0.75`
  (saturation); the program reports that instead of inventing a number.
- **Kimura 2-parameter (1980)** — separate rates for transitions
  (A↔G, C↔T) and transversions: with `P`/`Q` the fractions of sites showing
  each, `K = -1/2 ln((1 - 2P - Q) sqrt(1 - 2Q))`.

Tree methods:

- **UPGMA** (Sokal & Michener, 1958) — joins the closest clusters and
  averages distances weighted by cluster size. Assumes a molecular clock,
  so the result is rooted and ultrametric.
- **Neighbor-joining** (Saitou & Nei, 1987) — joins the pair minimising the
  Q criterion, which corrects for unequal lineage rates. No clock is
  assumed; the result is unrooted (written with a trifurcating root).

Sites where either sequence has a gap, `N`, or an IUPAC ambiguity code are
excluded for that pair (pairwise deletion). Input must already be aligned:
all sequences the same length, which the parser validates along with the
alphabet (ACGT, U, IUPAC codes, N, `-`) and duplicate taxon names.

See [docs/RESEARCH.md](docs/RESEARCH.md) for sources and
[docs/ALGORITHMS.md](docs/ALGORITHMS.md) for the exact recurrences used.

## Project structure

```
src/main/java/phylotree/
  Alignment.java        validated aligned sequences
  FastaParser.java      aligned FASTA parsing + validation
  DistanceModel.java    p-distance, Jukes-Cantor, Kimura 2-parameter
  DistanceMatrix.java   pairwise matrix + text table
  TreeNode.java         tree node
  Newick.java           Newick writer and parser (round-trip)
  Upgma.java            UPGMA tree building
  NeighborJoining.java  neighbor-joining tree building
  AsciiTree.java        ASCII cladogram rendering
  TreeStats.java        patristic distances, cophenetic r, ultrametric check
  Main.java             CLI: distance / tree / batch
tests/TestMain.java     hand-rolled test harness (no dependencies)
examples/               synthetic aligned FASTA + generated outputs
docs/                   RESEARCH.md, ALGORITHMS.md
```

## Build, test, run

Requires a JDK 21 (only `javac`/`java`; nothing to download).

```bash
./build.sh        # compiles into out/
./run_tests.sh    # builds, then runs the test harness
```

```bash
java -cp out phylotree.Main distance --model jc examples/primates-rodents.fasta
java -cp out phylotree.Main tree --model k2p --method nj examples/primates-rodents.fasta
java -cp out phylotree.Main tree --model jc --method upgma examples/primates-rodents.fasta
java -cp out phylotree.Main batch --model all --method both examples/small.fasta
java -cp out phylotree.Main --help
```

`batch` accepts several files and `--model all` / `--method both`, running
every combination. Models: `p`, `jc`, `k2p`. Methods: `nj`, `upgma`.

## Example

`examples/primates-rodents.fasta` is a **synthetic** 6-taxon, 120-site
alignment constructed so the expected grouping is known in advance:
(Human, Chimp, Gorilla), (Mouse, Rat), with Chicken as the outgroup. It is
illustrative data, not a real gene alignment. Real output from the commands
above (also saved under `examples/output/`):

```
$ java -cp out phylotree.Main distance --model jc examples/primates-rodents.fasta
# examples/primates-rodents.fasta  taxa=6 sites=120 model=jukes-cantor
             Human      Chimp    Gorilla      Mouse        Rat    Chicken
Human     0.000000   0.042869   0.079020   0.210226   0.232616   0.342569
Chimp     0.042869   0.000000   0.097771   0.221338   0.255695   0.342569
Gorilla   0.079020   0.097771   0.000000   0.232616   0.255695   0.342569
Mouse     0.210226   0.221338   0.232616   0.000000   0.088337   0.487247
Rat       0.232616   0.255695   0.255695   0.088337   0.000000   0.471456
Chicken   0.342569   0.342569   0.342569   0.487247   0.471456   0.000000
```

```
$ java -cp out phylotree.Main tree --model k2p --method nj examples/primates-rodents.fasta
# examples/primates-rodents.fasta  taxa=6 sites=120 model=kimura-2p method=nj
Newick: (Chicken:0.292638,(Mouse:0.036035,Rat:0.052309):0.142674,(Gorilla:0.047546,(Human:0.015550,Chimp:0.027325):0.019416):0.006209);
(root)
|-- Chicken [0.292638]
|-- * [0.142674]
|   |-- Mouse [0.036035]
|   `-- Rat [0.052309]
`-- * [0.006209]
    |-- Gorilla [0.047546]
    `-- * [0.019416]
        |-- Human [0.015550]
        `-- Chimp [0.027325]
total branch length: 0.639702
cophenetic correlation: 0.998083
max |input - patristic|: 0.015984
ultrametric (tol 1e-9): false
```

Neighbor-joining recovers the planted grouping: Human+Chimp, joined by
Gorilla; Mouse+Rat; Chicken on its own long branch. UPGMA on the same data
(Jukes–Cantor) also recovers it, as an ultrametric tree:

```
$ java -cp out phylotree.Main tree --model jc --method upgma examples/primates-rodents.fasta
# examples/primates-rodents.fasta  taxa=6 sites=120 model=jukes-cantor method=upgma
Newick: (Chicken:0.198641,((Mouse:0.044169,Rat:0.044169):0.073180,(Gorilla:0.044198,(Human:0.021434,Chimp:0.021434):0.022764):0.073151):0.081292);
(root)
|-- Chicken [0.198641]
`-- * [0.081292]
    |-- * [0.073180]
    |   |-- Mouse [0.044169]
    |   `-- Rat [0.044169]
    `-- * [0.073151]
        |-- Gorilla [0.044198]
        `-- * [0.022764]
            |-- Human [0.021434]
            `-- Chimp [0.021434]
total branch length: 0.624432
cophenetic correlation: 0.950993
max |input - patristic|: 0.089965
ultrametric (tol 1e-9): true
```

Note the diagnostics: on this data the NJ tree fits its input matrix more
closely (cophenetic correlation 0.998083, max error 0.015984) than the
clock-constrained UPGMA tree does (0.950993, max error 0.089965) — the
synthetic lineages did not evolve at equal rates, which is exactly the
situation neighbor-joining was designed for.

## Design decisions

- **No dependencies, hand-rolled tests.** Everything is plain Java 21;
  `tests/TestMain.java` asserts 71 checks, including hand-computed distance
  values (computed independently of this code), exact recovery of a known
  additive matrix by NJ, exact recovery of a known ultrametric matrix by
  UPGMA, and Newick round-trips including quoted names.
- **Saturation is an error, not a fudge.** When a correction is undefined
  (Jukes–Cantor at p ≥ 0.75, Kimura when a logarithm argument is ≤ 0) the
  program fails with a clear message rather than capping the distance.
- **Negative NJ branch lengths are kept.** They signal non-additive data;
  silently clamping them would hide that. (Values that merely round to
  `-0.000000` are printed as `0.000000`.)
- **Pairwise deletion** for gaps/ambiguous sites, so one gappy taxon does
  not discard sites for every pair.
- **Deterministic tie-breaking** by first pair found in matrix order.

## Limitations & future work

- Nucleotide alignments only; no protein distances, no alignment step
  (input must already be aligned), no bootstrap/support values.
- Only the three distance models above — no GTR-family, gamma rate
  heterogeneity, or maximum-likelihood/Bayesian inference.
- Naive O(n³) implementations with list-based matrices; fine for teaching
  and small alignments, not for thousands of taxa.
- ASCII cladogram shows branch lengths numerically, not to scale.
- Possible extensions: bootstrap resampling, outgroup rooting of the NJ
  tree, PHYLIP-format distance-matrix input/output, Robinson–Foulds
  comparison between trees.

## License

MIT — see [LICENSE](LICENSE).
