# Research notes

Sources consulted for the models and algorithms in this project. Only URLs
returned by web search during development are listed; where no stable URL
was verified, the citation is given without a link.

## Distance models

- **Jukes & Cantor (1969)** — "Evolution of Protein Molecules", in
  *Mammalian Protein Metabolism*, vol. III, ed. H. N. Munro, Academic
  Press, pp. 21–132. The one-parameter correction
  `d = -3/4 ln(1 - 4p/3)` assumes equal base frequencies and equal
  substitution rates; it saturates as the observed difference fraction
  `p` approaches 0.75. Background:
  https://en.wikipedia.org/wiki/Models_of_DNA_evolution and the LANL HIV
  database tree tutorial,
  https://www.hiv.lanl.gov/content/sequence/TUTORIALS/TREE_TUTORIAL/Tree-tutorial.html
- **Kimura (1980)** — "A simple method for estimating evolutionary rates of
  base substitutions through comparative studies of nucleotide sequences",
  *Journal of Molecular Evolution* 16(2):111–120. Distinguishes transitions
  (type I) from transversions (type II); with fractions P and Q the
  distance is `K = -1/2 ln[(1 - 2P - Q) sqrt(1 - 2Q)]`.
  https://pubmed.ncbi.nlm.nih.gov/7463489/

## Tree-building methods

- **Sokal & Michener (1958)** — "A statistical method for evaluating
  systematic relationships", *University of Kansas Science Bulletin*
  38:1409–1438. Origin of UPGMA (unweighted pair group method with
  arithmetic mean): join the closest clusters, recompute distances as the
  cluster-size-weighted mean, place the ancestor at half the joined
  distance. The output is rooted and ultrametric, i.e. it encodes a strict
  molecular clock. Overview: https://nrtechstudio.com/tools/upgma/
- **Saitou & Nei (1987)** — "The neighbor-joining method: a new method for
  reconstructing phylogenetic trees", *Molecular Biology and Evolution*
  4(4):406–425. Joins the pair minimising
  `Q(i,j) = (n-2)d(i,j) - r(i) - r(j)` (r = row sum), which compensates for
  unequal lineage rates; no clock assumption, unrooted result.
  https://academic.oup.com/mbe/article/4/4/406/1029664?login=false

## Reference implementations

- **PHYLIP** (Felsenstein) — the long-standing phylogeny inference package;
  its `neighbor` program implements both neighbor-joining and UPGMA from a
  distance matrix, and its documentation is the classic reference for the
  behaviour expected of these methods (rooted UPGMA vs unrooted NJ output,
  negative branch lengths possible under NJ).
  https://en.wikipedia.org/wiki/PHYLIP and the original `neighbor`
  documentation mirror:
  http://bioinf.ibun.unal.edu.co/servicios/Curso_Nov-2000/EMBOSS/EMBASSY/PHYLIP/neighbor.html

## How this shaped the implementation

- Saturation handling follows the models' mathematics: when a correction
  is undefined the program errors instead of capping (see README).
- UPGMA distances to a merged cluster are weighted by cluster size so each
  original taxon pair contributes equally — the "unweighted" in the name
  refers to taxa, not clusters.
- NJ keeps negative limb lengths, matching PHYLIP's documented option,
  rather than clamping them to zero.
- Diagnostics (cophenetic correlation between input and patristic
  distances, ultrametric check) are included so the clock assumption's
  cost is visible when comparing UPGMA against NJ on the same data.
