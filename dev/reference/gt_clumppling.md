# Align replicate runs of a clustering algorithm with clumppling

`gt_clumppling()` aligns the clusters of replicate runs of a clustering
algorithm (e.g. ADMIXTURE or STRUCTURE), groups the runs with the same K
into modes, and aligns the modes across values of K, with the method of
clumppling (Liu, Kopelman and Rosenberg 2024). It is a native R and C++
port of the python package clumppling (version 2.0.10, by Xiran Liu;
<https://github.com/PopGenClustering/Clumppling>), and gives the same
results without the need for Python. If you use this function, please
cite Liu, Kopelman and Rosenberg (2024).

## Usage

``` r
gt_clumppling(
  x,
  use_rep = TRUE,
  merge = TRUE,
  cd_method = "louvain",
  use_best_pair = TRUE,
  seed = NULL,
  output_path = NULL,
  cd_res = 1,
  test_comm = FALSE,
  comm_min = 1e-06,
  comm_max = 0.01
)
```

## Arguments

- x:

  a `gt_admix` object with Q matrices for at least two values of K (see
  "Input" in the details)

- use_rep:

  boolean; if `TRUE` (the default), each mode is summarised by its
  representative replicate (the one with the smallest total cost to the
  others); if `FALSE`, by the average of its replicates, once aligned

- merge:

  boolean; if `TRUE` (the default), modes whose values of K differ by
  one are aligned by merging two clusters of the larger K (summing their
  memberships); if `FALSE`, each cluster of the larger K is matched on
  its own, as when K differ by more than one

- cd_method:

  the community detection method that groups replicates into modes: one
  of "louvain" (the default), "leiden", "infomap", "markov_clustering",
  "label_propagation", "walktrap" and "custom", or a function (see
  "Community detection" in the details). "louvain", "markov_clustering",
  "custom" and "infomap" use the similarities between replicates as edge
  weights; "leiden", "label_propagation" and "walktrap" only use the
  presence of edges.

- use_best_pair:

  boolean; if `TRUE` (the default), the order of the clusters is carried
  across K through the best aligned pair of modes of each pair of
  consecutive values of K; if `FALSE`, through their major modes

- seed:

  an optional integer, the seed of R's random number generator for
  community detection (e.g. "louvain"); the previous state of the
  generator is restored on exit. Defaults to `NULL` (no seed is set).

- output_path:

  deprecated and ignored (with a warning): results are returned as R
  objects rather than written to files

- cd_res:

  a positive number, the resolution of the "louvain" method (defaults to
  1); ignored by the other methods

- test_comm:

  boolean; if `TRUE`, replicates form a single mode when a Tracy-Widom
  test finds no community structure among them (defaults to `FALSE`)

- comm_min, comm_max:

  non-negative cost thresholds (default to 1e-6 and 1e-2): replicates
  form a single mode if all their pairwise costs are below `comm_min`,
  and one mode each if they are all above `comm_max`

## Value

an object of class `gt_clumppling`, a list with elements:

- `aligned_modes` a list of data.frames, one per mode, with the
  memberships of the individuals (rows) to the clusters (columns `V1`,
  `V2`, ...), whose order is consistent across K. It is named after the
  modes (e.g. "K3M2" for the second mode with K = 3), sorted by K and
  then by decreasing number of replicates.

- `cost_acrossK` a list with the alignment cost of each pair of modes
  with the same K or with consecutive values of K, named after the two
  modes (e.g. "K2M1-K3M2", the mode with the smaller K first)

- `mode_replicates` a list with the replicates of each mode (their
  numbers among the replicates with the same K), named after the modes

- `K_range` the values of K (an integer vector)

- `N` the number of individuals

- `mode_stats` a data.frame with, for each mode (`Mode`), its
  representative replicate (`Representative`, e.g. "5_K3R1" for the
  first replicate with K = 3, the fifth Q matrix once sorted by K), its
  number of replicates (`Size`), the average alignment cost between
  pairs of its replicates (`Cost`) and their average similarity
  (`Performance`, the average of 1 - sqrt(cost)); single replicates have
  a cost of 0 and a performance of 1

## Details

The algorithm has three steps:

1.  all pairs of replicates with the same K are aligned, finding the
    matching of clusters that minimises the squared distance between
    their memberships;

2.  replicates with the same K are grouped into modes by community
    detection on the network of their alignment costs; each mode is
    summarised by a representative replicate (the one with the smallest
    cost to the others) or by the average of its replicates;

3.  modes are aligned across K (merging two clusters of the larger K
    when two values of K differ by one), and their clusters are
    reordered so that they are consistent across K.

The port solves the alignment of each pair of runs, an integer linear
program in clumppling, exactly as an equivalent assignment problem (with
an implementation of the Hungarian algorithm adapted from
cp-algorithms), and its community detection uses ports of the
implementations that clumppling uses through cdlib (python-louvain and
markov_clustering) or the 'igraph' package. The licences of the ported
code are in the file `COPYRIGHTS` of the package
(`system.file("COPYRIGHTS", package = "tidygenclust")`).

### Input

The replicates are the Q matrices of a `gt_admix` object, as returned by
the clustering functions of 'tidypopgen' (e.g.
[`tidypopgen::gt_admixture()`](https://evolecolgroup.github.io/tidypopgen/reference/gt_admixture.html))
and 'tidygenclust' (e.g.
[`gt_radmix()`](https://evolecolgroup.github.io/tidygenclust/dev/reference/gt_radmix.md));
Q files can be read into a `gt_admix` object with
[`tidypopgen::read_q_files()`](https://evolecolgroup.github.io/tidypopgen/reference/read_q_files.html).
Replicates with the same K are numbered in the order in which they
appear in `x`, and Q matrices with K = 1 are ignored (with a message).
All the Q matrices must have the same individuals (rows), memberships in
\[0, 1\], and rows that sum to 1 (to within about 1e-5, as in
clumppling): memberships that were rounded (e.g. by STRUCTURE) should be
rescaled first.

To label groups (e.g. populations) in the plots of
[`autoplot()`](https://evolecolgroup.github.io/tidygenclust/dev/reference/autoplot_gt_clumppling.md),
the individuals of each group must be adjacent in `x` (see
[`tidypopgen::gt_admix_reorder_q()`](https://evolecolgroup.github.io/tidypopgen/reference/gt_admix_reorder_q.html)).

### Community detection

The modes of a value of K are the communities of a network whose nodes
are its replicates, and whose edges are weighted by the similarity
between replicates: their alignment costs, rescaled so that the most
similar pair has weight 1 and the most dissimilar pair weight 0 (no
edge). The methods of `cd_method` are those of clumppling:

- "louvain": the Louvain method (Blondel et al. 2008), as in
  python-louvain, with resolution `cd_res`;

- "markov_clustering": Markov clustering (van Dongen 2000), with the
  parameters of cdlib; "custom" is the example of a custom method of
  clumppling, Markov clustering with a pruning threshold of 0.2;

- "leiden", "infomap", "label_propagation" and "walktrap": the methods
  of the 'igraph' package, which must be installed. As in clumppling
  (which calls them through cdlib), "infomap" uses the weights of the
  edges, while "leiden", "label_propagation" and "walktrap" only use
  their presence.

`cd_method` can also be a function that takes the matrix of similarities
between the replicates (with ones on the diagonal) and returns a vector
of community labels, one per replicate.

Community detection is not run when its result is clear: replicates form
a single mode if all their pairwise costs are below `comm_min`, and one
mode each if they are all above `comm_max` (two replicates form a single
mode only if their cost is below `comm_min`). With `test_comm = TRUE`,
they also form a single mode if a Tracy-Widom test finds no community
structure in the network.

### Differences from clumppling

The only random step is community detection. For the default "louvain"
method, the C++ implementation follows python-louvain, but random
numbers are drawn from R's generator: the modes are the same as in
python unless the community structure is ambiguous, but the same seed
does not give the same random choices in R and python. When a mode
includes replicates with identical Q matrices, the representative of the
mode can also differ from that of python (it is then an identical
replicate), as their costs only differ by rounding errors.

### Example data

The example data (`capeverde_admix.rds` and `chicken_admix.rds` in
`extdata`) are the example datasets of clumppling: runs of ADMIXTURE on
the Cape Verde data of Verdu et al. (2017), and runs of STRUCTURE on the
chicken data of Rosenberg et al. (2001).

## References

X. Liu, N. M. Kopelman, N. A. Rosenberg (2024) Clumppling: cluster
matching and permutation program with integer linear programming.
Bioinformatics 40(1): btad751. doi:
https://doi.org/10.1093/bioinformatics/btad751

V. D. Blondel, J.-L. Guillaume, R. Lambiotte, E. Lefebvre (2008) Fast
unfolding of communities in large networks. Journal of Statistical
Mechanics: Theory and Experiment 2008(10): P10008. doi:
https://doi.org/10.1088/1742-5468/2008/10/P10008

S. van Dongen (2000) Graph clustering by flow simulation. PhD thesis,
University of Utrecht.

N. A. Rosenberg, T. Burke, K. Elo, M. W. Feldman, P. J. Freidlin, M. A.
M. Groenen, J. Hillel, A. Mäki-Tanila, M. Tixier-Boichard, A. Vignal, K.
Wimmers, S. Weigend (2001) Empirical evaluation of genetic clustering
methods using multilocus genotypes from 20 chicken breeds. Genetics
159(2): 699-713.

P. Verdu, E. M. Jewett, T. J. Pemberton, N. A. Rosenberg, M. Baptista
(2017) Parallel trajectories of genetic and linguistic admixture in a
genetically admixed creole population. Current Biology 27(16):
2529-2535.

## Examples

``` r
capeverde <- readRDS(
  system.file("extdata", "capeverde_admix.rds", package = "tidygenclust")
)
clump_res <- gt_clumppling(capeverde, seed = 1)
clump_res$mode_stats
#>   Mode Representative Size         Cost Performance
#> 1 K2M1       39_K2R39   50 8.043783e-14   0.9999998
#> 2 K3M1       65_K3R15   50 3.067899e-09   0.9999592
#> 3 K4M1      112_K4R12   39 7.341008e-04   0.9788892
#> 4 K4M2      138_K4R38   11 4.944349e-02   0.7918295
#> 5 K5M1      192_K5R42   18 5.074185e-02   0.7939366
#> 6 K5M2      167_K5R17   18 3.704965e-02   0.8188414
#> 7 K5M3      160_K5R10   14 2.550706e-02   0.8478811
```
