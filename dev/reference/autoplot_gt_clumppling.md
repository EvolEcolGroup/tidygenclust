# Plot the modes of a `gt_clumppling` object

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
draws the modes of a
[`gt_clumppling`](https://evolecolgroup.github.io/tidygenclust/dev/reference/gt_clumppling.md)
object as structure plots, for a quick inspection of the results.

## Usage

``` r
# S3 method for class 'gt_clumppling'
autoplot(
  object,
  type = c("modes", "modes_within_k", "major_modes", "all_modes"),
  group = NULL,
  k = NULL,
  ...
)
```

## Arguments

- object:

  a
  [`gt_clumppling`](https://evolecolgroup.github.io/tidygenclust/dev/reference/gt_clumppling.md)
  object

- type:

  the type of plot, one of "modes" (the default), "modes_within_k",
  "major_modes" and "all_modes" (see Details)

- group:

  an optional vector (character or factor) with the group (e.g. the
  population) of each individual, used to draw and label the boundaries
  between groups. The individuals of each group must be adjacent (see
  [`tidypopgen::gt_admix_reorder_q()`](https://evolecolgroup.github.io/tidypopgen/reference/gt_admix_reorder_q.html)).
  Defaults to `NULL` (no groups).

- k:

  for `type = "modes_within_k"`, the value of K whose modes are plotted
  (one of the values in `object$K_range`). Defaults to `NULL`; required
  for that type, ignored by the others.

- ...:

  not used (must be empty)

## Value

a `patchwork` object (a ggplot), drawn when printed

## Details

The types of plot are:

- "modes" (the default): all the modes on a grid, with one row per K and
  one column per rank of the modes, linked as a multipartite graph whose
  edges join the modes of consecutive values of K. Darker edges mean
  better alignments (lower costs); their colour scale is shown in an
  empty cell of the grid, if there is one. The number of replicates of
  each mode is given in brackets.

- "modes_within_k": the modes with K = `k`, one above the other.

- "major_modes": the major mode of each K, one above the other.

- "all_modes": all the modes, one above the other.

These plots are not customisable: for publication-ready figures, use
`ggplot2` with the ancestry proportions of the modes given by
[`tidy()`](https://evolecolgroup.github.io/tidygenclust/dev/reference/tidy_gt_clumppling.md).

## Examples

``` r
# the runs of ADMIXTURE for K = 2 to 5 of the Cape Verde example of
# clumppling, aligned into modes
capeverde <- readRDS(
  system.file("extdata", "capeverde_admix.rds", package = "tidygenclust")
)
clump_res <- gt_clumppling(capeverde, seed = 1)

# all the modes, linked by the costs of their alignment
# \donttest{
autoplot(clump_res, type = "modes")

# }

# the major mode of each K, labelled with the populations (whose
# individuals are adjacent in the Q matrices)
autoplot(clump_res, type = "major_modes", group = capeverde_pops)


# the modes with K = 3
autoplot(clump_res, type = "modes_within_k", k = 3)
```
