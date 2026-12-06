# Subset a `gt_clumppling` object

Keep some values of K (with their modes), a block of individuals, or
both, of a
[`gt_clumppling`](https://evolecolgroup.github.io/tidygenclust/dev/reference/gt_clumppling.md)
object, e.g. to plot them as an inset.

## Usage

``` r
subset_gt_clumppling(x, k = NULL, indivs = NULL)
```

## Arguments

- x:

  a
  [`gt_clumppling`](https://evolecolgroup.github.io/tidygenclust/dev/reference/gt_clumppling.md)
  object

- k:

  an optional vector of values of K to keep: values of `x$K_range` that
  follow each other in it, in increasing order (e.g. `c(17, 19)` if
  `K_range` is 17, 19 and 21). Defaults to `NULL` (all values of K).

- indivs:

  an optional vector of the indices of the individuals to keep:
  consecutive and increasing (a block of individuals, see
  [`tidypopgen::gt_admix_reorder_q()`](https://evolecolgroup.github.io/tidypopgen/reference/gt_admix_reorder_q.html)).
  Defaults to `NULL` (all individuals).

## Value

a `gt_clumppling` object with the modes of the values of K in `k` and
the individuals in `indivs`

## Details

Subsetting by individuals keeps the modes, their statistics and costs
computed on all the individuals (and
[`autoplot()`](https://evolecolgroup.github.io/tidygenclust/dev/reference/autoplot_gt_clumppling.md)
warns about it): to find the modes of a subset of individuals, subset
the `gt_admix` object and run
[`gt_clumppling()`](https://evolecolgroup.github.io/tidygenclust/dev/reference/gt_clumppling.md)
again.

## Examples

``` r
# the runs of ADMIXTURE for K = 2 to 5 of the Cape Verde example of
# clumppling, aligned into modes
capeverde <- readRDS(
  system.file("extdata", "capeverde_admix.rds", package = "tidygenclust")
)
clump_res <- gt_clumppling(capeverde, seed = 1)

# the modes with K = 3 and 4
clump_k34 <- subset_gt_clumppling(clump_res, k = c(3, 4))
autoplot(clump_k34, type = "modes")


# the Cape Verdean individuals only, e.g. for an inset (their modes are
# still those of all the individuals, and autoplot() warns about it)
cape_verdeans <- which(capeverde_pops == "Cape Verdean")
clump_cv <- subset_gt_clumppling(clump_res, indivs = cape_verdeans)
clump_cv$N
#> [1] 44
```
