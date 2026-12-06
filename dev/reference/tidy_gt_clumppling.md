# Tidy a `gt_clumppling` object

Extract the modes of a
[`gt_clumppling`](https://evolecolgroup.github.io/tidygenclust/dev/reference/gt_clumppling.md)
object, or their ancestry proportions, as tibbles.

## Usage

``` r
# S3 method for class 'gt_clumppling'
tidy(
  x,
  matrix = c("modes", "major_modes", "Q_modes", "q_modes", "Q_major_modes",
    "q_major_modes"),
  ...
)
```

## Arguments

- x:

  a
  [`gt_clumppling`](https://evolecolgroup.github.io/tidygenclust/dev/reference/gt_clumppling.md)
  object

- matrix:

  the information to extract, one of "modes" (the default, all the
  modes), "major_modes" (the major mode of each K), "Q_modes" (or
  "q_modes", the ancestry proportions of all the modes) and
  "Q_major_modes" (or "q_major_modes", those of the major modes)

- ...:

  not used (must be empty)

## Value

for "modes" and "major_modes", a
[tibble::tibble](https://tibble.tidyverse.org/reference/tibble.html)
with the K (`k`), the rank within K (`m`) and the label (`label`) of
each mode. For "Q_modes" and "Q_major_modes", a list of tibbles named
after the modes, each with one row per individual and cluster: the index
of the individual (`id`), the cluster (`q`, as text) and the ancestry
proportion (`percentage`, between 0 and 1).

## Details

Modes are labelled by their K and their rank within K (e.g. "K3M2" is
the second mode with K = 3). Modes are ranked by decreasing number of
replicates, so that mode 1 is the major mode of each K.

## Examples

``` r
# the runs of ADMIXTURE for K = 2 to 5 of the Cape Verde example of
# clumppling, aligned into modes
capeverde <- readRDS(
  system.file("extdata", "capeverde_admix.rds", package = "tidygenclust")
)
clump_res <- gt_clumppling(capeverde, seed = 1)

# the modes, with their K, their rank within K and their label
tidy(clump_res, matrix = "modes")
#> # A tibble: 7 × 3
#>       k     m label
#>   <dbl> <dbl> <chr>
#> 1     2     1 K2M1 
#> 2     3     1 K3M1 
#> 3     4     1 K4M1 
#> 4     4     2 K4M2 
#> 5     5     1 K5M1 
#> 6     5     2 K5M2 
#> 7     5     3 K5M3 

# the ancestry proportions of the major modes, one tibble per mode
q_major <- tidy(clump_res, matrix = "Q_major_modes")
names(q_major)
#> [1] "K2M1" "K3M1" "K4M1" "K5M1"
q_major[["K3M1"]]
#> # A tibble: 1,197 × 3
#>       id q     percentage
#>    <int> <chr>      <dbl>
#>  1     1 1      1.000    
#>  2     1 2      0.0000100
#>  3     1 3      0.0000100
#>  4     2 1      1.000    
#>  5     2 2      0.0000100
#>  6     2 3      0.0000100
#>  7     3 1      1.000    
#>  8     3 2      0.0000100
#>  9     3 3      0.0000100
#> 10     4 1      1.000    
#> # ℹ 1,187 more rows
```
