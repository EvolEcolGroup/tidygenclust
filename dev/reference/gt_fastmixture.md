# fastmixture algorithm for population genetics clustering

This function runs fastmixture, a python package that estimates ancestry
proportions with the model of ADMIXTURE, with accelerated EM updates on
mini-batches of loci, starting from a randomised SVD of the genotypes.
If you use this function, make sure that you cite the paper by
Santander, Refoyo Martinez and Meisner (2024).

## Usage

``` r
gt_fastmixture(
  x,
  k,
  n_runs = 1,
  threads = 1,
  seed = 42,
  iter = 1000,
  tole = 1e-09,
  batches = 32,
  supervised = NULL,
  check = 5,
  power = 11,
  chunk = 8192,
  subsample = 0.7,
  min_subsample = 50000,
  max_subsample = 5e+05,
  als_iter = 1000,
  als_tole = 1e-04,
  no_freqs = TRUE,
  random_init = FALSE,
  safety = NULL,
  cv = NULL,
  cv_tole = 1e-07
)
```

## Arguments

- x:

  either a
  [`tidypopgen::gen_tibble`](https://evolecolgroup.github.io/tidypopgen/reference/gen_tibble.html),
  or the prefix of a set of PLINK files (the path of the .bed file
  without its extension)

- k:

  the number of ancestral components (clusters), either a single value
  or a vector, each greater than 1

- n_runs:

  the number of repeats for each k value (1)

- threads:

  the number of threads to use (1)

- seed:

  the random seed (defaults to 42): a vector of length `n_runs`, with
  one seed per run (the same seeds are used for each value of `k`), or a
  single seed, used for the first run and incremented for the following
  ones

- iter:

  the maximum number of iterations (1000)

- tole:

  the tolerance: the fit stops when the log-likelihood, divided by the
  number of observed genotypes, increases by less than `tole` between
  convergence checks (1e-9). While several mini-batches are used, the
  same test halves their number instead: the fit only stops once a
  single batch is left

- batches:

  the initial number of mini-batches (32)

- supervised:

  the path of a file with the population of each individual for a
  supervised fit, one integer per line, in the order of the individuals
  of `x`: 0 for an individual whose ancestry is estimated, or the
  ancestral component (1 to `k`) of an individual whose ancestry is
  fixed (NULL, an unsupervised fit)

- check:

  the number of iterations between convergence checks (5)

- power:

  the number of power iterations of the randomised SVD (11)

- chunk:

  the number of SNPs in chunk operations (8192)

- subsample:

  the fraction of SNPs subsampled for the SVD and the ALS (0.7)

- min_subsample:

  the minimum number of SNPs subsampled for the SVD and the ALS (50000)

- max_subsample:

  the maximum number of SNPs subsampled for the SVD and the ALS (500000)

- als_iter:

  the maximum number of iterations of the alternating least squares
  (ALS) that turn the SVD into starting values (1000)

- als_tole:

  the tolerance of the ALS, on the root mean square change of P between
  iterations (1e-4)

- no_freqs:

  boolean; if `TRUE` (the default), the P matrices are not returned

- random_init:

  boolean; if `TRUE`, the fits start from random values (defaults to
  `FALSE`). By default, as in the fastmixture program, the parameters
  are initialised from a randomised SVD of the genotypes (followed by
  alternating least squares), which needs all the loci to be
  polymorphic; random starting values can take much longer to converge

- safety:

  deprecated and ignored: fastmixture turns on its safety updates by
  itself when an update is unstable

- cv:

  the number of cross-validation folds, greater than 1 (NULL, no
  cross-validation); only for unsupervised fits

- cv_tole:

  the tolerance of the fits of the cross-validation, in the same units
  as `tole` (1e-7)

## Value

an object of class `gt_admix` (see
[`tidypopgen::gt_admixture()`](https://evolecolgroup.github.io/tidypopgen/reference/gt_admixture.html)):
a list with the value of k of each run (`k`), their Q matrices (`Q`),
cross-validation errors (`cv`, if `cv` is set) and P matrices (`P`,
unless `no_freqs`), the name of the algorithm (`algorithm`) and, for a
`gen_tibble`, the ids of the individuals (`id`) and, if it is grouped,
their group (`group`). The runs are in the order of `k`, and then of the
seeds. As for
[`gt_radmix()`](https://evolecolgroup.github.io/tidygenclust/dev/reference/gt_radmix.md),
the P matrices give the frequency of the alternate allele of each locus
(for PLINK files, of the first allele in the bim file).

## Details

This function returns a `gt_admix` object that can be plotted with
`autoplot`, and tidied with `tidy` methods from the `tidypopgen`
package. Cross-validation is not performed by default (`cv = NULL`); if
you want to include cross-validation you can set `cv` to the number of
folds, a value greater than 1 (e.g. 5 for 5-fold cross-validation).
fastmixture holds out whole individuals rather than genotypes, so its
cross-validation errors can be compared between values of `k`, but not
with those of
[`gt_radmix()`](https://evolecolgroup.github.io/tidygenclust/dev/reference/gt_radmix.md)
or ADMIXTURE.

`fastmixture` is an optional tool, which is not needed by the rest of
`tidygenclust` (see
[`gt_radmix()`](https://evolecolgroup.github.io/tidygenclust/dev/reference/gt_radmix.md)
for a native implementation of the ADMIXTURE model). Install it with
`tgc_tools_install(tools = "fastmixture")`, or add it to an existing
`ctidygenclust` conda environment with
[`tgc_fastmixture_install()`](https://evolecolgroup.github.io/tidygenclust/dev/reference/tgc_fastmixture_install.md)
(only on Linux at the moment, see
[`tgc_tools_install()`](https://evolecolgroup.github.io/tidygenclust/dev/reference/tgc_tools_install.md)).

## References

Santander CG, Refoyo Martinez A, Meisner J (2024) Faster model-based
estimation of ancestry proportions. Peer Community Journal, 4, e115.
doi: https://doi.org/10.24072/pcjournal.503

## Examples

``` r
# \donttest{
# fastmixture is optional: this example only runs if it is installed (see
# tgc_tools_install(), only on Linux at the moment)
if (!is.na(tgc_tools_version()$fastmixture)) {
  # the lizard Anolis punctatus, an example dataset of tidypopgen
  vcf_path <- system.file("extdata", "anolis",
    "punctatus_t70_s10_n46_filtered.recode.vcf.gz",
    package = "tidypopgen"
  )
  anole_gt <- tidypopgen::gen_tibble(vcf_path,
    quiet = TRUE, backingfile = tempfile("anolis_")
  )
  anole_fm <- gt_fastmixture(anole_gt, k = 2:3, seed = 1)
  anole_fm$Q[[2]]

  # choose K by cross-validation
  anole_fm_cv <- gt_fastmixture(anole_gt, k = 2:4, seed = 1, cv = 5)
  autoplot(anole_fm_cv, type = "cv")
}

# }
```
