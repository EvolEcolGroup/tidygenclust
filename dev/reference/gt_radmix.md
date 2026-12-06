# Estimate ancestry proportions with the ADMIXTURE method

Estimates the ancestry proportions of individuals (Q) and the allele
frequencies of the ancestral populations (P) by maximum likelihood under
the ADMIXTURE model, with the algorithm of ADMIXTURE (Alexander et al.
2009; Alexander and Lange 2011), implemented in C++ and multithreaded
with OpenMP. It also offers the cross-validation of ADMIXTURE to choose
`k`, supervised analyses, fixed Q or P (e.g. to project individuals onto
a reference panel), starts from a singular value decomposition (SVD) of
the genotypes, pseudohaploid data, data larger than the memory and, for
genotype likelihoods given by another package (see
[`gt_radmix_data()`](https://evolecolgroup.github.io/tidygenclust/dev/reference/gt_radmix_data.md)),
the model of NGSadmix (Skotte et al. 2013). If you use this function,
please cite Alexander et al. (2009) for the method, and, if you use
cross-validation, Alexander and Lange (2011); with genotype likelihoods,
also cite Skotte et al. (2013).

## Usage

``` r
gt_radmix(
  x,
  k,
  n_runs = 1,
  seed = NULL,
  max_iter = 1000,
  rtol = 1e-08,
  step_tol = NULL,
  n_em_iter = 5,
  n_qn = 3,
  gl_curvature = c("complete", "observed"),
  init = c("random", "svd", "svd_block"),
  svd_power = 3,
  svd_scores = c("simple", "least_squares", "plink"),
  init_q = NULL,
  init_p = NULL,
  fix_q = FALSE,
  fix_p = FALSE,
  supervised = NULL,
  use_imputed = FALSE,
  crossval = FALSE,
  n_folds = 5,
  cv_max_iter = max_iter,
  cv_rtol = max(rtol, 1e-07),
  n_cores = 1,
  verbose = FALSE
)
```

## Arguments

- x:

  a
  [`tidypopgen::gen_tibble`](https://evolecolgroup.github.io/tidypopgen/reference/gen_tibble.html)
  (possibly grouped), or genotype likelihoods from another package (see
  "Genotype likelihoods" in the details)

- k:

  an integer vector giving the number(s) of ancestral populations

- n_runs:

  the number of runs for each value of `k` (defaults to 1)

- seed:

  the seeds of the runs: a vector of length `n_runs` (the same seeds are
  used for each `k`) or of length `n_runs * length(k)`; the state of the
  global random number generator is then restored on exit. Defaults to
  `NULL`, to draw from (and advance) the global generator

- max_iter:

  the maximum number of iterations (defaults to 1000; 0 returns the
  starting values, after any EM priming)

- rtol:

  the convergence threshold on the relative change in log-likelihood
  between iterations (defaults to 1e-8; see "Algorithm" in the details)

- step_tol:

  optional second convergence threshold (e.g. 1e-4), on the largest
  change of any ancestry proportion or allele frequency in the first
  round of block updates of an iteration: the fit then stops only when
  both thresholds are met. Defaults to `NULL`, to stop on `rtol` alone;
  not used by the refits of cross-validation

- n_em_iter:

  the number of EM iterations that prime a random start (defaults to 5,
  as in ADMIXTURE); not used with the starts from the SVD, nor when both
  `init_q` and `init_p` are given

- n_qn:

  the number of secant pairs used by the quasi-Newton acceleration
  (defaults to 3, as in ADMIXTURE)

- gl_curvature:

  the curvature of the Newton steps for genotype likelihoods:
  `"complete"` (the default), that of the expected log-likelihood of the
  genotypes, or `"observed"`, that of the log-likelihood itself
  (floored), usually faster on low-depth data. Not used with genotypes,
  for which the two are the same

- init:

  how the starting values of each run are chosen: `"random"` (the
  default), random values primed by `n_em_iter` EM iterations, as in
  ADMIXTURE; `"svd"`, from a truncated SVD of the genotypes computed by
  [`tidypopgen::gt_pca()`](https://evolecolgroup.github.io/tidypopgen/reference/gt_pca.html);
  or `"svd_block"`, from a randomised SVD computed by passes over the
  genotypes. The starts from an SVD cannot be combined with `init_q`,
  `init_p` or `supervised` (see "Starting values from the SVD" in the
  details)

- svd_power:

  the number of power iterations of the randomised SVD of
  `init = "svd_block"`, and of both SVD starts for genotype likelihoods
  (defaults to 3)

- svd_scores:

  how the scores of the individuals in the SVD are corrected for missing
  data: `"simple"` (the default), not at all; `"least_squares"`,
  refitted on the loci at which each individual has data; or `"plink"`,
  divided by its fraction of loci with data. Only with
  `init = "svd_block"`, or either SVD start for genotype likelihoods

- init_q:

  optional matrix (individuals x k) of starting ancestry proportions;
  only with a single value of `k`

- init_p:

  optional matrix (loci x k) of starting allele frequencies, as the P
  matrices returned by this function (those of
  [`tidypopgen::gt_admixture()`](https://evolecolgroup.github.io/tidypopgen/reference/gt_admixture.html)
  give the frequency of the reference allele, so use `1 - P`); only with
  a single value of `k`. Its rows are matched to the loci of `x` by
  their names if it has row names (other loci are then ignored), and by
  position otherwise

- fix_q, fix_p:

  booleans; if `TRUE`, Q (respectively P) is kept at the value given in
  `init_q` (respectively `init_p`). Default to `FALSE`; they cannot both
  be `TRUE`, nor be combined with `crossval` or `supervised`

- supervised:

  optional vector (character or factor) with one element per individual
  of `x`, for a supervised analysis: the population of each reference
  individual, whose ancestry is then fixed, and `NA` for the individuals
  to estimate. `k` must be a single value, equal to the number of
  populations

- use_imputed:

  boolean; if `TRUE`, imputed genotypes are used as if they were
  observed; otherwise they are treated as missing (the default). Not
  available for genotype likelihoods

- crossval:

  boolean; should the cross-validation error be computed (defaults to
  `FALSE`)?

- n_folds:

  the number of folds of cross-validation, at least 2 (defaults to 5, as
  in ADMIXTURE)

- cv_max_iter, cv_rtol:

  the maximum number of iterations and the convergence threshold of the
  refit of each fold in cross-validation (default to `max_iter`, and to
  1e-7, or `rtol` if it is larger). Smaller `cv_max_iter` or larger
  `cv_rtol` make cross-validation faster, but bias its errors downwards

- n_cores:

  the number of threads (defaults to 1); the results do not depend on it

- verbose:

  boolean; should progress be printed (defaults to `FALSE`)? A verbose
  fit also computes and logs the log-likelihood every 5 EM iterations of
  the priming, which leaves the estimates unchanged

## Value

an object of class `gt_admix`, a list with elements:

- `k` the number of ancestral populations of each run

- `Q` a list of
  [`tidypopgen::q_matrix()`](https://evolecolgroup.github.io/tidypopgen/reference/q_matrix.html)
  objects (individuals x k) with the ancestry proportions

- `P` a list of matrices (loci x k, with the names of the loci as row
  names) with the frequencies of the alternate allele (of `allele2` for
  genotype likelihoods)

- `log` a list with the log of each run (a character vector)

- `loglik` the log-likelihood of each run

- `converged` whether each run converged

- `cv` the cross-validation error of each run (only if `crossval` is
  `TRUE`)

- `id` the id column of `x`

- `group` the group column of `x` (only if `x` is grouped)

- `ref_pops` the reference population of each column of Q and P (only
  for a supervised analysis)

- `algorithm` `"radmix"`

The runs are ordered by `k`, then by run.

## Details

The genotypes are read directly from the backing file of the
`gen_tibble` (respecting any filtering of individuals and selection of
loci), so no intermediate PLINK file is written. Missing genotypes are
ignored in the likelihood. Only diploid and pseudohaploid `gen_tibble`s
are supported: pseudohaploid individuals (see
[`tidypopgen::gt_pseudohaploid()`](https://evolecolgroup.github.io/tidypopgen/reference/gt_pseudohaploid.html))
contribute a single allele per locus. `P` gives the frequency of the
**alternate** allele (`allele_alt` in
[`tidypopgen::show_loci()`](https://evolecolgroup.github.io/tidypopgen/reference/show_loci.html))
in each ancestral population.

The C++ code started as a port of the Julia package
[OpenADMIXTURE.jl](https://github.com/OpenMendel/OpenADMIXTURE.jl) (Ko
et al. 2023), from which its solver of the quadratic programs, its
projections, its quasi-Newton step and the structure of its fitting loop
are derived; the alternating least squares of the SVD starts are adapted
from [ADAMIXTURE](https://github.com/AI-sandbox/ADAMIXTURE) (see
`system.file("COPYRIGHTS", package = "tidygenclust")`).

### Algorithm

As in ADMIXTURE, each run starts from random values primed by
`n_em_iter` EM iterations (the EM algorithm of FRAPPE, Tang et al.
2005), unless it starts from the SVD (see below). Each iteration then
applies two rounds of block updates, each a Newton step for the ancestry
proportions of each individual given P, then for the allele frequencies
of each locus given the new Q, each step solved exactly as a small
quadratic program on its feasible set (Lange 2010). The changes made by
the block updates of the last `n_qn` iterations give a quasi-Newton step
(Zhou, Alexander and Lange 2011), which is kept only if it improves the
log-likelihood of the previous iteration (otherwise the iteration ends
with the plain block updates). All estimates are kept within \[1e-5, 1 -
1e-5\], as in ADMIXTURE.

Iterations stop when the relative change in log-likelihood falls below
`rtol` (a decrease never counts as convergence) and, if `step_tol` is
given, when the first round of block updates of the iteration changes no
estimate by more than `step_tol`. A threshold `rtol = 1e-7` takes 10-20%
less time than the default, but can stop a few log-likelihood units
short of convergence, with ancestry proportions up to about 0.05 away
from the converged ones. The log of each run (element `log` of the
result) gives, for each iteration, the log-likelihood and its relative
change, the largest change of the first round of block updates ("step"),
and the log-likelihoods of the quasi-Newton point ("QN") and of the
plain block updates ("basic", only computed when the quasi-Newton point
is rejected).

### Fixed Q or P

`init_q` and `init_p` give starting values, and with `fix_q = TRUE` or
`fix_p = TRUE`, Q or P stays at its starting value. With P fixed, e.g.
at the allele frequencies of a reference panel estimated by an earlier
run, the ancestry of each individual of `x` is estimated on its own
given them (a "projection"), so `x` can hold any number of individuals
(even a single one).

### Supervised analyses

As with ADMIXTURE's `--supervised` option, `supervised` gives the
population of some reference individuals (and `NA` for the individuals
to estimate), and each population is one of the `k` ancestral
populations, so `k` must equal their number. The ancestry proportions of
each reference individual are fixed at 1 for its population and 0 for
the others (moved inside the feasible set, to 1 - (k - 1) 1e-5 and 1e-5,
as ADMIXTURE reports); P is estimated from all the individuals, and the
ancestry of the other individuals given it. The columns of Q and P
follow the populations in the order of the levels of `supervised` if it
is a factor, or of their first appearance otherwise (the order of
ADMIXTURE's `.pop` file), and the element `ref_pops` of the result lists
them (the columns of Q keep the names `.Q1`, `.Q2`, ..., which
tidypopgen's methods expect).

Cross-validation is available: the reference individuals stay fixed in
the fit of each fold, and their genotypes belong to the folds and are
predicted like the others. `init_q` (whose rows for the reference
individuals are ignored) and `init_p` can give starting values; `fix_q`,
`fix_p` and the starts from the SVD are not available. With many
reference individuals, starting P from the allele frequencies of the
reference populations, as fastmixture does, can save iterations: pass
them as `init_p` (e.g. from
[`tidypopgen::loci_alt_freq()`](https://evolecolgroup.github.io/tidypopgen/reference/loci_alt_freq.html)
on the individuals of each population, in the order of the columns),
with `n_em_iter = 0` (the individuals to estimate then start from random
values).

### Genotype likelihoods

tidygenclust does not store genotype likelihoods: a package that does
gives them to `gt_radmix()` through a method of
[`gt_radmix_data()`](https://evolecolgroup.github.io/tidygenclust/dev/reference/gt_radmix_data.md)
for its class. Each individual has the likelihoods of its data (its
reads) given each of the three genotypes at a locus, with 0, 1 and 2
copies of `allele2`. The model is that of NGSadmix (Skotte et al. 2013):
the genotypes follow the ADMIXTURE model, with `P` the frequency of
`allele2` (often the minor allele), and the log-likelihood is
\$\$\sum\_{ij} \log \sum\_{g=0}^{2} P(D\_{ij} \| g) P(g \| x\_{ij}),\$\$
where \\x\_{ij} = \sum_k q\_{ik} p\_{kj}\\, \\P(g \| x)\\ is binomial
(Hardy-Weinberg proportions), and the likelihoods \\P(D\_{ij} \| g)\\ of
each individual are normalised to sum to 1, as in the beagle files read
by NGSadmix. Individuals without data at a locus do not contribute to
it, whereas NGSadmix counts \\\log(1/3)\\ for each of them; otherwise,
the log-likelihoods of the two programs are the same. Unlike NGSadmix,
which by default drops loci with a minor allele frequency below 0.05
(its option `-minMaf`), `gt_radmix()` uses all the loci of `x`.

The algorithm is the same as for genotypes, with the expected numbers of
copies of each allele, given the likelihoods and the current estimates,
in place of the observed ones (the EM steps are then those of NGSadmix).
By default (`gl_curvature = "complete"`), the Newton steps use the
curvature of the expected log-likelihood of the genotypes (that of the
EM algorithm), which keeps every quadratic program convex, but makes the
steps short where genotypes are uncertain. With
`gl_curvature = "observed"`, they use the curvature of the
log-likelihood itself, floored at a quarter of the complete one: on
simulated data at depths of 1-2 reads per site, fits were then about 1.5
times faster and reached maxima at least as good, but as each fit takes
a different path, a given run can reach a different maximum.
Cross-validation, supervised analyses and the starts from the SVD are
available; `use_imputed` is not.

### Starting values from the SVD

With `init = "svd"` or `init = "svd_block"`, each run starts from the
principal components of the genotypes rather than from random values, as
in ADAMIXTURE (Saurina-i-Ricos et al. 2026) and fastmixture (Santander
et al. 2024). A truncated SVD of the genotypes (centred by twice the
allele frequency f and scaled by sqrt(2 f (1 - f)), as by default in
[`tidypopgen::gt_pca()`](https://evolecolgroup.github.io/tidypopgen/reference/gt_pca.html))
with `max(k) + 5` components (so the data need more than `max(k) + 5`
individuals and loci) is computed once and shared by all the runs. For
each run, bounded alternating least squares (ALS) find Q and P whose
product approximates the allele frequencies predicted by the first
`k + 5` components, from random allele frequencies; the best of 3 such
solutions, by log-likelihood, starts the fit, without EM priming. The
ALS only uses the SVD, not the genotypes, so it is fast. Pseudohaploids
enter the SVD as homozygotes.

With `init = "svd"`, the SVD is computed by
[`tidypopgen::gt_pca()`](https://evolecolgroup.github.io/tidypopgen/reference/gt_pca.html).
Missing genotypes need no imputation there (as in PLINK 1.9, each pair
of individuals is compared over the loci genotyped in both), but a pair
of individuals without any locus genotyped in both (common with ancient
DNA of low coverage) stops it. With more than 20,000 individuals, the
SVD is randomised (`gt_pca(method = "random")`) and needs the missing
genotypes imputed first (e.g. with
[`tidypopgen::gt_impute_simple()`](https://evolecolgroup.github.io/tidypopgen/reference/gt_impute_simple.html)).
Imputed genotypes, if any, are used for the SVD, but the fit ignores
them (unless `use_imputed = TRUE`).

With `init = "svd_block"`, the SVD is a randomised SVD (Halko,
Martinsson and Tropp 2011) computed by passes over the genotypes,
without storing them, so that its memory is linear in the numbers of
individuals and loci. Missing genotypes are imputed with the mean on the
fly, so they need no imputation, whatever their pattern (imputed
genotypes are used only with `use_imputed = TRUE`, as in the fit). Its
random test matrix depends on the first value of `seed`, and `svd_power`
sets its number of power iterations (each makes the trailing components
more accurate, at the cost of two more passes over the data; the default
is enough for the leading components, those of the structure). With
genotype likelihoods, both values of `init` give this SVD, of the
posterior dosages of the genotypes (their expected numbers of copies of
`allele2`) under Hardy-Weinberg proportions with the allele frequencies
estimated from the likelihoods (emMAF, Kim et al. 2011), as in the first
step of PCAngsd (Meisner and Albrechtsen 2018); an individual without
data at a locus gets the mean dosage.

Imputing with the mean pulls the individuals with many missing genotypes
towards the centre of the SVD (by about their fraction of loci with
data), and hence their starting ancestry towards the mean of the sample.
For the SVD computed by passes over the data, `svd_scores` corrects the
scores of the individuals (their rows of U) for this, as
[`tidypopgen::predict.gt_pca()`](https://evolecolgroup.github.io/tidypopgen/reference/predict_gt_pca.html)
corrects projections: `"least_squares"` refits each individual by least
squares on the loci at which it has data (as `lsqproject` in smartpca),
at the cost of two more passes over the data, and `"plink"` divides its
scores by its fraction of loci with data (as PLINK 1.9 projects
individuals), at the cost of one. On ancient DNA, `"least_squares"` gave
starts of much higher likelihood, which converged in fewer iterations to
the same maximum. For genotype likelihoods, the loci with data are those
with reads, so the corrections do not undo the shrinkage of the
posterior dosages of individuals of low depth. By default (`"simple"`),
the scores are not corrected, as in ADAMIXTURE.

Fits from the SVD need fewer iterations (often less than half as many as
from random starts in our tests), and usually reach a good fit (though,
as from any start, not always the best one): they suit a single fit of a
large dataset, or a first exploration. However, the starts of different
runs vary little, and favour some solutions over others: to explore the
modes of the likelihood with several runs (e.g. with
[`gt_clumppling()`](https://evolecolgroup.github.io/tidygenclust/dev/reference/gt_clumppling.md)),
use random starts (the default), and do not mix runs started in the two
ways.

### Cross-validation

With `crossval = TRUE`, the cross-validation error of ADMIXTURE
(Alexander and Lange 2011) is computed for each run, to choose `k`
(lower is better; see `autoplot(type = "cv")`). The observed genotypes
are split into `n_folds` folds of roughly equal size; for each fold, the
model is refitted with the genotypes of that fold treated as missing,
and each of them is predicted by its expected value \\\mu = n \sum_k
q\_{ik} p\_{kj}\\, where \\n\\ is the number of allele copies of the
individual (1 for pseudohaploids). The error is the binomial deviance
\$\$d(g, \mu) = g \log(g / \mu) + (n - g) \log((n - g) / (n - \mu))\$\$
averaged over all the masked genotypes of all folds. Where ADMIXTURE
does not document its choices, each fold is refitted starting from the
estimates for the full data, and genotypes are assigned to folds by a
hash of their position and of a seed drawn from the random number
generator (reproducible with `seed`), so the folds differ from those of
ADMIXTURE, and the errors agree with ADMIXTURE's closely but not
exactly. Cross-validation does not change the estimates of Q and P.

With genotype likelihoods, the folds are drawn over the individuals and
loci with data, and the error of a masked individual and locus is the
deviance of its likelihoods, \$\$d = \log \max_x f(x) - \log
f(x\_{ij}),\$\$ where \\f(x) = \sum\_{g} P(D\_{ij} \| g) P(g \| x)\\ is
the likelihood of its data given a frequency \\x\\ of `allele2`,
maximised over \\x\\ in \\\[0, 1\]\\, and \\x\_{ij}\\ is the prediction
of the refitted model. For the likelihoods of a hard call, this is the
binomial deviance above (with \\n = 2\\); with uncertain genotypes, the
errors are smaller, so they can be compared across values of `k`, but
not with those of genotypes.

Each run needs `n_folds` more fits, which usually converge in a few
iterations. They stop earlier than the fit to the full data
(`cv_rtol = 1e-7`, against `rtol = 1e-8`), and can be shortened further
with `cv_max_iter` (ADAMIXTURE refits each fold with 5 iterations) or a
larger `cv_rtol`. This saves time, but biases the errors downwards, the
more so at larger `k`, as each refit starts from estimates that have
seen the masked genotypes. On `EUR_subset` (`k` = 1-6), the default
halved the cost of cross-validation, with biases (at most 2e-4) smaller
than the differences between the errors of successive values of `k`
(5e-4 to 3e-3), and did not change the value of `k` with the lowest
error. To refit each fold to convergence, set `cv_rtol = rtol`.

### Reproducibility and threads

The random starting values, the randomised SVD of `init = "svd_block"`
(and of both SVD starts for genotype likelihoods) and the folds of
cross-validation are drawn from R's random number generator, so runs are
reproducible with `seed` (or
[`set.seed()`](https://rdrr.io/r/base/Random.html)). The passes over the
data run on `n_cores` threads, with the work divided in a way that
depends only on the dimensions of the data, so the results are identical
for any `n_cores`.

On x86-64 Linux, when the package is compiled with GCC 12 or later, the
main computations are also compiled for processors with the AVX2 and FMA
instructions (most processors made since 2015), and the faster version
is chosen when the package is loaded. Results are reproducible on a
given machine, but can differ in the last digits between machines with
and without these instructions. Compiling the package with
`-DRADMIX_NO_MULTIVERSION` (e.g. added to `CXXFLAGS` in `~/.R/Makevars`)
builds only the portable version, whose results are the same on every
x86-64 machine.

### Data larger than the memory

The genotypes (or likelihoods) are read from their memory-mapped backing
file at every pass, and never copied into memory, so data larger than
the memory can be analysed. When the part of the file read by a pass is
larger than 0.8 times the memory available (on Linux, `MemAvailable` or
the limit of the control group), the passes stream it: they work on one
chunk of loci at a time, while the operating system reads the next one.
Genotypes that fit in memory, with 8,192 individuals or more, also have
some passes in chunks of loci, which is faster. The results are
identical either way. The option `tidygenclust.radmix_stream` forces
streaming on (`TRUE`) or off (`FALSE`, which also turns off the chunks
in memory), and `tidygenclust.radmix_chunk_mb` sets the size of the
chunks in MB (by default, a sixteenth of the memory available, between
16 and 256 MB, when streaming, and 64 MB in memory). Once the data are
much larger than the memory, a fit runs at the speed of the disk.

### Comparison with ADMIXTURE

The model, the log-likelihood and the algorithm are those of ADMIXTURE,
so both programs reach the same maximum likelihood estimates, up to
local optima and the convergence criterion (ADMIXTURE stops when the
log-likelihood increases by less than 1e-4 between iterations). The test
suite checks this, and that the cross-validation errors and the
supervised estimates agree, on the `EUR_subset` data of SnpArrays.jl.
Note that:

- ADMIXTURE reports the frequency of the second allele in the PLINK bim
  file, which for a `gen_tibble` is the reference allele, so its P
  matrices are 1 - P of those returned here;

- ADMIXTURE treats the autosomal genotypes of every individual as
  diploid, whereas `gt_radmix()` counts a single allele per locus for
  pseudohaploid individuals;

- `supervised` gives the populations as a vector (with `NA` for the
  individuals to estimate) instead of a `.pop` file (with `-`);

- bootstrap standard errors, available in ADMIXTURE, are not
  implemented.

## References

Alexander DH, Novembre J, Lange K (2009) Fast model-based estimation of
ancestry in unrelated individuals. Genome Research, 19(9), 1655-1664.

Alexander DH, Lange K (2011) Enhancements to the ADMIXTURE algorithm for
individual ancestry estimation. BMC Bioinformatics, 12, 246.

Zhou H, Alexander D, Lange K (2011) A quasi-Newton acceleration for
high-dimensional optimization algorithms. Statistics and Computing,
21(2), 261-273.

Tang H, Peng J, Wang P, Risch NJ (2005) Estimation of individual
admixture: analytical and study design considerations. Genetic
Epidemiology, 28(4), 289-301.

Lange K (2010) Numerical Analysis for Statisticians, 2nd edition.
Springer, New York.

Ko S, Chu BB, Peterson D, Okenwa C, Papp JC, Alexander DH, Sobel EM,
Zhou H, Lange KL (2023) Unsupervised discovery of ancestry-informative
markers and genetic admixture proportions in biobank-scale datasets. The
American Journal of Human Genetics, 110(2), 314-325.

Saurina-i-Ricos J, Mas Montserrat D, Ioannidis AG (2026) ADAMIXTURE:
adaptive first-order optimization for biobank-scale genetic clustering.
Bioinformatics, 42(Supplement_1). doi:
https://doi.org/10.1093/bioinformatics/btag236

Santander CG, Refoyo Martinez A, Meisner J (2024) Faster model-based
estimation of ancestry proportions. Peer Community Journal, 4, e115.
doi: https://doi.org/10.24072/pcjournal.503

Skotte L, Korneliussen TS, Albrechtsen A (2013) Estimating individual
admixture proportions from next generation sequencing data. Genetics,
195(3), 693-702.

Kim SY, Lohmueller KE, Albrechtsen A, Li Y, Korneliussen T, Tian G,
Grarup N, Jiang T, Andersen G, Witte D, Jorgensen T, Hansen T, Pedersen
O, Wang J, Nielsen R (2011) Estimation of allele frequency and
association mapping using next-generation sequencing data. BMC
Bioinformatics, 12, 231.

Meisner J, Albrechtsen A (2018) Inferring population structure and
admixture proportions in low-depth NGS data. Genetics, 210(2), 719-731.

Halko N, Martinsson PG, Tropp JA (2011) Finding structure with
randomness: probabilistic algorithms for constructing approximate matrix
decompositions. SIAM Review, 53(2), 217-288.

## Examples

``` r
bed_file <-
  system.file("extdata", "pop_a.bed", package = "tidypopgen")
pop_a <- tidypopgen::gen_tibble(bed_file,
  backingfile = tempfile("pop_a"),
  quiet = TRUE
)
adm <- gt_radmix(pop_a, k = 2, seed = 1)
adm$Q[[1]]
#>            .Q1       .Q2
#> [1,] 0.5051543 0.4948457
#> [2,] 0.0000100 0.9999900
#> [3,] 0.9999900 0.0000100
#> [4,] 0.0000100 0.9999900
#> [5,] 0.9999900 0.0000100
#> attr(,"class")
#> [1] "q_matrix" "matrix"   "array"   

# choose k by cross-validation
adm_cv <- gt_radmix(pop_a, k = 1:3, seed = 1, crossval = TRUE)
adm_cv$cv
#> [1] 0.8224648 1.8254380 1.1548134

# supervised analysis: the first two individuals are references of
# population "A" and the next two of population "B"; the ancestry of the
# others is estimated
pops <- rep(NA, nrow(pop_a))
pops[1:4] <- c("A", "A", "B", "B")
adm_sup <- gt_radmix(pop_a, k = 2, seed = 1, supervised = pops)
adm_sup$ref_pops
#> [1] "A" "B"
adm_sup$Q[[1]]
#>          .Q1     .Q2
#> [1,] 0.99999 0.00001
#> [2,] 0.99999 0.00001
#> [3,] 0.00001 0.99999
#> [4,] 0.00001 0.99999
#> [5,] 0.00001 0.99999
#> attr(,"class")
#> [1] "q_matrix" "matrix"   "array"   
```
