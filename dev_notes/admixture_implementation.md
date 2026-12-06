# Implementation of `gt_radmix()`

`gt_radmix()` estimates ancestry proportions (Q) and ancestral allele
frequencies (P) by maximum likelihood under the model of ADMIXTURE
(Alexander, Novembre and Lange 2009). It uses the optimisation strategy of
ADMIXTURE: block relaxation, in which Q and P are updated in turn by
constrained Newton steps, accelerated by the quasi-Newton scheme of Zhou,
Alexander and Lange (2011), after a few EM steps that prime a random start.
It offers the cross-validation of ADMIXTURE to choose K (Alexander and
Lange 2011), the supervised analyses of ADMIXTURE (individuals of known
ancestry) and, as an option, a start from a truncated singular value
decomposition (SVD) of the genotypes, as in fastmixture and ADAMIXTURE.
With genotype likelihoods, given by a package that stores them, it fits the
model of NGSadmix (Skotte, Korneliussen and Albrechtsen 2013) with the same
algorithm (section "Genotype likelihoods").

The computations are in C++, multithreaded with OpenMP, and read the
genotypes directly from the backing file of a `gen_tibble`. This document
derives the algorithm from first principles, describes how it is
implemented, and ends with the origins of the code.

## Where the code is

| File | Role |
|---|---|
| `R/gt_radmix.R` | User interface: checks the arguments, prepares the data once, loops over K and runs, assembles the `gt_admix` object |
| `R/radmix_data.R` | Builds the description of the genotypes passed to C++ (backing file, selected rows and columns, decoding table, ploidy) and the cross-validation masks |
| `R/radmix_svd.R` | The SVD start (`init = "svd"`): the factors of the SVD, and the best of several ALS solutions |
| `R/radmix_fit.R` | Thin wrapper around the C++ fitting loop |
| `R/radmix_cv.R` | Cross-validation |
| `src/radmix_fit.cpp` | The fitting loop: random start, EM priming, block updates, quasi-Newton steps, convergence |
| `src/radmix_kernels.cpp` | The passes over the genotypes: log-likelihood, deviance, EM step, gradients and Hessians, block updates |
| `src/radmix_qp_sweep.cpp` | The solver of the quadratic program of each column (sweep operator, active set) |
| `src/radmix_quasi_newton.cpp` | The quasi-Newton step |
| `src/radmix_projections.cpp` | Projections onto the simplex (Q) and the box (P) |
| `src/radmix_als.cpp` | Alternating least squares on the factors of the SVD (`init = "svd"`) |
| `src/radmix_block_svd.cpp` | The randomised SVD of `init = "svd_block"`, and of `init = "svd"` for genotype likelihoods: the allele frequencies (observed alleles, or emMAF) and the products of the standardised dosages with blocks of vectors, by passes over a view of either kind |
| `src/radmix_geno_access.h` | Read-only view of the genotypes in the backing file, with the cross-validation masks, or of a source of genotype likelihoods |
| `inst/include/tidygenclust/radmix_gl_source.h` | The C interface of a source of genotype likelihoods, for the packages that store them (`src/radmix_gl_source.cpp` is an example, used by the tests) |
| `src/radmix_exports.cpp` | The R interface of the building blocks (used by the tests, and by R for the log-likelihood, the deviance and the projections) |

The C++ files are commented in detail; this document gives the overall
picture and the reasons for the main choices.

## The model

For individual `i` and locus `j`, the genotype `g_ij` is the number of copies
of the alternate allele, out of `n_i = 2` for diploids or `n_i = 1` for
pseudohaploids. It is binomial,

```
g_ij ~ Binomial(n_i, qp_ij),    qp_ij = sum_k q_ki p_kj,
```

where `q_ki` is the proportion of the genome of individual `i` that comes from
ancestral population `k`, and `p_kj` the frequency of the alternate allele at
locus `j` in population `k`. Writing `h_ij = n_i - g_ij` for the copies of the
reference allele, the log-likelihood over the observed genotypes (missing
genotypes do not contribute, and the binomial coefficients, which do not
depend on Q or P, are dropped) is

```
L(Q, P) = sum_ij l_ij(qp_ij),    l_ij(x) = g_ij log(x) + h_ij log(1 - x).
```

It is maximised subject to each column of Q lying on the simplex
(`q_ki >= 0`, `sum_k q_ki = 1`) and each `p_kj` lying in `[0, 1]`. All
estimates are kept within `[1e-5, 1 - 1e-5]`, as in ADMIXTURE, so that `qp`
and `1 - qp` are strictly positive and the log-likelihood is always finite.

Internally, Q is stored as a K x I matrix and P as a K x J matrix,
column-major: the K values of one individual (or one locus), which are
updated together, are contiguous. Q and P are returned to R as I x K and
J x K matrices.

### Derivatives

Everything the algorithm needs comes from three per-genotype quantities. For
one genotype (dropping the indices), let

```
a  = g / qp,                     b = h / (1 - qp),
d1 = l'(qp)  = a - b,            d2 = -l''(qp) = g / qp^2 + h / (1 - qp)^2.
```

`qp_ij` is linear in the column `q_.i` (with coefficients `p_.j`) and in the
column `p_.j` (with coefficients `q_.i`), so by the chain rule

```
dL / dq_ki = sum_j d1_ij p_kj,      -d2L / dq_ki dq_k'i = sum_j d2_ij p_kj p_k'j,
dL / dp_kj = sum_i d1_ij q_ki,      -d2L / dp_kj dp_k'j = sum_i d2_ij q_ki q_k'i.
```

Three properties shape the algorithm:

- **Separability.** Given P, `L` is a sum of one term per individual, and
  given Q, of one term per locus. So with one block fixed, each column of the
  other block can be optimised on its own, with its own K x K Hessian.
- **Concavity.** `d2 >= 0`, so each negative Hessian is a sum of terms
  `d2 v v'` and is positive semi-definite: `L` is concave in each column,
  and a constrained Newton step for a column is a convex quadratic program.
- **Symmetry.** The Q and P sides have the same form, with the roles of the
  individuals and the loci swapped. The implementation shares the
  per-genotype coefficients between them; only the direction of the sums
  differs.

## The algorithm, step by step

### 1. Preparing the data (once per call)

`radmix_prepare()` gathers what the C++ code needs, without copying the
genotypes:

- the file-backed matrix (FBM) of the `gen_tibble`, one byte per genotype,
  memory-mapped;
- the FBM row of each selected individual and the FBM column of each selected
  locus. Filtering, reordering and `select_loci()` only change these indices,
  never the backing file;
- a 256-entry decoding table of the bytes (0, 1, 2 are dosages, everything
  else is missing, and the imputed codes 4-6 are used only with
  `use_imputed = TRUE`). This makes the result independent of the `code256`
  currently attached to the R object;
- the number of allele copies `n_i` of each individual (2, or 1 for
  pseudohaploids), and the factor that turns a stored dosage into a count out
  of `n_i` (pseudohaploids are stored as 0/2).

This is shared by all the runs and values of K. In C++, a `GenoView`
(`radmix_geno_access.h`) reads genotype `(i, j)` as a memory read, a table
lookup and a multiplication.

### 2. Runs

For each value of K and each run, `gt_radmix()` sets the seed (if given) and
calls the fitting loop (`radmix_fit_cpp()`). Random starting values are drawn
from R's random number generator, so `set.seed()` makes fits reproducible;
when `seed` is given, the user's random number state is restored on exit.

### 3. Starting values

There are three ways to start a fit.

**Random start (the default).** Q and P are drawn from uniform
distributions, and each column of Q is rescaled to sum to one. This is far
from the optimum, so the fit first runs `n_em_iter` (5 by default) EM steps
(section 4), which move it cheaply into a sensible region of the parameter
space. Random starts explore the modes of the likelihood, which is what the
multi-run analyses of `gt_clumppling()` need.

**Starting values given by the user** (`init_q`, `init_p`). They replace
the corresponding block after the EM priming, so that when only one block is
given the other still starts from a sensible value; with both, EM is
skipped. With `fix_q` or `fix_p`, the given block is kept fixed throughout
(e.g. to project new individuals onto the allele frequencies of a reference
panel).

**SVD start** (`init = "svd"`). Under the model, the expected allele
frequencies `Pi = P' Q` (loci x individuals) form a matrix of rank at most K.
A truncated SVD of the centred and scaled genotypes gives a low-rank
approximation of it, and alternating least squares (ALS) then looks for
non-negative factors of that approximation, which are a good start:

- the SVD (`radmix_svd_factors()`) is computed once per call, with
  `max(k) + 5` components, by `tidypopgen::gt_pca_partialSVD()`, with each
  locus centred by `2 f` and scaled by `sqrt(2 f (1 - f))`, `f` being the
  frequency of its alternate allele (monomorphic loci are left unscaled, and
  contribute nothing). It needs a `gen_tibble` without missing genotypes, or
  with imputed ones; the imputed genotypes are only used for the start. The
  factors give `Pi ~ Za Ua'`, with K + 5 components plus a column of allele
  frequencies (in `Za`) and of ones (in `Ua`);
- ALS (`radmix_als.cpp`) alternates a Q step, which for each individual
  solves a least squares problem bounded in `[0, 1]`, weighting each locus by
  the inverse of its binomial variance (`1 / max(f (1 - f), 1e-3)`,
  normalised to mean one), and a P step, which does the same for each locus
  without weights, from Q extrapolated along its last change (momentum 0.8).
  Each step only involves products with the factors, never the genotypes.
  The bounded problems share their matrix, so their unconstrained solutions
  are computed at once and used where they lie inside the box; the others
  are solved by coordinate descent. Q is then clipped to
  `[1e-5, 1 - 1e-5]` and normalised, and P clipped. ALS stops when the root
  mean square change of Q falls below 1e-4;
- three ALS solutions, from random allele frequencies, are computed, and the
  one with the highest log-likelihood (one pass over the genotypes each) is
  the start. The fit then skips EM.

K + 5 components rather than K, and the best of three ALS solutions, were
chosen in `data-raw/radmix/explore_svd_start_refined.R`: they avoid the poor
starts that the plain version gave on weakly structured data. An SVD start
typically halves the number of iterations, but it is nearly deterministic,
so repeated runs explore few modes: it is an option, for a fast single fit,
not the default. R's BLAS is limited to one thread while ALS runs: its
products are tall and skinny, and BLAS threads only competed with the OpenMP
threads.

### 4. The EM step

Each allele copy of individual `i` at locus `j` comes from one of the K
ancestral populations. Given an alternate allele, the probability that it
came from population `k` is `q_ki p_kj / qp_ij`; given a reference allele, it
is `q_ki (1 - p_kj) / (1 - qp_ij)`. The E step assigns to population `k`

```
g q_ki p_kj / qp + h q_ki (1 - p_kj) / (1 - qp) = q_ki [a p_kj + b (1 - p_kj)]
```

expected allele copies, of which `q_ki p_kj a` are alternate alleles. The M
step sets `q_ki` to the share of the allele copies of individual `i` assigned
to `k`, and `p_kj` to the share of alternate alleles among the copies at
locus `j` assigned to `k`:

```
q_new_ki = q_ki sum_j [a p_kj + b (1 - p_kj)] / (n_i J_i)
p_new_kj = A / (A + B),   A = p_kj sum_i a q_ki,   B = (1 - p_kj) sum_i b q_ki
```

This is the EM algorithm of FRAPPE (Tang et al. 2005). Summed over `k`, the
copies assigned at one locus are `a qp + b (1 - qp) = g + h = n_i`, so the
denominator `n_i J_i` (`J_i` being the number of loci observed in individual
`i`) is the sum of the numerators over `k`: normalising by that sum keeps Q
on the simplex exactly, with any pattern of missing data. Both blocks are
updated from the same Q and P, in two passes over the genotypes (one over
blocks of individuals for Q, one over blocks of loci for P). EM never
decreases the likelihood, but converges slowly, which is why it is only used
to prime random starts.

### 5. Block updates

Each iteration of the main loop applies the block-update map `F` twice: one
application updates all of Q given P, then all of P given the new Q. By
separability, every column is updated on its own, by a constrained Newton
step.

**The quadratic program.** For a column `x` (the K proportions of an
individual, or the K frequencies of a locus), with gradient `grad` and
negative Hessian `H` from the formulas above, the step `delta` maximises the
quadratic approximation of the log-likelihood,

```
maximise  grad' delta - delta' H delta / 2
subject to  0 <= x + delta <= 1    (and sum_k delta_k = 1 - sum_k x_k for Q).
```

Without the constraints the solution is the Newton step `H^-1 grad`.

**The solver** (`radmix_qp_sweep.cpp`). K is small (typically below 20)
and there are I + J problems per sweep, so each is solved exactly by a small
dense active-set method based on the sweep operator (Lange 2010), with
preallocated scratch memory and no library calls:

- a symmetric tableau bundles H, the gradient and, for Q, the sum
  constraint. Sweeping a diagonal entry brings a parameter into the Newton
  system (Gauss-Jordan elimination on one pivot, keeping the matrix
  symmetric), and the inverse sweep takes it out again, each at O(K^2) cost;
- sweeping all the parameters, and then the sum constraint, gives the Newton
  step of the problem with the equality constraint (by Lagrange
  multipliers) but without the bounds;
- the solver walks along that step until a parameter reaches a bound, fixes
  that parameter (inverse sweep), recomputes the step of the others, and
  frees again any fixed parameter whose gradient points back into the box,
  until the KKT conditions hold;
- a pivot that is not positive, or that has shrunk below 1e-8 of its
  original value while sweeping, means that H is not numerically positive
  definite: the step is then 0.

For Q, sweeping the parameters requires the K x K block to be positive
definite, whereas the constrained problem only needs H to be positive
definite on the subspace `sum_k delta_k = 0`. Since H is positive
semi-definite, `H + mu 11'` is positive definite for any `mu > 0` as soon as H
is positive definite on that subspace (for `x` with `1'x != 0`,
`x'(H + mu 11')x >= mu (1'x)^2 > 0`), and the shift does not change the
solution, as every feasible step has the same `1' delta`. The tableau uses
`mu = trace(H) / K^2`, which adds the mean eigenvalue of H along the direction
of the ones and so keeps the matrix as well conditioned as H.

A solution at a vertex of the simplex (every parameter of a column of Q on a
bound) makes the active set cycle: a parameter is freed, cannot move, is
fixed again, and so on. This is detected (a parameter fixed again right
after being freed, after a step of exactly 0), and the solver stops at once
with the right step. Its return value (0 in that case, or on failure) is
therefore not a failure signal, and the updates use the step it found
regardless.

**Projection.** The new column `x + delta` is projected onto
`{sum = 1, q >= 1e-5}` for Q (by the sort-and-threshold algorithm for the
Euclidean projection onto a simplex), or clamped to `[1e-5, 1 - 1e-5]` for P
(`radmix_projections.cpp`). This removes rounding errors and keeps every
estimate strictly inside `(0, 1)`.

**Impossible genotypes.** If a genotype is impossible under the current
estimates (`qp` of exactly 0 with `g > 0`, or 1 with `h > 0`), its
coefficients are infinite, and so is the step of its column. Such a step is
discarded: the column keeps its value for this update, the other columns
are updated, and it gets another chance at the next update, once the other
block has moved. Without this, the NaN would spread to the whole column
and, through the next updates, to the log-likelihood. This is a safeguard
only: the estimates stay within `[1e-5, 1 - 1e-5]`, and the exact 0 or 1
that an EM step can give at a monomorphic locus agrees with its genotypes.

### 6. Quasi-Newton acceleration

The maximum likelihood estimate is a fixed point of the block-update map,
`x = F(x)`, with `x = (Q, P)`. Each iteration gives `x0` (the current
estimate), `x1 = F(x0)` and `x2 = F(x1)`, hence a secant pair `u = x1 - x0`,
`v = x2 - x1`, which tells how `F` changes along `u`. With the last `n_qn`
pairs (3 by default) as the columns of U and V, the smallest matrix `M` that
satisfies the secant conditions `M U = V` is `M = V (U'U)^-1 U'`. Solving
`x = F(x0) + M (x - x0)` for the fixed point of the linear approximation of
`F`, by the Woodbury identity, gives the quasi-Newton point (Zhou, Alexander
and Lange 2011)

```
x_qn = x1 - V (U'(U - V))^-1 U'(x0 - x1).
```

Only an `n_qn` x `n_qn` system is solved, so the step costs three passes over
the parameters (the sums of the small system, the point, and its
projection; `radmix_quasi_newton.cpp`). A system that is singular to
machine precision (secant pairs become nearly collinear close to
convergence), or that is not finite, is rejected, and the step is skipped.
The point ignores the constraints, so it is projected onto the feasible set.

**Accept or reject.** The quasi-Newton point is kept if its log-likelihood
is higher than that of `x0`; otherwise the iteration ends at `x2`. The
comparison is with `x0` rather than with `x2`: a point slightly worse than
`x2` still makes progress, and tends to pay off in the following
iterations. It also means that `L(x2)` is only needed when the point is
rejected; the point is accepted in most iterations.

**Evaluating a point and starting from it in one pass.** The first block
update of an iteration, the update of Q given `x0 = (q, p)`, forms `qp` for
every genotype, which is all that the log-likelihood of `x0` needs. So
whenever the loop evaluates a point from which the next iteration may start
(the start, the quasi-Newton point, and `x2` after a rejection), it also
computes the update of Q from that point in the same pass
(`update_q_loglik()`), and the next iteration starts from it. An iteration
then costs four passes over the genotypes (three block updates and the
fused pass at the quasi-Newton point) instead of five, and five instead of
six after a rejection. The update is identical to that of a separate pass,
and the log-likelihood differs from that of `loglik()` only by rounding (the
same terms, added up in another order, still independent of the number of
threads). The update computed with the last log-likelihood of a fit (at
convergence) or with a rejected point is wasted; it is not computed after
the last iteration allowed (`max_iter`), nor when Q is fixed.

### 7. Convergence

The loop stops when the relative change in log-likelihood over an iteration
falls below `rtol` (1e-8 by default), or after `max_iter` iterations (1000).
A NaN change (e.g. with no observed genotype) never counts as convergence.

### 8. Cross-validation (optional)

With `crossval = TRUE`, the cross-validation error of ADMIXTURE (Alexander and
Lange 2011) is computed after the main fit, so the main estimates are the
same with or without it. The observed genotypes are split into `n_folds`
folds (5 by default). For each fold:

1. The model is refitted without the genotypes of that fold, through a
   "training" view of the genotypes, which hides them from every pass
   exactly as if they were missing. The fit starts from the estimates for
   the full data (a warm start, as in fastmixture), without EM: they are
   close to the optimum without the fold, so each fold converges in a few
   iterations. A refit stops at a relative change of the log-likelihood
   of 1e-7 (`cv_rtol`, or `rtol` if larger), looser than the main fit's
   1e-8: the start has seen the held-out genotypes, so a refit stopped
   early predicts them too well, and its error is biased downwards, but
   at 1e-7 the bias stays below 2e-4 (EUR_subset, K = 1-6) while the
   cost of cross-validation halves where refits are slow (decided on
   15 Nov 2026 from the desktop runs, see `radmix_performance.md`).
   `cv_max_iter` and a larger `cv_rtol` shorten the refits further, and
   `cv_rtol = rtol` refits to convergence.
2. The genotypes of the fold are predicted by `mu = n qp`, through a
   "held-out" view that shows only them.
3. The binomial deviance of those genotypes is summed:
   ```
   d(g, mu) = g log(g / mu) + (n - g) log((n - g) / (n - mu))
   ```
   with `0 log 0 = 0` (ADMIXTURE gives this formula for diploids).

The error is the deviance averaged over all the held-out genotypes of all the
folds. The fold of a genotype is computed from a hash (the splitmix64
finaliser) of a seed and the position of the genotype, modulo the number of
folds. This is thread safe and gives the same folds for the same seed;
folds are of roughly equal size, and genotypes that are already missing
belong to no fold. The fit of a fold evaluates the hash once per genotype,
before its first pass, and keeps which genotypes are visible as a bit mask
(one bit per genotype, 1/8 of the size of the genotypes; e.g. 18 MB for the
HGDP of 1043 x 130,943, 87 MB for 1043 x 642,794), so that its passes read
one 64-bit word per slice of 64 individuals instead of hashing every
genotype. Beyond 1 GiB of mask (8.6e9 genotypes), the passes hash instead.
The results are the same either way; the held-out view, used once per fold,
always hashes. The seed is drawn from the random number
generator after the main fit, whose state is then restored. ADMIXTURE's own
random partition cannot be reproduced (its source code is not available), so
the errors agree with ADMIXTURE's statistically, not exactly.

### 9. Supervised analyses (optional)

With `supervised` (ADMIXTURE's `--supervised`), some individuals are
references of known populations, and each of the K ancestral populations is
one of these populations (K must equal their number, as in ADMIXTURE). The
ancestry proportions of a reference individual are fixed at the indicator
of its population, projected onto the feasible set like any other fixed
value: `1 - (K - 1) 1e-5` for its population and `1e-5` for the others,
which are the values that ADMIXTURE reports. P and the ancestry of the
other individuals are estimated by maximum likelihood with the references
fixed. Each column of Q and P is one population, in the order of first
appearance of the labels (ADMIXTURE's order for its `.pop` file; checked
empirically, with labels whose first appearance and alphabetical orders
differ), or of the levels of a factor; `ref_pops` in the result records it.

`radmix_check_supervised()` (`R/gt_radmix.R`) validates the labels and
builds an I x K matrix with the fixed values of the references (and NA for
the others), which `radmix_fit_cpp()` turns into a mask of fixed
individuals:

- the references are set to their fixed values right after the random
  start (the values drawn for them are discarded, so the draws of the
  others do not move), before EM, so that EM estimates P from them;
- EM and the Q block updates copy their columns instead of updating them
  (`radmix_kernels.h`, "Fixed individuals"); P is updated from all the
  individuals;
- the quasi-Newton step leaves them unchanged (u = v = 0), but its
  projection could move them by rounding errors, so they are restored
  exactly after it, as a fixed Q block is;
- `init_q` gives the start of the other individuals (its rows for the
  references are replaced by their fixed values), and `init_p` that of P;
  `fix_q`, `fix_p` and the SVD start (whose clusters come in an arbitrary
  order) are not available;
- cross-validation (which ADMIXTURE allows with `--supervised`) keeps the
  references fixed in the fit of each fold; their held-out genotypes are
  predicted, and count in the error, like the others.

**Skipping the references.** The ancestry of a reference is never updated,
so the Q-side passes (EM and the Q block updates) skip it entirely: they
build the list of the free individuals, transpose only their columns of Q
(a "compact" transpose), and work on blocks of 64 consecutive entries of
that list rather than of 64 consecutive individuals. A slice of free
individuals that are consecutive rows of the backing file takes the fast
path; otherwise their bytes are read from the column of the locus through
their rows (and decoded with the same tables), or, with pseudohaploids,
through the general path. The sums of
each free individual are the same as without the mask (the same terms,
added in the same order). Neither the sums nor the quadratic programs of the
references are computed; the P-side passes and the log-likelihood still read
every genotype. With references the bulk of the individuals, a supervised
fit is therefore cheaper per iteration than an unsupervised one (the Q side
is about half of the work of the block updates).

**The fused pass of supervised fits.** A supervised fit uses the fused
pass ("Evaluating a point and starting from it in one pass") too, split in
two Q-side passes over disjoint individuals, so that each genotype is still
read once: the free individuals get their Newton update and the
log-likelihood of their genotypes (`q_side()` with NEWTON and LOGLIK over
the list of free individuals), and the references only the log-likelihood
of theirs (`q_side()` with LOGLIK alone, over the list of references:
`accum_q_block()` then computes qp, the genotypes and the log-likelihood of
each slice, and no sums), and the two are added (`update_q_loglik()` with
the mask). An accepted iteration then costs 4 passes instead of 5 (2 of
them over the free individuals only), with the same estimates (Q and P
bit-identical to the separate passes) and the log-likelihoods up to
rounding. Fits take 0.88-0.89 of the time on the HGDP, with 139 or 660
references, on 1 and 8 threads (`radmix_performance.md`). The alternative,
the fused pass over every individual followed by restoring the references
(their Newton updates computed and discarded), gained as much with 139
references but nothing with 660, as it pays for the sums of the
references. Added on 18 Nov 2026 (branch `radmix_extensions`); before, a
supervised fit computed the log-likelihood with a pass of its own (5 passes
per iteration).

**Genotype likelihoods.** Supervised analyses also work with genotype
likelihoods: the free individuals of a slice are read from the source
through their index, a run of consecutive individuals in one call (as
without references) and scattered ones one at a time (`slice_gl()`), and
everything else is the same. The tests compare a supervised fit of the
likelihoods of hard calls with the same fit of the genotypes
(`test_gt_radmix.R`), and the Q side with and without fixed individuals
(`test_radmix_kernels.R`). Added when the branches `newspeed` and
`supervised` were ported onto `dev` (15 Nov 2026), after #35; there is no
reference program to compare with (NGSadmix has no supervised mode).

## How the passes over the genotypes are organised

Every pass reads the whole genotype matrix, so the number of passes and
their cost determine the run time on large data. A fit makes `n_em_iter`
EM steps (two passes each), one pass for the starting log-likelihood (and
the first update of Q), and four passes per iteration (five after a
rejected quasi-Newton step), see "Evaluating a point and starting from it
in one pass" above.

### Data access

The backing file is memory-mapped, and read through the row and column
indices of the current selection, so filtering individuals or selecting loci
costs nothing, and nothing is exported to a PLINK file. The genotypes are
stored individuals x loci, column-major, so the genotypes of consecutive
individuals at one locus are adjacent bytes. When the individuals of a slice
(below) are adjacent rows of the backing file and decoded alike (no
pseudohaploids), their bytes are read directly and decoded with two tables
giving `g` and `h` (0 for missing); otherwise each genotype goes through the
row index, the decoding table and the ploidy scale. With a cross-validation
view, hidden genotypes are zeroed by multiplying rather than by a branch,
which would be mispredicted (they are spread at random). The fit of a fold
reads their visibility from its bit mask (see section 8), one word per
slice; without the mask, the fold hash runs for every genotype in every
pass, and is kept cheap (the remainder by the number of folds uses
compile-time constants for 2 to 10 folds, a multiplication instead of a
64-bit division), but such a pass costs about 1.5 times a plain pass.

### Slices and coefficients

The unit of work is a *slice*: one locus and up to 64 individuals. For each
slice, `qp` is computed for all its individuals with unit-stride loops over
a transposed copy of Q (made once per pass); the genotypes are decoded in a
separate loop (the only one with table lookups); and the coefficients (`a`
and `b` for EM, `d1` and `d2` for the Newton updates) are computed without
branches. A missing genotype has `g = h = 0`, so it drops out of every sum
without a test, and terms with a zero count are computed as 0 (by dividing
the count by 1 instead of `qp`), so that `qp` of exactly 0 or 1 does not give
`0/0`. These loops vectorise. `d1` and `d2` take two divisions rather than
four (`rx = 1 / qp`, `a = g rx`, `a rx = g / qp^2`).

### Accumulation

- **Q side** (one sum per individual): a block of 64 individuals is
  streamed over the loci, with one accumulator vector of length 64 per
  gradient entry and per entry of the Hessians, so that each update is a
  unit-stride loop over the individuals of the slice. The products
  `p_kj p_k'j` do not depend on the individual, so they are computed once
  per locus.
- **P side** (one sum per locus): for a block of 64 loci, each sum is a dot
  product over the individuals of the slice, while the 64 x K corner of Q
  stays in the L1 cache.
- **Two loci at a time.** The coefficients of two loci are computed first,
  and each accumulator is then read and written once for both, which halves
  the memory traffic of the accumulators (the accumulation is limited by
  loads and stores rather than arithmetic; 6-14% faster). A range with an
  odd number of loci is padded with a locus whose coefficients are zero.
- **Half Hessians.** Only the K (K + 1) / 2 entries of each symmetric
  Hessian with `k' >= k` are accumulated; the others are filled in at the
  end.
- **Hessians never stored.** Each thread accumulates the gradients and
  Hessians of one block of individuals (or loci) into thread-local buffers,
  and solves their quadratic programs straight away. The array of the
  Hessians of all the loci (K times the size of P) is never allocated, and
  each Hessian is used while it is in cache.

### The log-likelihood

For a hard call, the contribution of a genotype is `log(z)` with
`z = qp^g (1 - qp)^h`, which can be computed without logarithms or branches
(a polynomial in `g` and `h`). Within a slice of 64 individuals, the `z` of
8 genotypes are multiplied together, in 8 interleaved products that
vectorise, before taking a single logarithm: 8 logarithms per 64 genotypes
instead of up to 128. Each factor is at least 1e-30, so a product of 8 cannot
underflow; dosages and the rare `z` below 1e-30 (including `z = 0`, which
correctly gives `-Inf`) use the direct formula.

### Parallelism and determinism

Work is split into tiles of 64 individuals x 64 loci. Q-side work is
parallelised over blocks of individuals and P-side work over blocks of loci,
so each thread writes its own output columns: there are no races and no
reductions across threads. The scalar sums (log-likelihood, deviance) keep
one partial sum per block of loci, added up in order, and the long inner
products of the quasi-Newton step are split into chunks of fixed size, added
up in order.

With few individuals there are few blocks of 64 (379 individuals give 6, 50
individuals a single one), which cannot keep many threads busy, and
population genetic data often have tens to hundreds of individuals and many
loci. When there are fewer than 32 blocks, the Q side therefore also splits
the loci into segments (of at least 256 loci), and each (block, segment) pair
is a separate task; the partial sums of the segments are added up in order.

Block and segment boundaries depend only on the dimensions of the data,
never on the number of threads, and each block is processed start to finish
by one thread, so the estimates are bit-identical for any `n_cores`.

### Instruction sets

R compiles packages for the baseline x86-64 instruction set (SSE2, no fused
multiply-add). On x86-64 Linux with GCC 12 or later, the two accumulation
functions, which hold the hot loops, are also compiled for the x86-64-v3
level (AVX2 and FMA), and the version that suits the processor is chosen
when the package is loaded; this makes the block updates and EM steps
15-30% faster. The two versions can differ by rounding, so results are
reproducible on a given machine but not bit-identical across machines;
compiling with `-DRADMIX_NO_MULTIVERSION` builds only the baseline version.
The log-likelihood is not multiversioned (its AVX2 version was slower).

### Memory

The whole fitting loop runs in C++, and every estimate lives in a buffer
allocated at the start of the fit: `x0`, `x1`, `x2` and the `2 n_qn` secant
vectors, i.e. `3 + 2 n_qn` copies of the K (I + J) parameters (9 with the
default `n_qn = 3`). The quasi-Newton point overwrites `x0`, which is no
longer needed once the secant pair is stored, and accepting an estimate
swaps buffers rather than copying them. Each pass also makes a transposed
copy of Q (K x I), and each thread small buffers of the size of a tile.

## Genotype likelihoods

With low-depth sequencing data, genotypes are uncertain, and the
likelihoods of each individual's reads given the three genotypes at each
locus are used instead. `gt_radmix()` then fits the model of NGSadmix
(Skotte et al. 2013): the ADMIXTURE model for the unobserved genotypes,
with `p_kj` the frequency of `allele2` (often the minor allele), and the
log-likelihood

```
L(Q, P) = sum_ij log f_ij(qp_ij),
f(x) = (1 - x)^2 + 2 e1 x (1 - x) + e2 x^2,
```

where `(1, e1, e2)` are the likelihoods of 0, 1 and 2 copies of
`allele2`, up to a constant factor per individual and locus.

**Bounds (decided 2026-11-20, Andrea).** Estimates from likelihoods are
kept within the same `[1e-5, 1 - 1e-5]` as those from genotypes, not
NGSadmix's `1e-9`: one set of bounds for both kinds of data. The cost is a
log-likelihood about 1e-6 (relative) below NGSadmix's on data with many
estimates at the bounds (`data-raw/radmix/gl/REPORT.md`).

### The same algorithm, with expected allele counts

Every pass of the algorithm is built from the counts `g` and `h` of the two
alleles (section "Derivatives"). With likelihoods, the passes use their
expected values given the data and the current `qp`:

```
w0 = (1 - x)^2,  w1 = 2 e1 x (1 - x),  w2 = e2 x^2,  f = w0 + w1 + w2,
g = (w1 + 2 w2) / f,   h = (2 w0 + w1) / f      (g + h = 2).
```

This single substitution (`slice_gl()` in `src/radmix_kernels.cpp`, called
by `slice_geno()`) gives:

- **the EM step of NGSadmix**: the E step now covers both the genotypes and
  the ancestry of each allele copy, and `em()` is unchanged;
- **exact gradients**: `d1 = g / x - h / (1 - x) = f'(x) / f(x)` is the
  derivative of `log f(x)` (both equal
  `[2 e1 (1 - 2x) + 2 e2 x - 2 (1 - x)] / f`), so the gradients of the block
  updates are those of `L`;
- **positive semi-definite Hessians**: `d2 = g / x^2 + h / (1 - x)^2 >= 0` is
  the curvature of the expected log-likelihood of the genotypes (the
  function that an EM step maximises), not of `log f(x)`. The latter is not
  concave in `x`: its negative second derivative is `d2` minus the variance
  of the score of the genotype (the missing information, Louis 1982), and
  can be negative, which would make the quadratic programs non-convex (the
  solver then returns a zero step, section 5). Each block update is
  therefore a Newton step on a concave function that touches `L` with the
  same gradient at the current estimates, a step between EM and Newton's
  method on `L`; the quasi-Newton step is accepted on `L` itself. A test
  checks that the Hessians of the kernels exceed those of `L` by a positive
  semi-definite matrix.

`h` is computed directly rather than as `2 - g`, which would lose precision
when `g` is close to 2. `f > 0` always (the likelihoods of a source must be
positive), and `qp` of exactly 0 or 1 gives finite counts: with
likelihoods, no genotype is impossible. An individual without data at a
locus gets `g = h = 0`, and drops out of every sum.

**The log-likelihood** (`loglik_gl_slice()`) normalises the likelihoods of
each individual to sum to 1, as in the beagle files read by NGSadmix, so
that it does not depend on the constant factor of the likelihoods:
`log(f / (1 + e1 + e2))`. Each such factor is a weighted mean of the three
genotype probabilities, far above `LOG_MIN_Z` in practice (as long as the
likelihoods are within a few tens of nats of the best), so the factors are
batched before taking logarithms, as for hard calls. NGSadmix also
counts `log(1/3)` for each individual without data, which we leave out;
otherwise the two log-likelihoods are the same (to 1e-9 in the tests).

### Data access: sources of likelihoods

tidygenclust neither stores nor decodes genotype likelihoods, and does not
depend on the packages that do. Such a package provides a method of the
exported generic `gt_radmix_data()` (`R/radmix_data.R`) for its class,
which returns a list of kind `"gl_source"`: an external pointer to a C
function that fills the likelihoods `e1` and `e2` and the indicator of data
`obs` of a block of individuals at one locus, an external pointer to the
context that the function reads, the numbers of individuals and loci, and
anything that must stay alive while the source is used (e.g. the
file-backed matrix that the context points into).
The generic takes `x` alone: `use_imputed` is an argument of the
`gen_tbl` method only, given only when it is `TRUE`, and `gt_radmix()`
itself rejects it for a `"gl_source"`. The generic is exported but
`@keywords internal`, so it is not in the pkgdown reference index.
- The interface (version 1) is a single typedef, in
  `inst/include/tidygenclust/radmix_gl_source.h`, which such a package
  copies or takes with `LinkingTo`. `GenoView` checks
  the version and the tag of the external pointer to the function, so a
  mismatch is an error rather than a crash.
- The function is called from the OpenMP threads of the kernels, so it must
  only read, never call R and never throw.
- `src/radmix_gl_source.cpp` is an example over matrices in memory, which
  the tests use, so that tidygenclust tests the likelihood kernels on its
  own.

`gt_radmix()` checks that the data describe the individuals and loci of `x`
(which label the rows of Q and of P). The same `GenoView` holds genotypes
or a source, and the fitting loop and the R wrappers are shared. The kind
of data is a template parameter (`GL`) of the functions that process
slices (`slice_geno()`, `slice_coef()`, the two accumulation functions and
`sum_slices()`), chosen once per pass by `q_side()`, `p_side()` and
`loglik()`, so that the passes over genotypes compile as they did before
likelihoods existed: testing `is_gl()` in every slice instead made them up
to 11% slower (the log-likelihood; 4% for a fit). `GenoView::gl_slice()`
calls the function of the source once per slice of up to 64 individuals.
The call is indirect, so the decoding is never inlined into the
accumulation functions, which is what they need: in a first version, in
which tidygenclust decoded the likelihoods itself (from 16-bit codes),
inlining the decoding made the passes over likelihoods about 50% slower (it
competes for registers with the accumulators); reading the same codes
through a source was then as fast as, or slightly faster than, the
decoding in tidygenclust. `slice_gl()` then computes the expected
counts in a loop that vectorises. It and `loglik_gl_slice()` are forced
inline (`RADMIX_INLINE`), so that they are compiled into the AVX2 clones
of the accumulation functions: GCC had kept them as calls to their
baseline versions, which took 17% of the cycles of a fit on likelihoods
(perf, 18 Nov 2026); inlined, fits take 0.96 of the time with tidypopgl's
current source, and 0.92 with its faster one (`radmix_performance.md`).

The cost of a pass over likelihoods depends on the source (how much it
reads per individual and locus, and how it decodes it); the expected counts
cost a division and a few multiplications more than the decoding of a
genotype. On 200 individuals and 50,000 loci (one thread), with the
example source of `src/radmix_gl_source.cpp` (three doubles per individual
and locus, in memory), a pass over likelihoods takes 1.0 (log-likelihood)
to 2.1 (update of Q) times the cycles of a pass over genotypes, and a fit
2.5 times as many, as it also needs more iterations (16 instead of 9: the
curvature of the expected log-likelihood of the genotypes, larger than
that of `L` when genotypes are uncertain, makes the Newton steps shorter).
The passes over genotypes execute the same instructions as on `dev` (0.2
to 0.6% fewer) and take at most 1.5% more cycles (counted with `perf`).
NGSadmix, on the same likelihoods and with 4 threads, is about 40 times
slower (153 iterations of its accelerated EM, against 16). The measurements
are in `data-raw/radmix/gl/REPORT.md`.

### Cross-validation

Cross-validation masks work as for genotypes (added 18 Nov 2026, branch
`radmix_extensions`): the folds are drawn over the same (i, j) (the hash, or
the bit mask of a training view), and `slice_gl()` multiplies the indicator
of data of a hidden individual and locus by 0, so that it counts as one
without data in every pass. The error of a held-out individual and locus
with data is

```
d = log max_x f(x) - log f(qp),   f(x) = (1 - x)^2 + 2 e1 x (1 - x) + e2 x^2,
```

the log-likelihood ratio of the best frequency of allele2 for that datum
alone (the "saturated" model, as g / n for a genotype) against the
prediction (`deviance_gl()`). `f` is a quadratic, `a x^2 + b x + 1` with
`a = 1 - 2 e1 + e2` and `b = 2 e1 - 2`, so its maximum on [0, 1] is at an
end (`1` or `e2`) or, when `a < 0` and the vertex `-b / (2 a)` is inside,
`1 - b^2 / (4 a)` (no cancellation, as `a < 0`). For the likelihoods of a
hard call this is ADMIXTURE's binomial deviance (maxima at x = 0, 1/2 and
1), which the tests check, together with the uncertain case against a
numerical maximisation in R; with uncertain genotypes, errors are smaller
than those of hard calls (less information per datum), so they compare
values of K, not data types. The count is the number of visible
individuals and loci with data.

Does it choose K? On simulated data (200 individuals x 20,000 loci, K = 3
admixed, 1% missing; likelihoods from reads at mean depths 1, 2 and 4 with
an error rate of 0.01; seeds 1-3), the CV error over K = 1-5 is lowest at
K = 3 in all 12 cases (genotypes and the three depths), with a margin over
K = 4 of 1.1-4.1% for likelihoods and 2.4-3.4% for genotypes (desktop,
E-cores, 18 Nov 2026; `radmix_extensions_2026-11/cv_choose_k.R` and
`cv_choose_k.csv`).

### The SVD start

`init = "svd"` works with genotype likelihoods (added 18 Nov 2026, branch
`radmix_extensions`): the SVD is that of the standardised posterior
dosages,

```
X_ij = (E[g_ij | D_ij, f_j] - 2 f_j) / sqrt(2 f_j (1 - f_j)),
E[g | D, f] = (w1 + 2 w2) / (w0 + w1 + w2)   (slice_gl()'s g with qp = f),
```

with `f_j` the frequency of allele2 estimated by EM from the likelihoods
(emMAF, Kim et al. 2011; `radmix_dosage_freq_cpp()`, from 0.25, to a change
below 1e-6), as in the first step of PCAngsd. An individual without data
gets the mean dosage (`X_ij = 0`), so no imputation is needed. X is never
stored: `radmix_block_svd_factors()` (`R/radmix_svd.R`) runs a randomised
SVD (Halko, Martinsson and Tropp 2011, algorithm 4.4: `rank + 10` vectors,
`svd_power` power iterations, 3 by default; an argument of `gt_radmix()`
since 18 Nov 2026, at Andrea's request) whose products with blocks of vectors
(`radmix_dosage_prod_cpp()`, `src/radmix_block_svd.cpp`) are passes over
the source: 8 passes, plus one for the frequencies. The factors are those
of `radmix_svd_factors()`, and the ALS starts are unchanged. The test
matrix is drawn after `set.seed(seed[1])`, so that starts are reproducible.

Accuracy: the leading (structure) components converge fast, the noise
components (k + 5 are used, k - 1 of them structure) slowly, as their
singular values are close (60 x 300 test data at depth 2: subspace error
of the first 2 components 0.0025 with 3 power iterations, 9e-5 with 5, and
0.2-0.5 for components 3-5). For hard calls the factors are those of the
genotypes (to 1e-5 with 8 power iterations), and fits from them reach the
same maximum. Not done: an EM-based PCA of the likelihoods (PCAngsd's
iterations), which would refine the dosages with the individual allele
frequencies.

Is it worth it? On simulated likelihoods (400 x 100,000, K = 3 simulated,
depth 4; desktop, 8 threads, 18 Nov 2026; tidypopgl's faster source),
against random starts with seeds 1-3: at K = 3 the SVD start costs about
0.7 s more (1.7-1.9 s against 1.0-1.2 s for a fit; 12-13 iterations
against 14-15), and reaches the same maximum (0.1-0.5 units higher); at
K = 5, where random starts take 137-246 iterations (15-29 s), the SVD
start takes 27-125 (5-16 s) and reaches higher maxima, by 5,000 to 12,000
units (`radmix_extensions_2026-11/svd_eval.R`, `svd_eval.csv`). As for
genotypes, it pays for fits that are slow from random starts.

### `init = "svd_block"` (2 Dec 2026, branch `svd_block`)

The SVD of `init = "svd"` for genotypes (`tidypopgen::gt_pca()`) fails on
ancient DNA: `method = "partial"` compares each pair of individuals over
the loci genotyped in both, and stops when a pair has none (138 pairs of
low-coverage individuals in the 5,242 of the AADR set of tidygenf's
Southern Arc article); `method = "random"` (more than 20,000 individuals)
needs complete or imputed genotypes. Decided by Andrea (2 Dec 2026):
`init = "random"` stays the default, `"svd"` keeps `gt_pca()`, and a new
`"svd_block"` gives the randomised SVD of the likelihoods for genotypes
too, with missing genotypes imputed with the mean on the fly; which of the
two SVDs gives better starts on such data needs exploring, so the user
chooses.

The plumbing is that of the likelihoods: `radmix_dosage_freq_cpp()` and
`radmix_dosage_prod_cpp()` take a view of either kind, and only the
standardised dosage of a slice of individuals at a locus differs
(`slice_x()`): for genotypes, `d = 2 g / n_i` (g out of n_i trials, so a
pseudohaploid stored 0/2 is a homozygote, as in `gt_pca()`), with f the
frequency of the observed alleles (sum g / sum n_i, one allele per
pseudohaploid), and 0 for a missing genotype; for likelihoods, the
posterior dosage as before. The R driver, `radmix_block_svd_factors()`
(formerly `radmix_gl_svd_factors()`), is shared unchanged; the likelihood
path sums in the same order as before. Memory is linear in the numbers of
individuals and loci (no relationship matrix), for any number of
individuals. For likelihoods, `"svd"` and `"svd_block"` are the same.

Tests: the products equal those of the mean-imputed standardised genotypes
built in R, with missing genotypes and pseudohaploids, on 1 and 3 threads
(identical); with complete genotypes, the factors are those of `gt_pca()`
(to 1e-5) and the fit reaches the same maximum; a pair of individuals
without loci genotyped in both stops `"svd"`, not `"svd_block"`;
reproducible, RNG state restored; the same fit as `"svd"` for likelihoods.

Mean imputation pulls individuals with many missing genotypes towards
the centre of the SVD; `svd_scores` (below, 2 Dec 2026) counters it.

First data point (2 Dec 2026, manica01, 8 P-cores): the ADMIXTURE set of
tidygenf's Southern Arc article (5,242 AADR individuals, 94%
pseudohaploid, 379,851 SNPs after tidypopgen's pseudohaploid LD pruning),
K = 8:

| start | log-likelihood | time |
|---|---|---|
| random, 5 seeds | best -281,271,057 (4 of 5 runs there) | ~8 min each |
| `"svd"` (after `gt_impute_simple()`, as `gt_pca()` fails) | -281,271,065 | ~5 min |
| `"svd_block"` | -281,216,820 | 2.8 min |

`"svd_block"` found a mode 54,000 units higher, with a different
structure: the random starts and `"svd"` give the four West Eurasian
components of Lazaridis et al. 2022 (Anatolian farmers, western/Balkan
hunter-gatherers, Iran/Caucasus, and EHG) plus African, Papuan, East Asian
and Native American; `"svd_block"` splits the Africans (Khoisan, West
African) and has no EHG component (EHG individuals: 0.65 western
hunter-gatherer, 0.25 Iran/Caucasus, 0.11 Native American). So starts
from different SVDs can reach different modes, and the better likelihood
is not the more familiar picture: one more reason to let the user choose,
and to compare starts by likelihood.

No loss for likelihoods (2 Dec 2026, manica01, 8 P-cores, -O2 installs,
A B B A A B in separate processes): simulated likelihoods of 2,000 admixed
individuals (K = 8) at 100,000 loci (5% missing genotypes, Poisson(2)
reads: 18% without reads), held by the dense example source, rank 13 + 10
oversampling, 3 power iterations. Medians (ranges within 1%), in seconds:

| step | dev (1e27d22) | `svd_block` |
|---|---|---|
| allele frequencies (EM) | 0.345 | 0.346 |
| X b | 0.324 | 0.332 |
| X' b | 0.298 | 0.278 |
| whole randomised SVD | 3.18 | 3.10 |

All results are identical to dev's. The first version of `svd_block` made
X b 20% slower (0.385 s): it read the dosage from the slice buffer
(`x[ii]`) in the loop over the columns of b, and since the compiler cannot
tell that the buffer and the accumulator do not overlap, it reloaded it
after each store; copying it to a local first (as dev did) fixed it. X' b
is faster because it now reads the likelihoods in slices of 64 individuals
rather than a whole locus at a time. The scripts are
`dev_notes/admixture_svd_block/` (`gen_gl.R` simulates, `bench_gl.R`
times one version, `compare_gl.R` compares).

### `svd_scores` (and the dropped `svd_weights`): missing data in the SVD start (2 Dec 2026, branch `svd_shrinkage`)

The problem. With mean imputation, the row of U of an individual with a
fraction c of its loci with data is about c times its row with complete
data (as a simple projection: `predict_gt_pca(project_method = "simple")`
in tidypopgen). The ALS of the start (ADAMIXTURE's, which reads only the
factors) fits P Q' to Pi = f 1' + 0.5 Z U', so such an individual's column
of Pi is about c pi_i + (1 - c) f; since f is about P times the mean
ancestry of the sample, the Q step gives it about c q_i + (1 - c) q_mean.
That alone matters little (the first iterations of the fit refit Q from
the genotypes), but the P step weighs all the individuals equally, so the
blended columns pull the ancestral frequencies towards each other, and a
group made mostly of low-coverage individuals may get no component of its
own in the start. The fit maximises the likelihood of the observed
genotypes, so only the mode reached and the speed can change, not the
estimates at a given mode.

What ADAMIXTURE does (1.9.6, `model/svd.py`, read 2 Dec 2026): a
randomised SVD with dynamic shifts (dashSVD), single precision, on PLINK's
packed genotypes; a missing genotype is 0 once centred (mean imputation,
as here), without any correction; K components, k + 10 (at least 20)
vectors, up to 5 power iterations (stopping when the leading singular
values change by less than 10%), each one pass computing X'(X Q) chunk by
chunk, orthonormalised by the eigendecomposition of the small Gram matrix;
the subspace found on the scaled genotypes, then the SVD of the centred,
unscaled genotypes within it. Its ALS (`model/als.py`) is the one adapted
here (unweighted P step, Q step weighted by 1 / f(1 - f), momentum 0.8,
best of 3 starts by log-likelihood).

Decided by Andrea (2 Dec 2026): offer the corrections as options of the
randomised SVD start, off by default, and compare them on the AADR set.

- `svd_scores = "least_squares"`: each row of U refitted by least squares
  on the loci at which the individual has data, on all the components of
  the SVD (max(k) + 5, shared by all k; with missing data the restricted
  loadings are not orthogonal, so this differs slightly from a fit on the
  first k + 5): u_i = G_i^-1 a' x_i with a = W D = z / scale the loadings
  of the standardised dosages and G_i = sum over the loci with data of
  a_j a_j' (`radmix_svd_lsq_cpp()`). One pass over the data: one task per
  slice of 64 individuals counts their loci with data, then sums a' x_i
  and, for each individual, the rank-one terms of whichever set is smaller
  (the loci with data, or those without, G_i = sum_j a_j a_j' minus their
  sum), so that the cost is sum_i min(n_obs, n_missing) r(r + 1) / 2
  (packed upper triangle), small for both moderns and low-coverage
  ancients; then a Cholesky solve (pivot below 1e-12 of the largest
  diagonal: singular). Individuals with r loci or fewer, or a singular
  G_i, keep their uncorrected row (reported in the log). With complete
  data, the scores are those of the SVD (exactly when the randomised SVD
  spans all the individuals; test).
- `svd_scores = "plink"`: each row divided by the fraction of loci with
  data (PLINK 1.9's projection); one pass that only counts.
- `svd_weights = TRUE` (dropped, see below): the P step of the ALS
  weights each individual by its number of loci with data (normalised to
  mean one): A = Q' V Q,
  b_j = Q' V Ua za_j. The unweighted P step keeps its own code (Armadillo
  computes Q Q' with a symmetric product, which rounds differently from
  the weighted one), so the defaults give the starts of earlier versions
  bit for bit. Weighting alone does not remove the blend; with the least
  squares scores it gives an unbiased fit weighted by information.
- Genotype likelihoods: the loci with data are those with reads, so the
  corrections remove the shrinkage due to loci without reads, not that of
  the posterior dosages of low-depth individuals towards 2f (PCAngsd's
  iterations, with individual allele frequencies, would; not done).

On the AADR (2 Dec 2026, manica01, 8 P-cores, 0.2.0.9001 at 42213da;
the ADMIXTURE set of tidygenf's Southern Arc article, 5,242 individuals,
94% pseudohaploid, 379,851 SNPs; seed 42 for all the SVD starts, so they
share the SVD; `admixture_svd_block/validate_svd_scores.R`, results in
`admixture_svd_block/validate_svd_2026-12-02.csv`):

| K | start | start log-lik | final log-lik | iterations | minutes |
|---|---|---|---|---|---|
| 8 | `"simple"` | -284,181,574 | -281,216,816 | 15 | 3.0 |
| 8 | `"simple"`, weights | -284,191,077 | -281,216,817 | 15 | 3.0 |
| 8 | `"least_squares"` | -282,637,956 | -281,216,862 | 12 | 2.7 |
| 8 | `"least_squares"`, weights | -282,645,950 | -281,216,818 | 16 | 3.3 |
| 8 | `"plink"` | -282,915,705 | -281,216,818 | 14 | 3.0 |
| 8 | `"plink"`, weights | -282,911,042 | -281,216,820 | 13 | 2.9 |
| 8 | random, 5 seeds (Nov) | | best -281,271,057 | | ~8 each |
| 9 | `"simple"` | -283,876,326 | -280,926,147 | 16 | 3.7 |
| 9 | `"simple"`, weights | -283,893,263 | -280,926,153 | 11 | 2.9 |
| 9 | `"least_squares"` | -282,297,087 | -280,926,154 | 11 | 3.0 |
| 9 | `"least_squares"`, weights | -282,339,689 | -280,926,159 | 11 | 2.8 |
| 9 | `"plink"` | -282,574,104 | -280,926,151 | 11 | 3.6 |
| 9 | `"plink"`, weights | -282,579,859 | -280,926,140 | 12 | 2.9 |
| 9 | random, seed 1 | | -280,781,678 | 28 | 4.6 |
| 9 | random, seed 2 | | -280,770,817 | 64 | 11.7 |
| 9 | random, seed 3 | | -280,910,158 | 29 | 4.8 |

- The corrections work as intended: the least squares scores raise the
  log-likelihood of the start by 1.5-1.6 million units (`"plink"` by
  1.3), at no visible cost; the weights change little.
- But all six SVD starts end at the same mode for each K (within 50
  units, the same components): the shrinkage does not decide the mode
  here. That mode splits the Africans (Ju|'hoan and Mbuti, Yoruba and
  Mandenka) and has no component of the steppe and Eastern
  hunter-gatherers (EHG share that of the Western hunter-gatherers, 0.65);
  at K = 9 one component is nearly empty (no population above 0.04).
- At K = 8 this mode is 54,000 units above the best of 5 random starts;
  at K = 9, 155,000 units below the best of 3 (seed 2), and below all
  three. The random starts at K = 9 give one African component, an EHG
  and steppe one (Yamnaya, Khvalynsk 0.75), and one of the Levant. So on
  these data a single SVD start does not reliably reach the best mode,
  whatever its correction; random starts stay the default, and several
  are needed.
- With the least squares scores, the iterations fall from 15 to 12
  (K = 8) and from 16 to 11 (K = 9); with the weights as well, less
  consistently (16 and 11).

Then (2 Dec 2026, Andrea's go-ahead) two changes of the ALS, to see
whether the mode comes from the start's least squares
(`admixture_svd_block/explore_als.R`, results in
`explore_als_2026-12-02_*.csv`; least squares scores, seed 42):

- 30 ALS solutions instead of 3: all in the same basin (log-likelihoods
  within 12,000 units at K = 8, 16,000 at K = 9, against 1.5 million
  gained by the scores), all with EHG in the component of the Western
  hunter-gatherers; at K = 9 every one already has the African split and
  a nearly empty component (no population above 0.08); at K = 8 the split
  comes during the fit. The fit from the best of 30 ends at the same mode
  as that from the best of 3 (K = 8: -281,216,817; K = 9:
  -280,926,139).
- Element-wise weights 1 / pi (1 - pi) in both steps (the binomial
  information of each genotype; each individual and locus then has its
  own normal equations, about 1e11 operations per step: 16-19 s per
  iteration on 8 cores, against 0.1 s), 5 iterations from each of the
  first 3 unweighted solutions. Weights from the SVD's predicted
  frequencies were worse on simulated data (log-likelihoods of the start
  3,000-6,000 units lower) and dropped; weights from the current fit
  (iteratively reweighted) lowered the start on the AADR by 130,000-
  230,000 units, and gave 2 of 3 starts at K = 9 a component of their own
  for EHG, but the best of them by log-likelihood fitted to the same mode
  (K = 8: -281,216,817; K = 9: -280,926,150). Dropped; the code is kept
  under the tag `archive/svd-als-elementwise` (456a52b), which
  `explore_als.R` needs.

So the mode is set by the SVD start as a whole, not by the shrinkage, the
number of ALS solutions or their weighting: with these data, the ALS on
the K + 5 leading components finds no EHG component, while random starts
do. Random starts stay the default, and several are needed for such data;
the SVD start is a fast, reproducible single fit, whose mode can be
better (K = 8) or worse (K = 9) than random starts.

Decided by Andrea (2 Dec 2026), from these results: keep `svd_scores`
(default `"simple"`, as ADAMIXTURE) for the PR into `dev`, and drop
`svd_weights`, which changed nothing that the scores do not. The branch
with the weights is kept under the tag `archive/svd-weights` (43a7b28),
which `validate_svd_scores.R` needs.

Not done (possible later): the fused pass per power iteration (as
ADAMIXTURE), which would cut the passes of the SVD from 9 to 6; weighting
pseudohaploids by their larger variance in the SVD.

## Numerical safeguards

None of these changes the results when the computations are well behaved:

- coefficients with a zero count are 0 even when `qp` is exactly 0 or 1;
- a Newton step that is not finite is discarded (section 5);
- the quadratic program gives up (step 0) on a pivot that is not positive or
  has shrunk below 1e-8 of its original value, never sweeps a vanishing pivot
  back in, and stops when the active set cycles at a vertex;
- the projections reset a column of Q with a non-finite value to the centre
  of the simplex, and a NaN in P to 0.5 (this should never happen, given the
  guards above);
- the quasi-Newton step is rejected if its small system is singular to
  machine precision or not finite;
- EM can return `p` of exactly 0 or 1 at monomorphic loci; the other passes
  handle it through the guards on `qp` of exactly 0 or 1.

## Validation

The test suite checks:

- every pass against a plain R implementation on dense matrices
  (`tests/testthat/helper-radmix-reference.R`), with missing data,
  pseudohaploids, unsorted rows and columns, tiles at the edges and the
  segmented Q side, and the gradients and Hessians against numerical
  derivatives;
- the quadratic program against `quadprog`, and the quasi-Newton step against
  its formula;
- that the results are identical for any number of threads;
- the estimates, log-likelihoods and cross-validation errors against stored
  results of ADMIXTURE 1.3.0 on the `EUR_subset` data of SnpArrays.jl
  (`tests/testthat/test_radmix_vs_admixture.R`), unsupervised (K = 2 to 4)
  and supervised (K = 3);
- the log-likelihood, EM step, Newton updates and full path against stored
  results of OpenADMIXTURE.jl, an independent implementation of the same
  model and of a closely related algorithm
  (`tests/testthat/test_radmix_vs_julia.R`);
- with genotype likelihoods (given by the example source of
  `src/radmix_gl_source.cpp`): every pass against the R reference, the
  gradients against numerical derivatives of `L`, and the Hessians against
  its curvature (`tests/testthat/test_radmix_kernels.R`); that likelihoods of
  hard calls, through a method of `gt_radmix_data()`, give the fit of the
  genotypes (`test_gt_radmix.R`); and the log-likelihood and estimates
  against stored results of NGSadmix (ANGSD 0.940) on simulated likelihoods
  (`test_radmix_vs_ngsadmix.R`). `data-raw/radmix/gl/` holds the
  benchmarks of the likelihoods, with a comparison of speed with NGSadmix
  (its `REPORT.md`).

`data-raw/radmix/README.md` describes how the stored results were made.

## Performance

`vignettes/articles/admixture_benchmark.Rmd` compares `gt_radmix()` with
ADMIXTURE, fastmixture, ADAMIXTURE and OpenADMIXTURE.jl on the HGDP data,
on 1 to 8 cores, with and without cross-validation and with random and SVD
starts. `dev_notes/radmix_performance.md` records the changes that made the code
faster, with their measurements, the profile and the multi-core scaling,
the ideas that were tried and rejected, and the leads for further speed;
its last section explains how to read the full reports, scripts and
results of that work, archived under the git tag
`archive/radmix-perf-verify`.

## Possible further improvements

For speed, see "Leads not pursued yet" in `dev_notes/radmix_performance.md`. For
memory:

- Store the secant pairs in single precision (saving 3 of the 9 copies of
  the parameters).
- For very large data, fit on a subset of loci and then estimate P for the
  others, one locus at a time, to bound memory.

## Origins of the code

The C++ code of `gt_radmix()` started as a port of OpenADMIXTURE.jl (Ko et
al. 2023; commit `401ac5c4056f0f6f2a7ea6ffc3af69c2b1e56fdc`), a Julia
implementation of the ADMIXTURE model and algorithm. It has since been
rewritten extensively, and its computations now differ from those of
OpenADMIXTURE.jl in many places. The main changes were:

- the derivatives of the Q block are those of the log-likelihood itself
  (OpenADMIXTURE.jl differentiates a homogeneous form of it, which gives the
  same Newton steps but twice the work for the Hessians), so that both
  blocks share the same per-genotype coefficients; and the shift `mu` of the
  quadratic programs of Q is `trace(H) / K^2`;
- the passes over the genotypes were reorganised: quadratic programs solved
  block by block, without storing the Hessians; branch-free, vectorised
  coefficients; half Hessians; two loci at a time; batched logarithms;
  two-dimensional blocking of the Q side; deterministic sums; and
  multiversioning;
- the fitting loop runs entirely in C++, with a fixed set of buffers, and
  computes the log-likelihood of `x2` only when the quasi-Newton point is
  rejected (and that of the EM steps only when it is reported);
- the EM step normalises Q by the observed allele copies of each individual,
  which keeps it on the simplex with missing data;
- pseudohaploid individuals, the cross-validation and supervised analyses
  of ADMIXTURE, the SVD start and the direct reading of the backing file of
  a `gen_tibble` were added;
- numerical safeguards were added (section "Numerical safeguards"), and the
  active-set solver stops when it cycles at a vertex;
- the selection of ancestry informative markers by sparse K-means, which is
  a central part of OpenADMIXTURE, and its GPU support were not ported.

What remains derived from other software was audited on 18 Nov 2026
against the sources (OpenADMIXTURE.jl at the commit above, ADAMIXTURE
1.8.9, fastmixture 1.3.0). Each file says so at its top, with what was
changed, and `inst/COPYRIGHTS` lists the files and reproduces the licences;
the copyright holders have the `cph` role in DESCRIPTION (Ko and Lange had
been dropped in #33 and were restored then).

| Code | Derived from | Licence |
|---|---|---|
| `sweep()`, `create_tableau()`, `qp_solve_column()` (`radmix_qp_sweep.cpp`) | translations of `sweep!()`, `create_tableau!()`, `quadratic_program!()` (OpenADMIXTURE.jl `src/qp.jl`, K. Lange's code modified by S. Ko) | MIT |
| `project_q()`, `project_p()` (`radmix_projections.cpp`) | translations of `project_q!()`, `project_p!()` (`src/projections.jl`) | MIT |
| `SecantPairs::store()`, `qn_step()` (`radmix_quasi_newton.cpp`) | `update_UV!()`, `update_QN!()` (`src/quasi_newton.jl`), computation rewritten | MIT |
| the fitting loop (`radmix_fit.cpp`) | structure of `init_em!()`, `admixture_qn!()` (`src/algorithms_outer.jl`) | MIT |
| the ALS of the SVD start (`radmix_als.cpp`, inputs in `radmix_svd_start()`) | adapted from `ALS()` of ADAMIXTURE 1.8.9 (`adamixture/model/als.py`) | BSD 3-clause, (c) 2024 Ioannidis Lab |
| `inst/python/py_rfastmixture.py` (`gt_fastmixture()`) | modified copy of fastmixture's `main.py` and `fastmixture.py` (1.3.0) | GPL-3.0-only (so this file cannot go to a later GPL) |
| the finaliser in `GenoView::fold()` | splitmix64, S. Vigna's implementation | public domain (CC0) |

Written for tidygenclust, with no code from elsewhere: the kernels
(`radmix_kernels.cpp`, the first version of which was ported from
`src/algorithms_inner.jl` and `src/loops.jl` and then replaced), the
genotype view and cross-validation, supervised analyses, genotype
likelihoods (formulas of NGSadmix, no code), the SVD factors
(`radmix_svd_factors()`), and `py_radamixture.py` (glue code that calls
ADAMIXTURE's API). Two paragraphs describing the algorithm for the paper,
and how it compares with ADMIXTURE, fastmixture, ADAMIXTURE and
OpenADMIXTURE.jl, are in `paper_methods_text.md`.

## References

Alexander DH, Novembre J, Lange K (2009) Fast model-based estimation of
ancestry in unrelated individuals. *Genome Research*, 19, 1655-1664.

Alexander DH, Lange K (2011) Enhancements to the ADMIXTURE algorithm for
individual ancestry estimation. *BMC Bioinformatics*, 12, 246.

Ko S, Chu BB, Peterson D, Okenwa C, Papp JC, Alexander DH, Sobel EM, Zhou H,
Lange KL (2023) Unsupervised discovery of ancestry-informative markers and
genetic admixture proportions in biobank-scale datasets. *The American
Journal of Human Genetics*, 110, 314-325.

Lange K (2010) *Numerical Analysis for Statisticians*, 2nd edition.
Springer.

Louis TA (1982) Finding the observed information matrix when using the EM
algorithm. *Journal of the Royal Statistical Society B*, 44, 226-233.

Skotte L, Korneliussen TS, Albrechtsen A (2013) Estimating individual
admixture proportions from next generation sequencing data. *Genetics*,
195, 693-702.

Tang H, Peng J, Wang P, Risch NJ (2005) Estimation of individual admixture:
analytical and study design considerations. *Genetic Epidemiology*, 28,
289-301.

Zhou H, Alexander D, Lange K (2011) A quasi-Newton acceleration for
high-dimensional optimization algorithms. *Statistics and Computing*, 21,
261-273.
