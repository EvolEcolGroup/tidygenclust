#' Estimate ancestry proportions with the ADMIXTURE method
#'
#' This function estimates individual ancestry proportions (Q) and the allele
#' frequencies of the ancestral populations (P) with the method of ADMIXTURE
#' (Alexander et al. 2009), i.e. by maximum likelihood under the ADMIXTURE
#' model. It uses the optimisation strategy of ADMIXTURE: a few EM
#' iterations to prime a random start, then block-wise Newton updates of Q
#' and P, each solved as a constrained quadratic program, accelerated by the
#' quasi-Newton scheme of Zhou, Alexander and Lange (2011). It also offers
#' the cross-validation of ADMIXTURE to choose K (Alexander and Lange 2011),
#' a start from a truncated singular value decomposition (SVD) of the
#' genotypes, supervised analyses with individuals of known ancestry, and
#' support for pseudohaploid data. With genotype likelihoods (given by
#' another package, see [gt_radmix_data()]), it fits the model of NGSadmix
#' (Skotte et al. 2013), the ADMIXTURE model for low-depth sequencing data,
#' with the same algorithm. If you use this function,
#' please cite Alexander et al. (2009) for the method, and, if you use
#' cross-validation, Alexander and Lange (2011); with genotype likelihoods,
#' also cite Skotte et al. (2013).
#'
#' Genotypes are read directly from the backing file of the `gen_tibble`
#' (respecting any filtering of individuals and selection of loci), so no
#' intermediate PLINK file is written; the same holds for genotype
#' likelihoods, which the package that stores them gives to `gt_radmix()`
#' through a method of [gt_radmix_data()]. Computation is in C++, multithreaded
#' with OpenMP. The C++ code started as a port of the Julia package
#' [OpenADMIXTURE.jl](https://github.com/OpenMendel/OpenADMIXTURE.jl)
#' (Ko et al. 2023), and has since been extensively rewritten; its solver
#' of the quadratic programs, its projections, its quasi-Newton step and the
#' structure of its fitting loop are still derived from OpenADMIXTURE.jl,
#' and the alternating least squares of `init = "svd"` are adapted from
#' [ADAMIXTURE](https://github.com/AI-sandbox/ADAMIXTURE) (see the file
#' `COPYRIGHTS` of the package,
#' `system.file("COPYRIGHTS", package = "tidygenclust")`).
#'
#' @details Missing genotypes are ignored in the likelihood. Pseudohaploid
#'   individuals (see [tidypopgen::gt_pseudohaploid()]) contribute a single
#'   allele per locus. Only diploid and pseudohaploid `gen_tibble`s are
#'   supported.
#'
#'   `P` gives the frequency of the **alternate** allele (`allele_alt` in
#'   [tidypopgen::show_loci()]) in each ancestral population (for genotype
#'   likelihoods, of `allele2`, often the minor allele; see
#'   "Genotype likelihoods" below).
#'
#'   Supplying `init_p` together with `fix_p = TRUE` estimates the ancestry of
#'   new individuals given the allele frequencies of a reference panel (a
#'   "projection" analysis); the loci of `x` must then match the rows of
#'   `init_p`.
#'
#'   ## Algorithm
#'
#'   As in ADMIXTURE (Alexander et al. 2009; Alexander and Lange 2011), each
#'   run consists of:
#'   1. a random initialisation followed by a few EM iterations
#'      (`n_em_iter`; the EM algorithm of FRAPPE, Tang et al. 2005), or,
#'      with `init = "svd"` or `"svd_block"`, a start from the SVD of the
#'      genotypes (see below);
#'   2. block-wise Newton updates (block relaxation): all of Q given P (one
#'      individual at a time, on the simplex), then all of P given the new
#'      Q (one locus at a time, in the unit interval). Each Newton step is
#'      solved exactly as a small quadratic program, by an active-set method
#'      based on the sweep operator (Lange 2010);
#'   3. quasi-Newton acceleration (Zhou, Alexander and Lange 2011): each
#'      iteration applies two rounds of block updates, and the changes that
#'      they made in the last `n_qn` iterations (secant pairs) give a
#'      quasi-Newton step, which is accepted only when it improves the
#'      log-likelihood of the previous iteration (otherwise the iteration
#'      ends with the plain block updates).
#'
#'   Iterations stop when the relative change in log-likelihood falls below
#'   `rtol` (a decrease of the log-likelihood, which can happen after a
#'   rejected quasi-Newton point, never counts as convergence) and, if
#'   `step_tol` is given, when the first round of block updates of the
#'   iteration changes no ancestry proportion or allele frequency by more
#'   than `step_tol`. That change, reported in the log of each iteration as
#'   "step", shows how far the estimates still are from converged, in their
#'   own units. All estimates are kept within \[1e-5, 1 - 1e-5\], as in
#'   ADMIXTURE. The log of each run (element `log` of the result) reports the
#'   log-likelihood at each iteration, together with that of the
#'   quasi-Newton point ("QN") and that of the plain block updates
#'   ("basic"). The latter is only computed when the quasi-Newton point is
#'   rejected (otherwise it is reported as "not computed"), which saves a
#'   pass over the genotypes in most iterations.
#'
#'   A few numerical safeguards handle degenerate cases, without changing
#'   the results when the computations are well behaved: for example, a
#'   Newton step that is not finite (because a genotype is impossible under
#'   the current estimates) is discarded, and the individual or locus keeps
#'   its current value for that iteration.
#'
#'   ## Genotype likelihoods
#'
#'   With genotype likelihoods, the genotypes are not observed: each
#'   individual has the likelihoods of its data (its reads) given each of
#'   the three genotypes at a locus, with 0, 1 and 2 copies of `allele2`.
#'   tidygenclust does not store them: a package that does can provide a
#'   method of [gt_radmix_data()] for its class. The model is that of
#'   NGSadmix (Skotte et al. 2013): the genotypes follow the ADMIXTURE
#'   model, with `P` the frequency of `allele2`, and the log-likelihood is
#'   \deqn{\sum_{ij} \log \sum_{g=0}^{2} P(D_{ij} | g) P(g | x_{ij}),}{
#'   sum_ij log sum_g P(D_ij | g) P(g | x_ij),}
#'   where \eqn{x_{ij} = \sum_k q_{ik} p_{kj}}{x_ij = sum_k q_ik p_kj},
#'   \eqn{P(g | x)}{P(g | x)} is binomial (Hardy-Weinberg proportions), and
#'   the likelihoods \eqn{P(D_{ij} | g)}{P(D_ij | g)} of each individual are
#'   normalised to sum to 1, as in the beagle files read by NGSadmix.
#'   Individuals without data at a locus do not contribute to it, whereas
#'   NGSadmix counts \eqn{\log(1/3)}{log(1/3)} for each of them (they have
#'   three equal likelihoods): otherwise, the log-likelihoods of the two
#'   programs are the same.
#'
#'   The algorithm is the same as for genotypes: every step uses the
#'   expected numbers of copies of each allele given the likelihoods and the
#'   current estimates in place of the observed ones. EM steps are then
#'   those of NGSadmix, and the gradients of the block updates are exact; as
#'   the log-likelihood of genotype likelihoods is not concave in each block,
#'   the Newton steps use by default the curvature of the expected
#'   log-likelihood of the genotypes (that of the EM algorithm), which keeps
#'   every quadratic program convex. That curvature exceeds the curvature of
#'   the log-likelihood itself by the missing information (the uncertainty
#'   about the genotypes), so the steps are short where genotypes are
#'   uncertain. With `gl_curvature = "observed"`, the Newton steps use the
#'   curvature of the log-likelihood instead, floored at a quarter of the
#'   complete one for each individual and locus (which keeps the programs
#'   convex). On simulated data at depths of 1-2 reads per site, with K
#'   from 3 to 10, this made fits about 1.5 times faster (fewer
#'   iterations, at the same cost each), and the fits reached maxima at
#'   least as good; as it changes the path of each fit, the maxima found by
#'   a given run can differ. The quasi-Newton steps are accepted on the
#'   log-likelihood above. Cross-validation (`crossval`) is available (see
#'   "Cross-validation"), and so are starts from the SVD (`init = "svd"` or
#'   `"svd_block"`, which are the same for genotype likelihoods):
#'   the SVD is then that of the posterior dosages of the genotypes (their
#'   expected numbers of copies of `allele2`) under Hardy-Weinberg
#'   proportions with the allele frequencies estimated from the likelihoods
#'   (emMAF, Kim et al. 2011), as in the first step of PCAngsd (Meisner and
#'   Albrechtsen 2018), computed by a randomised SVD (Halko et al. 2011)
#'   whose products are passes over the likelihoods; individuals without
#'   data at a locus get the mean dosage. `use_imputed` is not available
#'   for genotype likelihoods. Unlike NGSadmix, which by default drops loci
#'   with a minor allele frequency below 0.05 (its option `-minMaf`),
#'   `gt_radmix()` uses all the loci of `x`: select them beforehand if
#'   needed.
#'
#'   ## Supervised analyses
#'
#'   As with ADMIXTURE's `--supervised` option, the ancestry of some
#'   individuals can be given rather than estimated: `supervised` gives the
#'   population of each of these reference individuals (and `NA` for the
#'   individuals to estimate), and each population is one of the `k`
#'   ancestral populations, so `k` must equal the number of populations in
#'   `supervised`. The ancestry proportions of each reference individual
#'   are fixed at 1 for its population and 0 for the others (moved inside
#'   the feasible set like every estimate, i.e. 1 - (k - 1) 1e-5 and 1e-5,
#'   as reported by ADMIXTURE); the allele frequencies of the ancestral
#'   populations (P) are estimated from all the individuals, and the ancestry
#'   of the other individuals is estimated given them. Each column of Q and
#'   P is one reference population: in the order of the levels of
#'   `supervised` if it is a factor, or of their first appearance otherwise
#'   (the order used by ADMIXTURE for the populations of its `.pop` file).
#'   The populations are listed in the element `ref_pops` of the result (the
#'   columns of Q keep the names `.Q1`, `.Q2`, ..., which tidypopgen's
#'   methods expect).
#'
#'   The fit is the same as in an unsupervised analysis (random start, EM
#'   priming, block updates and quasi-Newton steps), with the reference
#'   individuals fixed from the start; their ancestry proportions are never
#'   updated, and the passes over the genotypes skip the work that only
#'   serves them, so a supervised fit with many reference individuals is
#'   faster than an unsupervised one. Cross-validation (`crossval = TRUE`)
#'   is available, as in ADMIXTURE: the reference individuals stay fixed in
#'   the fit of each fold, and their genotypes belong to the folds and are
#'   predicted like the others (ADMIXTURE does not document this detail).
#'   `init_q` (whose rows for the reference individuals are ignored) and
#'   `init_p` can give starting values; `fix_q`, `fix_p` and the starts from
#'   an SVD cannot be combined with `supervised`. Supervised analyses are also
#'   available for genotype likelihoods.
#'
#'   When the reference individuals are many, starting P from the allele
#'   frequencies of the reference populations, as fastmixture does in its
#'   supervised mode, can save iterations: pass them as `init_p` (the
#'   frequency of the alternate allele, e.g. from
#'   [tidypopgen::loci_alt_freq()] on the individuals of each population,
#'   in the order of the columns), with `n_em_iter = 0` (the individuals to
#'   estimate then start from random values). On the HGDP data (K = 5, 660
#'   of 1043 individuals as references), this took 7 iterations instead of
#'   11 and 5 EM steps, to the same log-likelihood; with fewer references
#'   (`EUR_subset`, 102 of 379), it made no difference.
#'
#'   ## Starting values from the SVD
#'
#'   With `init = "svd"` or `init = "svd_block"`, each run starts from the
#'   principal components of the genotypes rather than from random values,
#'   as in ADAMIXTURE (Saurina-i-Ricos et al. 2026) and fastmixture
#'   (Santander et al. 2024):
#'   1. a truncated SVD of the genotypes (centred by twice the allele
#'      frequency and scaled by sqrt(2 f (1 - f)), as by default in
#'      [tidypopgen::gt_pca()]) with `max(k) + 5` components is computed
#'      once and shared by all the runs (monomorphic loci are left
#'      unscaled); the two values of `init` compute it in different ways
#'      (below);
#'   2. for each run, alternating least squares (ALS) find Q and P whose
#'      product approximates the allele frequencies predicted by the first
#'      `k + 5` components, starting from random allele frequencies. As in
#'      ADAMIXTURE, the least squares are bounded, the loci are weighted by
#'      the inverse of their binomial variance when solving for Q, and Q is
#'      extrapolated (momentum) when solving for P. The ALS only uses the
#'      SVD, not the genotypes, so it is fast;
#'   3. the best of 3 such solutions, by log-likelihood, starts the fit,
#'      without EM priming (`n_em_iter` is not used).
#'
#'   With `init = "svd"`, the SVD is computed by [tidypopgen::gt_pca()].
#'   Missing genotypes need no imputation there: as in PLINK 1.9, each pair
#'   of individuals is compared over the loci genotyped in both, and
#'   pseudohaploids enter the SVD as homozygous diploids; but a pair of
#'   individuals without any locus genotyped in both (common with ancient
#'   DNA of low coverage) stops it. With more than 20,000 individuals, the
#'   SVD is a randomised SVD (`gt_pca(method = "random")`), which cannot use
#'   missing genotypes, so they must then be imputed first (e.g. with
#'   [tidypopgen::gt_impute_simple()]). Imputed genotypes, if any, are only
#'   used for the SVD, and the fit ignores them (unless
#'   `use_imputed = TRUE`).
#'
#'   With `init = "svd_block"`, the SVD is a randomised SVD (Halko,
#'   Martinsson and Tropp 2011) computed by passes over the genotypes,
#'   block by block, without storing them or computing a relationship
#'   matrix, so that it needs memory linear in the numbers of individuals
#'   and loci, for any number of individuals. A missing genotype is imputed
#'   with the mean (twice the allele frequency) on the fly, so that missing
#'   genotypes need no imputation, whatever their pattern; pseudohaploids
#'   enter it as homozygotes, and the allele frequencies count one allele
#'   for each of them. Imputed genotypes are used only with
#'   `use_imputed = TRUE`, as in the fit. Its random test matrix is drawn
#'   after setting the first value of `seed`, and its number of power
#'   iterations is `svd_power` (3 by default, enough for the leading
#'   components, those of the structure; each further iteration makes the
#'   trailing components more accurate at the cost of two more passes over
#'   the data). Which method gives the better starts on data with many
#'   missing genotypes has not been studied yet, so both are offered.
#'
#'   Imputing with the mean pulls the individuals with many missing
#'   genotypes towards the centre of the SVD (by about their fraction of
#'   loci with data, as a simple projection of their genotypes), so that
#'   the ALS gives them ancestry proportions pulled towards the mean of the
#'   sample, and lets them pull the allele frequencies of the ancestral
#'   populations towards each other. Two options of the SVD computed by
#'   passes over the data (`init = "svd_block"`, and both values of `init`
#'   for genotype likelihoods) counter this, at the cost of one more pass
#'   over the data: `svd_scores` corrects the scores of the individuals
#'   (their rows of U), as [tidypopgen::predict.gt_pca()] corrects
#'   projections: `"least_squares"` refits each individual by least squares
#'   on the loci at which it has data (as `lsqproject` in smartpca), and
#'   `"plink"` divides its scores by its fraction of loci with data (as
#'   PLINK 1.9 projects individuals); and `svd_weights = TRUE` weights each
#'   individual in the ALS, when solving for P, by its number of loci with
#'   data, so that those with few data (whose scores are noisier) weigh
#'   less on the allele frequencies. For genotype likelihoods, the loci
#'   with data are those with reads, so the corrections do not undo the
#'   shrinkage of the posterior dosages of individuals of low depth towards
#'   the mean. Whether these options give better starts has not been
#'   studied yet: by default (`"simple"` and `FALSE`), the SVD is not
#'   corrected, as in ADAMIXTURE.
#'
#'   With genotype likelihoods, the SVD is that of the posterior dosages
#'   (see "Genotype likelihoods"), computed as with `init = "svd_block"`
#'   (an individual without data at a locus gets the mean dosage), for both
#'   values of `init`. The SVD also needs more individuals and loci than
#'   `max(k) + 5`.
#'
#'   Fits from the SVD need fewer iterations (often less than half as many as
#'   from random starts in our tests), and usually reach a good fit (though,
#'   as from any start, not always the best one). They are therefore useful
#'   for a single good fit of a large dataset, where many random runs would
#'   be costly, or as a first exploration before a more extensive search
#'   with random starts. However, the starts of different runs vary little,
#'   and favour some solutions over others: to explore the modes of the
#'   likelihood with several runs (e.g. with [gt_clumppling()]), use random
#'   starts (the default), and do not mix runs started in the two ways, as
#'   the runs started from the SVD would over-represent the solutions that
#'   they favour.
#'
#'   ## Cross-validation
#'
#'   With `crossval = TRUE`, the cross-validation error of ADMIXTURE
#'   (Alexander and Lange 2011) is computed for each run, and can be used to
#'   choose `k` (lower is better; see `autoplot(type = "cv")`). The observed
#'   genotypes are split into `n_folds` folds of roughly equal size; for each
#'   fold, the model is refitted with the genotypes of that fold treated as
#'   missing, and each of them is predicted by its expected value
#'   \eqn{\mu = n \sum_k q_{ik} p_{kj}}{mu = n sum_k q_ik p_kj}, where
#'   \eqn{n} is the number of allele copies of the individual. The error is
#'   the binomial deviance
#'   \deqn{d(g, \mu) = g \log(g / \mu) + (n - g) \log((n - g) / (n - \mu))}{
#'   d(g, mu) = g log(g / mu) + (n - g) log((n - g) / (n - mu))}
#'   averaged over all the masked genotypes of all folds. Where ADMIXTURE does
#'   not document the details, we made the following choices:
#'   - each fold is fitted starting from the estimates for the full data, with
#'     at most `max_iter` iterations and a convergence threshold of 1e-7
#'     (or `rtol`, if larger) by default (see below for `cv_max_iter` and
#'     `cv_rtol`);
#'   - genotypes are assigned to folds by a hash of their position and of a
#'     seed drawn from the random number generator (reproducible with
#'     `seed`), so the folds differ from those of ADMIXTURE and the errors
#'     agree with ADMIXTURE's closely but not exactly;
#'   - pseudohaploid individuals use \eqn{n = 1}.
#'
#'   With genotype likelihoods, the folds are drawn over the individuals and
#'   loci with data, in the same way, and the error of a masked individual
#'   and locus is the deviance of its likelihoods,
#'   \deqn{d = \log \max_x f(x) - \log f(x_{ij}),}{
#'   d = log max_x f(x) - log f(x_ij),}
#'   where \eqn{f(x) = \sum_{g} P(D_{ij} | g) P(g | x)}{
#'   f(x) = sum_g P(D_ij | g) P(g | x)} is the likelihood of its data given a
#'   frequency \eqn{x} of `allele2` (see "Genotype likelihoods"), maximised
#'   over \eqn{x} in \eqn{[0, 1]}, and \eqn{x_{ij}}{x_ij} is the prediction
#'   of the refitted model. For the likelihoods of a hard call, this is the
#'   binomial deviance above (with \eqn{n = 2}); with uncertain genotypes,
#'   the errors are smaller, as the data say less about each genotype, so
#'   they can be compared across values of `k` but not with those of
#'   genotypes.
#'
#'   Cross-validation does not change the estimates of Q and P, but requires
#'   `n_folds` additional fits for each run (each usually converging in a few
#'   iterations).
#'
#'   The refits of the folds stop earlier than the fit to the full data
#'   (`cv_rtol = 1e-7`, against `rtol = 1e-8`), and can be shortened further
#'   with `cv_max_iter` (at most that many iterations per fold; ADAMIXTURE
#'   refits each fold with 5) or a larger `cv_rtol`. This saves time, but
#'   biases the errors downwards: each refit starts from the estimates for
#'   the full data, which have seen the masked genotypes, and a refit stopped
#'   early still predicts them too well, the more so at larger `k`. In our
#'   tests, the default halved the cost of cross-validation on EUR_subset
#'   (379 individuals, 54,051 loci, `k` = 1-6, 5 seeds), where refits run to
#'   `rtol` took 24 iterations on average, and lowered the errors by at most
#'   1.5e-5 up to `k` = 4, and by 1.2e-4 and 2e-4 at `k` = 5 and 6, while
#'   the errors of successive values of `k` differed by 5e-4 to 3e-3. On the
#'   HGDP (1,043 individuals, 130,943 loci, `k` = 2-10, 3 seeds), where
#'   refits converge in about 7 iterations, it saved 11% of the passes and
#'   changed the errors by less than 1e-6. Shorter refits save more on
#'   EUR_subset (`cv_rtol = 1e-6`: 74%; `cv_max_iter = 5`: 80%) with larger
#'   biases (up to 6.7e-4 and 1e-3 at `k` = 6). None of these choices changed
#'   the value of `k` with the lowest error, for any seed. To refit each fold
#'   to convergence, set `cv_rtol = rtol`.
#'
#'   ## Reproducibility
#'
#'   The random starting values (and the folds of cross-validation) are
#'   drawn from R's random number generator, so runs are reproducible with
#'   `seed` (or [set.seed()]). The work is divided between threads in a way
#'   that depends only on the dimensions of the data, so the results are
#'   identical for any `n_cores`.
#'
#'   On x86-64 Linux, when the package is compiled with GCC 12 or later, the
#'   main computations are also compiled for processors with the AVX2 and
#'   FMA instructions (most processors made since 2015), and the faster
#'   version is chosen when the package is loaded. Results are reproducible
#'   on a given machine, but can differ in the last digits between machines
#'   with and without these instructions. Compiling the package with
#'   `-DRADMIX_NO_MULTIVERSION` (e.g. added to `CXXFLAGS` in
#'   `~/.R/Makevars`) builds only the portable version, whose results are the
#'   same on every x86-64 machine.
#'
#'   ## Data larger than the memory
#'
#'   The genotypes (or likelihoods) are read from their memory-mapped backing
#'   file at every pass, and never copied into memory, so data larger than
#'   the memory can be analysed: the operating system reads the file again
#'   as needed. When the file read by a pass is larger than 0.8 times the
#'   memory available (on Linux, `MemAvailable` or the limit of the control
#'   group), the passes stream it: all the threads work on one chunk of loci
#'   at a time, a helper thread asks the operating system to read the next
#'   chunk meanwhile, and the passes that can take the chunks in any order
#'   alternate their direction, so that each starts with the data that the
#'   previous one left in memory. Genotypes that fit in memory, with 8,192
#'   individuals or more, have the passes over the individuals in chunks of
#'   loci too (all the threads reading the same part of the file), which is
#'   faster. The results are identical. The option
#'   `tidygenclust.radmix_stream` forces streaming on (`TRUE`) or off
#'   (`FALSE`, which also turns off the chunks in memory), and
#'   `tidygenclust.radmix_chunk_mb` sets the size of the chunks (by default
#'   a sixteenth of the memory available, between 16 and 256 MB, when
#'   streaming, and 64 MB in memory). Each pass still reads the part of the
#'   file that is not in memory, so a fit runs at the speed of the disk once
#'   the data are much larger than the memory.
#'
#'   ## Comparison with ADMIXTURE
#'
#'   The model, the log-likelihood and the optimisation strategy are those of
#'   ADMIXTURE (Alexander et al. 2009; Alexander and Lange 2011), so both
#'   programs reach the same maximum likelihood estimates, up to local optima
#'   and the convergence criterion (ADMIXTURE stops when the log-likelihood
#'   increases by less than 1e-4 between iterations). The test suite checks
#'   this on the `EUR_subset` data of SnpArrays.jl. Note that:
#'   - ADMIXTURE reports the frequency of the second allele in the PLINK bim
#'     file, which for a `gen_tibble` is the reference allele, so its P
#'     matrices are 1 - P of those returned here;
#'   - cross-validation follows ADMIXTURE (see above), and the test suite
#'     checks that the errors agree with those of ADMIXTURE on `EUR_subset`;
#'   - ADMIXTURE treats the autosomal genotypes of every individual as
#'     diploid, whereas `gt_radmix()` counts a single allele per locus for
#'     pseudohaploid individuals (see above);
#'   - supervised analyses (`supervised`) follow ADMIXTURE's `--supervised`
#'     option: the same fixed ancestry of the reference individuals, the
#'     same order of the populations, and the same requirement that `k`
#'     equals their number; `supervised` gives the populations as a vector
#'     (with `NA` for the individuals to estimate) instead of a `.pop` file
#'     (with `-`). The test suite checks the estimates against those of
#'     ADMIXTURE on `EUR_subset`;
#'   - bootstrap standard errors, available in ADMIXTURE, are not
#'     implemented.
#'
#' @references Alexander DH, Novembre J, Lange K (2009) Fast model-based
#'   estimation of ancestry in unrelated individuals. Genome Research, 19(9),
#'   1655-1664.
#'
#'   Alexander DH, Lange K (2011) Enhancements to the ADMIXTURE algorithm for
#'   individual ancestry estimation. BMC Bioinformatics, 12, 246.
#'
#'   Zhou H, Alexander D, Lange K (2011) A quasi-Newton acceleration for
#'   high-dimensional optimization algorithms. Statistics and Computing,
#'   21(2), 261-273.
#'
#'   Tang H, Peng J, Wang P, Risch NJ (2005) Estimation of individual
#'   admixture: analytical and study design considerations. Genetic
#'   Epidemiology, 28(4), 289-301.
#'
#'   Lange K (2010) Numerical Analysis for Statisticians, 2nd edition.
#'   Springer, New York.
#'
#'   Ko S, Chu BB, Peterson D, Okenwa C, Papp JC, Alexander DH, Sobel EM,
#'   Zhou H, Lange KL (2023) Unsupervised discovery of ancestry-informative
#'   markers and genetic admixture proportions in biobank-scale datasets.
#'   The American Journal of Human Genetics, 110(2), 314-325.
#'
#'   Saurina-i-Ricos J, Mas Montserrat D, Ioannidis AG (2026) ADAMIXTURE:
#'   adaptive first-order optimization for biobank-scale genetic clustering.
#'   Bioinformatics, 42(Supplement_1). doi:
#'   https://doi.org/10.1093/bioinformatics/btag236
#'
#'   Santander CG, Refoyo Martinez A, Meisner J (2024) Faster model-based
#'   estimation of ancestry proportions. Peer Community Journal, 4, e115.
#'   doi: https://doi.org/10.24072/pcjournal.503
#'
#'   Skotte L, Korneliussen TS, Albrechtsen A (2013) Estimating individual
#'   admixture proportions from next generation sequencing data. Genetics,
#'   195(3), 693-702.
#'
#'   Kim SY, Lohmueller KE, Albrechtsen A, Li Y, Korneliussen T, Tian G,
#'   Grarup N, Jiang T, Andersen G, Witte D, Jorgensen T, Hansen T,
#'   Pedersen O, Wang J, Nielsen R (2011) Estimation of allele frequency and
#'   association mapping using next-generation sequencing data. BMC
#'   Bioinformatics, 12, 231.
#'
#'   Meisner J, Albrechtsen A (2018) Inferring population structure and
#'   admixture proportions in low-depth NGS data. Genetics, 210(2),
#'   719-731.
#'
#'   Halko N, Martinsson PG, Tropp JA (2011) Finding structure with
#'   randomness: probabilistic algorithms for constructing approximate
#'   matrix decompositions. SIAM Review, 53(2), 217-288.
#'
#' @param x a [`tidypopgen::gen_tibble`], or genotype likelihoods from
#'   another package (see "Genotype likelihoods" in the details), possibly
#'   grouped
#' @param k an integer vector giving the number(s) of ancestral populations
#' @param n_runs the number of runs for each value of `k` (defaults to 1)
#' @param seed the seed for the random number generator (defaults to `NULL`).
#'   Either a vector of length `n_runs` (the same seeds are used for each `k`)
#'   or of length `n_runs * length(k)`. The global random number generator
#'   state is restored on exit.
#' @param max_iter the maximum number of iterations (defaults to 1000)
#' @param rtol the convergence threshold on the relative change in
#'   log-likelihood between iterations (defaults to 1e-8). A threshold of
#'   1e-7 takes 10-20% less time, but can stop a few log-likelihood units
#'   short of convergence, with ancestry proportions up to about 0.05 away
#'   from the converged ones
#' @param step_tol optional second convergence threshold: the largest change
#'   of any ancestry proportion or allele frequency in the first round of
#'   block updates of an iteration (e.g. 1e-4). If given, the fit stops only
#'   when both this change and the relative change in log-likelihood fall
#'   below their thresholds. Defaults to `NULL`, to stop on `rtol` alone.
#'   Not used by the refits of cross-validation.
#' @param n_em_iter the number of EM iterations used to prime the estimates
#'   (defaults to 5, as in ADMIXTURE); not used with the starts from an SVD
#' @param n_qn the number of secant pairs used by the quasi-Newton
#'   acceleration (defaults to 3, as in ADMIXTURE)
#' @param gl_curvature the curvature used by the Newton steps for genotype
#'   likelihoods: `"complete"` (the default), that of the expected
#'   log-likelihood of the genotypes; or `"observed"`, that of the
#'   log-likelihood itself (floored), usually faster on low-depth data (see
#'   "Genotype likelihoods" in the details). Not used with genotypes, for
#'   which the two are the same
#' @param init how the starting values of each run are chosen: `"random"`
#'   (the default), random values followed by `n_em_iter` EM iterations, as
#'   in ADMIXTURE; `"svd"`, from a truncated SVD of the genotypes computed
#'   by [tidypopgen::gt_pca()]; or `"svd_block"`, from a randomised SVD
#'   computed by passes over the genotypes, with missing genotypes imputed
#'   with the mean on the fly. Starts from an SVD need fewer iterations but
#'   are not suited to exploring the modes of the likelihood with several
#'   runs (see "Starting values from the SVD" in the details); they cannot
#'   be combined with `init_q` or `init_p`.
#' @param svd_power the number of power iterations of the randomised SVD of
#'   `init = "svd_block"`, and of `init = "svd"` for genotype likelihoods
#'   (defaults to 3; see "Starting values from the SVD" in the details). Not
#'   used with `init = "svd"` for genotypes, whose truncated SVD is computed
#'   by [tidypopgen::gt_pca()]
#' @param svd_scores how the scores of the individuals in the SVD start
#'   (their rows of U) are corrected for missing data: `"simple"` (the
#'   default), not at all; `"least_squares"`, refitted by least squares on
#'   the loci at which each individual has data; or `"plink"`, divided by
#'   the fraction of loci at which it has data. Only with
#'   `init = "svd_block"` (or, for genotype likelihoods, `init = "svd"`;
#'   see "Starting values from the SVD" in the details)
#' @param svd_weights boolean; should the ALS of the SVD start weight each
#'   individual by its number of loci with data when solving for P?
#'   Defaults to `FALSE`; only with `init = "svd_block"` (or, for genotype
#'   likelihoods, `init = "svd"`)
#' @param init_q optional matrix (individuals x k) of starting ancestry
#'   proportions; only allowed with a single value of `k`
#' @param init_p optional matrix (loci x k) of starting allele frequencies
#'   (of the alternate allele, or of `allele2` for genotype likelihoods, as
#'   in the P matrices returned by this
#'   function; those of [tidypopgen::gt_admixture()] give the frequency of
#'   the reference allele, so use `1 - P`); only allowed with a single value
#'   of `k`. If it has row names (as the P matrices returned by this
#'   function), they are used to match its rows to the loci of `x` (it can
#'   then include other loci, which are ignored); otherwise its rows must be
#'   in the order of the loci of `x`
#' @param fix_q,fix_p booleans; if `TRUE`, Q (respectively P) is kept at the
#'   value given in `init_q` (respectively `init_p`)
#' @param supervised optional vector (character or factor) with one element
#'   per individual of `x`, for a supervised analysis (as ADMIXTURE's
#'   `--supervised`): the population of each reference individual, whose
#'   ancestry is then fixed, and `NA` for the individuals to estimate. `k`
#'   must be a single value, equal to the number of populations. See
#'   "Supervised analyses" in the details.
#' @param use_imputed boolean; if `TRUE`, imputed genotypes are used as if
#'   they were observed; otherwise they are treated as missing (the default).
#'   Only for genotypes.
#' @param crossval boolean; should the cross-validation error be computed
#'   (defaults to `FALSE`)? See the details (for genotype likelihoods, the
#'   error is the deviance of the held-out likelihoods).
#' @param n_folds the number of folds used for cross-validation (defaults to
#'   5, as in ADMIXTURE)
#' @param cv_max_iter,cv_rtol the maximum number of iterations and the
#'   convergence threshold of the refit of each fold in cross-validation
#'   (default to `max_iter`, as for the full data, and to 1e-7, or `rtol` if
#'   it is larger). Smaller `cv_max_iter` or larger `cv_rtol` make
#'   cross-validation faster but bias its errors downwards (see
#'   "Cross-validation" in the details).
#' @param n_cores the number of cores to use (defaults to 1); the results
#'   do not depend on it
#' @param verbose boolean; should progress be printed (defaults to `FALSE`)?
#'   With `verbose = TRUE`, the log-likelihood is also computed (and logged)
#'   every 5 EM steps during the initial EM iterations; otherwise only their
#'   number is logged, as these values are not needed by the algorithm.
#' @returns an object of class `gt_admix`, a list with elements:
#' - `k` the number of clusters of each run
#' - `Q` a list of [tidypopgen::q_matrix()] objects with the ancestry
#'   proportions
#' - `P` a list of matrices (loci x k) with the alternate allele frequencies
#'   (frequencies of `allele2` for genotype likelihoods)
#' - `log` a list with the log of each run
#' - `loglik` the log-likelihood of each run
#' - `converged` whether each run converged
#' - `cv` the cross-validation error of each run (if `crossval` is `TRUE`)
#' - `id` the id column of `x`
#' - `group` the group column of `x` (if `x` is grouped)
#' - `ref_pops` the reference population of each column of Q and P (only for
#'   a supervised analysis)
#' - `algorithm` "radmix"
#' @export
#' @examples
#' bed_file <-
#'   system.file("extdata", "pop_a.bed", package = "tidypopgen")
#' pop_a <- tidypopgen::gen_tibble(bed_file,
#'   backingfile = tempfile("pop_a"),
#'   quiet = TRUE
#' )
#' adm <- gt_radmix(pop_a, k = 2, seed = 1)
#' adm$Q[[1]]
#'
#' # choose k by cross-validation
#' adm_cv <- gt_radmix(pop_a, k = 1:3, seed = 1, crossval = TRUE)
#' adm_cv$cv
#'
#' # supervised analysis: the first two individuals are references of
#' # population "A" and the next two of population "B"; the ancestry of the
#' # others is estimated
#' pops <- rep(NA, nrow(pop_a))
#' pops[1:4] <- c("A", "A", "B", "B")
#' adm_sup <- gt_radmix(pop_a, k = 2, seed = 1, supervised = pops)
#' adm_sup$ref_pops
#' adm_sup$Q[[1]]
gt_radmix <- function(x, k, n_runs = 1, seed = NULL, max_iter = 1000,
                      rtol = 1e-8, step_tol = NULL, n_em_iter = 5,
                      n_qn = 3, gl_curvature = c("complete", "observed"),
                      init = c("random", "svd", "svd_block"), svd_power = 3,
                      svd_scores = c("simple", "least_squares", "plink"),
                      svd_weights = FALSE, init_q = NULL, init_p = NULL,
                      fix_q = FALSE, fix_p = FALSE, supervised = NULL,
                      use_imputed = FALSE, crossval = FALSE, n_folds = 5,
                      cv_max_iter = max_iter, cv_rtol = max(rtol, 1e-7),
                      n_cores = 1,
                      verbose = FALSE) {
  # This function is a thin wrapper: it checks the arguments, prepares the
  # data once, and then calls radmix_fit() (R/radmix_fit.R, which
  # runs the fit in C++, src/radmix_fit.cpp) for each run,
  # collecting the results into a gt_admix object with the same structure as
  # the one returned by tidypopgen::gt_admixture().

  # Check the arguments: counts must be whole numbers (rather than being
  # truncated, e.g. k = 2.5), flags TRUE or FALSE (NA would be taken as TRUE
  # by the C++ code), and rtol a positive number (NA or a negative value
  # would silently stop the fit from converging)
  check_count(k, "k", scalar = FALSE,
    message = "'k' should be a vector of positive integers"
  )
  check_count(n_runs, "n_runs",
    message = "'n_runs' should be a positive integer"
  )
  check_count(max_iter, "max_iter", min = 0)
  check_count(n_em_iter, "n_em_iter", min = 0)
  check_count(n_qn, "n_qn")
  check_count(svd_power, "svd_power", min = 0)
  check_count(n_cores, "n_cores")
  check_count(n_folds, "n_folds", min = 2,
    message = "'n_folds' should be an integer of at least 2"
  )
  for (flag in c(
    "fix_q", "fix_p", "use_imputed", "crossval", "svd_weights", "verbose"
  )) {
    check_flag(get(flag), flag)
  }
  init <- match.arg(init)
  svd_scores <- match.arg(svd_scores)
  gl_curvature <- match.arg(gl_curvature)
  check_count(cv_max_iter, "cv_max_iter", min = 0)
  # rtol and cv_rtol must be positive numbers
  for (tol in c("rtol", "cv_rtol")) {
    value <- get(tol)
    tol_ok <- is.numeric(value) && length(value) == 1 && is.finite(value) &&
      value > 0
    if (!tol_ok) {
      stop("'", tol, "' should be a positive number", call. = FALSE)
    }
  }
  # step_tol is NULL (not used, an infinite threshold for the C++ code) or a
  # positive number
  if (is.null(step_tol)) {
    step_tol <- Inf
  } else {
    step_ok <- is.numeric(step_tol) && length(step_tol) == 1 &&
      is.finite(step_tol) && step_tol > 0
    if (!step_ok) {
      stop("'step_tol' should be NULL or a positive number", call. = FALSE)
    }
  }
  k <- as.integer(k)
  n_runs <- as.integer(n_runs)
  n_folds <- as.integer(n_folds)
  n_seeds_ok <- length(seed) %in% c(n_runs, n_runs * length(k))
  if (!is.null(seed) && !n_seeds_ok) {
    stop(
      "'seed' should be a vector of length 'n_runs' OR 'n_runs' * ",
      "'length(k)'",
      call. = FALSE
    )
  }
  # seeds are given to set.seed() for each run: check them now, rather than
  # after the first fits
  if (!is.null(seed) && (!is.numeric(seed) || any(!is.finite(seed)))) {
    stop("'seed' should only contain numbers", call. = FALSE)
  }
  # as in gt_admixture(), seeds can be given per run (and reused for each k)
  # or per combination of k and run
  if (!is.null(seed) && length(seed) == n_runs) {
    seed <- rep(seed, length(k))
  }
  # the starts from an SVD (the method of the SVD differs, see
  # R/radmix_svd.R)
  svd_start <- init != "random"
  init_arg <- paste0("'init = \"", init, "\"'")
  if (svd_start && (!is.null(init_q) || !is.null(init_p))) {
    stop(init_arg, " cannot be combined with 'init_q' or 'init_p'",
      call. = FALSE
    )
  }
  if ((!is.null(init_q) || !is.null(init_p)) && length(k) > 1) {
    stop("'init_q' and 'init_p' can only be used with a single 'k'",
      call. = FALSE
    )
  }
  # fixing both blocks would leave nothing to estimate (and make the
  # quasi-Newton system singular); fixing a block without starting values
  # would fix it at a random value
  if (fix_q && fix_p) {
    stop("'fix_q' and 'fix_p' cannot both be TRUE", call. = FALSE)
  }
  if (fix_q && is.null(init_q)) {
    stop("'fix_q = TRUE' requires 'init_q'", call. = FALSE)
  }
  if (fix_p && is.null(init_p)) {
    stop("'fix_p = TRUE' requires 'init_p'", call. = FALSE)
  }
  # cross-validation refits both Q and P for each fold, so it is not
  # available when one of them is fixed
  if (crossval && (fix_q || fix_p)) {
    stop("'crossval' cannot be used with 'fix_q' or 'fix_p'", call. = FALSE)
  }
  # A supervised analysis fixes the ancestry of the reference individuals:
  # it estimates the ancestry of the others and P, for the K populations of
  # the references. The options that fix a whole block, or start from
  # clusters in an arbitrary order (the SVD start), do not fit with it.
  if (!is.null(supervised)) {
    if (length(k) > 1) {
      stop("'supervised' can only be used with a single 'k'", call. = FALSE)
    }
    if (fix_q || fix_p) {
      stop("'supervised' cannot be combined with 'fix_q' or 'fix_p'",
        call. = FALSE
      )
    }
    if (svd_start) {
      stop("'supervised' cannot be combined with ", init_arg,
        call. = FALSE
      )
    }
  }

  # Prepare the data: indices into the backing file, decoding table and
  # ploidy of each individual of a gen_tibble (R/radmix_data.R), or the
  # source of genotype likelihoods given by the method of another package.
  # This is done once and shared by all runs.
  # `use_imputed` only concerns a gen_tibble, so it is given to the method
  # only when it is TRUE: the methods of other packages take `x` alone
  # (and genotype likelihoods with `use_imputed` are rejected below).
  data <- if (use_imputed) {
    gt_radmix_data(x, use_imputed = TRUE)
  } else {
    gt_radmix_data(x)
  }
  # the method of another package must give the individuals and loci of x,
  # which label the rows of Q and of P
  n_loci_x <- nrow(tidypopgen::show_loci(x))
  if (!isTRUE(data$n_indiv == nrow(x)) || !isTRUE(data$n_loci == n_loci_x)) {
    stop(
      "gt_radmix_data() gave data for ", format(data$n_indiv),
      " individuals and ", format(data$n_loci), " loci, but 'x' has ",
      nrow(x), " individuals and ", n_loci_x, " loci",
      call. = FALSE
    )
  }
  # genotype likelihoods: imputed genotypes mean nothing for them (a method
  # that ignored `use_imputed` is caught here)
  if (identical(data$kind, "gl_source")) {
    if (use_imputed) {
      stop("'use_imputed' is not available for genotype likelihoods",
        call. = FALSE
      )
    }
    # the curvature of the Newton steps, read by the C++ code from the data
    # (src/radmix_geno_access.h), so that the fits and the refits of
    # cross-validation all use it
    data$gl_curvature <- gl_curvature
  }
  # data larger than the memory are streamed (R/radmix_stream.R): the same
  # results, with fewer reads of the backing file
  data <- radmix_stream_mode(data)
  # with as many clusters as individuals, each individual could form its own
  # ancestral population, so the model would not be identifiable
  # (with P fixed, the ancestry of each individual is estimated on its own,
  # so a few individuals, or a single one, can be projected onto a panel)
  if (!fix_p && any(k >= data$n_indiv)) {
    stop("'k' should be smaller than the number of individuals",
      call. = FALSE
    )
  }
  # the SVD computed by passes over the data: init = "svd_block", and any
  # SVD start for genotype likelihoods; only it can be corrected for missing
  # data (radmix_svd_scores() in R/radmix_svd.R)
  block_svd <- svd_start &&
    (identical(data$kind, "gl_source") || init == "svd_block")
  if ((svd_scores != "simple" || svd_weights) && !block_svd) {
    stop(
      "'svd_scores' and 'svd_weights' can only be used with ",
      "'init = \"svd_block\"' (or, for genotype likelihoods, ",
      "'init = \"svd\"')",
      call. = FALSE
    )
  }
  # the SVD start uses K + 5 components, which needs more individuals and
  # loci than that (it is meant for large datasets anyway)
  svd_rank <- max(k) + 5
  if (svd_start && min(data$n_indiv, data$n_loci) <= svd_rank) {
    stop(
      init_arg, " needs more than max(k) + 5 = ", svd_rank,
      " individuals and loci",
      call. = FALSE
    )
  }
  # The starting values can only be checked against the data now that the
  # numbers of individuals and loci are known. They are only allowed with a
  # single k (checked above), hence k[1]. The validated matrices are plain
  # double matrices, moved strictly inside the feasible set, and are shared
  # by all runs.
  init_q <- radmix_check_init(init_q, data$n_indiv, k[1], "init_q", TRUE)
  # a P with row names (e.g. estimated on another dataset, whose loci may be
  # in a different order, or include other loci) is matched to the loci by
  # name: matching by position would silently give wrong results
  if (!is.null(init_p) && !is.null(rownames(init_p))) {
    p_rows <- match(tidypopgen::show_loci(x)$name, rownames(init_p))
    if (anyNA(p_rows)) {
      stop(
        "the row names of 'init_p' do not include all the loci of 'x' ",
        "(remove them to match the rows of 'init_p' to the loci by position)",
        call. = FALSE
      )
    }
    init_p <- init_p[p_rows, , drop = FALSE]
  }
  init_p <- radmix_check_init(init_p, data$n_loci, k[1], "init_p", FALSE)
  # the reference populations (in the order of the columns of Q and P) and
  # the fixed ancestry proportions of the reference individuals (NULL for an
  # unsupervised analysis); k is a single value here (checked above)
  sup <- radmix_check_supervised(supervised, data$n_indiv, k[1])

  # use our own seeds without disturbing the global RNG state
  # (the random starting values are drawn with R's generator, so set.seed()
  # makes each run reproducible; on exit we restore the user's RNG state, or
  # remove .Random.seed if there was none before). The handler is registered
  # before the first set.seed(), so the state is also restored if a fit
  # fails. Without seeds, the fits draw from (and advance) the global
  # generator, like any other R function.
  if (!is.null(seed)) {
    if (exists(".Random.seed", envir = globalenv())) {
      old_seed <- get(".Random.seed", envir = globalenv())
      on.exit(assign(".Random.seed", old_seed, envir = globalenv())) # nolint
    } else {
      on.exit(rm(".Random.seed", envir = globalenv()))
    }
  }

  # The group of each individual, stored in the result. It is taken now, so
  # that a gen_tibble grouped by several variables fails before the fits
  # rather than after them
  group <- gt_single_group(x)

  # The SVD of the genotypes for the SVD starts (R/radmix_svd.R), with the
  # components needed by the largest k, computed once and shared by all the
  # runs (each k uses its first k + 5 components). It is computed after the
  # RNG state is saved above, in case it draws random numbers.
  if (svd_start) {
    if (verbose) {
      message(
        "Computing the SVD of the ",
        if (identical(data$kind, "gl_source")) "posterior dosages" else
          "genotypes",
        " (", svd_rank, " components)"
      )
    }
    if (block_svd) {
      # by passes over the data: the only SVD of genotype likelihoods, and
      # init = "svd_block" for genotypes (the randomised SVD draws its test
      # matrix from the generator, so that it depends on the first seed;
      # the runs set their own seeds below)
      if (!is.null(seed)) set.seed(seed[1])
      svd_factors <- radmix_block_svd_factors(data,
        rank = svd_rank, n_cores = n_cores, n_power = svd_power
      )
      # the scores of the individuals corrected for missing data, and their
      # numbers of loci with data for the weights of the ALS (unchanged with
      # the defaults)
      svd_factors <- radmix_svd_scores(data, svd_factors,
        scores = svd_scores, count = svd_weights, n_cores = n_cores
      )
    } else {
      svd_factors <- radmix_svd_factors(x, rank = svd_rank, n_cores = n_cores)
    }
  }

  # Run the fits, one per combination of k and run, filling in the elements
  # of the gt_admix object in the same order as gt_admixture() (by k, then by
  # run)
  # show_loci() lists the loci in the same order as the columns prepared
  # above (`data$cols`), so these names label the rows of P
  loci_names <- tidypopgen::show_loci(x)$name
  adm_list <- list(
    k = integer(0), Q = list(), P = list(), log = list(),
    loglik = numeric(0), converged = logical(0)
  )
  if (crossval) adm_list$cv <- numeric(0)
  # position of the current combination of k and run, both in the output
  # and in `seed` (which was expanded above to one seed per combination)
  index <- 1
  for (this_k in k) {
    for (this_rep in seq_len(n_runs)) {
      if (!is.null(seed)) set.seed(seed[index])
      if (verbose) {
        message("Running k = ", this_k, ", run ", this_rep)
      }
      # Each run draws its own random start inside the C++ code. When both
      # init_q and init_p are given, that start is overwritten and EM
      # priming is skipped, so all the runs give the same result. An SVD
      # start gives both, from ALS solutions that each run draws from its
      # own random allele frequencies.
      run_q <- init_q
      run_p <- init_p
      if (svd_start) {
        start <- radmix_svd_start(data,
          factors = svd_factors, k = this_k, n_cores = n_cores,
          weights = svd_weights, verbose = verbose
        )
        run_q <- start$q
        run_p <- start$p
      }
      fit <- radmix_fit(
        data,
        k = this_k, init_q = run_q, init_p = run_p,
        fix_q = fix_q, fix_p = fix_p, sup_q = sup$q, max_iter = max_iter,
        rtol = rtol, step_tol = step_tol, n_em_iter = n_em_iter,
        n_qn = n_qn, n_cores = n_cores,
        verbose = verbose
      )
      if (svd_start) fit$log <- c(start$log, fit$log)
      # P has one row per locus, in the order of show_loci(x), and gives the
      # frequency of the alternate allele in each ancestral population (of
      # allele2, for genotype likelihoods)
      p_mat <- fit$p
      dimnames(p_mat) <- list(loci_names, paste0(".P", seq_len(this_k)))
      adm_list$k[index] <- this_k
      # q_matrix() gives Q the class and column names (.Q1, .Q2, ...) that
      # tidypopgen's methods (autoplot(), tidy(), augment()) expect
      adm_list$Q[[index]] <- tidypopgen::q_matrix(fit$q)
      adm_list$P[[index]] <- p_mat
      adm_list$log[[index]] <- fit$log
      adm_list$loglik[index] <- fit$loglik
      adm_list$converged[index] <- fit$converged
      if (crossval) {
        # The folds of each run get their own seed, drawn from R's random
        # number generator after the main fit (so that the main fit, and
        # hence Q and P, are the same with or without cross-validation), and
        # therefore reproducible with `seed`. The seed is an integer in
        # [0, 2^31), stored exactly as a double, as radmix_set_cv()
        # expects. Cross-validation also draws random numbers in the fits of
        # the folds, so the state of the generator is restored afterwards:
        # otherwise, without `seed`, it would shift the random starts of the
        # following runs, and change their estimates.
        rng_state <- get(".Random.seed", envir = globalenv())
        cv_seed <- floor(stats::runif(1) * 2^31)
        cv_res <- radmix_cv(data,
          fit = fit, k = this_k, n_folds = n_folds, cv_seed = cv_seed,
          sup_q = sup$q, max_iter = cv_max_iter, rtol = cv_rtol,
          n_qn = n_qn,
          n_cores = n_cores
        )
        assign(".Random.seed", rng_state, envir = globalenv()) # nolint
        adm_list$cv[index] <- cv_res$cv
        # the log of the fit is followed by one line per fold and by the
        # "CV error (K=...)" line, in the format of ADMIXTURE's output
        adm_list$log[[index]] <- c(fit$log, cv_res$log)
        if (verbose) message(utils::tail(cv_res$log, 1))
      }
      index <- index + 1
    }
  }

  # metadata used by tidypopgen's methods to label and group individuals in
  # plots and tables (the group was taken from x before the fits); both
  # follow the rows of x, as do the rows of Q
  adm_list$id <- x$id
  if (!is.null(group)) {
    adm_list$group <- group
  }
  # in a supervised analysis, the reference population of each column of Q
  # and P (the column names stay .Q1, .Q2, ..., which tidypopgen's methods
  # expect)
  if (!is.null(sup)) {
    adm_list$ref_pops <- sup$pops
  }
  adm_list$algorithm <- "radmix"
  class(adm_list) <- c("gt_admix", "list")
  adm_list
}

#' Validate the population labels of a supervised analysis
#'
#' The reference populations are the distinct labels of `supervised`, in the
#' order of their levels for a factor, or of their first appearance
#' otherwise (as ADMIXTURE orders the populations of its `.pop` file). Each
#' reference individual has its ancestry fixed at the indicator of its
#' population, moved inside the feasible set as other fixed values (the
#' population gets 1 - (k - 1) 1e-5, the others 1e-5, as in ADMIXTURE).
#' @param supervised the population of each individual (`NA` for the
#'   individuals to estimate), or `NULL`
#' @param n_indiv the number of individuals
#' @param k the number of ancestral populations
#' @returns `NULL` for an unsupervised analysis; otherwise a list with
#'   elements `pops` (the reference populations, in the order of the columns
#'   of Q) and `q` (a matrix, individuals x k, with the fixed ancestry
#'   proportions of the reference individuals and `NA` for the others)
#' @keywords internal
#' @noRd
radmix_check_supervised <- function(supervised, n_indiv, k) {
  if (is.null(supervised)) {
    return(NULL)
  }
  if (!is.character(supervised) && !is.factor(supervised)) {
    stop("'supervised' should be a character vector or a factor",
      call. = FALSE
    )
  }
  if (length(supervised) != n_indiv) {
    stop("'supervised' should have one element per individual of 'x' (",
      n_indiv, "), not ", length(supervised),
      call. = FALSE
    )
  }
  is_ref <- !is.na(supervised)
  if (!any(is_ref)) {
    stop("'supervised' should give the population of at least one ",
      "individual (it only contains NA)",
      call. = FALSE
    )
  }
  # The order of the populations, which is that of the columns of Q and P:
  # the levels of a factor (each of which must have a reference individual,
  # as k must equal their number), or the order of first appearance, as in
  # the .pop file of ADMIXTURE
  if (is.factor(supervised)) {
    pops <- levels(supervised)
    empty <- setdiff(pops, as.character(supervised[is_ref]))
    if (length(empty) > 0) {
      stop("the level(s) ", paste(empty, collapse = ", "), " of ",
        "'supervised' have no reference individual (use droplevels() to ",
        "remove them)",
        call. = FALSE
      )
    }
  } else {
    pops <- unique(supervised[is_ref])
  }
  # as in ADMIXTURE, k is the number of reference populations: each
  # population is one ancestral population (and there are no others)
  if (length(pops) != k) {
    stop("'k' should equal the number of reference populations in ",
      "'supervised' (", length(pops), ": ", paste(pops, collapse = ", "),
      "), not ", k,
      call. = FALSE
    )
  }
  # The fixed ancestry proportions of the reference individuals: the
  # indicator of their population, projected onto the feasible set (rows
  # summing to one with entries of at least 1e-5) by the same projection as
  # the starting values (radmix_check_init()); the projection works on the
  # columns of a K x I matrix, hence the transposes
  pop_index <- match(as.character(supervised[is_ref]), pops)
  indicator <- matrix(0, nrow = sum(is_ref), ncol = k)
  indicator[cbind(seq_along(pop_index), pop_index)] <- 1
  q <- matrix(NA_real_, nrow = n_indiv, ncol = k)
  q[is_ref, ] <- t(radmix_project_cpp(t(indicator), TRUE))
  list(pops = as.character(pops), q = q)
}

#' Validate a matrix of starting values
#' @param init the matrix (or `NULL`)
#' @param n_rows the expected number of rows
#' @param k the expected number of columns
#' @param arg the name of the argument, for error messages
#' @param simplex boolean; should rows sum to one
#' @returns a numeric matrix, or `NULL`
#' @keywords internal
#' @noRd
radmix_check_init <- function(init, n_rows, k, arg, simplex) {
  if (is.null(init)) {
    return(NULL)
  }
  # as.matrix() also accepts data frames, q_matrix objects (e.g. a Q matrix
  # from a previous run) and, for k = 1, plain vectors; non-numeric values
  # become NA here and are rejected below
  init <- as.matrix(init)
  storage.mode(init) <- "double"
  if (nrow(init) != n_rows || ncol(init) != k) {
    stop("'", arg, "' should be a matrix with ", n_rows, " rows and ", k,
      " columns",
      call. = FALSE
    )
  }
  if (any(!is.finite(init)) || any(init < 0) || any(init > 1)) {
    stop("'", arg, "' should only contain values between 0 and 1",
      call. = FALSE
    )
  }
  if (simplex && any(abs(rowSums(init) - 1) > 1e-6)) {
    stop("the rows of '", arg, "' should sum to 1", call. = FALSE)
  }
  # keep starting values strictly inside the feasible set
  # (the same bounds used for the estimates: entries of Q of at least 1e-5,
  # with rows summing to one, and P in [1e-5, 1 - 1e-5]); this avoids
  # log(0) in the log-likelihood and keeps the Newton steps well defined
  eps <- 1e-5
  if (simplex) {
    # the projection works on the columns of a K x I matrix (the layout of
    # the C++ code), hence the transposes; rows that are already feasible
    # are left unchanged
    init <- t(radmix_project_cpp(t(init), TRUE))
  } else {
    init <- pmin(pmax(init, eps), 1 - eps)
  }
  # drop row and column names (e.g. the loci names of a previous P), which
  # the C++ code does not use
  unname(init)
}
