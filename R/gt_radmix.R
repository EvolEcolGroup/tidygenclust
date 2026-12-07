#' Estimate ancestry proportions with the ADMIXTURE method
#'
#' Estimates the ancestry proportions of individuals (Q) and the allele
#' frequencies of the ancestral populations (P) by maximum likelihood under
#' the ADMIXTURE model, with the algorithm of ADMIXTURE (Alexander et al.
#' 2009; Alexander and Lange 2011), implemented in C++ and multithreaded with
#' OpenMP. It also offers the cross-validation of ADMIXTURE to choose `k`,
#' supervised analyses, fixed Q or P (e.g. to project individuals onto a
#' reference panel), starts from a singular value decomposition (SVD) of the
#' genotypes, pseudohaploid data, data larger than the memory and, for
#' genotype likelihoods given by another package (see [gt_radmix_data()]),
#' the model of NGSadmix (Skotte et al. 2013). If you use this function,
#' please cite Alexander et al. (2009) for the method, and, if you use
#' cross-validation, Alexander and Lange (2011); with genotype likelihoods,
#' also cite Skotte et al. (2013).
#'
#' @details The genotypes are read directly from the backing file of the
#'   `gen_tibble` (respecting any filtering of individuals and selection of
#'   loci), so no intermediate PLINK file is written. Missing genotypes are
#'   ignored in the likelihood. Only diploid and pseudohaploid `gen_tibble`s
#'   are supported: pseudohaploid individuals (see
#'   [tidypopgen::gt_pseudohaploid()]) contribute a single allele per locus.
#'   `P` gives the frequency of the **alternate** allele (`allele_alt` in
#'   [tidypopgen::show_loci()]) in each ancestral population.
#'
#'   The C++ code started as a port of the Julia package
#'   [OpenADMIXTURE.jl](https://github.com/OpenMendel/OpenADMIXTURE.jl)
#'   (Ko et al. 2023), from which its solver of the quadratic programs, its
#'   projections, its quasi-Newton step and the structure of its fitting
#'   loop are derived; the alternating least squares of the SVD starts are
#'   adapted from [ADAMIXTURE](https://github.com/AI-sandbox/ADAMIXTURE);
#'   the damped quasi-Newton retries, zero-clamped observed curvature for
#'   genotype likelihoods, first-order KKT optimality check,
#'   single-precision Hessian accumulation at `k >= 8`, multi-start
#'   convergence test (`n_conv`) and Q-matrix distances are adapted from
#'   [admixer](https://github.com/aalbrechtsen/admixer)
#'   (see `system.file("COPYRIGHTS", package = "tidygenclust")`).
#'
#'   ## Algorithm
#'
#'   As in ADMIXTURE, each run starts from random values primed by
#'   `n_em_iter` EM iterations (the EM algorithm of FRAPPE, Tang et al.
#'   2005), unless it starts from the SVD (see below). Each iteration then
#'   applies two rounds of block updates, each a Newton step for the
#'   ancestry proportions of each individual given P, then for the allele
#'   frequencies of each locus given the new Q, each step solved exactly as
#'   a small quadratic program on its feasible set (Lange 2010). The changes
#'   made by the block updates of the last `n_qn` iterations give a
#'   quasi-Newton step (Zhou, Alexander and Lange 2011), which is kept only
#'   if it improves the log-likelihood of the previous iteration; if
#'   rejected, the extrapolation step is retried up to twice with the step
#'   halved before falling back to the plain block updates. For called
#'   genotypes with `k >= 8`, the Newton steps accumulate the blocked
#'   Hessians in single precision before adding into double-precision
#'   accumulators, while gradients, log-likelihoods, quadratic programs, EM
#'   priming and all genotype-likelihood fits stay in double precision. All
#'   estimates are kept within \[1e-5, 1 - 1e-5\], as in ADMIXTURE.
#'
#'   Iterations stop when the relative change in log-likelihood falls below
#'   `rtol` (a decrease never counts as convergence) and, if `step_tol` is
#'   given, when the first round of block updates of the iteration changes
#'   no estimate by more than `step_tol`. A threshold `rtol = 1e-7` takes
#'   10-20% less time than the default, but can stop a few log-likelihood
#'   units short of convergence, with ancestry proportions up to about 0.05
#'   away from the converged ones. The log of each run (element `log` of the
#'   result) gives, for each iteration, the log-likelihood and its relative
#'   change, the largest change of the first round of block updates
#'   ("step"), and the log-likelihoods of the quasi-Newton point ("QN") and
#'   of the plain block updates ("basic", only computed when the
#'   quasi-Newton point is rejected), followed at the end of the run by the
#'   quasi-Newton rejection and damping counts and a first-order KKT
#'   optimality check (maximum projected gradient for P and Q).
#'
#'   ## Fixed Q or P
#'
#'   `init_q` and `init_p` give starting values, and with `fix_q = TRUE` or
#'   `fix_p = TRUE`, Q or P stays at its starting value. With P fixed, e.g.
#'   at the allele frequencies of a reference panel estimated by an earlier
#'   run, the ancestry of each individual of `x` is estimated on its own
#'   given them (a "projection"), so `x` can hold any number of individuals
#'   (even a single one).
#'
#'   ## Supervised analyses
#'
#'   As with ADMIXTURE's `--supervised` option, `supervised` gives the
#'   population of some reference individuals (and `NA` for the individuals
#'   to estimate), and each population is one of the `k` ancestral
#'   populations, so `k` must equal their number. The ancestry proportions
#'   of each reference individual are fixed at 1 for its population and 0
#'   for the others (moved inside the feasible set, to 1 - (k - 1) 1e-5 and
#'   1e-5, as ADMIXTURE reports); P is estimated from all the individuals,
#'   and the ancestry of the other individuals given it. The columns of Q and
#'   P follow the populations in the order of the levels of `supervised` if
#'   it is a factor, or of their first appearance otherwise (the order of
#'   ADMIXTURE's `.pop` file), and the element `ref_pops` of the result lists
#'   them (the columns of Q keep the names `.Q1`, `.Q2`, ..., which
#'   tidypopgen's methods expect).
#'
#'   Cross-validation is available: the reference individuals stay fixed in
#'   the fit of each fold, and their genotypes belong to the folds and are
#'   predicted like the others. `init_q` (whose rows for the reference
#'   individuals are ignored) and `init_p` can give starting values; `fix_q`,
#'   `fix_p` and the starts from the SVD are not available. With many
#'   reference individuals, starting P from the allele frequencies of the
#'   reference populations, as fastmixture does, can save iterations: pass
#'   them as `init_p` (e.g. from [tidypopgen::loci_alt_freq()] on the
#'   individuals of each population, in the order of the columns), with
#'   `n_em_iter = 0` (the individuals to estimate then start from random
#'   values).
#'
#'   ## Genotype likelihoods
#'
#'   tidygenclust does not store genotype likelihoods: a package that does
#'   gives them to `gt_radmix()` through a method of [gt_radmix_data()] for
#'   its class. Each individual has the likelihoods of its data (its reads)
#'   given each of the three genotypes at a locus, with 0, 1 and 2 copies of
#'   `allele2`. The model is that of NGSadmix (Skotte et al. 2013): the
#'   genotypes follow the ADMIXTURE model, with `P` the frequency of
#'   `allele2` (often the minor allele), and the log-likelihood is
#'   \deqn{\sum_{ij} \log \sum_{g=0}^{2} P(D_{ij} | g) P(g | x_{ij}),}{
#'   sum_ij log sum_g P(D_ij | g) P(g | x_ij),}
#'   where \eqn{x_{ij} = \sum_k q_{ik} p_{kj}}{x_ij = sum_k q_ik p_kj},
#'   \eqn{P(g | x)}{P(g | x)} is binomial (Hardy-Weinberg proportions), and
#'   the likelihoods \eqn{P(D_{ij} | g)}{P(D_ij | g)} of each individual are
#'   normalised to sum to 1, as in the beagle files read by NGSadmix.
#'   Individuals without data at a locus do not contribute to it, whereas
#'   NGSadmix counts \eqn{\log(1/3)}{log(1/3)} for each of them; otherwise,
#'   the log-likelihoods of the two programs are the same. Unlike NGSadmix,
#'   which by default drops loci with a minor allele frequency below 0.05
#'   (its option `-minMaf`), `gt_radmix()` uses all the loci of `x`.
#'
#'   The algorithm is the same as for genotypes, with the expected numbers
#'   of copies of each allele, given the likelihoods and the current
#'   estimates, in place of the observed ones (the EM steps are then those
#'   of NGSadmix). By default (`gl_curvature = "complete"`), the Newton steps
#'   use the curvature of the expected log-likelihood of the genotypes (that
#'   of the EM algorithm), which keeps every quadratic program convex, but
#'   makes the steps short where genotypes are uncertain. With
#'   `gl_curvature = "observed"`, they use the curvature of the
#'   log-likelihood itself, floored at zero: on simulated low-depth data,
#'   fits are substantially faster and reach maxima at least as good, though
#'   as each fit takes a different path, a given run can reach a different
#'   maximum.
#'   Cross-validation, supervised analyses and the starts from the SVD are
#'   available; `use_imputed` is not.
#'
#'   ## Starting values from the SVD
#'
#'   With `init = "svd"` or `init = "svd_block"`, each run starts from the
#'   principal components of the genotypes rather than from random values,
#'   as in ADAMIXTURE (Saurina-i-Ricos et al. 2026) and fastmixture
#'   (Santander et al. 2024). A truncated SVD of the genotypes (centred by
#'   twice the allele frequency f and scaled by sqrt(2 f (1 - f)), as by
#'   default in [tidypopgen::gt_pca()]) with `max(k) + 5` components (so
#'   the data need more than `max(k) + 5` individuals and loci) is computed
#'   once and shared by all the runs. For each run, bounded alternating
#'   least squares (ALS) find Q and P whose product approximates the allele
#'   frequencies predicted by the first `k + 5` components, from random
#'   allele frequencies; the best of 3 such solutions, by log-likelihood,
#'   starts the fit, without EM priming. The ALS only uses the SVD, not the
#'   genotypes, so it is fast. Pseudohaploids enter the SVD as homozygotes.
#'
#'   With `init = "svd"`, the SVD is computed by [tidypopgen::gt_pca()].
#'   Missing genotypes need no imputation there (as in PLINK 1.9, each pair
#'   of individuals is compared over the loci genotyped in both), but a pair
#'   of individuals without any locus genotyped in both (common with ancient
#'   DNA of low coverage) stops it. With more than 20,000 individuals, the
#'   SVD is randomised (`gt_pca(method = "random")`) and needs the missing
#'   genotypes imputed first (e.g. with [tidypopgen::gt_impute_simple()]).
#'   Imputed genotypes, if any, are used for the SVD, but the fit ignores
#'   them (unless `use_imputed = TRUE`).
#'
#'   With `init = "svd_block"`, the SVD is a randomised SVD (Halko,
#'   Martinsson and Tropp 2011) computed by passes over the genotypes,
#'   without storing them, so that its memory is linear in the numbers of
#'   individuals and loci. Missing genotypes are imputed with the mean on
#'   the fly, so they need no imputation, whatever their pattern (imputed
#'   genotypes are used only with `use_imputed = TRUE`, as in the fit). Its
#'   random test matrix depends on the first value of `seed`, and
#'   `svd_power` sets its number of power iterations (each makes the
#'   trailing components more accurate, at the cost of two more passes over
#'   the data; the default is enough for the leading components, those of
#'   the structure). With genotype likelihoods, both values of `init` give
#'   this SVD, of the posterior dosages of the genotypes (their expected
#'   numbers of copies of `allele2`) under Hardy-Weinberg proportions with
#'   the allele frequencies estimated from the likelihoods (emMAF, Kim et
#'   al. 2011), as in the first step of PCAngsd (Meisner and Albrechtsen
#'   2018); an individual without data at a locus gets the mean dosage.
#'
#'   Imputing with the mean pulls the individuals with many missing
#'   genotypes towards the centre of the SVD (by about their fraction of
#'   loci with data), and hence their starting ancestry towards the mean of
#'   the sample. For the SVD computed by passes over the data,
#'   `svd_scores` corrects the scores of the individuals (their rows of U)
#'   for this, as [tidypopgen::predict.gt_pca()] corrects projections:
#'   `"least_squares"` refits each individual by least squares on the loci
#'   at which it has data (as `lsqproject` in smartpca), at the cost of two
#'   more passes over the data, and `"plink"` divides its scores by its
#'   fraction of loci with data (as PLINK 1.9 projects individuals), at the
#'   cost of one. On ancient DNA, `"least_squares"` gave starts of much
#'   higher likelihood, which converged in fewer iterations to the same
#'   maximum. For genotype likelihoods, the loci with data are those with
#'   reads, so the corrections do not undo the shrinkage of the posterior
#'   dosages of individuals of low depth. By default (`"simple"`), the
#'   scores are not corrected, as in ADAMIXTURE.
#'
#'   Fits from the SVD need fewer iterations (often less than half as many
#'   as from random starts in our tests), and usually reach a good fit
#'   (though, as from any start, not always the best one): they suit a
#'   single fit of a large dataset, or a first exploration. However, the
#'   starts of different runs vary little, and favour some solutions over
#'   others: to explore the modes of the likelihood with several runs (e.g.
#'   with [gt_clumppling()]), use random starts (the default), and do not
#'   mix runs started in the two ways.
#'
#'   ## Multi-start convergence testing
#'
#'   The ADMIXTURE likelihood is multimodal, so a single run can stop at a
#'   local optimum. Setting `n_conv` (an integer of at least 2, following
#'   `admixer`'s `--conv` option) turns on early-stopping multi-start
#'   convergence testing for each value of `k`: `gt_radmix()` runs up to
#'   `n_runs` independent starts and, after each run, aligns all completed
#'   `Q` matrices of that `k` to the run with the highest log-likelihood via
#'   the Hungarian algorithm (see [gt_admix_conv()]). As soon as at least
#'   `n_conv` runs (including the best run itself) agree with the best run
#'   within `max |dQ| < conv_tol`, further starts for that `k` are skipped.
#'
#'   When `init` is `"svd"` or `"svd_block"` and `n_conv` is set, only run 1
#'   of each `k` uses the SVD start, and runs 2..`n_runs` use random starts,
#'   so that near-deterministic SVD starts do not cause false convergence.
#'   When `crossval = TRUE` and `n_conv` is set, cross-validation is computed
#'   only for the highest-log-likelihood run of each `k` (with `NA` for the
#'   other runs of that `k`), avoiding redundant fold refits. All completed
#'   runs are kept in the returned `gt_admix` object (so [gt_clumppling()]
#'   can still be used on it), together with `conv` (the convergence table
#'   from [gt_admix_conv()]) and `conv_reached` (a named logical vector, one
#'   entry per unique `k`).
#'
#'   ## Cross-validation
#'
#'   With `crossval = TRUE`, the cross-validation error of ADMIXTURE
#'   (Alexander and Lange 2011) is computed for each run, to choose `k`
#'   (lower is better; see `autoplot(type = "cv")`). The observed genotypes
#'   are split into `n_folds` folds of roughly equal size; for each fold,
#'   the model is refitted with the genotypes of that fold treated as
#'   missing, and each of them is predicted by its expected value
#'   \eqn{\mu = n \sum_k q_{ik} p_{kj}}{mu = n sum_k q_ik p_kj}, where
#'   \eqn{n} is the number of allele copies of the individual (1 for
#'   pseudohaploids). The error is the binomial deviance
#'   \deqn{d(g, \mu) = g \log(g / \mu) + (n - g) \log((n - g) / (n - \mu))}{
#'   d(g, mu) = g log(g / mu) + (n - g) log((n - g) / (n - mu))}
#'   averaged over all the masked genotypes of all folds. Where ADMIXTURE
#'   does not document its choices, each fold is refitted starting from the
#'   estimates for the full data, and genotypes are assigned to folds by a
#'   hash of their position and of a seed drawn from the random number
#'   generator (reproducible with `seed`), so the folds differ from those of
#'   ADMIXTURE, and the errors agree with ADMIXTURE's closely but not
#'   exactly. Cross-validation does not change the estimates of Q and P.
#'
#'   With genotype likelihoods, the folds are drawn over the individuals and
#'   loci with data, and the error of a masked individual and locus is the
#'   deviance of its likelihoods,
#'   \deqn{d = \log \max_x f(x) - \log f(x_{ij}),}{
#'   d = log max_x f(x) - log f(x_ij),}
#'   where \eqn{f(x) = \sum_{g} P(D_{ij} | g) P(g | x)}{
#'   f(x) = sum_g P(D_ij | g) P(g | x)} is the likelihood of its data given a
#'   frequency \eqn{x} of `allele2`, maximised over \eqn{x} in
#'   \eqn{[0, 1]}, and \eqn{x_{ij}}{x_ij} is the prediction of the refitted
#'   model. For the likelihoods of a hard call, this is the binomial deviance
#'   above (with \eqn{n = 2}); with uncertain genotypes, the errors are
#'   smaller, so they can be compared across values of `k`, but not with
#'   those of genotypes.
#'
#'   Each run needs `n_folds` more fits, which usually converge in a few
#'   iterations. They stop earlier than the fit to the full data
#'   (`cv_rtol = 1e-7`, against `rtol = 1e-8`), and can be shortened further
#'   with `cv_max_iter` (ADAMIXTURE refits each fold with 5 iterations) or a
#'   larger `cv_rtol`. This saves time, but biases the errors downwards, the
#'   more so at larger `k`, as each refit starts from estimates that have
#'   seen the masked genotypes. On `EUR_subset` (`k` = 1-6), the default
#'   halved the cost of cross-validation, with biases (at most 2e-4) smaller
#'   than the differences between the errors of successive values of `k`
#'   (5e-4 to 3e-3), and did not change the value of `k` with the lowest
#'   error. To refit each fold to convergence, set `cv_rtol = rtol`.
#'
#'   ## Reproducibility and threads
#'
#'   The random starting values, the randomised SVD of `init = "svd_block"`
#'   (and of both SVD starts for genotype likelihoods) and the folds of
#'   cross-validation are drawn from R's random number generator, so runs
#'   are reproducible with `seed` (or [set.seed()]). The passes over the
#'   data run on `n_cores` threads, with the work divided in a way that
#'   depends only on the dimensions of the data, so the results are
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
#'   the memory can be analysed. When the part of the file read by a pass is
#'   larger than 0.8 times the memory available (on Linux, `MemAvailable` or
#'   the limit of the control group), the passes stream it: they work on one
#'   chunk of loci at a time, while the operating system reads the next one.
#'   Genotypes that fit in memory, with 8,192 individuals or more, also have
#'   some passes in chunks of loci, which is faster. The results are
#'   identical either way. The option `tidygenclust.radmix_stream` forces
#'   streaming on (`TRUE`) or off (`FALSE`, which also turns off the chunks
#'   in memory), and `tidygenclust.radmix_chunk_mb` sets the size of the
#'   chunks in MB (by default, a sixteenth of the memory available, between
#'   16 and 256 MB, when streaming, and 64 MB in memory). Once the data are
#'   much larger than the memory, a fit runs at the speed of the disk.
#'
#'   ## Comparison with ADMIXTURE
#'
#'   The model, the log-likelihood and the algorithm are those of ADMIXTURE,
#'   so both programs reach the same maximum likelihood estimates, up to
#'   local optima and the convergence criterion (ADMIXTURE stops when the
#'   log-likelihood increases by less than 1e-4 between iterations). The
#'   test suite checks this, and that the cross-validation errors and the
#'   supervised estimates agree, on the `EUR_subset` data of SnpArrays.jl.
#'   Note that:
#'   - ADMIXTURE reports the frequency of the second allele in the PLINK bim
#'     file, which for a `gen_tibble` is the reference allele, so its P
#'     matrices are 1 - P of those returned here;
#'   - ADMIXTURE treats the autosomal genotypes of every individual as
#'     diploid, whereas `gt_radmix()` counts a single allele per locus for
#'     pseudohaploid individuals;
#'   - `supervised` gives the populations as a vector (with `NA` for the
#'     individuals to estimate) instead of a `.pop` file (with `-`);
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
#'   Albrechtsen A (2026) admixer: fast ancestry estimation with multi-start
#'   convergence testing. <https://github.com/aalbrechtsen/admixer>
#'
#' @param x a [`tidypopgen::gen_tibble`] (possibly grouped), or genotype
#'   likelihoods from another package (see "Genotype likelihoods" in the
#'   details)
#' @param k an integer vector giving the number(s) of ancestral populations
#' @param n_runs the number of runs for each value of `k` (defaults to 1).
#'   When `n_conv` is set, `n_runs` sets the maximum number of runs per `k`
#'   and must be at least `n_conv`
#' @param seed the seeds of the runs: a vector of length `n_runs` (the same
#'   seeds are used for each `k`) or of length `n_runs * length(k)`; when
#'   `n_conv` is set, a single number is also accepted and expanded to
#'   `seed + seq_len(n_runs) - 1` for each `k`. The state of the global
#'   random number generator is restored on exit. Defaults to `NULL`, to
#'   draw from (and advance) the global generator
#' @param max_iter the maximum number of iterations (defaults to 1000; 0
#'   returns the starting values, after any EM priming)
#' @param rtol the convergence threshold on the relative change in
#'   log-likelihood between iterations (defaults to 1e-8; see "Algorithm"
#'   in the details)
#' @param step_tol optional second convergence threshold (e.g. 1e-4), on the
#'   largest change of any ancestry proportion or allele frequency in the
#'   first round of block updates of an iteration: the fit then stops only
#'   when both thresholds are met. Defaults to `NULL`, to stop on `rtol`
#'   alone; not used by the refits of cross-validation
#' @param n_em_iter the number of EM iterations that prime a random start
#'   (defaults to 5, as in ADMIXTURE); not used with the starts from the
#'   SVD, nor when both `init_q` and `init_p` are given
#' @param n_qn the number of secant pairs used by the quasi-Newton
#'   acceleration (defaults to 3, as in ADMIXTURE)
#' @param gl_curvature the curvature of the Newton steps for genotype
#'   likelihoods: `"complete"` (the default), that of the expected
#'   log-likelihood of the genotypes, or `"observed"`, that of the
#'   log-likelihood itself (floored), usually faster on low-depth data. Not
#'   used with genotypes, for which the two are the same
#' @param init how the starting values of each run are chosen: `"random"`
#'   (the default), random values primed by `n_em_iter` EM iterations, as in
#'   ADMIXTURE; `"svd"`, from a truncated SVD of the genotypes computed by
#'   [tidypopgen::gt_pca()]; or `"svd_block"`, from a randomised SVD
#'   computed by passes over the genotypes. The starts from an SVD cannot be
#'   combined with `init_q`, `init_p` or `supervised` (see "Starting values
#'   from the SVD" in the details)
#' @param svd_power the number of power iterations of the randomised SVD of
#'   `init = "svd_block"`, and of both SVD starts for genotype likelihoods
#'   (defaults to 3)
#' @param svd_scores how the scores of the individuals in the SVD are
#'   corrected for missing data: `"simple"` (the default), not at all;
#'   `"least_squares"`, refitted on the loci at which each individual has
#'   data; or `"plink"`, divided by its fraction of loci with data. Only
#'   with `init = "svd_block"`, or either SVD start for genotype likelihoods
#' @param init_q optional matrix (individuals x k) of starting ancestry
#'   proportions; only with a single value of `k`
#' @param init_p optional matrix (loci x k) of starting allele frequencies,
#'   as the P matrices returned by this function (those of
#'   [tidypopgen::gt_admixture()] give the frequency of the reference allele,
#'   so use `1 - P`); only with a single value of `k`. Its rows are matched
#'   to the loci of `x` by their names if it has row names (other loci are
#'   then ignored), and by position otherwise
#' @param fix_q,fix_p booleans; if `TRUE`, Q (respectively P) is kept at the
#'   value given in `init_q` (respectively `init_p`). Default to `FALSE`;
#'   they cannot both be `TRUE`, nor be combined with `crossval` or
#'   `supervised`
#' @param supervised optional vector (character or factor) with one element
#'   per individual of `x`, for a supervised analysis: the population of
#'   each reference individual, whose ancestry is then fixed, and `NA` for
#'   the individuals to estimate. `k` must be a single value, equal to the
#'   number of populations
#' @param use_imputed boolean; if `TRUE`, imputed genotypes are used as if
#'   they were observed; otherwise they are treated as missing (the
#'   default). Not available for genotype likelihoods
#' @param crossval boolean; should the cross-validation error be computed
#'   (defaults to `FALSE`)?
#' @param n_folds the number of folds of cross-validation, at least 2
#'   (defaults to 5, as in ADMIXTURE)
#' @param cv_max_iter,cv_rtol the maximum number of iterations and the
#'   convergence threshold of the refit of each fold in cross-validation
#'   (default to `max_iter`, and to 1e-7, or `rtol` if it is larger).
#'   Smaller `cv_max_iter` or larger `cv_rtol` make cross-validation faster,
#'   but bias its errors downwards
#' @param n_conv optional integer of at least 2 enabling early-stopping
#'   multi-start convergence testing: for each `k`, up to `n_runs` runs are
#'   performed and fitting stops as soon as `n_conv` runs agree with the
#'   highest-log-likelihood run within `conv_tol` (see "Multi-start
#'   convergence testing" in the details). Defaults to `NULL` (run all
#'   `n_runs` starts without early stopping); cannot be combined with
#'   `fix_q`, `fix_p`, or both `init_q` and `init_p`
#' @param conv_tol positive numeric scalar; threshold on `max |dQ|` (after
#'   optimal cluster matching) used with `n_conv` to decide whether a run
#'   agrees with the best run (defaults to `0.01`)
#' @param n_cores the number of threads (defaults to 1); the results do not
#'   depend on it
#' @param verbose boolean; should progress be printed (defaults to `FALSE`)?
#'   A verbose fit also computes and logs the log-likelihood every 5 EM
#'   iterations of the priming, which leaves the estimates unchanged
#' @returns an object of class `gt_admix`, a list with elements:
#' - `k` the number of ancestral populations of each run
#' - `Q` a list of [tidypopgen::q_matrix()] objects (individuals x k) with
#'   the ancestry proportions
#' - `P` a list of matrices (loci x k, with the names of the loci as row
#'   names) with the frequencies of the alternate allele (of `allele2` for
#'   genotype likelihoods)
#' - `log` a list with the log of each run (a character vector)
#' - `loglik` the log-likelihood of each run
#' - `converged` whether each run converged
#' - `cv` the cross-validation error of each run (only if `crossval` is
#'   `TRUE`; when `n_conv` is set, computed only for the best run of each
#'   `k`, with `NA` for the other runs)
#' - `conv_table` a tibble summarising multi-start agreement (as returned by
#'   [gt_admix_conv()]; only when `n_conv` is set)
#' - `conv_reached` a named logical vector with one entry per unique `k`,
#'   `TRUE` if at least `n_conv` runs agreed with the best run (only when
#'   `n_conv` is set)
#' - `id` the id column of `x`
#' - `group` the group column of `x` (only if `x` is grouped)
#' - `ref_pops` the reference population of each column of Q and P (only
#'   for a supervised analysis)
#' - `algorithm` `"radmix"`
#'
#' The runs are ordered by `k`, then by run.
#' @seealso [gt_admix_conv()] to inspect multi-start convergence on any
#'   `gt_admix` object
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
                      init_q = NULL, init_p = NULL, fix_q = FALSE,
                      fix_p = FALSE, supervised = NULL,
                      use_imputed = FALSE, crossval = FALSE, n_folds = 5,
                      cv_max_iter = max_iter, cv_rtol = max(rtol, 1e-7),
                      n_conv = NULL, conv_tol = 0.01,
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
  for (flag in c("fix_q", "fix_p", "use_imputed", "crossval", "verbose")) {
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
  # (whole numbers, checked above, stored as integers from now on)
  k <- as.integer(k)
  n_runs <- as.integer(n_runs)
  n_folds <- as.integer(n_folds)
  radmix_check_conv_tol(conv_tol)
  if (!is.null(n_conv)) {
    check_count(n_conv, "n_conv", min = 2,
      message = "'n_conv' should be NULL or an integer of at least 2"
    )
    n_conv <- as.integer(n_conv)
    if (n_runs < n_conv) {
      stop(
        "'n_runs' (", n_runs, ") must be at least 'n_conv' (", n_conv,
        "): 'n_runs' sets the maximum number of runs per 'k'",
        call. = FALSE
      )
    }
    if (fix_q || fix_p) {
      stop("'n_conv' cannot be used with 'fix_q' or 'fix_p'", call. = FALSE)
    }
    if (!is.null(init_q) && !is.null(init_p)) {
      stop(
        "'n_conv' cannot be used when both 'init_q' and 'init_p' are given",
        call. = FALSE
      )
    }
  }
  # seeds are given to set.seed() for each run: check them now, rather than
  # after the first fits
  if (!is.null(seed) && (!is.numeric(seed) || any(!is.finite(seed)))) {
    stop("'seed' should only contain numbers", call. = FALSE)
  }
  if (is.null(n_conv)) {
    n_seeds_ok <- length(seed) %in% c(n_runs, n_runs * length(k))
    if (!is.null(seed) && !n_seeds_ok) {
      stop(
        "'seed' should be a vector of length 'n_runs' OR 'n_runs' * ",
        "'length(k)'",
        call. = FALSE
      )
    }
    # as in gt_admixture(), seeds can be given per run (and reused for each
    # k) or per combination of k and run
    if (!is.null(seed) && length(seed) == n_runs) {
      seed <- rep(seed, length(k))
    }
  } else if (!is.null(seed)) {
    n_seeds_ok <- length(seed) %in% c(1L, n_runs, n_runs * length(k))
    if (!n_seeds_ok) {
      stop(
        "'seed' should be a single number or a vector of length 'n_runs' ",
        "OR 'n_runs' * 'length(k)'",
        call. = FALSE
      )
    }
    # a scalar seed with n_conv expands to consecutive seeds per k, matching
    # admixer
    if (length(seed) == 1L) {
      seed <- rep(seed + seq_len(n_runs) - 1L, length(k))
    } else if (length(seed) == n_runs) {
      seed <- rep(seed, length(k))
    }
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
  # which label the rows of Q and of P (the loci table of x, in the order of
  # the loci of the data, is also used below to match init_p and to name
  # the rows of P)
  loci <- tidypopgen::show_loci(x)
  n_loci_x <- nrow(loci)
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
  # data larger than the memory are streamed, and genotypes in memory with
  # many individuals have their Q-side passes in chunks of loci
  # (R/radmix_stream.R): the same results, faster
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
  if (svd_scores != "simple" && !block_svd) {
    stop(
      "'svd_scores' can only be used with ",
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
    p_rows <- match(loci$name, rownames(init_p))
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
  # RNG state is saved above, as it can draw random numbers.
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
      # the scores of the individuals corrected for missing data (unchanged
      # with the default)
      svd_factors <- radmix_svd_scores(data, svd_factors,
        scores = svd_scores, n_cores = n_cores
      )
    } else {
      svd_factors <- radmix_svd_factors(x, rank = svd_rank, n_cores = n_cores)
    }
  }

  # Run the fits, one per combination of k and run, filling in the elements
  # of the gt_admix object in the same order as gt_admixture() (by k, then by
  # run). When n_conv is set, runs for each k stop early once n_conv starts
  # agree with the best run so far within conv_tol.
  if (!is.null(n_conv) && svd_start && verbose) {
    message(
      "Convergence testing with ", init_arg,
      ": using the SVD start for run 1 of each k and random starts for ",
      "subsequent runs"
    )
  }
  adm_list <- list(
    k = integer(0), Q = list(), P = list(), log = list(),
    loglik = numeric(0), converged = logical(0)
  )
  if (crossval) adm_list$cv <- numeric(0)
  # position of the current run in the output (with n_conv, early stopping
  # can make each k use fewer than n_runs slots, so `seed` is indexed by
  # `(k_idx - 1L) * n_runs + this_rep` rather than `index`)
  index <- 1L
  for (k_idx in seq_along(k)) {
    this_k <- k[k_idx]
    if (!is.null(n_conv)) {
      k_q_mats <- list()
      k_loglik <- numeric(0)
      k_indices <- integer(0)
      k_converged <- FALSE
      best_rep <- 1L
      n_agree <- 0L
    }
    for (this_rep in seq_len(n_runs)) {
      # each run starts from its own seed, if given
      if (!is.null(seed)) {
        set.seed(seed[(k_idx - 1L) * n_runs + this_rep])
      }
      if (verbose) {
        message("Running k = ", this_k, ", run ", this_rep)
      }
      # Each run draws its own random start inside the C++ code. When both
      # init_q and init_p are given, that start is overwritten and EM
      # priming is skipped, so all the runs give the same result. An SVD
      # start gives both, from ALS solutions that each run draws from its
      # own random allele frequencies. With n_conv, only run 1 of each k
      # uses the SVD start so near-deterministic starts cannot cause false
      # convergence.
      run_q <- init_q
      run_p <- init_p
      use_svd <- svd_start && (is.null(n_conv) || this_rep == 1L)
      if (use_svd) {
        start <- radmix_svd_start(data,
          factors = svd_factors, k = this_k, n_cores = n_cores,
          verbose = verbose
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
      # the log of a run starts with that of its SVD start
      if (use_svd) fit$log <- c(start$log, fit$log)
      # P has one row per locus, in the order of show_loci(x), and gives the
      # frequency of the alternate allele in each ancestral population (of
      # allele2, for genotype likelihoods)
      p_mat <- fit$p
      dimnames(p_mat) <- list(loci$name, paste0(".P", seq_len(this_k)))
      adm_list$k[index] <- this_k
      # q_matrix() gives Q the class and column names (.Q1, .Q2, ...) that
      # tidypopgen's methods (autoplot(), tidy(), augment()) expect
      adm_list$Q[[index]] <- tidypopgen::q_matrix(fit$q)
      adm_list$P[[index]] <- p_mat
      adm_list$log[[index]] <- fit$log
      adm_list$loglik[index] <- fit$loglik
      adm_list$converged[index] <- fit$converged
      if (is.null(n_conv)) {
        if (crossval) {
          # The folds of each run get their own seed, drawn from R's random
          # number generator after the main fit (so that the main fit, and
          # hence Q and P, are the same with or without cross-validation),
          # and therefore reproducible with `seed`. The seed is an integer in
          # [0, 2^31), stored exactly as a double, as radmix_set_cv()
          # expects. Cross-validation also draws random numbers in the fits
          # of the folds, so the state of the generator is restored
          # afterwards: otherwise, without `seed`, it would shift the random
          # starts of the following runs, and change their estimates.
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
        index <- index + 1L
      } else {
        if (crossval) adm_list$cv[index] <- NA_real_
        k_q_mats[[this_rep]] <- fit$q
        k_loglik[this_rep] <- fit$loglik
        k_indices[this_rep] <- index
        conv_res <- radmix_conv_check(k_q_mats, k_loglik, conv_tol)
        best_rep <- conv_res$best
        n_agree <- conv_res$n_agree
        if (verbose) {
          message(
            "k = ", this_k, ", run ", this_rep, ": loglik = ",
            formatC(fit$loglik, format = "f", digits = 4),
            ", max |dQ| to best = ",
            sprintf("%.4g", conv_res$max_abs[this_rep]),
            ", ", n_agree, " of ", this_rep, " runs agree"
          )
        }
        index <- index + 1L
        if (n_agree >= n_conv) {
          k_converged <- TRUE
          break
        }
      }
    }
    if (!is.null(n_conv)) {
      if (verbose) {
        status <- if (k_converged) "Converged" else "Not converged"
        message(
          status, " for k = ", this_k, ": ", n_agree, " of ",
          length(k_q_mats), " runs agree with best run (run ", best_rep,
          ", max |dQ| < ", conv_tol, ")"
        )
      }
      if (crossval) {
        # With n_conv, run cross-validation only on the highest-loglik run
        # of this k, preserving the RNG state so CV never perturbs later k.
        best_index <- k_indices[best_rep]
        if (!exists(".Random.seed", envir = globalenv())) {
          stats::runif(1)
        }
        rng_state <- get(".Random.seed", envir = globalenv())
        cv_seed <- floor(stats::runif(1) * 2^31)
        best_fit <- list(
          q = unname(unclass(adm_list$Q[[best_index]])),
          p = unname(adm_list$P[[best_index]])
        )
        cv_res <- radmix_cv(data,
          fit = best_fit, k = this_k, n_folds = n_folds, cv_seed = cv_seed,
          sup_q = sup$q, max_iter = cv_max_iter, rtol = cv_rtol,
          n_qn = n_qn,
          n_cores = n_cores
        )
        assign(".Random.seed", rng_state, envir = globalenv()) # nolint
        adm_list$cv[best_index] <- cv_res$cv
        adm_list$log[[best_index]] <- c(adm_list$log[[best_index]], cv_res$log)
        if (verbose) message(utils::tail(cv_res$log, 1))
      }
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
  if (!is.null(n_conv)) {
    conv_tbl <- gt_admix_conv(adm_list, conv_tol = conv_tol)
    adm_list$conv_table <- conv_tbl
    unique_k <- unique(adm_list$k)
    conv_reached <- vapply(unique_k, function(kv) {
      sum(conv_tbl$agrees[conv_tbl$k == kv]) >= n_conv
    }, logical(1))
    names(conv_reached) <- as.character(unique_k)
    adm_list$conv_reached <- conv_reached
  }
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
