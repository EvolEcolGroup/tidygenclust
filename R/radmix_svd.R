#' The factors of a truncated SVD of the genotypes, for the starts of
#' gt_radmix(init = "svd")
#'
#' Computes a truncated SVD of the genotypes of `x` with
#' [tidypopgen::gt_pca()], each locus being centred by twice the frequency f
#' of its alternate allele and scaled by sqrt(2 f (1 - f)), as with the
#' default scaling of tidypopgen's PCAs (Patterson et al. 2006), and returns
#' it as factors of the expected allele frequencies of the individuals. With
#' G the genotypes (individuals x loci), the SVD gives
#' (G - 2 1 f') S^-1 ~ U D V', with S the diagonal matrix of the scales, so
#' the expected frequencies G' / 2 (loci x individuals) are approximately
#' f 1' + 0.5 Z U', with Z = S V D. f is the frequency among the observed
#' genotypes, as the allele frequencies of ADAMIXTURE's start (one allele
#' per pseudohaploid, which are coded 0 or 2, so that half their dosage is
#' their allele frequency, as for diploids). Monomorphic loci are left
#' unscaled: their centred genotypes are all zero, so they do not contribute
#' to the SVD, and their rows of Z are zero.
#'
#' Up to `max_grm` individuals, gt_pca() uses `method = "partial"`: the
#' leading eigenvectors of the relationship matrix of the standardised
#' genotypes, built from blocks of loci (of about 128 MB) with its own
#' matrix products, which do not need an optimised BLAS (12 s against 195 s
#' for bigstatsr's partial SVD on 1,000 x 300,000 genotypes with R's
#' reference BLAS, in tidypopgen's tests). Missing genotypes need no
#' imputation there: each pair of individuals is compared over the loci
#' genotyped in both, as in PLINK 1.9, and the loadings V are computed with
#' missing genotypes as 0 (the mean, once centred). With more individuals,
#' whose relationship matrix would take 8 bytes per pair (3.2 GB for
#' 20,000), it uses `method = "random"`, bigstatsr's randomised SVD (memory
#' linear in the numbers of individuals and loci), which needs complete
#' genotypes. In both cases, imputed genotypes, when the backing file has
#' them, replace the missing ones (they are switched on during the call).
#' @param x a [`tidypopgen::gen_tibble`]
#' @param rank the number of components
#' @param n_cores the number of cores used for the allele frequencies, the
#'   missingness and the SVD
#' @param max_grm the largest number of individuals for which the SVD uses
#'   the relationship matrix (`method = "partial"`)
#' @returns a list with elements `z` (loci x rank), `u` (individuals x
#'   rank) and `f` (the frequency of the alternate allele at each locus), in
#'   the order of the loci and individuals of `x`
#' @keywords internal
#' @noRd
radmix_svd_factors <- function(x, rank, n_cores = 1, max_grm = 20000) {
  # the allele frequencies of a grouped gen_tibble would be computed by
  # group
  x <- dplyr::ungroup(x)
  method <- if (nrow(x) <= max_grm) "partial" else "random"
  # (gt_has_imputed() tells whether the backing file holds imputed values,
  # which then replace all the missing genotypes; without them, only the
  # relationship matrix can use missing genotypes)
  if (method == "random") {
    has_missing <- !tidypopgen::gt_has_imputed(x) &&
      any(tidypopgen::loci_missingness(x, n_cores = n_cores) > 0)
    if (has_missing) {
      stop(
        "init = \"svd\" needs a gen_tibble without missing genotypes, or ",
        "with imputed ones, for more than ", max_grm, " individuals: ",
        "impute them first with tidypopgen::gt_impute_simple() (the ",
        "imputed genotypes are only used for the starting values; the fit ",
        "ignores them, unless 'use_imputed = TRUE')",
        call. = FALSE
      )
    }
  }
  # (the frequencies of the observed genotypes, before the imputed ones are
  # switched on below)
  f <- tidypopgen::loci_alt_freq(x, n_cores = n_cores)
  # (a locus without any observed genotype, whose imputed values are
  # arbitrary)
  f[!is.finite(f)] <- 0.5
  scale <- sqrt(2 * f * (1 - f))
  scale[scale == 0] <- 1
  # gt_pca() calls the scaling function with the FBM and the indices of the
  # selected individuals and loci, and expects the values of the loci in
  # `ind.col` only; f and scale are in the order of the loci of x, i.e. of
  # their columns in the FBM
  fbm_cols <- tidypopgen::show_loci(x)$big_index
  scaling <- function(X, ind.row, ind.col) { # nolint: object_name_linter
    pos <- match(ind.col, fbm_cols)
    data.frame(center = 2 * f[pos], scale = scale[pos])
  }
  # the imputed genotypes, if any, replace the missing ones (gt_pca() uses
  # them with "partial" only when they are switched on)
  if (tidypopgen::gt_has_imputed(x) && !tidypopgen::gt_uses_imputed(x)) {
    tidypopgen::gt_set_imputed(x, set = TRUE)
    on.exit(tidypopgen::gt_set_imputed(x, set = FALSE), add = TRUE)
  }
  pca <- tidypopgen::gt_pca(x,
    k = rank, method = method, fun_scaling = scaling, n_cores = n_cores,
    total_var = FALSE
  )
  list(
    z = unname(sweep(pca$v, 2, pca$d, "*") * scale),
    u = unname(pca$u),
    f = f
  )
}

#' The factors of a truncated SVD computed by passes over the data, for the
#' starts of gt_radmix(init = "svd_block"), and of init = "svd" for genotype
#' likelihoods
#'
#' A randomised SVD (Halko, Martinsson and Tropp 2011, algorithm 4.4) with
#' `rank + 10` vectors and `n_power` power iterations, whose products with
#' the standardised dosages are passes over the data of `data` (2 n_power + 2
#' passes, plus one for the frequencies; src/radmix_block_svd.cpp). The
#' dosages are never stored, and no relationship matrix is computed, so
#' that memory grows linearly with the numbers of individuals and loci. Its
#' random test matrix is drawn from R's generator.
#'
#' - Genotypes: the observed allele counts on the diploid scale
#'   (pseudohaploids as homozygotes, as in `radmix_svd_factors()`), centred
#'   by 2 f and scaled by sqrt(2 f (1 - f)), with f the frequency of the
#'   observed alleles (one allele per pseudohaploid). A missing genotype
#'   gets the mean dosage, 2 f (0 once centred): it is imputed on the fly,
#'   so that missing genotypes need no imputation, and pairs of individuals
#'   without any locus genotyped in both (common with ancient DNA) are no
#'   problem, unlike in `radmix_svd_factors()`. With complete genotypes, the
#'   SVD is that of `radmix_svd_factors()`, up to the precision of the
#'   randomised SVD.
#' - Genotype likelihoods (a source given by a method of
#'   [gt_radmix_data()]): the genotypes are not observed, so the SVD is that
#'   of their posterior dosages (expected numbers of copies of `allele2`)
#'   under Hardy-Weinberg proportions with the frequency f of `allele2` at
#'   each locus, estimated from the likelihoods by EM (emMAF, Kim et al.
#'   2011), centred and scaled as above, as in the first step of PCAngsd
#'   (Meisner and Albrechtsen 2018); an individual without data at a locus
#'   gets the mean dosage, 2 f. For the likelihoods of hard calls without
#'   missing genotypes, the dosages are the genotypes.
#' @param data the data of `gt_radmix()`: the output of `radmix_prepare()`
#'   (genotypes), or the list of kind `"gl_source"` given by
#'   [gt_radmix_data()]
#' @param rank the number of components
#' @param n_cores the number of threads of the passes over the data
#' @param n_power the number of power iterations
#' @returns a list with elements `z` (loci x rank), `u` (individuals x
#'   rank) and `f` (the frequency of the alternate allele, or of `allele2`,
#'   at each locus), as `radmix_svd_factors()`
#' @references Halko N, Martinsson PG, Tropp JA (2011) Finding structure
#'   with randomness: probabilistic algorithms for constructing approximate
#'   matrix decompositions. SIAM Review 53: 217-288.
#'
#'   Kim SY, Lohmueller KE, Albrechtsen A, et al. (2011) Estimation of allele
#'   frequency and association mapping using next-generation sequencing
#'   data. BMC Bioinformatics 12: 231.
#'
#'   Meisner J, Albrechtsen A (2018) Inferring population structure and
#'   admixture proportions in low-depth NGS data. Genetics 210: 719-731.
#' @keywords internal
#' @noRd
radmix_block_svd_factors <- function(data, rank, n_cores = 1,
                                     n_power = 3) {
  # the allele frequencies that centre and scale the dosages (one pass)
  f <- radmix_dosage_freq_cpp(data, n_cores)
  # the number of random vectors: the rank, oversampled by 10 (Halko et al.
  # 2011)
  n_vec <- rank + 10
  # the range of the dosages: Y = X Omega, refined by power iterations
  # (each product orthonormalised first, for numerical stability)
  omega <- matrix(stats::rnorm(data$n_loci * n_vec), data$n_loci, n_vec)
  y <- radmix_dosage_prod_cpp(data, f, omega, FALSE, n_cores)
  for (it in seq_len(n_power)) {
    z <- radmix_dosage_prod_cpp(data, f, qr.Q(qr(y)), TRUE, n_cores)
    y <- radmix_dosage_prod_cpp(data, f, qr.Q(qr(z)), FALSE, n_cores)
  }
  qy <- qr.Q(qr(y))
  # X ~ Qy Qy' X = Qy B', with B = X' Qy (loci x n_vec), whose SVD
  # B = W D V' gives X ~ (Qy V) D W'
  b <- radmix_dosage_prod_cpp(data, f, qy, TRUE, n_cores)
  sv <- svd(b, nu = rank, nv = rank)
  # the factors of the expected allele frequencies, as those of
  # radmix_svd_factors(): z = W D times the scale of each locus (1 for
  # monomorphic loci, whose standardised dosages are all 0), and u = Qy V
  scale <- sqrt(2 * f * (1 - f))
  scale[scale == 0] <- 1
  list(
    z = unname(sweep(sv$u, 2, sv$d[seq_len(rank)], "*") * scale),
    u = unname(qy %*% sv$v),
    f = f
  )
}

#' Scores of the individuals corrected for missing data, for
#' gt_radmix(svd_scores)
#'
#' In the SVD of `radmix_block_svd_factors()`, an individual without data
#' at a locus gets the mean dosage, so the row of U of an individual with a
#' fraction c of its loci with data is shrunk towards 0 by about c, as in a
#' simple projection (the allele frequencies that the SVD predicts for it
#' are then about c times its own plus 1 - c times the mean, and the ALS
#' of the start gives it ancestry proportions pulled towards the mean of
#' the sample). Two corrections, as in [tidypopgen::predict.gt_pca()]:
#'
#' - `"least_squares"`: each row of U is refitted by least squares on the
#'   loci at which the individual has data (`radmix_svd_lsq_cpp()`, two
#'   passes over the data, one that counts the loci with data and one that
#'   sums the terms of the fit; the `lsqproject` of smartpca), on all the
#'   components of the SVD. The rows of individuals with no more loci than
#'   components (whose fit is not defined) are left as they are.
#' - `"plink"`: each row of U is divided by the fraction of loci at which
#'   the individual has data, as PLINK 1.9 projects individuals (one pass
#'   over the data, which only counts).
#'
#' With `"simple"`, U is left as it is. With genotype likelihoods, the
#' loci with data are those with reads: the corrections then remove the
#' shrinkage due to loci without reads, not that of the posterior dosages
#' of individuals of low depth towards the mean.
#' @param data the data given to `radmix_block_svd_factors()`
#' @param factors the output of `radmix_block_svd_factors()`
#' @param scores `"simple"`, `"least_squares"` or `"plink"`
#' @param n_cores the number of threads of the passes over the data
#' @returns `factors`, with `u` corrected, and elements `scores` (as
#'   given), `n_obs` (the number of loci at which each individual has data,
#'   or `NULL` with `"simple"`, which does not count them) and `n_unfitted`
#'   (the number of individuals whose rows were left as they are by
#'   `"least_squares"`, 0 otherwise)
#' @references Patterson N, Price AL, Reich D (2006) Population structure
#'   and eigenanalysis. PLoS Genetics 2: e190.
#' @keywords internal
#' @noRd
radmix_svd_scores <- function(data, factors, scores = "simple",
                              n_cores = 1) {
  # the correction and its counts, reported in the log of the start
  factors$scores <- scores
  factors$n_obs <- NULL
  factors$n_unfitted <- 0
  if (scores == "simple") {
    return(factors)
  }
  # the loadings of the standardised dosages, X ~ U a' (z = a * scale; see
  # radmix_block_svd_factors()); none for "plink", which only counts the
  # loci with data
  a <- matrix(0, data$n_loci, 0)
  if (scores == "least_squares") {
    scale <- sqrt(2 * factors$f * (1 - factors$f))
    scale[scale == 0] <- 1
    a <- factors$z / scale
  }
  # the number of loci with data of each individual (one pass over the
  # data) and, for "least_squares", its refitted row of U (NaN where the
  # fit is not defined; a second pass)
  res <- radmix_svd_lsq_cpp(data, factors$f, a, n_cores)
  factors$n_obs <- res$n_obs
  if (scores == "least_squares") {
    fitted <- !is.nan(res$u[, 1])
    factors$u[fitted, ] <- res$u[fitted, , drop = FALSE]
    factors$n_unfitted <- sum(!fitted)
  } else if (scores == "plink") {
    # (individuals without any data keep their row)
    frac <- res$n_obs / data$n_loci
    has_data <- frac > 0
    factors$u[has_data, ] <- factors$u[has_data, , drop = FALSE] /
      frac[has_data]
  }
  factors
}

#' A start for gt_radmix(init = "svd") and gt_radmix(init = "svd_block")
#'
#' Fits `n_starts` ALS solutions (`radmix_als_cpp()`, src/radmix_als.cpp)
#' to the factors of the SVD with K + 5 components, each from random allele
#' frequencies drawn from R's random number generator, and returns the one
#' with the highest log-likelihood (one pass over the data each). R's
#' BLAS is set to one thread while the ALS runs, and restored afterwards.
#'
#' The inputs of the ALS (the factors scaled by 0.5 and augmented with the
#' allele frequencies and a column of ones, and the weights of the loci)
#' are prepared as in ALS() of ADAMIXTURE 1.8.9 (adamixture/model/als.py,
#' Copyright (c) 2024, Ioannidis Lab, BSD 3-clause licence), from which the
#' ALS itself is adapted (see src/radmix_als.cpp and inst/COPYRIGHTS).
#' @param data the data of `gt_radmix()` (genotypes or genotype
#'   likelihoods, see `radmix_fit()`), for the log-likelihoods
#' @param factors the output of `radmix_svd_factors()`, or of
#'   `radmix_block_svd_factors()` and `radmix_svd_scores()`, with at least
#'   K + 5 components
#' @param k the number of ancestral populations
#' @param n_starts the number of ALS solutions
#' @param n_cores the number of cores (OpenMP threads)
#' @param verbose boolean; should the log be printed as it comes?
#' @returns a list with elements `q` (individuals x K), `p` (loci x K) and
#'   `log` (lines to add to the log of the fit)
#' @keywords internal
#' @noRd
radmix_svd_start <- function(data, factors, k, n_starts = 3, n_cores = 1,
                             verbose = FALSE) {
  # ADAMIXTURE uses K components; K + 5 found better starts in our tests
  # (data-raw/radmix/explore_svd_start_refined.R), for little extra cost
  rank <- k + 5
  # Pi ~ za ua' (see radmix_svd_factors())
  za <- cbind(0.5 * factors$z[, seq_len(rank), drop = FALSE], factors$f)
  ua <- cbind(factors$u[, seq_len(rank), drop = FALSE], 1)
  # the weights of the loci in the Q step: the inverse of their binomial
  # variance, bounded for loci with rare alleles, and normalised to mean one
  # (as in ADAMIXTURE)
  w <- 1 / pmax(factors$f * (1 - factors$f), 1e-3)
  w <- w / mean(w)
  add_log <- function(log, line) {
    if (verbose) message(line)
    c(log, line)
  }
  log <- add_log(character(0), paste0(
    "SVD start: best of ", n_starts, " ALS solutions, with ", rank,
    " components"
  ))
  if (!is.null(factors$scores) && factors$scores != "simple") {
    log <- add_log(log, paste0(
      "SVD scores corrected for missing data (", factors$scores, ")",
      if (factors$n_unfitted > 0) {
        paste0(
          "; ", factors$n_unfitted, " individuals with too few loci kept ",
          "their uncorrected scores"
        )
      }
    ))
  }
  # the ALS with one BLAS thread: its products are tall and skinny, so BLAS
  # threads (OpenBLAS uses all the cores by default) gain nothing and compete
  # with the OpenMP threads of its bounded least squares (HGDP, 1043 x
  # 130,943, K = 10, n_cores = 8: 4.7 s with 24 OpenBLAS threads, 2.4 s with
  # one)
  blas_threads <- RhpcBLASctl::blas_get_num_procs()
  if (isTRUE(blas_threads > 1)) {
    RhpcBLASctl::blas_set_num_threads(1)
    on.exit(RhpcBLASctl::blas_set_num_threads(blas_threads), add = TRUE)
  }
  best <- NULL
  for (s in seq_len(n_starts)) {
    init_p <- matrix(stats::runif(data$n_loci * k), data$n_loci, k)
    als <- radmix_als_cpp(za, ua, w, init_p,
      max_iter = 1000, tol = 1e-4, n_cores = n_cores
    )
    # the log-likelihood of the solution (a pass over the data), which
    # chooses the start
    als$loglik <- radmix_loglik_cpp(data, als$q, als$p, n_cores)
    als$index <- s
    log <- add_log(log, paste0(
      "ALS solution ", s, ": ", als$n_iter, " iterations",
      if (!als$converged) " (not converged)",
      ", loglikelihood = ", format(als$loglik, digits = 12)
    ))
    # (isTRUE() keeps the first solution if the log-likelihoods are NaN)
    if (is.null(best) || isTRUE(als$loglik > best$loglik)) {
      best <- als
    }
  }
  log <- add_log(log, paste0("Starting from ALS solution ", best$index))
  # the user layout (individuals x K and loci x K), as radmix_fit() expects
  list(q = t(best$q), p = t(best$p), log = log)
}
