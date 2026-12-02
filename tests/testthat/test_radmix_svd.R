# Starts from the SVD of the genotypes, with init = "svd" and
# init = "svd_block" of gt_radmix() (R/radmix_svd.R, src/radmix_als.cpp and
# src/radmix_block_svd.cpp)

# complete genotypes (the SVD needs them, or imputed ones)
svd_sim <- radmix_simulate_admixed(
  n = 60, m = 300, k = 3, missing = 0, seed = 7
)
svd_gt <- radmix_test_gt(svd_sim$genotypes)

test_that("the SVD factors give the allele frequencies at full rank", {
  # with all the components of the centred genotypes (one fewer than the
  # individuals), f 1' + 0.5 Z U' is exactly G' / 2; monomorphic loci,
  # which tidypopgen's default scaling rejects, have zero rows in Z
  g <- svd_sim$genotypes[1:20, 1:50]
  g[, 1] <- 0
  g[, 2] <- 2
  fac <- radmix_svd_factors(radmix_test_gt(g), rank = 19)
  expect_equal(fac$f, colMeans(g) / 2, ignore_attr = TRUE)
  # (the components come from the eigenvectors of the relationship matrix,
  # which keep about half the digits of a direct SVD: errors near 1e-8,
  # beyond the default tolerance with the BLAS of macOS and Windows)
  expect_equal(fac$f + 0.5 * fac$z %*% t(fac$u), t(g) / 2,
    ignore_attr = TRUE, tolerance = 1e-6
  )
  expect_equal(fac$z[1:2, ], matrix(0, 2, 19))
})

test_that("the randomised SVD of many individuals gives the same SVD", {
  # (up to max_grm individuals, gt_pca(method = "partial") computes the
  # leading eigenvectors of the relationship matrix; beyond, the randomised
  # SVD, accurate to its tolerance; the low-rank approximation they give
  # does not depend on the signs of the vectors)
  fac <- radmix_svd_factors(svd_gt, rank = 5)
  fac_random <- radmix_svd_factors(svd_gt, rank = 5, max_grm = 50)
  expect_identical(fac$f, fac_random$f)
  expect_equal(fac$z %*% t(fac$u), fac_random$z %*% t(fac_random$u),
    tolerance = 1e-3
  )
  # the same with imputed genotypes, which both switch on
  sim_missing <- radmix_simulate_admixed(
    n = 60, m = 300, k = 3, missing = 0.05, seed = 8
  )
  gt_imputed <- tidypopgen::gt_impute_simple(
    radmix_test_gt(sim_missing$genotypes),
    method = "mean0"
  )
  fac <- radmix_svd_factors(gt_imputed, rank = 5)
  fac_random <- radmix_svd_factors(gt_imputed, rank = 5, max_grm = 50)
  expect_equal(fac$z %*% t(fac$u), fac_random$z %*% t(fac_random$u),
    tolerance = 1e-3
  )
  # (and the imputed genotypes are switched off again)
  expect_false(tidypopgen::gt_uses_imputed(gt_imputed))
})

test_that("the ALS matches the R reference, whatever the number of cores", {
  fac <- radmix_svd_factors(svd_gt, rank = 8)
  za <- cbind(0.5 * fac$z, fac$f)
  ua <- cbind(fac$u, 1)
  w <- 1 / pmax(fac$f * (1 - fac$f), 1e-3)
  w <- w / mean(w)
  set.seed(1)
  init_p <- matrix(stats::runif(300 * 3), 300, 3)
  als <- radmix_als_cpp(za, ua, w, init_p,
    max_iter = 1000, tol = 1e-4, n_cores = 1
  )
  ref <- radmix_ref_als(za, ua, w, init_p)
  expect_true(als$converged)
  expect_identical(als$n_iter, ref$n_iter)
  expect_equal(als$q, ref$q, tolerance = 1e-6)
  expect_equal(als$p, ref$p, tolerance = 1e-6)
  # Q on the simplex and P within the bounds of the estimates
  expect_equal(colSums(als$q), rep(1, 60))
  expect_true(all(als$q >= 1e-5 - 1e-12))
  expect_true(all(als$p >= 1e-5 & als$p <= 1 - 1e-5))
  # each individual and locus is solved on its own
  expect_identical(
    radmix_als_cpp(za, ua, w, init_p,
      max_iter = 1000, tol = 1e-4, n_cores = 2
    ),
    als
  )
})

test_that("the ALS of the SVD start runs with one BLAS thread", {
  # BLAS threads compete with the OpenMP threads of the ALS; the number of
  # BLAS threads is restored afterwards
  blas_threads <- RhpcBLASctl::blas_get_num_procs()
  withr::defer(RhpcBLASctl::blas_set_num_threads(blas_threads))
  RhpcBLASctl::blas_set_num_threads(2)
  skip_if(
    RhpcBLASctl::blas_get_num_procs() != 2,
    "the BLAS does not let us set its number of threads"
  )
  als <- radmix_als_cpp
  seen <- integer(0)
  local_mocked_bindings(radmix_als_cpp = function(...) {
    seen <<- c(seen, RhpcBLASctl::blas_get_num_procs())
    als(...)
  })
  fac <- radmix_svd_factors(svd_gt, rank = 8)
  set.seed(1)
  radmix_svd_start(radmix_prepare(svd_gt), factors = fac, k = 3)
  expect_equal(seen, rep(1, 3))
  expect_equal(RhpcBLASctl::blas_get_num_procs(), 2)
})

test_that("fits from the SVD are valid and reach the maximum", {
  adm <- gt_radmix(svd_gt, k = 2:3, n_runs = 2, seed = 1:2, init = "svd")
  expect_true(all(adm$converged))
  for (i in seq_along(adm$Q)) {
    expect_equal(unname(rowSums(adm$Q[[i]])), rep(1, 60), tolerance = 1e-10)
    p <- adm$P[[i]]
    expect_true(all(p >= 1e-5 - 1e-12 & p <= 1 - 1e-5 + 1e-12))
  }
  # the log records the start (k + 5 components), without EM priming
  log <- adm$log[[3]]
  expect_identical(
    log[1], "SVD start: best of 3 ALS solutions, with 8 components"
  )
  expect_length(grep("^ALS solution [1-3]: ", log), 3)
  expect_length(grep("^Starting from ALS solution [1-3]$", log), 1)
  expect_false(any(grepl("EM", unlist(adm$log))))
  # the same maximum as random starts, and the true ancestry
  rnd <- gt_radmix(svd_gt, k = 3, n_runs = 3, seed = 1:3)
  expect_equal(adm$loglik[3], max(rnd$loglik), tolerance = 1e-6)
  q <- unclass(adm$Q[[3]])
  perm <- radmix_match_clusters(q, svd_sim$q)
  expect_gt(min(diag(stats::cor(q[, perm], svd_sim$q))), 0.9)
})

test_that("SVD fits are reproducible and restore the RNG state", {
  set.seed(123)
  adm <- gt_radmix(svd_gt, k = 3, seed = 1, init = "svd")
  after <- stats::runif(1)
  set.seed(123)
  expect_identical(after, stats::runif(1))
  expect_identical(gt_radmix(svd_gt, k = 3, seed = 1, init = "svd"), adm)
})

test_that("missing genotypes need imputing only for many individuals", {
  sim_missing <- radmix_simulate_admixed(
    n = 60, m = 300, k = 3, missing = 0.02, seed = 7
  )
  gt_missing <- radmix_test_gt(sim_missing$genotypes)
  # the relationship matrix uses the observed genotypes only, also with
  # pseudohaploids
  adm <- gt_radmix(gt_missing, k = 3, seed = 1, init = "svd")
  expect_true(adm$converged)
  pseudo_missing <- radmix_pseudohaploid_gt(sim_missing$genotypes, 1:20)
  adm <- gt_radmix(pseudo_missing, k = 3, seed = 1, init = "svd")
  expect_true(adm$converged)
  # the randomised SVD (very many individuals) needs imputed genotypes
  expect_error(
    radmix_svd_factors(gt_missing, rank = 5, max_grm = 50),
    "more than 50 individuals"
  )
  gt_imputed <- tidypopgen::gt_impute_simple(gt_missing, method = "mean0")
  adm <- gt_radmix(gt_imputed, k = 3, seed = 1, init = "svd")
  expect_true(adm$converged)
  # the log-likelihood is that of the observed genotypes
  dat <- radmix_prepare(gt_imputed)
  expect_equal(
    adm$loglik,
    radmix_loglik_cpp(dat, t(unclass(adm$Q[[1]])), t(adm$P[[1]]), 1)
  )
})

test_that("the SVD start works with grouped and pseudohaploid data", {
  grouped <- dplyr::group_by(svd_gt, population)
  adm <- gt_radmix(grouped, k = 3, seed = 1, init = "svd")
  expect_identical(adm$group, svd_gt$population)
  expect_identical(
    adm$Q, gt_radmix(svd_gt, k = 3, seed = 1, init = "svd")$Q
  )
  pseudo_gt <- radmix_pseudohaploid_gt(svd_sim$genotypes, 1:20)
  adm <- gt_radmix(pseudo_gt, k = 3, seed = 1, init = "svd")
  expect_true(adm$converged)
})

test_that("invalid uses of the SVD start are caught", {
  expect_error(
    gt_radmix(svd_gt, k = 3, init = "svd", init_q = svd_sim$q),
    "cannot be combined"
  )
  expect_error(
    gt_radmix(svd_gt[1:8, ], k = 3, init = "svd"),
    "more than max(k) + 5 = 8",
    fixed = TRUE
  )
  expect_error(gt_radmix(svd_gt, k = 3, init = "pca"), "should be one of")
})

test_that("SVD fits report their progress as messages", {
  expect_message(
    gt_radmix(svd_gt, k = 2, seed = 1, init = "svd", verbose = TRUE),
    "Computing the SVD"
  )
})

# Genotype likelihoods (through the example source, see radmix_test_gl()):
# the SVD of the posterior dosages (src/radmix_block_svd.cpp and
# radmix_block_svd_factors())
test_that("the SVD start works with genotype likelihoods", {
  # likelihoods with missing data, and their reference in R: the emMAF
  # frequencies and the standardised posterior dosages
  set.seed(3)
  ll <- radmix_simulate_gl(svd_sim$genotypes, depth = 2)
  ll[cbind(1:5, 1:5, 1)] <- 0
  ll[cbind(1:5, 1:5, 2)] <- 0
  ll[cbind(1:5, 1:5, 3)] <- 0
  gl_dat <- radmix_test_gl(ll)
  expect_true(any(!gl_dat$obs))
  dosage <- function(f) {
    fm <- matrix(f, nrow(gl_dat$e1), length(f), byrow = TRUE)
    w1 <- 2 * gl_dat$e1 * fm * (1 - fm)
    w2 <- gl_dat$e2 * fm^2
    (w1 + 2 * w2) / ((1 - fm)^2 + w1 + w2)
  }
  f <- rep(0.25, ncol(gl_dat$e1))
  for (it in 1:100) {
    f <- colSums(dosage(f) * gl_dat$obs) / (2 * colSums(gl_dat$obs))
  }
  freq <- radmix_dosage_freq_cpp(gl_dat, 1, tol = 1e-12, max_iter = 1000)
  expect_equal(freq, f, tolerance = 1e-8)
  expect_identical(radmix_dosage_freq_cpp(gl_dat, 2, 1e-12, 1000), freq)
  fm <- matrix(freq, nrow(gl_dat$e1), length(freq), byrow = TRUE)
  x <- (dosage(freq) - 2 * fm) / sqrt(2 * fm * (1 - fm)) * gl_dat$obs
  b <- matrix(stats::rnorm(300 * 4), 300, 4)
  expect_equal(radmix_dosage_prod_cpp(gl_dat, freq, b, FALSE, 1), x %*% b)
  b2 <- matrix(stats::rnorm(60 * 4), 60, 4)
  expect_equal(radmix_dosage_prod_cpp(gl_dat, freq, b2, TRUE, 1),
               t(x) %*% b2)
  expect_identical(
    radmix_dosage_prod_cpp(gl_dat, freq, b2, TRUE, 3),
    radmix_dosage_prod_cpp(gl_dat, freq, b2, TRUE, 1)
  )
  # the randomised SVD gives the leading components of the dosages (those
  # of the structure, K - 1 = 2; the others are noise, with small gaps
  # between their singular values), and nearly the best approximation of
  # rank 5
  fac <- radmix_block_svd_factors(gl_dat, rank = 5)
  sv <- svd(x, nu = 5, nv = 5)
  fac8 <- radmix_block_svd_factors(gl_dat, rank = 5, n_power = 8)
  expect_equal(abs(fac8$u[, 1:2]), abs(sv$u[, 1:2]), tolerance = 1e-5)
  fm_t <- t(matrix(freq, nrow(x), ncol(x), byrow = TRUE))
  scale <- sqrt(2 * fm_t * (1 - fm_t))
  x5 <- t(fac$z %*% t(fac$u) / scale)
  best5 <- sv$u %*% diag(sv$d[1:5]) %*% t(sv$v)
  expect_lt(sum((x - x5)^2), 1.01 * sum((x - best5)^2))
  # (the frequencies, to the default tolerance of their EM)
  expect_equal(fac$f, freq, tolerance = 1e-5)
  # the likelihoods of hard calls without missing data give the start of
  # the genotypes, and fits from it reach the same maximum
  hard_ll <- array(-Inf, c(dim(svd_sim$genotypes), 3))
  for (gg in 0:2) hard_ll[, , gg + 1][svd_sim$genotypes == gg] <- 0
  test_gl <- svd_gt
  class(test_gl) <- c("test_svd_likelihoods", class(test_gl))
  local_mocked_s3_method(
    "gt_radmix_data", "test_svd_likelihoods",
    function(x, ...) radmix_test_gl(hard_ll)
  )
  fac_gl <- radmix_block_svd_factors(radmix_test_gl(hard_ll),
    rank = 5, n_power = 8
  )
  fac_gt <- radmix_svd_factors(svd_gt, rank = 5)
  expect_equal(fac_gl$f, fac_gt$f, tolerance = 1e-8, ignore_attr = TRUE)
  expect_equal(abs(fac_gl$u[, 1:2]), abs(fac_gt$u[, 1:2]), tolerance = 1e-5)
  # (a stringent rtol, as the log-likelihoods differ by a constant, which
  # changes the relative changes that the convergence criterion tests)
  adm_gl <- gt_radmix(test_gl, k = 3, seed = 1, init = "svd", rtol = 1e-12)
  adm_gt <- gt_radmix(svd_gt, k = 3, seed = 1, init = "svd", rtol = 1e-12)
  expect_true(adm_gl$converged)
  expect_match(adm_gl$log[[1]][1], "^SVD start")
  expect_equal(adm_gl$loglik, adm_gt$loglik + sum(svd_sim$genotypes == 1) *
                 log(2), tolerance = 1e-6)
  # more power iterations give the same maximum; svd_power must be a
  # count
  adm_gl8 <- gt_radmix(test_gl,
    k = 3, seed = 1, init = "svd", rtol = 1e-12, svd_power = 8
  )
  expect_equal(adm_gl8$loglik, adm_gl$loglik, tolerance = 1e-6)
  for (bad in list(-1, 1.5, NA_real_, "3")) {
    expect_error(
      gt_radmix(test_gl, k = 3, init = "svd", svd_power = bad),
      "'svd_power' should be an integer of at least 0"
    )
  }
  # reproducible with the same seed, whatever the number of cores
  expect_identical(
    gt_radmix(test_gl,
      k = 3, seed = 1, init = "svd", rtol = 1e-12, n_cores = 2
    )$Q,
    adm_gl$Q
  )
})

# init = "svd_block": the randomised SVD of the genotypes by passes over
# them, with missing genotypes imputed with the mean (src/radmix_block_svd.cpp
# and radmix_block_svd_factors())
test_that("the block SVD is that of the mean-imputed standardised genotypes", {
  # missing genotypes and pseudohaploids (stored as 0 or 2)
  sim_missing <- radmix_simulate_admixed(
    n = 60, m = 300, k = 3, missing = 0.1, seed = 9
  )
  pseudo_gt <- radmix_pseudohaploid_gt(sim_missing$genotypes, 1:20)
  dat <- radmix_prepare(pseudo_gt)
  g <- tidypopgen::show_genotypes(pseudo_gt)
  # the frequency of the observed alleles: one per pseudohaploid
  n_trials <- ifelse(seq_len(nrow(g)) <= 20, 1, 2)
  alleles <- g * n_trials / 2
  f <- colSums(alleles, na.rm = TRUE) /
    colSums((!is.na(g)) * n_trials)
  freq <- radmix_dosage_freq_cpp(dat, 1)
  expect_equal(freq, f, ignore_attr = TRUE)
  expect_identical(radmix_dosage_freq_cpp(dat, 3), freq)
  # the standardised genotypes on the diploid scale (pseudohaploids as
  # homozygotes), 0 where missing
  fm <- matrix(freq, nrow(g), ncol(g), byrow = TRUE)
  x <- (g - 2 * fm) / sqrt(2 * fm * (1 - fm))
  x[is.na(x)] <- 0
  set.seed(4)
  b <- matrix(stats::rnorm(300 * 4), 300, 4)
  expect_equal(radmix_dosage_prod_cpp(dat, freq, b, FALSE, 1), x %*% b,
    ignore_attr = TRUE
  )
  b2 <- matrix(stats::rnorm(60 * 4), 60, 4)
  expect_equal(radmix_dosage_prod_cpp(dat, freq, b2, TRUE, 1), t(x) %*% b2,
    ignore_attr = TRUE
  )
  # whatever the number of cores
  expect_identical(
    radmix_dosage_prod_cpp(dat, freq, b, FALSE, 3),
    radmix_dosage_prod_cpp(dat, freq, b, FALSE, 1)
  )
  expect_identical(
    radmix_dosage_prod_cpp(dat, freq, b2, TRUE, 3),
    radmix_dosage_prod_cpp(dat, freq, b2, TRUE, 1)
  )
  # with complete genotypes, the SVD of gt_pca() (init = "svd")
  fac_block <- radmix_block_svd_factors(radmix_prepare(svd_gt),
    rank = 5, n_power = 8
  )
  fac <- radmix_svd_factors(svd_gt, rank = 5)
  expect_equal(fac_block$f, fac$f, ignore_attr = TRUE)
  expect_equal(abs(fac_block$u[, 1:2]), abs(fac$u[, 1:2]), tolerance = 1e-5)
})

test_that("init = 'svd_block' works without loci genotyped in both", {
  # two individuals without any locus genotyped in both, as with ancient
  # DNA of low coverage: gt_pca() cannot compare them
  sim <- radmix_simulate_admixed(n = 60, m = 300, k = 3, missing = 0, seed = 7)
  g <- sim$genotypes
  g[1, 151:300] <- NA
  g[2, 1:150] <- NA
  gt_disjoint <- radmix_test_gt(g)
  expect_error(gt_radmix(gt_disjoint, k = 3, seed = 1, init = "svd"))
  adm <- gt_radmix(gt_disjoint, k = 3, seed = 1, init = "svd_block")
  expect_true(adm$converged)
  expect_match(adm$log[[1]][1], "^SVD start")
  # the log-likelihood is that of the observed genotypes
  dat <- radmix_prepare(gt_disjoint)
  expect_equal(
    adm$loglik,
    radmix_loglik_cpp(dat, t(unclass(adm$Q[[1]])), t(adm$P[[1]]), 1)
  )
  # reproducible with the same seed, whatever the number of cores, and the
  # state of the random number generator is restored
  set.seed(11)
  before <- stats::runif(1)
  set.seed(11)
  adm2 <- gt_radmix(gt_disjoint, k = 3, seed = 1, init = "svd_block",
    n_cores = 2
  )
  expect_identical(stats::runif(1), before)
  expect_identical(adm2$Q, adm$Q)
  # with complete genotypes, the same maximum as init = "svd"
  adm_block <- gt_radmix(svd_gt, k = 3, seed = 1, init = "svd_block",
    rtol = 1e-12
  )
  adm_svd <- gt_radmix(svd_gt, k = 3, seed = 1, init = "svd", rtol = 1e-12)
  expect_equal(adm_block$loglik, adm_svd$loglik, tolerance = 1e-6)
})

test_that("init = 'svd_block' is init = 'svd' for genotype likelihoods", {
  set.seed(3)
  ll <- radmix_simulate_gl(svd_sim$genotypes, depth = 2)
  test_gl <- svd_gt
  class(test_gl) <- c("test_svd_block_likelihoods", class(test_gl))
  local_mocked_s3_method(
    "gt_radmix_data", "test_svd_block_likelihoods",
    function(x, ...) radmix_test_gl(ll)
  )
  expect_identical(
    gt_radmix(test_gl, k = 3, seed = 1, init = "svd_block")$Q,
    gt_radmix(test_gl, k = 3, seed = 1, init = "svd")$Q
  )
})

test_that("invalid uses of init = 'svd_block' are caught", {
  expect_error(
    gt_radmix(svd_gt, k = 3, init = "svd_block", init_q = svd_sim$q),
    "'init = \"svd_block\"' cannot be combined",
    fixed = TRUE
  )
  expect_error(
    gt_radmix(svd_gt[1:8, ], k = 3, init = "svd_block"),
    "'init = \"svd_block\"' needs more than max(k) + 5 = 8",
    fixed = TRUE
  )
})

test_that("the weighted ALS matches the R reference", {
  fac <- radmix_svd_factors(svd_gt, rank = 8)
  za <- cbind(0.5 * fac$z, fac$f)
  ua <- cbind(fac$u, 1)
  w <- 1 / pmax(fac$f * (1 - fac$f), 1e-3)
  w <- w / mean(w)
  set.seed(1)
  init_p <- matrix(stats::runif(300 * 3), 300, 3)
  v <- stats::runif(60, 0.1, 1)
  v <- v / mean(v)
  als <- radmix_als_cpp(za, ua, w, init_p,
    max_iter = 1000, tol = 1e-4, n_cores = 1, v = v
  )
  ref <- radmix_ref_als(za, ua, w, init_p, v = v)
  expect_true(als$converged)
  expect_identical(als$n_iter, ref$n_iter)
  expect_equal(als$q, ref$q, tolerance = 1e-6)
  expect_equal(als$p, ref$p, tolerance = 1e-6)
  expect_identical(
    radmix_als_cpp(za, ua, w, init_p,
      max_iter = 1000, tol = 1e-4, n_cores = 2, v = v
    ),
    als
  )
  # equal weights are no weights (up to rounding)
  unweighted <- radmix_als_cpp(za, ua, w, init_p,
    max_iter = 1000, tol = 1e-4, n_cores = 1
  )
  expect_equal(
    radmix_als_cpp(za, ua, w, init_p,
      max_iter = 1000, tol = 1e-4, n_cores = 1, v = rep(1, 60)
    )$q,
    unweighted$q
  )
  expect_error(
    radmix_als_cpp(za, ua, w, init_p,
      max_iter = 1000, tol = 1e-4, n_cores = 1, v = v[-1]
    ),
    "invalid arguments"
  )
})

test_that("least squares scores refit each individual on its loci", {
  # individuals 1-10 with few genotypes (their Gram matrices are summed
  # over the loci with data), the others with many (summed over the loci
  # without), pseudohaploids, one individual with fewer loci than
  # components, and one without any
  sim <- radmix_simulate_admixed(n = 60, m = 300, k = 3, missing = 0.1,
                                 seed = 12)
  g <- sim$genotypes
  set.seed(13)
  g[1:10, ][matrix(stats::runif(10 * 300), 10) < 0.8] <- NA
  g[11, -(1:3)] <- NA
  g[12, ] <- NA
  pseudo_gt <- radmix_pseudohaploid_gt(g, 21:30)
  dat <- radmix_prepare(pseudo_gt)
  fac <- radmix_block_svd_factors(dat, rank = 4)
  g <- tidypopgen::show_genotypes(pseudo_gt)
  fm <- matrix(fac$f, nrow(g), ncol(g), byrow = TRUE)
  x <- (g - 2 * fm) / sqrt(2 * fm * (1 - fm))
  scale <- sqrt(2 * fac$f * (1 - fac$f))
  a <- fac$z / scale
  ref <- t(vapply(seq_len(nrow(g)), function(i) {
    obs <- !is.na(g[i, ])
    if (sum(obs) <= 4) {
      return(rep(NaN, 4))
    }
    qr.solve(a[obs, ], x[i, obs])
  }, numeric(4)))
  lsq <- radmix_svd_lsq_cpp(dat, fac$f, a, 1)
  expect_identical(lsq$n_obs, as.numeric(rowSums(!is.na(g))))
  expect_equal(lsq$u, ref)
  expect_identical(radmix_svd_lsq_cpp(dat, fac$f, a, 3), lsq)
  # counting only
  expect_identical(
    radmix_svd_lsq_cpp(dat, fac$f, a[, 0], 1)$n_obs, lsq$n_obs
  )
  # radmix_svd_scores(): the fitted rows replaced, the others kept;
  # "plink" divides by the fraction of loci with data
  fac_lsq <- radmix_svd_scores(dat, fac, scores = "least_squares")
  expect_equal(fac_lsq$u[-(11:12), ], ref[-(11:12), ])
  expect_identical(fac_lsq$u[11:12, ], fac$u[11:12, ])
  expect_identical(fac_lsq$n_unfitted, 2L)
  fac_plink <- radmix_svd_scores(dat, fac, scores = "plink")
  frac <- lsq$n_obs / 300
  expect_equal(fac_plink$u[-12, ], fac$u[-12, ] / frac[-12])
  expect_identical(fac_plink$u[12, ], fac$u[12, ])
  fac_simple <- radmix_svd_scores(dat, fac, count = TRUE)
  expect_identical(fac_simple$u, fac$u)
  expect_identical(fac_simple$n_obs, lsq$n_obs)
  expect_null(radmix_svd_scores(dat, fac)$n_obs)
})

test_that("least squares scores undo the shrinkage of missing genotypes", {
  # with complete genotypes, the least squares scores are those of the SVD
  # (exactly so when the randomised SVD spans all the individuals: 12
  # individuals, 2 + 10 vectors)
  g <- svd_sim$genotypes[1:12, ]
  dat <- radmix_prepare(radmix_test_gt(g))
  fac <- radmix_block_svd_factors(dat, rank = 2)
  expect_equal(radmix_svd_scores(dat, fac, "least_squares")$u, fac$u)
  # with 80% of the genotypes of individuals 1-20 missing, their scores on
  # the two components of the structure shrink to about a fifth of their
  # length with complete genotypes; least squares restore it (the lengths
  # do not depend on a rotation of the components)
  dat_full <- radmix_prepare(svd_gt)
  g <- svd_sim$genotypes
  set.seed(14)
  g[1:20, ][matrix(stats::runif(20 * 300), 20) < 0.8] <- NA
  dat_missing <- radmix_prepare(radmix_test_gt(g))
  set.seed(15)
  fac_full <- radmix_block_svd_factors(dat_full, rank = 2, n_power = 8)
  fac_missing <- radmix_block_svd_factors(dat_missing, rank = 2,
                                          n_power = 8)
  len <- function(u) sqrt(rowSums(u[1:20, ]^2))
  ratio_simple <- stats::median(len(fac_missing$u) / len(fac_full$u))
  ratio_lsq <- stats::median(len(
    radmix_svd_scores(dat_missing, fac_missing, "least_squares")$u
  ) / len(fac_full$u))
  expect_lt(ratio_simple, 0.5)
  expect_gt(ratio_lsq, 0.7)
  expect_lt(ratio_lsq, 1.4)
})

test_that("SVD starts with corrected scores and weights", {
  sim <- radmix_simulate_admixed(n = 60, m = 300, k = 3, missing = 0.1,
                                 seed = 16)
  g <- sim$genotypes
  set.seed(17)
  g[1:15, ][matrix(stats::runif(15 * 300), 15) < 0.8] <- NA
  gt_missing <- radmix_test_gt(g)
  for (scores in c("least_squares", "plink")) {
    adm <- gt_radmix(gt_missing, k = 3, seed = 1, init = "svd_block",
      svd_scores = scores, svd_weights = TRUE
    )
    expect_true(adm$converged)
    expect_match(adm$log[[1]][2], paste0("corrected .*\\(", scores, "\\)"))
    expect_match(adm$log[[1]][3], "^ALS: individuals weighted")
    # reproducible whatever the number of cores
    expect_identical(
      gt_radmix(gt_missing, k = 3, seed = 1, init = "svd_block",
        svd_scores = scores, svd_weights = TRUE, n_cores = 2
      )$Q,
      adm$Q
    )
  }
  # the defaults leave the start unchanged
  expect_identical(
    gt_radmix(gt_missing, k = 3, seed = 1, init = "svd_block",
      svd_scores = "simple", svd_weights = FALSE
    )$Q,
    gt_radmix(gt_missing, k = 3, seed = 1, init = "svd_block")$Q
  )
  # genotype likelihoods, with either value of init
  set.seed(3)
  ll <- radmix_simulate_gl(svd_sim$genotypes, depth = 2)
  test_gl <- svd_gt
  class(test_gl) <- c("test_svd_scores_likelihoods", class(test_gl))
  local_mocked_s3_method(
    "gt_radmix_data", "test_svd_scores_likelihoods",
    function(x, ...) radmix_test_gl(ll)
  )
  adm_gl <- gt_radmix(test_gl, k = 3, seed = 1, init = "svd",
    svd_scores = "least_squares", svd_weights = TRUE
  )
  expect_true(adm_gl$converged)
  # only for the SVD computed by passes over the data
  for (init in c("random", "svd")) {
    expect_error(
      gt_radmix(svd_gt, k = 3, init = init, svd_scores = "least_squares"),
      "'svd_scores' and 'svd_weights' can only be used with",
      fixed = TRUE
    )
    expect_error(
      gt_radmix(svd_gt, k = 3, init = init, svd_weights = TRUE),
      "'svd_scores' and 'svd_weights' can only be used with",
      fixed = TRUE
    )
  }
  expect_error(gt_radmix(svd_gt, k = 3, svd_weights = NA))
})
