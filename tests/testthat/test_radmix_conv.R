# Tests of multi-start convergence testing: radmix_q_distance_cpp(),
# gt_admix_conv(), and gt_radmix(n_conv = ...).

# small well-separated K = 2 dataset so multi-start runs converge quickly
conv_sim <- radmix_simulate_admixed(
  n = 40, m = 200, k = 2, missing = 0.02, seed = 7
)
conv_gt <- radmix_test_gt(conv_sim$genotypes)

test_that("radmix_q_distance_cpp() is permutation-invariant and exact", {
  withr::local_seed(10)
  q <- matrix(stats::rgamma(30 * 4, 0.4), 30, 4)
  q <- q / rowSums(q)

  # identical matrices have zero distance and identity permutation
  d0 <- radmix_q_distance_cpp(q, q)
  expect_identical(d0$max_abs, 0)
  expect_identical(d0$mean_sum, 0)
  expect_identical(d0$rmse, 0)
  expect_identical(d0$perm, 1:4)

  # permuted columns give zero distance and recover the exact alignment
  perm <- c(3L, 1L, 4L, 2L)
  q_perm <- q[, perm]
  dp <- radmix_q_distance_cpp(q, q_perm)
  expect_equal(dp$max_abs, 0)
  expect_equal(dp$mean_sum, 0)
  expect_equal(dp$rmse, 0)
  expect_equal(q_perm[, dp$perm], q)

  # known perturbation on a hand-crafted matrix (also under column permutation)
  a <- matrix(
    c(
      0.8, 0.2, 0.0,
      0.1, 0.7, 0.2,
      0.2, 0.1, 0.7,
      0.5, 0.3, 0.2
    ),
    nrow = 4, ncol = 3, byrow = TRUE
  )
  delta <- matrix(
    c(
      0.04, -0.02, -0.02,
      -0.01, 0.03, -0.02,
      0.00, 0.05, -0.05,
      -0.02, 0.01, 0.01
    ),
    nrow = 4, ncol = 3, byrow = TRUE
  )
  b <- a + delta
  b_perm <- b[, c(2L, 3L, 1L)]
  d_known <- radmix_q_distance_cpp(a, b_perm)
  expect_equal(d_known$max_abs, max(abs(delta)), tolerance = 1e-15)
  expect_equal(
    d_known$mean_sum, mean(rowSums(abs(delta))),
    tolerance = 1e-15
  )
  expect_equal(
    d_known$rmse, sqrt(mean(rowSums(delta^2))),
    tolerance = 1e-15
  )
  expect_equal(b_perm[, d_known$perm], b)

  # K = 1 is handled trivially
  q1 <- matrix(1, nrow = 10, ncol = 1)
  d1 <- radmix_q_distance_cpp(q1, q1)
  expect_identical(d1$max_abs, 0)
  expect_identical(d1$mean_sum, 0)
  expect_identical(d1$rmse, 0)
  expect_identical(d1$perm, 1L)

  # dimension and non-finite errors
  expect_error(radmix_q_distance_cpp(a, a[-1, ]), "same dimensions")
  expect_error(radmix_q_distance_cpp(a, a[, 1:2]), "same dimensions")
  expect_error(
    radmix_q_distance_cpp(matrix(numeric(0), 0, 2), matrix(numeric(0), 0, 2)),
    "at least one row"
  )
  a_na <- a
  a_na[1, 1] <- NA_real_
  expect_error(radmix_q_distance_cpp(a_na, b), "could not be solved")
})

test_that("gt_admix_conv() summarises multi-run gt_admix objects", {
  # construct a multi-K gt_admix with known Qs and logliks (K = 3 before K = 2
  # to verify order-of-appearance preservation)
  q3_best <- matrix(
    c(0.9, 0.05, 0.05, 0.05, 0.9, 0.05, 0.05, 0.05, 0.9, 0.4, 0.3, 0.3),
    nrow = 4, ncol = 3, byrow = TRUE
  )
  # permuted copy with tiny noise (agrees at 0.01)
  q3_close <- q3_best[, c(2, 3, 1)] +
    matrix(c(0.002, -0.002, 0), nrow = 4, ncol = 3, byrow = TRUE)
  # far run (disagrees at 0.01)
  q3_far <- matrix(
    c(0.5, 0.3, 0.2, 0.4, 0.4, 0.2, 0.2, 0.4, 0.4, 0.1, 0.1, 0.8),
    nrow = 4, ncol = 3, byrow = TRUE
  )
  q2_a <- matrix(c(0.8, 0.2, 0.2, 0.8, 0.7, 0.3, 0.3, 0.7), 4, 2, byrow = TRUE)
  q2_b <- q2_a[, c(2, 1)]

  adm <- structure(
    list(
      k = c(3L, 3L, 3L, 2L, 2L),
      Q = list(
        tidypopgen::q_matrix(q3_far),
        tidypopgen::q_matrix(q3_best),
        tidypopgen::q_matrix(q3_close),
        tidypopgen::q_matrix(q2_a),
        tidypopgen::q_matrix(q2_b)
      ),
      loglik = c(-120, -100, -101, -90, -90)
    ),
    class = c("gt_admix", "list")
  )

  tbl <- gt_admix_conv(adm, conv_tol = 0.01)
  expect_s3_class(tbl, "tbl_df")
  expect_identical(
    names(tbl),
    c(
      "k", "run", "loglik", "loglik_diff",
      "max_abs_dQ", "mean_sum_abs_dQ", "rmse_dQ", "agrees"
    )
  )
  # K = 3 comes first (preserving order of appearance), sorted by loglik desc
  expect_identical(tbl$k, c(3L, 3L, 3L, 2L, 2L))
  expect_identical(tbl$run, c(2L, 3L, 1L, 1L, 2L))
  expect_identical(tbl$loglik_diff, c(0, -1, -20, 0, 0))
  expect_identical(tbl$agrees, c(TRUE, TRUE, FALSE, TRUE, TRUE))
  expect_equal(tbl$max_abs_dQ[1], 0)
  expect_equal(tbl$max_abs_dQ[2], 0.002, tolerance = 1e-12)
  expect_gt(tbl$max_abs_dQ[3], 0.01)

  # run index matches tidypopgen::get_q_matrix(adm, k, run)
  best_row <- tbl[tbl$k == 3L, ][1, ]
  q_got <- tidypopgen::get_q_matrix(adm, k = best_row$k, run = best_row$run)
  expect_equal(unname(unclass(q_got)), q3_best)

  # tighter tolerance rejects the perturbed run
  tbl_tight <- gt_admix_conv(adm, conv_tol = 0.001)
  expect_identical(tbl_tight$agrees[tbl_tight$k == 3L], c(TRUE, FALSE, FALSE))

  # without loglik: warns and compares against run 1 of each k
  adm_no_ll <- adm
  adm_no_ll$loglik <- NULL
  expect_warning(
    tbl_no_ll <- gt_admix_conv(adm_no_ll, conv_tol = 0.01),
    "no finite log-likelihood"
  )
  expect_identical(tbl_no_ll$run, c(1L, 2L, 3L, 1L, 2L))
  expect_true(all(is.na(tbl_no_ll$loglik)))
  expect_true(all(is.na(tbl_no_ll$loglik_diff)))
  # run 1 of K = 3 is q3_far, so runs 2 and 3 disagree with it
  expect_identical(tbl_no_ll$agrees[tbl_no_ll$k == 3L], c(TRUE, FALSE, FALSE))
  expect_identical(tbl_no_ll$agrees[tbl_no_ll$k == 2L], c(TRUE, TRUE))

  # empty gt_admix returns 0-row tibble with expected schema
  adm_empty <- structure(
    list(k = integer(0), Q = list()),
    class = c("gt_admix", "list")
  )
  tbl_empty <- gt_admix_conv(adm_empty)
  expect_identical(nrow(tbl_empty), 0L)
  expect_identical(names(tbl_empty), names(tbl))

  # invalid inputs
  expect_error(gt_admix_conv(list()), "gt_admix")
  expect_error(gt_admix_conv(adm, conv_tol = 0), "conv_tol")
  expect_error(gt_admix_conv(adm, conv_tol = -0.1), "conv_tol")
  expect_error(gt_admix_conv(adm, conv_tol = NA_real_), "conv_tol")
  expect_error(gt_admix_conv(adm, conv_tol = c(0.01, 0.02)), "conv_tol")
})

test_that("gt_radmix() stops early with n_conv and handles non-convergence", {
  # well-separated K = 2 should converge in 2 runs (out of max 6)
  adm <- gt_radmix(conv_gt, k = 2, n_runs = 6, n_conv = 2, seed = 1)
  expect_s3_class(adm, "gt_admix")
  expect_lt(length(adm$k), 6L)
  expect_gte(length(adm$k), 2L)
  expect_identical(adm$conv_reached, c("2" = TRUE))
  expect_identical(adm$conv_table, gt_admix_conv(adm, conv_tol = 0.01))
  expect_gte(sum(adm$conv_table$agrees), 2L)

  # multi-K (including K = 1): each K stops independently with its own seeds
  adm_multi <- gt_radmix(conv_gt, k = 1:2, n_runs = 6, n_conv = 2, seed = 1)
  expect_identical(adm_multi$conv_reached, c("1" = TRUE, "2" = TRUE))
  expect_identical(sum(adm_multi$k == 1L), 2L)
  # K = 2 result must match single-K call despite K = 1 stopping early
  idx2 <- which(adm_multi$k == 2L)
  expect_identical(adm_multi$loglik[idx2], adm$loglik)
  expect_identical(adm_multi$Q[idx2], adm$Q)

  # clumppling works directly on multi-K (K >= 2) output with n_conv
  adm_23 <- gt_radmix(conv_gt, k = 2:3, n_runs = 3, n_conv = 2, seed = 1)
  expect_no_error(gt_clumppling(adm_23))

  # impossible tolerance (and max_iter = 1): runs all n_runs, conv_reached FALSE
  adm_fail <- gt_radmix(
    conv_gt,
    k = 2, n_runs = 3, n_conv = 2, conv_tol = 1e-12,
    max_iter = 1, seed = 1
  )
  expect_identical(length(adm_fail$k), 3L)
  expect_identical(adm_fail$conv_reached, c("2" = FALSE))
  expect_lt(sum(adm_fail$conv_table$agrees), 2L)

  # verbose mode emits per-run progress and convergence summary
  msgs_ok <- testthat::capture_messages(
    gt_radmix(
      conv_gt,
      k = 2, n_runs = 4, n_conv = 2, seed = 1, verbose = TRUE
    )
  )
  expect_true(any(grepl("Converged for k = 2", msgs_ok)))
  msgs_fail <- testthat::capture_messages(
    gt_radmix(
      conv_gt,
      k = 2, n_runs = 2, n_conv = 2, conv_tol = 1e-12,
      max_iter = 1, seed = 1, verbose = TRUE
    )
  )
  expect_true(any(grepl("Not converged for k = 2", msgs_fail)))
})

test_that("gt_radmix() with n_conv and crossval computes CV for best run", {
  adm_no_cv <- gt_radmix(conv_gt, k = 1:2, n_runs = 5, n_conv = 2, seed = 1)
  adm_cv <- gt_radmix(
    conv_gt,
    k = 1:2, n_runs = 5, n_conv = 2, seed = 1, crossval = TRUE, n_folds = 3
  )
  # CV does not perturb Q, P, loglik or convergence decisions
  expect_identical(adm_cv$Q, adm_no_cv$Q)
  expect_identical(adm_cv$P, adm_no_cv$P)
  expect_identical(adm_cv$loglik, adm_no_cv$loglik)
  expect_identical(adm_cv$conv_table, adm_no_cv$conv_table)
  expect_identical(adm_cv$conv_reached, adm_no_cv$conv_reached)
  # exactly one finite CV error per K, placed at the highest-loglik run
  expect_length(adm_cv$cv, length(adm_cv$k))
  for (kv in 1:2) {
    idx <- which(adm_cv$k == kv)
    best_idx <- idx[which.max(adm_cv$loglik[idx])]
    expect_true(is.finite(adm_cv$cv[best_idx]) && adm_cv$cv[best_idx] > 0)
    other_idx <- setdiff(idx, best_idx)
    expect_true(all(is.na(adm_cv$cv[other_idx])))
  }
})

test_that("init = 'svd_block' with n_conv uses SVD for run 1 only", {
  msgs <- testthat::capture_messages(
    adm <- gt_radmix(
      conv_gt,
      k = 2, n_runs = 4, n_conv = 2, init = "svd_block",
      seed = 1, verbose = TRUE
    )
  )
  expect_true(any(grepl("SVD start for run 1", msgs)))
  expect_gte(length(adm$log), 2L)
  # run 1 used SVD start; run 2+ used random starts with EM priming
  expect_true(any(grepl("^SVD start", adm$log[[1]])))
  for (r in 2:length(adm$log)) {
    expect_false(any(grepl("^SVD start", adm$log[[r]])))
    expect_true(any(grepl("^EM ", adm$log[[r]])))
  }
  expect_identical(adm$conv_reached, c("2" = TRUE))
})

test_that("n_conv restores .Random.seed and is reproducible", {
  # .Random.seed is restored on exit when seed is given
  set.seed(123)
  before <- stats::runif(1)
  set.seed(123)
  adm_scalar <- gt_radmix(conv_gt, k = 2, n_runs = 5, n_conv = 2, seed = 10)
  after <- stats::runif(1)
  expect_identical(before, after)

  # scalar seed expands to seed + seq_len(n_runs) - 1
  adm_vec <- gt_radmix(conv_gt, k = 2, n_runs = 5, n_conv = 2, seed = 10:14)
  expect_identical(adm_scalar$Q, adm_vec$Q)
  expect_identical(adm_scalar$P, adm_vec$P)
  expect_identical(adm_scalar$loglik, adm_vec$loglik)
  expect_identical(adm_scalar$conv_table, adm_vec$conv_table)

  # invariant to n_cores
  adm_2c <- gt_radmix(
    conv_gt,
    k = 2, n_runs = 5, n_conv = 2, seed = 10, n_cores = 2
  )
  expect_identical(adm_scalar$Q, adm_2c$Q)
  expect_identical(adm_scalar$conv_table, adm_2c$conv_table)

  # n_conv = NULL leaves output unchanged (no conv / conv_reached)
  adm_null <- gt_radmix(conv_gt, k = 2, n_runs = 2, seed = 10:11)
  expect_false("conv_table" %in% names(adm_null))
  expect_null(adm_null$conv_table)
  expect_null(adm_null[["conv_reached"]])
})

test_that("n_conv validates its arguments", {
  expect_error(
    gt_radmix(conv_gt, k = 2, n_runs = 3, n_conv = 1),
    "at least 2"
  )
  expect_error(
    gt_radmix(conv_gt, k = 2, n_runs = 3, n_conv = 2.5),
    "at least 2"
  )
  expect_error(
    gt_radmix(conv_gt, k = 2, n_runs = 3, n_conv = NA),
    "at least 2"
  )
  expect_error(
    gt_radmix(conv_gt, k = 2, n_runs = 1, n_conv = 2),
    "must be at least 'n_conv'"
  )
  expect_error(
    gt_radmix(conv_gt, k = 2, n_runs = 2, n_conv = 3),
    "must be at least 'n_conv'"
  )
  expect_error(
    gt_radmix(conv_gt, k = 2, n_runs = 3, n_conv = 2, conv_tol = 0),
    "conv_tol"
  )
  expect_error(
    gt_radmix(
      conv_gt,
      k = 2, n_runs = 3, n_conv = 2, init_q = conv_sim$q, fix_q = TRUE
    ),
    "fix_q"
  )
  expect_error(
    gt_radmix(
      conv_gt,
      k = 2, n_runs = 3, n_conv = 2, init_p = t(conv_sim$p), fix_p = TRUE
    ),
    "fix_p"
  )
  expect_error(
    gt_radmix(
      conv_gt,
      k = 2, n_runs = 3, n_conv = 2,
      init_q = conv_sim$q, init_p = t(conv_sim$p)
    ),
    "both 'init_q' and 'init_p'"
  )
  expect_error(
    gt_radmix(conv_gt, k = 2, n_runs = 4, n_conv = 2, seed = 1:3),
    "seed"
  )
  # existing seed length validation is preserved when n_conv is NULL
  expect_error(
    gt_radmix(conv_gt, k = 2, n_runs = 3, seed = 1),
    "seed"
  )
})

test_that("n_conv works on genotype likelihoods", {
  withr::local_seed(11)
  ll <- radmix_simulate_gl(conv_sim$genotypes, depth = 4)
  test_gl <- radmix_test_gt(conv_sim$genotypes)
  class(test_gl) <- c("test_conv_gl", class(test_gl))
  local_mocked_s3_method(
    "gt_radmix_data", "test_conv_gl",
    function(x, ...) radmix_test_gl(ll)
  )
  adm <- gt_radmix(test_gl, k = 2, n_runs = 5, n_conv = 2, seed = 1)
  expect_s3_class(adm, "gt_admix")
  expect_identical(adm$conv_reached, c("2" = TRUE))
  expect_lt(length(adm$k), 5L)
  expect_identical(adm$conv_table, gt_admix_conv(adm, conv_tol = 0.01))
})
