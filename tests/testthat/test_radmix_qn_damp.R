# Tests for PR 1 (radmix_qn_damp):
# - step-damped quasi-Newton retries (qn_damp)
# - zero-clamped observed curvature for genotype likelihoods (GL_CURV_FLOOR = 0)
# - first-order KKT optimality check (kkt_residual)
# - strict thread invariance (1 vs 2 threads) and streaming parity

# Reference first-order KKT residual computed directly in R from the exact
# gradient kernels (radmix_grad_p_cpp / radmix_grad_q_cpp) and projections.
kkt_reference <- function(dat, q, p, obs_mat, fix_q = FALSE, fix_p = FALSE,
                          fixed = NULL) {
  n_indiv <- nrow(q)
  n_loci <- nrow(p)
  eps <- 1e-5
  qt <- t(q)
  pt <- t(p)
  vp <- 0
  if (!fix_p) {
    gp <- radmix_grad_p_cpp(dat, qt, pt, 1)$grad
    has_locus_obs <- colSums(obs_mat) > 0
    if (any(has_locus_obs)) {
      p_obs <- pt[, has_locus_obs, drop = FALSE]
      g_obs <- gp[, has_locus_obs, drop = FALSE]
      cand <- pmin(pmax(p_obs + g_obs / n_indiv, eps), 1 - eps)
      vp <- max(abs(cand - p_obs))
    }
  }
  vq <- 0
  if (!fix_q) {
    gq <- radmix_grad_q_cpp(dat, qt, pt, 1)$grad
    has_ind_obs <- rowSums(obs_mat) > 0
    free <- if (is.null(fixed)) rep(TRUE, n_indiv) else !fixed
    keep <- has_ind_obs & free
    if (any(keep)) {
      z <- qt[, keep, drop = FALSE] + gq[, keep, drop = FALSE] / n_loci
      z_proj <- radmix_project_cpp(z, TRUE)
      vq <- max(abs(z_proj - qt[, keep, drop = FALSE]))
    }
  }
  c(p = vp, q = vq)
}

test_that("qn_damp = 2 is bit-identical to qn_damp = 0 with 0 rejections", {
  sim <- radmix_simulate_admixed(n = 30, m = 150, k = 2, seed = 11)
  dat <- radmix_prepare(radmix_test_gt(sim$genotypes))
  set.seed(1)
  fit0 <- radmix_fit(dat, k = 2, qn_damp = 0L, n_cores = 1)
  set.seed(1)
  fit2 <- radmix_fit(dat, k = 2, qn_damp = 2L, n_cores = 1)
  # confirm 0 rejections occurred on this clean fit
  qn_line <- grep("^Quasi-Newton:", fit0$log, value = TRUE)
  expect_length(qn_line, 1)
  expect_match(qn_line, "^Quasi-Newton: 0 of [0-9]+ extrapolations rejected")
  # every field is bit-identical when no extrapolation is rejected
  expect_identical(fit2$q, fit0$q)
  expect_identical(fit2$p, fit0$p)
  expect_identical(fit2$loglik, fit0$loglik)
  expect_identical(fit2$loglik_history, fit0$loglik_history)
  expect_identical(fit2$n_iter, fit0$n_iter)
  expect_identical(fit2$kkt, fit0$kkt)
  expect_identical(fit2$log, fit0$log)
  # invalid qn_damp values are rejected
  expect_error(radmix_fit(dat, k = 2, qn_damp = -1L), "qn_damp")
  expect_error(radmix_fit(dat, k = 2, qn_damp = 1.5), "qn_damp")
})

test_that("qn_damp = 2 reduces rejections on overspecified low-depth GL fits", {
  # overspecified K = 5 on low-depth GL data generated from K = 3 triggers
  # QN rejections where damped retries keep acceleration active
  sim <- radmix_simulate_admixed(n = 50, m = 300, k = 3, seed = 21)
  set.seed(22)
  gl_dat <- radmix_test_gl(radmix_simulate_gl(sim$genotypes, depth = 1.0))
  set.seed(5)
  fit0 <- radmix_fit(gl_dat, k = 5, rtol = 1e-8, max_iter = 200, qn_damp = 0L)
  set.seed(5)
  fit2 <- radmix_fit(gl_dat, k = 5, rtol = 1e-8, max_iter = 200, qn_damp = 2L)
  parse_qn <- function(log_lines) {
    ln <- grep("^Quasi-Newton:", log_lines, value = TRUE)
    m <- regmatches(ln, regexec(
      "Quasi-Newton: ([0-9]+) of ([0-9]+) extrapolations rejected, ([0-9]+)",
      ln
    ))[[1]]
    c(rej = as.integer(m[2]), iter = as.integer(m[3]), damp = as.integer(m[4]))
  }
  s0 <- parse_qn(fit0$log)
  s2 <- parse_qn(fit2$log)
  expect_gt(s0[["rej"]], 0L)
  expect_identical(s0[["damp"]], 0L)
  expect_gt(s2[["damp"]], 0L)
  expect_lt(s2[["rej"]], s0[["rej"]])
  expect_lt(fit2$n_iter, fit0$n_iter)
  expect_gte(fit2$loglik, fit0$loglik - 1e-3)
})

test_that("KKT optimality check matches R reference and tracks convergence", {
  sim <- radmix_simulate_admixed(n = 70, m = 210, k = 3, missing = 0.05,
    seed = 31
  )
  # include an all-missing individual and an all-missing locus to verify
  # they are safely skipped
  g <- sim$genotypes
  g[70, ] <- NA
  g[, 210] <- NA
  dat <- radmix_prepare(radmix_test_gt(g))
  obs_mat <- !is.na(g)

  # 1 iteration: far from KKT point -> large residual
  set.seed(1)
  fit1 <- radmix_fit(dat, k = 3, max_iter = 1, n_em_iter = 0)
  expect_named(fit1$kkt, c("p", "q"))
  expect_gt(fit1$kkt["p"], 1e-3)
  expect_gt(fit1$kkt["q"], 1e-3)
  expect_equal(
    fit1$kkt,
    kkt_reference(dat, fit1$q, fit1$p, obs_mat),
    tolerance = 1e-12
  )
  expect_true(any(grepl(
    "^Optimality check \\(max projected gradient\\):",
    fit1$log
  )))

  # converged fit (rtol = 1e-10): tiny KKT residual
  set.seed(1)
  fit_conv <- radmix_fit(dat, k = 3, rtol = 1e-10)
  expect_true(fit_conv$converged)
  expect_lt(fit_conv$kkt["p"], 1e-4)
  expect_lt(fit_conv$kkt["q"], 1e-4)
  # near the optimum the residual is a small difference between nearly
  # equal numbers (projected step against Q or P), so the rounding of the
  # fused kernel and of the separate gradient kernels of the reference,
  # which sum in different orders, shows in the 11th digit or so (relative
  # error 7e-12 without the AVX2 clones, e.g. on Windows and macOS); a
  # wrong formula would be off by orders of magnitude
  expect_equal(
    fit_conv$kkt,
    kkt_reference(dat, fit_conv$q, fit_conv$p, obs_mat),
    tolerance = 1e-7
  )

  # fixed Q: kkt["q"] == 0, kkt["p"] matches reference
  fit_fq <- radmix_fit(dat,
    k = 3, init_q = fit1$q, init_p = fit1$p,
    fix_q = TRUE, max_iter = 1
  )
  expect_identical(unname(fit_fq$kkt["q"]), 0)
  expect_equal(
    fit_fq$kkt,
    kkt_reference(dat, fit_fq$q, fit_fq$p, obs_mat, fix_q = TRUE),
    tolerance = 1e-12
  )

  # fixed P: kkt["p"] == 0, kkt["q"] matches reference
  fit_fp <- radmix_fit(dat,
    k = 3, init_q = fit1$q, init_p = fit1$p,
    fix_p = TRUE, max_iter = 1
  )
  expect_identical(unname(fit_fp$kkt["p"]), 0)
  expect_equal(
    fit_fp$kkt,
    kkt_reference(dat, fit_fp$q, fit_fp$p, obs_mat, fix_p = TRUE),
    tolerance = 1e-12
  )

  # supervised references: fixed individuals skipped; all-fixed gives q == 0
  sup_q <- matrix(NA_real_, nrow = nrow(g), ncol = 3)
  fixed_mask <- seq_len(nrow(g)) <= 10
  sup_q[fixed_mask, ] <- fit1$q[fixed_mask, ]
  fit_sup <- radmix_fit(dat,
    k = 3, init_q = fit1$q, init_p = fit1$p,
    sup_q = sup_q, max_iter = 1
  )
  expect_equal(
    fit_sup$kkt,
    kkt_reference(dat, fit_sup$q, fit_sup$p, obs_mat, fixed = fixed_mask),
    tolerance = 1e-12
  )
  fit_all_sup <- radmix_fit(dat,
    k = 3, init_q = fit1$q, init_p = fit1$p,
    sup_q = fit1$q, max_iter = 1
  )
  expect_identical(unname(fit_all_sup$kkt["q"]), 0)

  # CV-masked view skips the optimality check completely
  train <- radmix_set_cv(dat, list(mode = "train", fold = 1, n_folds = 5,
    seed = 7
  ))
  fit_cv <- radmix_fit(train,
    k = 3, init_q = fit1$q, init_p = fit1$p, max_iter = 2
  )
  expect_true(all(is.na(fit_cv$kkt)))
  expect_false(any(grepl("^Optimality check", fit_cv$log)))

  # genotype likelihoods match R reference too
  set.seed(32)
  gl_ll <- radmix_simulate_gl(sim$genotypes, depth = 2)
  gl_dat <- radmix_test_gl(gl_ll)
  set.seed(2)
  fit_gl <- radmix_fit(gl_dat, k = 3, max_iter = 2, n_em_iter = 1)
  expect_equal(
    fit_gl$kkt,
    kkt_reference(gl_dat, fit_gl$q, fit_gl$p, gl_dat$obs),
    tolerance = 1e-12
  )
})

test_that("gl_curvature = \"observed\" with zero floor handles H = 0 GLs", {
  # construct an edge-case GL dataset where some loci and individuals have
  # strictly negative observed curvature (bimodal GL = (1, 0.05, 1) -> d2 = 0
  # -> H = 0) and some have completely uninformative GL = (1, 1, 1)
  sim <- radmix_simulate_admixed(n = 30, m = 100, k = 2, seed = 41)
  set.seed(42)
  ll <- radmix_simulate_gl(sim$genotypes, depth = 1.5)
  # loci 1..5: bimodal (1, 0.05, 1) for all individuals -> obs_curv < 0 -> H = 0
  ll[, 1:5, 1] <- 0
  ll[, 1:5, 2] <- log(0.05)
  ll[, 1:5, 3] <- 0
  # locus 6: completely uninformative (all equal -> no data)
  ll[, 6, ] <- 0
  # individual 1: bimodal across all loci -> H = 0 on the Q side too
  ll[1, , 1] <- 0
  ll[1, , 2] <- log(0.05)
  ll[1, , 3] <- 0
  gl_dat <- radmix_test_gl(ll)
  gl_dat$gl_curvature <- "observed"

  set.seed(3)
  fit <- radmix_fit(gl_dat, k = 2, max_iter = 50, rtol = 1e-8)
  expect_true(all(is.finite(fit$q)))
  expect_true(all(is.finite(fit$p)))
  expect_true(is.finite(fit$loglik))
  expect_true(all(is.finite(fit$kkt)))
  expect_equal(rowSums(fit$q), rep(1, nrow(fit$q)), tolerance = 1e-12)
  expect_true(all(fit$p >= 1e-5 - 1e-15 & fit$p <= 1 - 1e-5 + 1e-15))
})

test_that("damped QN and KKT are thread-invariant and stream-invariant", {
  sim <- radmix_simulate_admixed(n = 75, m = 250, k = 3, missing = 0.03,
    seed = 51
  )
  dat <- radmix_prepare(radmix_test_gt(sim$genotypes))
  # called genotypes: 1 vs 2 threads, K = 3 (plain) and K = 8 (blocked)
  for (k in c(3L, 8L)) {
    set.seed(7)
    f1 <- radmix_fit(dat, k = k, max_iter = 30, n_cores = 1)
    set.seed(7)
    f2 <- radmix_fit(dat, k = k, max_iter = 30, n_cores = 2)
    expect_identical(f2$q, f1$q)
    expect_identical(f2$p, f1$p)
    expect_identical(f2$loglik, f1$loglik)
    expect_identical(f2$loglik_history, f1$loglik_history)
    expect_identical(f2$kkt, f1$kkt)
    expect_identical(f2$log, f1$log)
  }
  # streaming parity (tiny chunk_bytes forces multiple chunks)
  dat_stream <- dat
  dat_stream$stream <- TRUE
  dat_stream$chunk_bytes <- 1
  set.seed(7)
  f_mem <- radmix_fit(dat, k = 3, max_iter = 20, n_cores = 2)
  set.seed(7)
  f_str <- radmix_fit(dat_stream, k = 3, max_iter = 20, n_cores = 2)
  expect_identical(f_str$kkt, f_mem$kkt)
  expect_identical(f_str$log, f_mem$log)

  # genotype likelihoods with gl_curvature = "observed" and damped retries
  set.seed(52)
  gl_dat <- radmix_test_gl(radmix_simulate_gl(sim$genotypes, depth = 1.0))
  gl_dat$gl_curvature <- "observed"
  set.seed(9)
  g1 <- radmix_fit(gl_dat, k = 5, max_iter = 30, n_cores = 1)
  set.seed(9)
  g2 <- radmix_fit(gl_dat, k = 5, max_iter = 30, n_cores = 2)
  expect_identical(g2$q, g1$q)
  expect_identical(g2$p, g1$p)
  expect_identical(g2$loglik, g1$loglik)
  expect_identical(g2$kkt, g1$kkt)
  expect_identical(g2$log, g1$log)
})
