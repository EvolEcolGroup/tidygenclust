# Tests for gt_evaladmix(), summary/tidy/print/autoplot methods, and C++ engine

# Pure-R reference implementation of the van Waaij et al. (2023) corrected
# residual correlation estimator (matching admixer/src/evaladmix.hpp and the
# mixed diploid + pseudohaploid scaling)
evaladmix_ref_r <- function(x_mat, obs_mat, q_mat, dh, impute = TRUE) {
  n <- nrow(x_mat)
  # P_Q = Q (Q'Q)^{-1} Q'
  a_mat <- q_mat %*% solve(crossprod(q_mat))
  pq <- a_mat %*% t(q_mat)

  x_imp <- x_mat
  if (impute) {
    for (i in seq_len(n)) {
      obs_i <- obs_mat[i, ]
      mu_i <- if (any(obs_i)) mean(x_mat[i, obs_i]) else 0
      x_imp[i, !obs_i] <- mu_i
    }
  }
  r_mat <- x_imp - pq %*% x_imp

  # Center observed residuals by per-individual mean over observed sites
  a_res <- matrix(0, nrow = n, ncol = ncol(x_mat))
  for (i in seq_len(n)) {
    obs_i <- obs_mat[i, ]
    if (any(obs_i)) {
      mr_i <- mean(r_mat[i, obs_i])
      a_res[i, obs_i] <- r_mat[i, obs_i] - mr_i
    }
  }

  # Model-implied covariance C = (I - P_Q) D (I - P_Q)
  ipq <- diag(n) - pq
  c_mat <- ipq %*% diag(dh, nrow = n) %*% ipq

  corres <- matrix(NA_real_, nrow = n, ncol = n)
  for (i in seq_len(n - 1L)) {
    for (l in seq.int(i + 1L, n)) {
      both <- obs_mat[i, ] & obs_mat[l, ]
      num <- sum(a_res[i, both] * a_res[l, both])
      den_il <- sum(a_res[i, both]^2)
      den_li <- sum(a_res[l, both]^2)
      if (den_il > 0 && den_li > 0) {
        b <- num / sqrt(den_il * den_li)
        c_prod <- c_mat[i, i] * c_mat[l, l]
        c_val <- if (c_mat[i, i] > 0 && c_mat[l, l] > 0 && c_prod > 0) {
          c_mat[i, l] / sqrt(c_prod)
        } else {
          0
        }
        corres[i, l] <- corres[l, i] <- b - c_val
      }
    }
  }
  corres
}

# Simulate 3 distinct populations (with pop1 & pop2 closer to each other than to
# pop3, so K = 2 merges pop1 & pop2 while K = 3 separates all three cleanly)
sim_three_pops <- function(n_per_pop = 20L, m = 800L, missing = 0.02,
                           seed = 42L) {
  set.seed(seed)
  n <- 3L * n_per_pop
  # Ancestral frequencies with clear Fst between populations
  p_anc <- stats::runif(m, 0.15, 0.85)
  p12 <- pmin(pmax(stats::rbeta(m, 20 * p_anc, 20 * (1 - p_anc)), 0.02), 0.98)
  p1 <- pmin(pmax(stats::rbeta(m, 8 * p12, 8 * (1 - p12)), 0.01), 0.99)
  p2 <- pmin(pmax(stats::rbeta(m, 8 * p12, 8 * (1 - p12)), 0.01), 0.99)
  p3 <- pmin(pmax(stats::rbeta(m, 4 * p_anc, 4 * (1 - p_anc)), 0.01), 0.99)
  p_true <- rbind(p1, p2, p3)

  pop <- rep(c("pop1", "pop2", "pop3"), each = n_per_pop)
  q_true <- matrix(0, nrow = n, ncol = 3L)
  q_true[cbind(seq_len(n), rep(1:3, each = n_per_pop))] <- 1
  prob <- q_true %*% p_true
  g <- matrix(stats::rbinom(n * m, 2L, prob), nrow = n, ncol = m)
  if (missing > 0) {
    g[sample(length(g), round(missing * length(g)))] <- NA
  }
  loci <- data.frame(
    name = paste0("rs", seq_len(m)),
    chromosome = rep(c("chr1", "chr2"), length.out = m),
    position = as.integer(seq_len(m) * 10L),
    genetic_dist = rep(0, m),
    allele_ref = rep("A", m),
    allele_alt = rep("T", m)
  )
  indiv_meta <- data.frame(
    id = paste0("ind", seq_len(n)),
    population = pop
  )
  gt <- tidypopgen::gen_tibble(
    x = g,
    loci = loci,
    indiv_meta = indiv_meta,
    backingfile = tempfile("evaladmix_3pop_"),
    quiet = TRUE
  )
  gt <- dplyr::group_by(gt, .data$population)
  list(gt = gt, genotypes = g, pop = pop, q_true = q_true, p_true = p_true)
}

# Build a mock gl_tibble object implementing gt_radmix_data()
make_mock_gl <- function(gt, ll) {
  gl_obj <- gt
  class(gl_obj) <- c("evaladmix_test_gl", class(gl_obj))
  attr(gl_obj, "evaladmix_ll") <- ll
  gl_obj
}

test_that("diploid gt_evaladmix matches pure-R reference with missing data", {
  sim <- radmix_simulate_admixed(n = 24, m = 300, k = 3, missing = 0.08,
    seed = 7
  )
  g <- sim$genotypes
  # Make individuals 1 and 2 share zero observed loci to verify NA handling
  g[1, seq_len(150)] <- NA
  g[2, seq.int(151, 300)] <- NA

  gt <- radmix_test_gt(g)
  adm <- gt_radmix(gt, k = 3, seed = 1, rtol = 1e-8)
  ev <- gt_evaladmix(gt, adm)

  expect_s3_class(ev, "gt_evaladmix")
  expect_identical(ev$k, 3L)
  expect_identical(ev$run, 1L)
  expect_identical(ev$id, gt$id)
  expect_identical(ev$n_loci, 300L)
  expect_identical(ev$data_kind, "genotypes")
  expect_null(ev$group)
  expect_identical(rownames(ev$corres), gt$id)
  expect_identical(colnames(ev$corres), gt$id)
  expect_true(all(is.na(diag(ev$corres))))
  expect_true(is.na(ev$corres[1, 2]))
  expect_true(is.na(ev$corres[2, 1]))
  expect_identical(ev$corres, t(ev$corres))

  # Compare against pure-R reference
  obs <- !is.na(g)
  x_mat <- ifelse(obs, g, 0)
  dh <- vapply(seq_len(nrow(g)), function(i) {
    gi <- g[i, obs[i, ]]
    mean(gi * (2 - gi))
  }, numeric(1))
  ref <- evaladmix_ref_r(x_mat, obs, as.matrix(adm$Q[[1]]), dh, impute = TRUE)
  expect_equal(unname(ev$corres), ref, tolerance = 1e-12)
})

test_that("well-specified K=3 vs under-specified K=2 on 3-population data", {
  sim <- sim_three_pops(n_per_pop = 20L, m = 800L, missing = 0.02, seed = 42L)
  adm <- gt_radmix(sim$gt, k = 2:3, seed = 1, rtol = 1e-8)

  ev_k3 <- gt_evaladmix(sim$gt, adm, k = 3)
  ev_k2 <- gt_evaladmix(sim$gt, adm, k = 2)

  sum_k3 <- summary(ev_k3)
  sum_k2 <- summary(ev_k2)

  # At true K = 3, mean within-population residual correlation is near 0
  expect_true(all(abs(sum_k3$mean_within) < 0.03))
  # At under-specified K = 2, the two merged populations show strong positive
  # within-population residual correlation
  expect_true(sum(sum_k2$mean_within > 0.08) >= 2L)
})

test_that("pseudohaploid and mixed diploid+pseudohaploid work accurately", {
  sim <- sim_three_pops(n_per_pop = 20L, m = 900L, missing = 0.02, seed = 11L)
  g_dip <- sim$genotypes
  n <- nrow(g_dip)

  # Helper to draw a single random allele (stored as 0/2) for haploid rows
  set.seed(12L)
  make_hap_mat <- function(g, hap_idx) {
    out <- g
    for (i in hap_idx) {
      het <- which(out[i, ] == 1)
      if (length(het) > 0L) {
        out[i, het] <- 2L * stats::rbinom(length(het), 1L, 0.5)
      }
    }
    out
  }

  # 1) All-pseudohaploid dataset: verify exact parity with pure-R reference AND
  #    admixer's 0/1 unscaled formulation, plus K=3 vs K=2 separation
  g_all_hap <- make_hap_mat(g_dip, seq_len(n))
  gt_hap <- tidypopgen::gt_pseudohaploid(
    tidypopgen::gen_tibble(
      x = g_all_hap,
      loci = tidypopgen::show_loci(sim$gt),
      indiv_meta = data.frame(id = sim$gt$id, population = sim$pop),
      backingfile = tempfile("evaladmix_allhap_"),
      quiet = TRUE
    )
  )
  gt_hap <- dplyr::group_by(gt_hap, .data$population)
  adm_hap <- gt_radmix(gt_hap, k = 2:3, seed = 1, rtol = 1e-8)

  ev_hap3 <- gt_evaladmix(gt_hap, adm_hap, k = 3)
  ev_hap2 <- gt_evaladmix(gt_hap, adm_hap, k = 2)

  # Exact parity with admixer's 0/1 formulation (g in {0, 1}, D = mean (g-h)^2)
  q3 <- as.matrix(adm_hap$Q[[2]])
  p3 <- as.matrix(adm_hap$P[[2]])
  h3 <- q3 %*% t(p3)
  obs_h <- !is.na(g_all_hap)
  g01 <- ifelse(obs_h, g_all_hap / 2, 0)
  dh_01 <- vapply(seq_len(n), function(i) {
    oi <- obs_h[i, ]
    mean((g01[i, oi] - h3[i, oi])^2)
  }, numeric(1))
  ref_01 <- evaladmix_ref_r(g01, obs_h, q3, dh_01, impute = TRUE)
  expect_equal(unname(ev_hap3$corres), ref_01, tolerance = 1e-12)

  expect_true(all(abs(summary(ev_hap3)$mean_within) < 0.03))
  expect_true(sum(summary(ev_hap2)$mean_within > 0.05) >= 2L)

  # Verify ADMIXTURE 1 - P flipping on pseudohaploid data
  adm_admixture <- adm_hap
  adm_admixture$algorithm <- "ADMIXTURE"
  adm_admixture$P <- lapply(adm_hap$P, function(pm) 1 - pm)
  ev_adm_flip <- gt_evaladmix(gt_hap, adm_admixture, k = 3)
  expect_equal(ev_adm_flip$corres, ev_hap3$corres, tolerance = 1e-12)

  # 2) Mixed diploid + pseudohaploid dataset (half of each population haploid)
  hap_idx <- seq(1L, n, by = 2L)
  g_mix <- make_hap_mat(g_dip, hap_idx)
  gt_mix <- tidypopgen::gt_pseudohaploid(
    tidypopgen::gen_tibble(
      x = g_mix,
      loci = tidypopgen::show_loci(sim$gt),
      indiv_meta = data.frame(id = sim$gt$id, population = sim$pop),
      backingfile = tempfile("evaladmix_mix_"),
      quiet = TRUE
    )
  )
  gt_mix <- dplyr::group_by(gt_mix, .data$population)
  expect_true(any(tidypopgen::indiv_ploidy(gt_mix) == 1))
  expect_true(any(tidypopgen::indiv_ploidy(gt_mix) == 2))

  adm_mix <- gt_radmix(gt_mix, k = 2:3, seed = 1, rtol = 1e-8)
  ev_mix3 <- gt_evaladmix(gt_mix, adm_mix, k = 3)
  ev_mix2 <- gt_evaladmix(gt_mix, adm_mix, k = 2)

  # Exact parity against mixed pure-R reference
  q_m3 <- as.matrix(adm_mix$Q[[2]])
  p_m3 <- as.matrix(adm_mix$P[[2]])
  h_m3 <- q_m3 %*% t(p_m3)
  obs_m <- !is.na(g_mix)
  x_m <- ifelse(obs_m, g_mix, 0)
  ploidy_m <- tidypopgen::indiv_ploidy(gt_mix)
  dh_m <- vapply(seq_len(n), function(i) {
    oi <- obs_m[i, ]
    if (ploidy_m[i] == 1) {
      mean((x_m[i, oi] - 2 * h_m3[i, oi])^2)
    } else {
      mean(x_m[i, oi] * (2 - x_m[i, oi]))
    }
  }, numeric(1))
  ref_m <- evaladmix_ref_r(x_m, obs_m, q_m3, dh_m, impute = TRUE)
  expect_equal(unname(ev_mix3$corres), ref_m, tolerance = 1e-12)

  expect_true(all(abs(summary(ev_mix3)$mean_within) < 0.03))
  expect_true(sum(summary(ev_mix2)$mean_within > 0.07) >= 2L)

  # Thread invariance on mixed diploid + pseudohaploid
  ev_mix3_2t <- gt_evaladmix(gt_mix, adm_mix, k = 3, n_cores = 2)
  expect_identical(ev_mix3_2t$corres, ev_mix3$corres)
})

test_that("genotype likelihoods match hard-call diploid and detect misfit", {
  local_mocked_s3_method(
    "gt_radmix_data", "evaladmix_test_gl",
    function(x, ...) radmix_test_gl(attr(x, "evaladmix_ll"))
  )

  # 1) Hard-call GLs without missingness: exact parity with diploid genotypes
  sim_hard <- radmix_simulate_admixed(n = 24, m = 250, k = 2, missing = 0,
    seed = 5
  )
  gt_hard <- radmix_test_gt(sim_hard$genotypes)
  hard_ll <- array(-Inf, c(dim(sim_hard$genotypes), 3L))
  for (gg in 0:2) {
    hard_ll[, , gg + 1L][sim_hard$genotypes == gg] <- 0
  }
  gl_hard <- make_mock_gl(gt_hard, hard_ll)
  adm_hard <- gt_radmix(gt_hard, k = 2, seed = 1, rtol = 1e-10)

  ev_dip <- gt_evaladmix(gt_hard, adm_hard)
  ev_gl_hard <- gt_evaladmix(gl_hard, adm_hard)
  expect_identical(ev_gl_hard$data_kind, "gl_source")
  # With exact hard calls (clamped at exp(-32) ~ 1e-14 in radmix_test_gl),
  # posterior e_ij == g_ij; D_i differs slightly in finite samples because
  # diploid uses g(2-g) while GL uses (e - 2h)^2, so verify exact parity with
  # the GL formula and very high agreement with diploid corres
  q_h <- as.matrix(adm_hard$Q[[1]])
  p_h <- as.matrix(adm_hard$P[[1]])
  h_h <- pmin(pmax(q_h %*% t(p_h), 1e-5), 1 - 1e-5)
  dh_h <- rowMeans((sim_hard$genotypes - 2 * h_h)^2)
  obs_h <- matrix(TRUE, nrow(sim_hard$genotypes), ncol(sim_hard$genotypes))
  ref_hard <- evaladmix_ref_r(
    sim_hard$genotypes, obs_h, q_h, dh_h,
    impute = FALSE
  )
  expect_equal(unname(ev_gl_hard$corres), ref_hard, tolerance = 1e-12)
  ut_h <- upper.tri(ev_dip$corres)
  expect_gt(stats::cor(ev_gl_hard$corres[ut_h], ev_dip$corres[ut_h]), 0.99)
  expect_lt(mean(abs(ev_gl_hard$corres[ut_h] - ev_dip$corres[ut_h])), 0.01)

  # 2) Low-depth (3x) GLs on 3-population data: exact parity with GL reference
  #    and clean K=3 (near 0) vs K=2 (positive misfit) separation
  sim3 <- sim_three_pops(n_per_pop = 20L, m = 800L, missing = 0.02, seed = 19L)
  set.seed(20L)
  ll3 <- radmix_simulate_gl(sim3$genotypes, depth = 3, err = 0.01)
  gl3 <- make_mock_gl(sim3$gt, ll3)
  adm_gl <- gt_radmix(gl3, k = 2:3, seed = 1, rtol = 1e-8)

  ev_gl3 <- gt_evaladmix(gl3, adm_gl, k = 3)
  ev_gl2 <- gt_evaladmix(gl3, adm_gl, k = 2)

  # Exact parity with pure-R GL reference
  gl_data <- radmix_test_gl(ll3)
  q_gl3 <- as.matrix(adm_gl$Q[[2]])
  p_gl3 <- as.matrix(adm_gl$P[[2]])
  h_gl3 <- pmin(pmax(q_gl3 %*% t(p_gl3), 1e-5), 1 - 1e-5)
  a_gl <- 1 - h_gl3
  w0 <- a_gl^2
  w1 <- 2 * gl_data$e1 * h_gl3 * a_gl
  w2 <- gl_data$e2 * h_gl3^2
  e_post <- ifelse(gl_data$obs, (w1 + 2 * w2) / (w0 + w1 + w2), 2 * h_gl3)
  dh_gl <- vapply(seq_len(nrow(e_post)), function(i) {
    oi <- gl_data$obs[i, ]
    mean((e_post[i, oi] - 2 * h_gl3[i, oi])^2)
  }, numeric(1))
  ref_gl <- evaladmix_ref_r(e_post, gl_data$obs, q_gl3, dh_gl, impute = FALSE)
  expect_equal(unname(ev_gl3$corres), ref_gl, tolerance = 1e-12)

  expect_true(all(abs(summary(ev_gl3)$mean_within) < 0.03))
  expect_true(sum(summary(ev_gl2)$mean_within > 0.06) >= 2L)

  # Thread invariance and streaming bit-identity on GLs
  ev_gl3_2t <- gt_evaladmix(gl3, adm_gl, k = 3, n_cores = 2)
  expect_identical(ev_gl3_2t$corres, ev_gl3$corres)

  ev_gl3_stream <- withr::with_options(
    list(
      tidygenclust.radmix_stream = TRUE,
      tidygenclust.radmix_chunk_mb = 0.001
    ),
    gt_evaladmix(gl3, adm_gl, k = 3)
  )
  expect_identical(ev_gl3_stream$corres, ev_gl3$corres)
})

test_that("thread invariance and streaming give bit-identical genotypes", {
  sim <- radmix_simulate_admixed(n = 30, m = 400, k = 3, missing = 0.05,
    seed = 3
  )
  gt <- radmix_test_gt(sim$genotypes)
  adm <- gt_radmix(gt, k = 3, seed = 1)

  ev_1 <- gt_evaladmix(gt, adm, n_cores = 1)
  ev_2 <- gt_evaladmix(gt, adm, n_cores = 2)
  expect_identical(ev_1$corres, ev_2$corres)

  ev_stream <- withr::with_options(
    list(
      tidygenclust.radmix_stream = TRUE,
      tidygenclust.radmix_chunk_mb = 0.001
    ),
    gt_evaladmix(gt, adm, n_cores = 2)
  )
  expect_identical(ev_stream$corres, ev_1$corres)
})

test_that("print, summary, tidy and autoplot work for grouped and ungrouped", {
  sim <- sim_three_pops(n_per_pop = 10L, m = 300L, missing = 0.02, seed = 9L)
  adm <- gt_radmix(sim$gt, k = 2, seed = 1)

  # Grouped object
  ev_grp <- gt_evaladmix(sim$gt, adm)
  out_txt <- utils::capture.output(ret <- print(ev_grp))
  expect_identical(ret, ev_grp)
  expect_true(any(grepl("evalAdmix residual correlations", out_txt)))
  expect_true(any(grepl("3 groups", out_txt)))

  s_grp <- summary(ev_grp)
  expect_s3_class(s_grp, "tbl_df")
  expect_identical(
    names(s_grp),
    c(
      "group", "n", "mean_within", "sd_within",
      "max_abs_between", "worst_between_group"
    )
  )
  expect_identical(nrow(s_grp), 3L)
  expect_identical(s_grp$n, c(10L, 10L, 10L))

  t_grp <- tidy(ev_grp, type = "groups")
  expect_s3_class(t_grp, "tbl_df")
  expect_identical(
    names(t_grp),
    c("group1", "group2", "mean_corres", "n_pairs")
  )
  # 3 within + 3 between = 6 unordered pairs
  expect_identical(nrow(t_grp), 6L)

  t_ind <- tidy(ev_grp, type = "individuals")
  expect_s3_class(t_ind, "tbl_df")
  expect_identical(
    names(t_ind),
    c("id1", "id2", "group1", "group2", "corres")
  )
  expect_identical(nrow(t_ind), 435L)
  expect_false(anyNA(t_ind$group1))

  p_grp <- autoplot(ev_grp)
  expect_s3_class(p_grp, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p_grp))

  p_bar <- autoplot(ev_grp, with_barplot = TRUE, max_z = 0.25)
  expect_s3_class(p_bar, "patchwork")
  expect_no_error(ggplot2::ggplot_build(p_bar))

  # A bar whose proportions sum to slightly more than 1 (from rounding) is
  # drawn, not dropped as outside the limits of the scale
  ev_round <- ev_grp
  ev_round$Q[1, ] <- ev_round$Q[1, ] / sum(ev_round$Q[1, ]) * (1 + 1e-9)
  p_round <- autoplot(ev_round, with_barplot = TRUE)
  expect_no_warning(ggplot2::ggplotGrob(p_round[[1]]))

  # Ungrouped object
  gt_ungrp <- dplyr::ungroup(sim$gt)
  ev_ungrp <- gt_evaladmix(gt_ungrp, adm)
  expect_null(ev_ungrp$group)
  expect_no_error(utils::capture.output(print(ev_ungrp)))

  s_ungrp <- summary(ev_ungrp)
  expect_s3_class(s_ungrp, "tbl_df")
  expect_identical(
    names(s_ungrp),
    c("n", "mean_corres", "sd_corres", "max_abs_corres", "q95_abs_corres")
  )
  expect_identical(nrow(s_ungrp), 1L)

  expect_error(
    tidy(ev_ungrp, type = "groups"),
    "requires a grouped"
  )
  t_ungrp <- tidy(ev_ungrp, type = "individuals")
  expect_identical(nrow(t_ungrp), 435L)
  expect_true(all(is.na(t_ungrp$group1)))

  p_ungrp <- autoplot(ev_ungrp)
  expect_s3_class(p_ungrp, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p_ungrp))

  p_ungrp_bar <- autoplot(ev_ungrp, with_barplot = TRUE,
    arrange_by_indiv = FALSE
  )
  expect_s3_class(p_ungrp_bar, "patchwork")
  expect_no_error(ggplot2::ggplot_build(p_ungrp_bar))
})

test_that("run selection, P row reordering, and error guards work", {
  sim <- radmix_simulate_admixed(n = 20, m = 120, k = 2, missing = 0.02,
    seed = 15
  )
  gt <- radmix_test_gt(sim$genotypes)
  adm_multi <- gt_radmix(gt, k = 2:3, n_runs = 2, seed = 1:4)

  # Multiple k without specifying k
  expect_error(gt_evaladmix(gt, adm_multi), "multiple values of k")
  # Unknown k
  expect_error(gt_evaladmix(gt, adm_multi, k = 5), "not found in 'admix'")
  # Run out of range
  expect_error(gt_evaladmix(gt, adm_multi, k = 2, run = 3), "exceeds")

  # Auto-selects best loglik run with a message when run = NULL
  k2_idx <- which(adm_multi$k == 2)
  best_run <- which.max(adm_multi$loglik[k2_idx])
  expect_message(
    ev_best <- gt_evaladmix(gt, adm_multi, k = 2),
    "highest log-likelihood"
  )
  expect_identical(ev_best$run, as.integer(best_run))
  ev_explicit <- gt_evaladmix(gt, adm_multi, k = 2, run = best_run)
  expect_identical(ev_best$corres, ev_explicit$corres)

  # Without loglik, multiple runs require explicit run
  adm_noll <- adm_multi
  adm_noll$loglik <- NULL
  expect_error(
    gt_evaladmix(gt, adm_noll, k = 2),
    "no log-likelihoods"
  )

  # Non-gt_admix input
  expect_error(gt_evaladmix(gt, list()), "gt_admix")

  # Mismatched individual IDs (reordered gt)
  adm1 <- gt_radmix(gt, k = 2, seed = 1)
  gt_reord <- gt[rev(seq_len(nrow(gt))), ]
  expect_error(gt_evaladmix(gt_reord, adm1), "individual IDs")

  # Singular Q'Q (duplicate / empty cluster)
  adm_sing <- adm1
  q_sing <- matrix(0.5, nrow = nrow(gt), ncol = 2L)
  adm_sing$Q[[1]] <- tidypopgen::q_matrix(q_sing)
  expect_error(gt_evaladmix(gt, adm_sing), "singular")

  # Pseudohaploid: P row names reordered still matches exact result; missing P
  # or missing locus errors cleanly
  gt_hap <- radmix_pseudohaploid_gt(sim$genotypes, hap = 1:5)
  adm_hap <- gt_radmix(gt_hap, k = 2, seed = 1)
  ev_orig <- gt_evaladmix(gt_hap, adm_hap)

  adm_shuf <- adm_hap
  perm <- rev(seq_len(nrow(adm_hap$P[[1]])))
  adm_shuf$P[[1]] <- adm_hap$P[[1]][perm, , drop = FALSE]
  ev_shuf <- gt_evaladmix(gt_hap, adm_shuf)
  expect_identical(ev_shuf$corres, ev_orig$corres)

  adm_nop <- adm_hap
  adm_nop$P <- NULL
  expect_error(gt_evaladmix(gt_hap, adm_nop), "required for pseudohaploid")

  adm_badloci <- adm_hap
  rownames(adm_badloci$P[[1]])[1] <- "missing_snp"
  expect_error(gt_evaladmix(gt_hap, adm_badloci), "do not include all the loci")

  # GL missing P and use_imputed rejection
  local_mocked_s3_method(
    "gt_radmix_data", "evaladmix_test_gl",
    function(x, ...) radmix_test_gl(attr(x, "evaladmix_ll"))
  )
  set.seed(16L)
  gl_obj <- make_mock_gl(gt, radmix_simulate_gl(sim$genotypes, depth = 3))
  adm_gl_nop <- adm1
  adm_gl_nop$P <- NULL
  expect_error(
    gt_evaladmix(gl_obj, adm_gl_nop),
    "required for genotype likelihoods"
  )
  expect_error(
    gt_evaladmix(gl_obj, adm1, use_imputed = TRUE),
    "use_imputed"
  )

  # Memory guard for > 20,000 individuals
  expect_error(
    evaladmix_check_memory(20001L, force = FALSE),
    "force = TRUE"
  )
  expect_true(evaladmix_check_memory(20001L, force = TRUE))
  expect_true(evaladmix_check_memory(20000L, force = FALSE))

  # Invalid max_z in autoplot
  expect_error(autoplot(ev_orig, max_z = -0.1), "max_z")
})
