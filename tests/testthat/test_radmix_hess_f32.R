# Single-precision (float) blocked Hessians for called genotypes with K >= 8
# (hess_strip_f32(), hess_block_f32(), hess_buffer_f32() in
# src/radmix_kernels.cpp). Gradients, log-likelihoods, QP solves, EM,
# genotype-likelihood fits, K < 8, and exact derivative queries
# (grad_q(), grad_p()) must remain in double precision.

sim_f32 <- radmix_simulate_admixed(
  n = 70, m = 201, k = 8, missing = 0.05, seed = 81
)
gt_f32 <- radmix_test_gt(sim_f32$genotypes)
inp_f32 <- radmix_ref_inputs(gt_f32)

# Exact double-precision reference Newton steps for Q and P from the R
# reference gradients and Hessians, solved with the package QP solver.
ref_newton_q <- function(inp, q, p) {
  ref <- radmix_ref_grad_q(inp$g, inp$n, q, p)
  q_ref <- q
  for (i in seq_len(ncol(q))) {
    step <- radmix_qp_solve_cpp(ref$hess[, , i], ref$grad[, i], q[, i], TRUE)
    q_ref[, i] <- q[, i] + step$delta
  }
  radmix_project_cpp(q_ref, TRUE)
}

ref_newton_p <- function(inp, q, p) {
  ref <- radmix_ref_grad_p(inp$g, inp$n, q, p)
  p_ref <- p
  for (j in seq_len(ncol(p))) {
    step <- radmix_qp_solve_cpp(ref$hess[, , j], ref$grad[, j], p[, j], FALSE)
    p_ref[, j] <- p[, j] + step$delta
  }
  radmix_project_cpp(p_ref, FALSE)
}

test_that("grad_q and grad_p stay exact double precision at K >= 8", {
  for (k in c(8L, 9L)) {
    st <- radmix_ref_start(70, 201, k, seed = 10 + k)
    gq <- radmix_grad_q_cpp(inp_f32$geno, st$q, st$p, 1L)
    gp <- radmix_grad_p_cpp(inp_f32$geno, st$q, st$p, 1L)
    expect_equal(
      gq, radmix_ref_grad_q(inp_f32$g, inp_f32$n, st$q, st$p),
      tolerance = 1e-11
    )
    expect_equal(
      gp, radmix_ref_grad_p(inp_f32$g, inp_f32$n, st$q, st$p),
      tolerance = 1e-11
    )
  }
})

test_that("K = 8 and K = 9 fits converge and are thread/stream invariant", {
  # K = 8 (36 pairs = 6 * 6) and K = 9 (45 pairs = 6 * 7 + 2 + 1 tail strips)
  for (k in c(8L, 9L)) {
    st <- radmix_ref_start(70, 201, k, seed = 20 + k)
    # Single Newton steps match double-precision reference within float
    # precision, and fused update_q_loglik matches update_q bit-identically.
    q_upd <- radmix_update_q_cpp(inp_f32$geno, st$q, st$p, 1L)
    p_upd <- radmix_update_p_cpp(inp_f32$geno, st$q, st$p, 1L)
    expect_equal(q_upd, ref_newton_q(inp_f32, st$q, st$p), tolerance = 1e-5)
    expect_equal(p_upd, ref_newton_p(inp_f32, st$q, st$p), tolerance = 1e-5)
    fused <- radmix_update_q_loglik_cpp(inp_f32$geno, st$q, st$p, 1L)
    expect_identical(fused$q, q_upd)
    expect_equal(
      fused$loglik, radmix_ref_loglik(inp_f32$g, inp_f32$n, st$q, st$p),
      tolerance = 1e-11
    )

    # Full fit: converges, matches reference loglik, bit-identical across
    # n_cores = 1 vs 2 and streaming TRUE vs FALSE.
    fit_1 <- withr::with_options(
      list(tidygenclust.radmix_stream = FALSE),
      gt_radmix(gt_f32, k = k, seed = 1L, n_cores = 1L)
    )
    fit_2 <- withr::with_options(
      list(tidygenclust.radmix_stream = FALSE),
      gt_radmix(gt_f32, k = k, seed = 1L, n_cores = 2L)
    )
    fit_stream <- withr::with_options(
      list(
        tidygenclust.radmix_stream = TRUE,
        tidygenclust.radmix_chunk_mb = 1e-4
      ),
      gt_radmix(gt_f32, k = k, seed = 1L, n_cores = 2L)
    )

    expect_true(fit_1$converged)
    expect_equal(
      fit_1$loglik,
      radmix_ref_loglik(
        inp_f32$g, inp_f32$n, t(as.matrix(fit_1$Q[[1]])), t(fit_1$P[[1]])
      ),
      tolerance = 1e-10
    )
    # At K = 8 (the generating model), the MLE loglik exceeds the true params.
    if (k == 8L) {
      ll_true <- radmix_ref_loglik(
        inp_f32$g, inp_f32$n, t(sim_f32$q), sim_f32$p
      )
      expect_gt(fit_1$loglik, ll_true)
    }

    expect_identical(fit_2$Q, fit_1$Q)
    expect_identical(fit_2$P, fit_1$P)
    expect_identical(fit_2$loglik, fit_1$loglik)
    expect_identical(fit_stream$Q, fit_1$Q)
    expect_identical(fit_stream$P, fit_1$P)
    expect_identical(fit_stream$loglik, fit_1$loglik)
  }
})

test_that("K < 8 and genotype likelihoods at K = 8 stay exact double", {
  # K = 3 and K = 7 are below HESS_F32_MIN_K (8) and keep double Hessians.
  for (k in c(3L, 7L)) {
    st <- radmix_ref_start(70, 201, k, seed = 30 + k)
    expect_equal(
      radmix_update_q_cpp(inp_f32$geno, st$q, st$p, 1L),
      ref_newton_q(inp_f32, st$q, st$p),
      tolerance = 1e-10
    )
    expect_equal(
      radmix_update_p_cpp(inp_f32$geno, st$q, st$p, 1L),
      ref_newton_p(inp_f32, st$q, st$p),
      tolerance = 1e-10
    )
  }

  # Genotype likelihoods at K = 8 must never use float Hessians and must stay
  # bit-identical across threads.
  set.seed(82)
  gl_dat <- radmix_test_gl(radmix_simulate_gl(sim_f32$genotypes, depth = 3))
  gl_inp <- radmix_ref_gl_inputs(gl_dat)
  st8 <- radmix_ref_start(70, 201, 8L, seed = 83)
  q_gl1 <- radmix_update_q_cpp(gl_dat, st8$q, st8$p, 1L)
  p_gl1 <- radmix_update_p_cpp(gl_dat, st8$q, st8$p, 1L)
  expect_equal(q_gl1, ref_newton_q(gl_inp, st8$q, st8$p), tolerance = 1e-10)
  expect_equal(p_gl1, ref_newton_p(gl_inp, st8$q, st8$p), tolerance = 1e-10)
  expect_identical(radmix_update_q_cpp(gl_dat, st8$q, st8$p, 2L), q_gl1)
  expect_identical(radmix_update_p_cpp(gl_dat, st8$q, st8$p, 2L), p_gl1)
})
