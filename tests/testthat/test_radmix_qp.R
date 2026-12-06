# reference solution with quadprog: minimise 0.5 d' H d - grad' d subject to
# 0 <= par + d <= 1 and, optionally, sum(d) == 1 - sum(par)
qp_reference <- function(h, grad, par, simplex) {
  k <- length(grad)
  # solve.QP() imposes t(amat) %*% d >= bvec (the first meq as equalities):
  # here d >= -par and -d >= par - 1, i.e. 0 <= par + d <= 1, preceded by
  # the equality sum(d) == 1 - sum(par) for the simplex
  amat <- cbind(diag(k), -diag(k))
  bvec <- c(-par, par - 1)
  meq <- 0
  if (simplex) {
    amat <- cbind(rep(1, k), amat)
    bvec <- c(1 - sum(par), bvec)
    meq <- 1
  }
  quadprog::solve.QP(h, grad, amat, bvec, meq = meq)$solution
}

# a random problem: a positive definite h, a starting point inside the
# feasible set (on the simplex, with entries of at least 0.05) and a gradient
# whose scale controls how often the bounds become active
random_qp <- function(k, grad_scale, simplex) {
  x <- matrix(rnorm((k + 3) * k), k + 3, k)
  h <- crossprod(x) + diag(0.01, k)
  par <- if (simplex) {
    p <- rexp(k)
    p <- p / sum(p)
    0.05 + p * (1 - 0.05 * k)
  } else {
    runif(k, 0.05, 0.95)
  }
  list(h = h, grad = rnorm(k, sd = grad_scale), par = par)
}

test_that("QP matches quadprog with and without the sum constraint", {
  set.seed(1)
  for (simplex in c(FALSE, TRUE)) {
    n_active <- 0
    for (rep in 1:300) {
      k <- sample(2:8, 1)
      prob <- random_qp(k, grad_scale = sample(c(0.1, 1, 10), 1), simplex)
      res <- radmix_qp_solve_cpp(prob$h, prob$grad, prob$par, simplex)
      ref <- qp_reference(prob$h, prob$grad, prob$par, simplex)
      info <- paste("simplex =", simplex, "rep =", rep)
      expect_equal(res$delta, ref, tolerance = 1e-6, info = info)
      est <- prob$par + res$delta
      # a vertex of the simplex (one entry at 1) is reached, but the active
      # set then cycles, which is detected and reported as 0
      vertex <- simplex && max(est) > 1 - 1e-8
      if (!vertex) expect_gt(res$iter, 0)
      expect_true(all(est >= -1e-10 & est <= 1 + 1e-10), info = info)
      if (simplex) expect_equal(sum(est), 1, tolerance = 1e-10, info = info)
      n_active <- n_active + any(est < 1e-8 | est > 1 - 1e-8)
    }
    # make sure the bounds were actually exercised
    expect_gt(n_active, 30)
  }
})

test_that("a simplex vertex solution is found but reported as iter 0", {
  h <- matrix(c(3.25, 1.13, 2.94, 1.13, 6.06, -2.28, 2.94, -2.28, 9.41), 3, 3)
  grad <- c(10, -1.6, -6.6)
  par <- c(0.36, 0.18, 0.46)
  res <- radmix_qp_solve_cpp(h, grad, par, simplex = TRUE)
  expect_equal(par + res$delta, c(1, 0, 0))
  expect_identical(res$iter, 0L)
  # the cycling of the active set at the vertex is detected at once (it used
  # to run until the limit of 1000 passes)
  expect_lt(res$passes, 10)
})

test_that("an interior solution is the unconstrained Newton step", {
  h <- matrix(c(2, 0.5, 0.5, 1), 2, 2)
  grad <- c(0.01, -0.02)
  res <- radmix_qp_solve_cpp(h, grad, c(0.5, 0.5), simplex = FALSE)
  expect_equal(res$iter, 1)
  expect_equal(res$delta, solve(h, grad))
})

test_that("zero or indefinite Hessians fail with a zero step", {
  grad <- c(1, -1, 0.5)
  par <- c(0.2, 0.3, 0.5)
  bad_h <- list(
    matrix(0, 3, 3),
    diag(c(1, -1, 1)),
    matrix(c(1, 2, 0, 2, 1, 0, 0, 0, 1), 3, 3)
  )
  for (h in bad_h) {
    res <- radmix_qp_solve_cpp(h, grad, par, simplex = FALSE)
    expect_identical(res$iter, 0L)
    expect_identical(res$delta, rep(0, 3))
  }
  # the mu * 11' shift cannot rescue a zero Hessian either
  res <- radmix_qp_solve_cpp(matrix(0, 3, 3), grad, par, simplex = TRUE)
  expect_identical(res$iter, 0L)
  expect_identical(res$delta, rep(0, 3))
})

test_that("nearly singular Hessians are shifted rather than giving no step", {
  grad <- c(1, -1, 0.5)
  par <- c(0.2, 0.3, 0.5)
  # positive semi-definite of rank 2: the pivot of the third parameter
  # vanishes, so the plain solver gives up
  v <- cbind(c(1, 2, 3), c(0, 1, -1))
  h <- v %*% t(v)
  for (simplex in c(FALSE, TRUE)) {
    plain <- radmix_qp_solve_cpp(h, grad, par, simplex = simplex)
    if (!simplex) expect_identical(plain$delta, rep(0, 3))
    res <- radmix_qp_solve_cpp(h, grad, par, simplex = simplex, ridge = TRUE)
    expect_identical(res$shifted, plain$passes == 0L)
    # without a failure, the plain step; otherwise the step of the problem
    # with the smallest shift that succeeds
    shifted <- h + diag(1e-6 * mean(diag(h)) * res$shifted, 3)
    expect_identical(
      res$delta,
      radmix_qp_solve_cpp(shifted, grad, par, simplex = simplex)$delta
    )
  }
  expect_true(any(res$delta != 0))
  # a zero or indefinite Hessian still gives no step
  for (bad in list(matrix(0, 3, 3), diag(c(-1, -1, 1)))) {
    res <- radmix_qp_solve_cpp(bad, grad, par, simplex = FALSE, ridge = TRUE)
    expect_identical(res$delta, rep(0, 3))
    expect_false(res$shifted)
  }
})

test_that("mismatched dimensions are rejected", {
  expect_error(
    radmix_qp_solve_cpp(diag(2), c(1, 1, 1), c(0, 0, 0), FALSE)
  )
})

test_that("box QP matches quadprog on boundary starts, all-bound, K > 30", {
  set.seed(2)
  # Starting on the boundary (1e-5 / 1 - 1e-5) exercises BPP active-set
  # prediction, bound-leaving KKT checks, and high-curvature boundaries
  for (rep in 1:60) {
    k <- sample(c(4, 10, 20), 1)
    x <- matrix(rnorm((k + 4) * k), k + 4, k)
    h <- crossprod(x) + diag(0.05, k)
    par <- runif(k, 0.05, 0.95)
    n_lo <- sample(1:(k %/% 2), 1)
    par[seq_len(n_lo)] <- 1e-5
    if (k >= 4) par[k] <- 1 - 1e-5
    grad <- rnorm(k, sd = sample(c(0.5, 5, 50), 1))
    res <- radmix_qp_solve_cpp(h, grad, par, simplex = FALSE)
    ref <- qp_reference(h, grad, par, simplex = FALSE)
    expect_equal(res$delta, ref, tolerance = 1e-8)
    expect_gt(res$iter, 0L)
  }

  # All coordinates clamped at bounds (nf == 0 in BPP)
  h_all <- diag(c(4, 5, 6, 7)) + 0.2
  par_all <- c(1e-5, 1e-5, 1 - 1e-5, 1 - 1e-5)
  grad_all <- c(-10, -20, 15, 25)
  res_all <- radmix_qp_solve_cpp(h_all, grad_all, par_all, simplex = FALSE)
  ref_all <- qp_reference(h_all, grad_all, par_all, simplex = FALSE)
  expect_equal(res_all$delta, ref_all, tolerance = 1e-10)
  expect_gt(res_all$iter, 0L)

  # K > 30 exercises the QPWork heap-buffer path (beyond stack fast path)
  for (simplex in c(FALSE, TRUE)) {
    k <- 35
    x <- matrix(rnorm((k + 5) * k), k + 5, k)
    h <- crossprod(x) + diag(0.05, k)
    par <- if (simplex) {
      p <- rexp(k)
      p / sum(p)
    } else {
      runif(k, 0.05, 0.95)
    }
    grad <- rnorm(k, sd = 2)
    res <- radmix_qp_solve_cpp(h, grad, par, simplex = simplex)
    ref <- qp_reference(h, grad, par, simplex = simplex)
    expect_equal(res$delta, ref, tolerance = 1e-6)
    expect_gt(res$iter, 0L)
  }
})
