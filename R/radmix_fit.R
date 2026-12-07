#' Fit the ADMIXTURE model with gt_radmix() for a single value of K
#'
#' This is the engine behind `gt_radmix()`. It follows the optimisation
#' strategy of ADMIXTURE (Alexander et al. 2009; Alexander and Lange 2011): a
#' random start (or user supplied starting values), a few EM iterations to
#' prime the estimates, and then block-wise constrained Newton updates of Q
#' and P accelerated by the quasi-Newton scheme of Zhou, Alexander and Lange
#' (2011). See dev_notes/admixture_implementation.md for the details.
#'
#' Each iteration of the main loop computes two rounds of block updates
#' (Q, then P with the new Q), giving three successive estimates x0, x1 and
#' x2. The secant pairs (x1 - x0, x2 - x1) of the last `n_qn` iterations
#' define a quasi-Newton step from x1, which is projected back onto the
#' feasible set and accepted only if it improves on the log-likelihood of
#' x0; if rejected, up to `qn_damp` damped retries halve the extrapolation
#' step before falling back to x2.
#'
#' @param data the data of `gt_radmix()`: the list returned by
#'   `gt_radmix_data()` (genotypes, or a source of genotype likelihoods),
#'   with the elements that `gt_radmix()` adds (`radmix_stream_mode()`,
#'   `gl_curvature`), and possibly a cross-validation mask (see
#'   `radmix_set_cv()`)
#' @param k the number of ancestral populations
#' @param init_q optional matrix (individuals x K) of starting ancestry
#'   proportions
#' @param init_p optional matrix (loci x K) of starting allele frequencies
#' @param fix_q,fix_p booleans; if `TRUE`, the corresponding parameter block
#'   is kept at its starting value
#' @param sup_q optional matrix (individuals x K) for a supervised analysis,
#'   as returned by `radmix_check_supervised()`: the rows of the reference
#'   individuals hold their fixed ancestry proportions, the rows of the
#'   individuals to estimate are `NA`
#' @param max_iter maximum number of iterations of the main loop
#' @param rtol convergence threshold on the relative change in log-likelihood
#' @param step_tol second convergence threshold, on the largest change of an
#'   estimate in the first sweep of an iteration (`Inf` for none)
#' @param n_em_iter number of EM iterations used to prime the estimates
#'   (skipped if both `init_q` and `init_p` are given)
#' @param n_qn number of secant pairs used by the quasi-Newton step
#' @param qn_damp maximum number of damped retries (step halved each time)
#'   when a quasi-Newton extrapolation fails to improve the log-likelihood
#'   (`0` disables damping)
#' @param n_cores number of threads
#' @param verbose boolean; print progress
#' @returns a list with elements `q` (individuals x K), `p` (loci x K),
#'   `loglik`, `loglik_history`, `step_history`, `n_iter`, `converged`,
#'   `log` and `kkt` (named vector `c(p, q)` of first-order KKT optimality
#'   residuals, or `NA` on cross-validation masked views)
#' @keywords internal
#' @noRd
radmix_fit <- function(data, k, init_q = NULL, init_p = NULL,
                       fix_q = FALSE, fix_p = FALSE, sup_q = NULL,
                       max_iter = 1000, rtol = 1e-8, step_tol = Inf,
                       n_em_iter = 5,
                       n_qn = 3, qn_damp = 2L, n_cores = 1,
                       verbose = FALSE) {
  check_count(qn_damp, "qn_damp", min = 0)
  # The whole fit runs in C++ (src/radmix_fit.cpp; the algorithm is
  # described in dev_notes/admixture_implementation.md). Running the loop in C++
  # means that the estimates live in buffers allocated once and reused at
  # every iteration: when the loop was written in R, each pass over the
  # genotypes returned new R matrices, and the discarded ones (each a copy of
  # P, with many loci) accumulated until R's garbage collector ran, more than
  # doubling the peak memory of a fit.
  #
  # The random start is drawn from R's random number generator inside
  # radmix_fit_cpp(), so set.seed() makes fits reproducible
  # (gt_radmix() handles the seeds). Starting values are passed in the
  # user layout (individuals x K and loci x K), as are the estimates returned.
  # The C++ function takes them, and sup_q, as numeric matrices or NULL
  # (Rcpp converts an integer matrix to doubles).
  radmix_fit_cpp(
    data,
    k = k, init_q = init_q, init_p = init_p,
    fix_q = fix_q, fix_p = fix_p, max_iter = max_iter, rtol = rtol,
    step_tol = step_tol,
    n_em_iter = n_em_iter, n_qn = n_qn, n_cores = n_cores,
    verbose = verbose, sup_q = sup_q, qn_damp = as.integer(qn_damp)
  )
}
