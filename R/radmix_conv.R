# Multi-start convergence testing for gt_admix objects and gt_radmix().
# Follows admixer's --conv convergence criterion and Q-matrix distances
# (src/multistart.hpp and src/admixer.cpp; Copyright (c) 2026 aalbrechtsen,
# MIT licence; see inst/COPYRIGHTS).

#' Assess multi-start convergence of a `gt_admix` object
#'
#' Compares replicate runs of a `gt_admix` object (from [gt_radmix()],
#' [tidypopgen::gt_admixture()], [gt_fastmixture()], [gt_adamixture()] or
#' `tidypopgen::gt_snmf()`) against the best run of each `k`, after matching
#' clusters with the Hungarian algorithm.
#'
#' @details For each unique value of `k` in `x`, the reference run is the run
#'   with the highest finite log-likelihood in `x$loglik` (the first run on
#'   ties). If `x` has no finite log-likelihoods for a value of `k` (e.g.
#'   objects from [gt_fastmixture()] or [gt_adamixture()]), run 1 of that `k`
#'   is used as the reference with a warning.
#'
#'   Each run's ancestry matrix \eqn{Q} is aligned to the reference matrix
#'   \eqn{Q_{\mathrm{ref}}}{Q_ref} by finding the column permutation
#'   \eqn{\pi} that minimises the total squared difference
#'   \eqn{\sum_{i,k} (Q_{ik} - Q_{\mathrm{ref}, i\pi(k)})^2}{
#'   sum_{i,k} (Q[i, k] - Q_ref[i, perm[k]])^2} via the \eqn{O(K^3)}
#'   Hungarian algorithm. Three distance summaries (matching `admixer`'s
#'   `--conv` table) are then computed from the aligned difference
#'   \eqn{d_{ik} = Q_{ik} - Q_{\mathrm{ref}, i\pi(k)}}{
#'   d[i, k] = Q[i, k] - Q_ref[i, perm[k]]}:
#'   - `max_abs_dQ`: \eqn{\max_{i,k} |d_{ik}|}{max_{i,k} |d[i, k]|}, the
#'     largest entry-wise difference across all individuals and clusters;
#'   - `mean_sum_abs_dQ`: \eqn{\frac{1}{N} \sum_i \sum_k |d_{ik}|}{
#'     mean_i sum_k |d[i, k]|}, the mean over individuals of the total
#'     absolute difference across clusters;
#'   - `rmse_dQ`: \eqn{\sqrt{\frac{1}{N} \sum_i \sum_k d_{ik}^2}}{
#'     sqrt(mean_i sum_k d[i, k]^2)}.
#'
#'   A run agrees with the best run when `max_abs_dQ < conv_tol` (the
#'   reference run itself always agrees).
#'
#' @references Albrechtsen A (2026) admixer: fast ancestry estimation with
#'   multi-start convergence testing.
#'   <https://github.com/aalbrechtsen/admixer>
#'
#' @param x a `gt_admix` object
#' @param conv_tol positive numeric scalar; the threshold on `max_abs_dQ`
#'   below which a run is considered to agree with the best run (defaults to
#'   `0.01`)
#' @returns a [tibble::tibble()] with one row per run and columns:
#' - `k`: integer, number of ancestral populations
#' - `run`: integer, 1-based run index within `k` (matching
#'   `tidypopgen::get_q_matrix(x, k, run)`)
#' - `loglik`: double, log-likelihood of the run (`NA_real_` if unavailable)
#' - `loglik_diff`: double, `loglik` minus the best `loglik` for that `k`
#' - `max_abs_dQ`: double, maximum absolute difference in ancestry
#'   proportions after optimal cluster matching
#' - `mean_sum_abs_dQ`: double, mean over individuals of the sum of absolute
#'   differences across clusters
#' - `rmse_dQ`: double, root mean squared difference across individuals
#' - `agrees`: logical, `TRUE` if `max_abs_dQ < conv_tol`
#'
#' Rows are ordered by `k` (preserving the order of appearance in `x`) and
#' by decreasing `loglik` (or `run` order when log-likelihoods are
#' unavailable) within each `k`.
#' @seealso [gt_radmix()] for integrated early-stopping convergence testing
#'   via `n_conv`
#' @export
#' @examples
#' # the anolis lizards of Prates et al. (2018), from tidypopgen
#' vcf_path <- system.file("extdata", "anolis",
#'   "punctatus_t70_s10_n46_filtered.recode.vcf.gz",
#'   package = "tidypopgen"
#' )
#' anole_gt <- tidypopgen::gen_tibble(vcf_path,
#'   backingfile = tempfile("anolis_"),
#'   quiet = TRUE
#' )
#' # three runs at K = 3, from different random starts
#' anole_adm <- gt_radmix(anole_gt, k = 3, n_runs = 3, seed = 1:3)
#' # all three runs agree with the best one
#' gt_admix_conv(anole_adm)
gt_admix_conv <- function(x, conv_tol = 0.01) {
  if (!inherits(x, "gt_admix")) {
    stop("'x' should be a 'gt_admix' object", call. = FALSE)
  }
  radmix_check_conv_tol(conv_tol)
  if (is.null(x$k) || is.null(x$Q) || length(x$Q) != length(x$k)) {
    stop("'x' should contain matching 'k' and 'Q' elements", call. = FALSE)
  }
  k_vec <- as.integer(x$k)
  if (length(k_vec) == 0L) {
    return(tibble::tibble(
      k = integer(0),
      run = integer(0),
      loglik = double(0),
      loglik_diff = double(0),
      max_abs_dQ = double(0),
      mean_sum_abs_dQ = double(0),
      rmse_dQ = double(0),
      agrees = logical(0)
    ))
  }

  unique_k <- unique(k_vec)
  has_ll_vec <- !is.null(x$loglik) && length(x$loglik) == length(k_vec)
  no_ll_k <- integer(0)
  tables <- vector("list", length(unique_k))

  for (j in seq_along(unique_k)) {
    this_k <- unique_k[j]
    idx <- which(k_vec == this_k)
    q_mats <- lapply(idx, function(i) radmix_as_q_matrix(x$Q[[i]]))
    ll <- if (has_ll_vec) {
      as.numeric(x$loglik[idx])
    } else {
      rep(NA_real_, length(idx))
    }
    res <- radmix_conv_check(q_mats, ll, conv_tol)
    if (!res$has_ll) {
      no_ll_k <- c(no_ll_k, this_k)
    }
    ll_diff <- if (res$has_ll) {
      ll - res$best_ll
    } else {
      rep(NA_real_, length(idx))
    }
    tbl <- tibble::tibble(
      k = rep(this_k, length(idx)),
      run = seq_along(idx),
      loglik = ll,
      loglik_diff = ll_diff,
      max_abs_dQ = res$max_abs,
      mean_sum_abs_dQ = res$mean_sum,
      rmse_dQ = res$rmse,
      agrees = res$agrees
    )
    # sort by decreasing log-likelihood (first run wins on ties, non-finite
    # values last), or preserve run order if log-likelihoods are unavailable
    if (res$has_ll) {
      ord <- order(ll, decreasing = TRUE, na.last = TRUE)
      tbl <- tbl[ord, , drop = FALSE]
    }
    tables[[j]] <- tbl
  }

  if (length(no_ll_k) > 0L) {
    warning(
      "'x' has no finite log-likelihood for k = ",
      paste(no_ll_k, collapse = ", "),
      "; comparing runs against run 1",
      call. = FALSE
    )
  }

  dplyr::bind_rows(tables)
}

# Validate conv_tol: positive finite numeric scalar
radmix_check_conv_tol <- function(conv_tol) {
  tol_ok <- is.numeric(conv_tol) && length(conv_tol) == 1L &&
    is.finite(conv_tol) && conv_tol > 0
  if (!tol_ok) {
    stop("'conv_tol' should be a positive number", call. = FALSE)
  }
  invisible(TRUE)
}

# Coerce a Q matrix (q_matrix, matrix or data.frame) to a plain double matrix
radmix_as_q_matrix <- function(q) {
  q <- as.matrix(q)
  storage.mode(q) <- "double"
  unname(q)
}

# Compare a list of N x K Q matrices for one value of K against the best run
# (highest finite log-likelihood, first on ties; run 1 if no finite
# log-likelihood is available). Returns a list with best index, best_ll,
# has_ll, distance vectors, agrees logical vector and n_agree count.
radmix_conv_check <- function(q_mats, loglik, conv_tol) {
  n_runs <- length(q_mats)
  has_ll <- !is.null(loglik) && length(loglik) == n_runs &&
    any(is.finite(loglik))
  if (has_ll) {
    ll_cmp <- replace(loglik, !is.finite(loglik), -Inf)
    best <- which.max(ll_cmp)
    best_ll <- loglik[best]
  } else {
    best <- 1L
    best_ll <- NA_real_
  }
  q_ref <- q_mats[[best]]
  max_abs <- numeric(n_runs)
  mean_sum <- numeric(n_runs)
  rmse <- numeric(n_runs)
  for (r in seq_len(n_runs)) {
    d <- radmix_q_distance_cpp(q_mats[[r]], q_ref)
    max_abs[r] <- d$max_abs
    mean_sum[r] <- d$mean_sum
    rmse[r] <- d$rmse
  }
  agrees <- max_abs < conv_tol
  # the reference run always agrees with itself
  agrees[best] <- TRUE
  list(
    best = best,
    best_ll = best_ll,
    has_ll = has_ll,
    max_abs = max_abs,
    mean_sum = mean_sum,
    rmse = rmse,
    agrees = agrees,
    n_agree = sum(agrees)
  )
}
