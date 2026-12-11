#' Evaluate admixture model fit with correlation of residuals (evalAdmix)
#'
#' Computes the corrected pairwise correlation of residuals between individuals
#' under an admixture model (Garcia-Erill and Albrechtsen 2020; van Waaij et
#' al. 2023), to diagnose model misfit such as an under-specified number of
#' ancestral populations `k` or cryptic population structure. Under a
#' well-specified model, residual correlations are centred around 0; pairs of
#' individuals sharing unmodelled ancestry or relatedness show positive
#' residual correlations.
#'
#' @details For each locus, genotypes are projected onto the column space of
#'   the ancestry matrix \eqn{Q} to obtain residuals
#'   \eqn{r_j = x_j - P_Q x_j}, where
#'   \eqn{P_Q = Q (Q^\top Q)^{-1} Q^\top} (missing genotypes are mean-imputed
#'   only inside the projection). The empirical Pearson correlation \eqn{b}
#'   of the residuals between each pair of individuals (computed over jointly
#'   observed loci, centred by each individual's mean residual) is then
#'   corrected by subtracting the correlation \eqn{c} implied by the
#'   projection under the model, derived from
#'   \eqn{C = (I - P_Q) D (I - P_Q)} (van Waaij et al. 2023).
#'
#'   ## Data types
#'
#'   - **Diploid genotypes**: uses the genotypes \eqn{g_{ij} \in \{0, 1, 2\}}
#'     and \eqn{Q} alone, with unbiased variance diagonal
#'     \eqn{D_i = \mathrm{mean}_{\mathrm{obs}} \, g_{ij}(2 - g_{ij})}.
#'   - **Pseudohaploid and mixed diploid/pseudohaploid genotypes**:
#'     pseudohaploid individuals (stored as 0/2 homozygotes) are kept on the
#'     diploid dosage scale \eqn{X_{ij} = 2 g_{ij} \in \{0, 2\}} so that
#'     diploids and pseudohaploids share the same expectation
#'     \eqn{E[X_{ij}] = 2 h_{ij}}, where \eqn{h_{ij} = (Q P^\top)_{ij}}.
#'     Because \eqn{g(1 - g) = 0} for haploid calls, the variance diagonal for
#'     pseudohaploid individuals uses the fitted allele frequencies `P`:
#'     \eqn{D_i = \mathrm{mean}_{\mathrm{obs}} \, (X_{ij} - 2 h_{ij})^2}.
#'   - **Genotype likelihoods** (via a method of [gt_radmix_data()]): uses the
#'     posterior expected genotypes
#'     \eqn{e_{ij} = E[g_{ij} \mid D_{ij}, h_{ij}]} given the fitted model
#'     prior \eqn{h_{ij} = \mathrm{clamp}((Q P^\top)_{ij}, 10^{-5}, 1 -
#'     10^{-5})},
#'     with unobserved entries set to \eqn{2 h_{ij}} (projected out without
#'     imputation) and
#'     \eqn{D_i = \mathrm{mean}_{\mathrm{obs}} \, (e_{ij} - 2 h_{ij})^2}.
#'
#'   When `admix` comes from [tidypopgen::gt_admixture()] (`algorithm ==
#'   "ADMIXTURE"`), its `P` matrix stores reference allele frequencies rather
#'   than alternate allele frequencies, so `1 - P` is used automatically when
#'   `P` is required.
#'
#'   Pairs with zero empirical denominator (for instance, two individuals
#'   sharing no observed loci) receive `NA` in `corres`, as does the diagonal.
#'   The C++ engine is adapted from
#'   [admixer](https://github.com/aalbrechtsen/admixer) (see
#'   `system.file("COPYRIGHTS", package = "tidygenclust")`), and produces
#'   bit-identical results for any `n_cores` and with or without streaming.
#'
#'   When using `gt_evaladmix()`, please cite Garcia-Erill and Albrechtsen
#'   (2020), who proposed the correlation of residuals, and van Waaij et al.
#'   (2023), who derived the corrected estimator computed here.
#'
#' @references Garcia-Erill G, Albrechtsen A (2020) Evaluation of model fit
#'   of inferred admixture proportions. Molecular Ecology Resources, 20(4),
#'   936-949. doi: https://doi.org/10.1111/1755-0998.13171
#'
#'   van Waaij J, Li S, Garcia-Erill G, Albrechtsen A, Wiuf C (2023)
#'   Evaluation of population structure inferred by principal component
#'   analysis or the admixture model. Genetics, 225(2), iyad157. doi:
#'   https://doi.org/10.1093/genetics/iyad157
#'
#' @param x a [`tidypopgen::gen_tibble`] (possibly grouped), or an object
#'   implementing [gt_radmix_data()] (such as genotype likelihoods)
#' @param admix a `gt_admix` object (e.g. from [gt_radmix()],
#'   [tidypopgen::gt_admixture()], [gt_fastmixture()], or [gt_adamixture()])
#' @param k integer; the number of ancestral populations to evaluate. Can be
#'   omitted if `admix` contains only a single value of `k`
#' @param run integer; the replicate run index within `k` to evaluate. If
#'   `NULL` (the default), uses the sole run when there is only one, or picks
#'   the run with the highest log-likelihood when `admix$loglik` is present
#' @param use_imputed boolean; if `TRUE`, imputed genotypes are used as if
#'   they were observed; otherwise they are treated as missing (the default).
#'   Not available for genotype likelihoods
#' @param n_cores integer; the number of OpenMP threads (defaults to 1).
#'   Results are bit-identical across `n_cores`
#' @param force boolean; `gt_evaladmix()` stops by default when `x` has more
#'   than 20,000 individuals because storing the \eqn{N \times N} correlation
#'   matrices requires \eqn{\approx 24 N^2} bytes of memory. Set `force = TRUE`
#'   to override this safeguard
#' @returns an object of class `gt_evaladmix`, a list with elements:
#' - `corres`: symmetric `N x N` numeric matrix of corrected residual
#'   correlations, with `rownames` and `colnames` set to `x$id` and `NA` on
#'   the diagonal
#' - `k`: integer number of ancestral populations
#' - `run`: integer run index within `k`
#' - `Q`: the [`tidypopgen::q_matrix()`] used
#' - `id`: the `id` column of `x`
#' - `group`: the grouping variable of `x` (present only if `x` is grouped)
#' - `n_loci`: integer number of loci
#' - `data_kind`: `"genotypes"` or `"gl_source"`
#' @seealso [autoplot.gt_evaladmix()], [summary.gt_evaladmix()],
#'   [tidy.gt_evaladmix()], [gt_radmix()]
#' @export
#' @examples
#' # the anolis lizards of Prates et al. (2018), from tidypopgen, grouped by
#' # genetic cluster: Eastern Amazonia (Eam), Western Amazonia (Wam) and
#' # Atlantic Forest (AF)
#' vcf_path <- system.file("extdata", "anolis",
#'   "punctatus_t70_s10_n46_filtered.recode.vcf.gz",
#'   package = "tidypopgen"
#' )
#' anole_gt <- tidypopgen::gen_tibble(vcf_path,
#'   backingfile = tempfile("anolis_"),
#'   quiet = TRUE
#' )
#' meta_path <- system.file("extdata", "anolis", "punctatus_n46_meta.csv",
#'   package = "tidypopgen"
#' )
#' anole_gt <- dplyr::left_join(anole_gt, utils::read.csv(meta_path),
#'   by = "id"
#' )
#' anole_gt <- dplyr::group_by(anole_gt, pop)
#' anole_adm <- gt_radmix(anole_gt, k = 2:3, seed = 1)
#' # at K = 2, Eam and AF share one cluster: the residuals are positively
#' # correlated within each of these groups, and negatively between them
#' ev_k2 <- gt_evaladmix(anole_gt, anole_adm, k = 2)
#' ev_k2
#' summary(ev_k2)
#' # at K = 3, the residual correlations are close to 0 in all three groups
#' ev_k3 <- gt_evaladmix(anole_gt, anole_adm, k = 3)
#' ev_k3
#' summary(ev_k3)
#' autoplot(ev_k3, with_barplot = TRUE)
gt_evaladmix <- function(x, admix, k = NULL, run = NULL,
                         use_imputed = FALSE, n_cores = 1, force = FALSE) {
  # Validate arguments before doing any data preparation or C++ work
  if (!inherits(admix, "gt_admix")) {
    stop("'admix' should be a 'gt_admix' object", call. = FALSE)
  }
  if (is.null(admix$Q) || length(admix$Q) == 0L || is.null(admix$k)) {
    stop("'admix' does not contain any Q matrices", call. = FALSE)
  }
  check_flag(use_imputed, "use_imputed")
  check_flag(force, "force")
  check_count(n_cores, "n_cores")
  if (!is.null(k)) {
    check_count(k, "k", scalar = TRUE)
    k <- as.integer(k)
  }
  if (!is.null(run)) {
    check_count(run, "run", scalar = TRUE)
    run <- as.integer(run)
  }

  # Select the requested (k, run) entry from admix
  sel <- evaladmix_select_run(admix, k = k, run = run)
  k <- sel$k
  run <- sel$run
  idx <- sel$idx

  # Prepare the data through gt_radmix_data(), matching gt_radmix()
  data <- if (use_imputed) {
    gt_radmix_data(x, use_imputed = TRUE)
  } else {
    gt_radmix_data(x)
  }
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
  is_gl <- identical(data$kind, "gl_source")
  if (is_gl && use_imputed) {
    stop("'use_imputed' is not available for genotype likelihoods",
      call. = FALSE
    )
  }
  # Check grouping early so a multi-grouped tibble fails before computation
  group <- gt_single_group(x)

  # Guard against allocating huge N x N matrices accidentally
  evaladmix_check_memory(data$n_indiv, force = force)

  # Validate Q and individual alignment with x
  q_obj <- admix$Q[[idx]]
  q_mat <- as.matrix(q_obj)
  storage.mode(q_mat) <- "double"
  if (nrow(q_mat) != data$n_indiv) {
    stop(
      "the selected Q matrix has ", nrow(q_mat),
      " individuals, but 'x' has ", data$n_indiv,
      call. = FALSE
    )
  }
  if (ncol(q_mat) != k) {
    stop(
      "the selected Q matrix has ", ncol(q_mat), " columns, expected k = ", k,
      call. = FALSE
    )
  }
  id_mismatch <- !is.null(admix$id) && !is.null(x$id) &&
    !identical(as.character(admix$id), as.character(x$id))
  if (id_mismatch) {
    stop(
      "the individual IDs in 'admix' do not match those in 'x' ",
      "(were individuals filtered or reordered?)",
      call. = FALSE
    )
  }
  if (any(!is.finite(q_mat))) {
    stop("the selected Q matrix contains non-finite values", call. = FALSE)
  }
  if (!inherits(q_obj, "q_matrix")) {
    q_obj <- tidypopgen::q_matrix(q_mat)
  }

  # Extract and align P when required (genotype likelihoods or pseudohaploids)
  has_hap <- !is_gl && any(data$n_trials != 2)
  needs_p <- is_gl || has_hap
  p_mat <- NULL
  if (needs_p) {
    if (is.null(admix$P) || length(admix$P) < idx || is.null(admix$P[[idx]])) {
      stop(
        "allele frequency matrix 'P' in 'admix' is required for ",
        if (is_gl) "genotype likelihoods" else "pseudohaploid data",
        ", but is missing",
        call. = FALSE
      )
    }
    p_mat <- as.matrix(admix$P[[idx]])
    storage.mode(p_mat) <- "double"
    if (!is.null(rownames(p_mat))) {
      p_rows <- match(loci$name, rownames(p_mat))
      if (anyNA(p_rows)) {
        stop(
          "the row names of 'P' in 'admix' do not include all the loci of 'x'",
          call. = FALSE
        )
      }
      p_mat <- p_mat[p_rows, , drop = FALSE]
    }
    if (nrow(p_mat) != data$n_loci || ncol(p_mat) != k) {
      stop(
        "the selected P matrix has dimensions ", nrow(p_mat), " x ",
        ncol(p_mat), ", expected ", data$n_loci, " x ", k,
        call. = FALSE
      )
    }
    if (any(!is.finite(p_mat))) {
      stop("the selected P matrix contains non-finite values", call. = FALSE)
    }
    # ADMIXTURE stores the frequency of the reference allele, whereas
    # genotypes in tidygenclust count the alternate allele
    if (identical(admix$algorithm, "ADMIXTURE")) {
      p_mat <- 1 - p_mat
    }
  }

  # Configure streaming mode (respecting tidygenclust.radmix_stream option)
  data <- radmix_stream_mode(data)

  # Keep BLAS single-threaded so it does not compete with OpenMP or vary
  # floating-point reduction order across n_cores (as in radmix_svd_start())
  blas_threads <- RhpcBLASctl::blas_get_num_procs()
  if (isTRUE(blas_threads > 1)) {
    RhpcBLASctl::blas_set_num_threads(1)
    on.exit(RhpcBLASctl::blas_set_num_threads(blas_threads), add = TRUE)
  }

  corres <- radmix_evaladmix_cpp(data, q_mat, p_mat, as.integer(n_cores))
  if (!is.null(x$id)) {
    ids <- as.character(x$id)
    rownames(corres) <- ids
    colnames(corres) <- ids
  }

  res <- list(
    corres = corres,
    k = k,
    run = run,
    Q = q_obj,
    id = x$id,
    n_loci = as.integer(data$n_loci),
    data_kind = if (is_gl) "gl_source" else "genotypes"
  )
  if (!is.null(group)) {
    res$group <- group
  }
  class(res) <- c("gt_evaladmix", "list")
  res
}

# Select the (k, run) index in a gt_admix object
evaladmix_select_run <- function(admix, k = NULL, run = NULL) {
  ks <- as.integer(admix$k)
  if (is.null(k)) {
    unique_k <- unique(ks)
    if (length(unique_k) == 1L) {
      k <- unique_k
    } else {
      stop(
        "'admix' contains multiple values of k (",
        paste(sort(unique_k), collapse = ", "), "); specify 'k'",
        call. = FALSE
      )
    }
  }
  k_idx <- which(ks == k)
  if (length(k_idx) == 0L) {
    stop(
      "k = ", k, " not found in 'admix' (available: ",
      paste(sort(unique(ks)), collapse = ", "), ")",
      call. = FALSE
    )
  }
  if (is.null(run)) {
    has_ll <- !is.null(admix$loglik) &&
      length(admix$loglik) == length(ks) &&
      any(is.finite(admix$loglik[k_idx]))
    if (length(k_idx) == 1L) {
      run <- 1L
      idx <- k_idx[1L]
    } else if (has_ll) {
      best <- which.max(admix$loglik[k_idx])
      run <- as.integer(best)
      idx <- k_idx[best]
      message(
        "Using run ", run, " for k = ", k, " (highest log-likelihood)."
      )
    } else {
      stop(
        "'admix' has ", length(k_idx), " runs for k = ", k,
        " and no log-likelihoods to select one; specify 'run'",
        call. = FALSE
      )
    }
  } else {
    if (run > length(k_idx)) {
      stop(
        "'run' (", run, ") exceeds the number of runs for k = ", k,
        " (", length(k_idx), ")",
        call. = FALSE
      )
    }
    idx <- k_idx[run]
  }
  list(k = k, run = run, idx = idx)
}

# Memory guard for N x N correlation matrices (peak ~24 N^2 bytes in C++)
evaladmix_check_memory <- function(n_indiv, force = FALSE, limit = 20000L) {
  if (n_indiv > limit && !force) {
    mem_gb <- round(24 * as.numeric(n_indiv)^2 / 1e9, 1)
    stop(
      "gt_evaladmix() on ", n_indiv, " individuals needs ~", mem_gb,
      " GB of memory for the N x N correlation matrices; set ",
      "'force = TRUE' to run anyway, or subset individuals first",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Print a `gt_evaladmix` object
#'
#' Prints a concise summary of a [`gt_evaladmix`] object, including its
#' dimensions, number of ancestral populations `k`, and the mean and maximum
#' absolute off-diagonal residual correlation.
#'
#' @param x a [`gt_evaladmix`] object
#' @param ... not used (must be empty)
#' @returns `x`, invisibly
#' @export
print.gt_evaladmix <- function(x, ...) {
  rlang::check_dots_empty()
  n <- nrow(x$corres)
  cat(
    "evalAdmix residual correlations (K = ", x$k, ", run = ", x$run, ")\n",
    sep = ""
  )
  cat(
    "  ", n, " individuals, ", x$n_loci, " loci (", x$data_kind, ")\n",
    sep = ""
  )
  if (!is.null(x$group)) {
    cat("  ", length(unique(x$group)), " groups\n", sep = "")
  }
  off <- x$corres[upper.tri(x$corres)]
  n_na <- sum(is.na(off))
  if (any(!is.na(off))) {
    abs_off <- abs(off[!is.na(off)])
    cat(
      "  off-diagonal |cor|: mean = ", sprintf("%.4f", mean(abs_off)),
      ", max = ", sprintf("%.4f", max(abs_off)),
      if (n_na > 0L) paste0(" (", n_na, " NA pairs)") else "",
      "\n",
      sep = ""
    )
  } else {
    cat("  no finite off-diagonal residual correlations\n")
  }
  invisible(x)
}

#' Summarise a `gt_evaladmix` object
#'
#' Summarises pairwise residual correlations from [gt_evaladmix()]. For a
#' grouped object, returns per-group within-group mean and standard deviation
#' along with the largest absolute mean between-group correlation and the
#' corresponding partner group. For an ungrouped object, returns overall
#' summary statistics across all off-diagonal pairs.
#'
#' @param object a [`gt_evaladmix`] object
#' @param ... not used (must be empty)
#' @returns a [tibble::tibble]:
#' - if grouped: columns `group`, `n`, `mean_within`, `sd_within`,
#'   `max_abs_between`, and `worst_between_group`
#' - if ungrouped: a single-row tibble with columns `n`, `mean_corres`,
#'   `sd_corres`, `max_abs_corres`, and `q95_abs_corres`
#' @export
#' @examples
#' # the anolis lizards of Prates et al. (2018), from tidypopgen, grouped by
#' # genetic cluster: Eastern Amazonia (Eam), Western Amazonia (Wam) and
#' # Atlantic Forest (AF)
#' vcf_path <- system.file("extdata", "anolis",
#'   "punctatus_t70_s10_n46_filtered.recode.vcf.gz",
#'   package = "tidypopgen"
#' )
#' anole_gt <- tidypopgen::gen_tibble(vcf_path,
#'   backingfile = tempfile("anolis_"),
#'   quiet = TRUE
#' )
#' meta_path <- system.file("extdata", "anolis", "punctatus_n46_meta.csv",
#'   package = "tidypopgen"
#' )
#' anole_gt <- dplyr::left_join(anole_gt, utils::read.csv(meta_path),
#'   by = "id"
#' )
#' anole_gt <- dplyr::group_by(anole_gt, pop)
#' anole_adm <- gt_radmix(anole_gt, k = 2:3, seed = 1)
#' # mean residual correlations within groups, too high for Eam and AF at
#' # K = 2, and close to 0 for all three groups at K = 3
#' summary(gt_evaladmix(anole_gt, anole_adm, k = 2))
#' summary(gt_evaladmix(anole_gt, anole_adm, k = 3))
summary.gt_evaladmix <- function(object, ...) {
  rlang::check_dots_empty()
  corres <- object$corres
  if (is.null(object$group)) {
    off <- corres[upper.tri(corres)]
    off_ok <- off[!is.na(off)]
    if (length(off_ok) == 0L) {
      return(tibble::tibble(
        n = nrow(corres),
        mean_corres = NA_real_,
        sd_corres = NA_real_,
        max_abs_corres = NA_real_,
        q95_abs_corres = NA_real_
      ))
    }
    return(tibble::tibble(
      n = nrow(corres),
      mean_corres = mean(off_ok),
      sd_corres = if (length(off_ok) >= 2L) stats::sd(off_ok) else NA_real_,
      max_abs_corres = max(abs(off_ok)),
      q95_abs_corres = stats::quantile(abs(off_ok), 0.95, names = FALSE)
    ))
  }

  # Preserve factor level order if grouped by a factor, else order of appearance
  grp_vec <- object$group
  grp_chr <- as.character(grp_vec)
  grp_levels <- if (is.factor(grp_vec)) {
    levels(droplevels(grp_vec))
  } else {
    unique(grp_chr)
  }
  n_grp <- length(grp_levels)
  idx_list <- lapply(grp_levels, function(g) which(grp_chr == g))

  # Compute the symmetric matrix of group-pair means once
  pair_means <- matrix(NA_real_, nrow = n_grp, ncol = n_grp)
  mean_within <- rep(NA_real_, n_grp)
  sd_within <- rep(NA_real_, n_grp)
  n_per_grp <- integer(n_grp)

  for (a in seq_len(n_grp)) {
    ia <- idx_list[[a]]
    n_per_grp[a] <- length(ia)
    if (length(ia) >= 2L) {
      sub <- corres[ia, ia, drop = FALSE]
      vals <- sub[upper.tri(sub)]
      vals_ok <- vals[!is.na(vals)]
      if (length(vals_ok) > 0L) {
        mean_within[a] <- mean(vals_ok)
        pair_means[a, a] <- mean_within[a]
      }
      if (length(vals_ok) >= 2L) {
        sd_within[a] <- stats::sd(vals_ok)
      }
    }
    if (a < n_grp) {
      for (b in seq.int(a + 1L, n_grp)) {
        ib <- idx_list[[b]]
        vals <- as.vector(corres[ia, ib, drop = FALSE])
        vals_ok <- vals[!is.na(vals)]
        if (length(vals_ok) > 0L) {
          m <- mean(vals_ok)
          pair_means[a, b] <- m
          pair_means[b, a] <- m
        }
      }
    }
  }

  max_abs_between <- rep(NA_real_, n_grp)
  worst_between <- rep(NA_character_, n_grp)
  if (n_grp >= 2L) {
    for (a in seq_len(n_grp)) {
      others <- setdiff(seq_len(n_grp), a)
      between_abs <- abs(pair_means[a, others])
      if (any(!is.na(between_abs))) {
        best <- which.max(between_abs)
        max_abs_between[a] <- between_abs[best]
        worst_between[a] <- grp_levels[others[best]]
      }
    }
  }

  tibble::tibble(
    group = grp_levels,
    n = n_per_grp,
    mean_within = mean_within,
    sd_within = sd_within,
    max_abs_between = max_abs_between,
    worst_between_group = worst_between
  )
}

#' Tidy a `gt_evaladmix` object
#'
#' Extracts pairwise residual correlations from a [`gt_evaladmix`] object as a
#' tidy tibble, either aggregated by group pairs (`type = "groups"`) or for
#' all upper-triangle individual pairs (`type = "individuals"`).
#'
#' @param x a [`gt_evaladmix`] object
#' @param type `"groups"` (the default; requires `x` to be grouped) or
#'   `"individuals"`
#' @param ... not used (must be empty)
#' @returns a [tibble::tibble]:
#' - for `type = "groups"`: columns `group1`, `group2`, `mean_corres`, and
#'   `n_pairs` (all unordered group pairs, including within-group pairs where
#'   `group1 == group2`)
#' - for `type = "individuals"`: upper-triangle pairs with columns `id1`,
#'   `id2`, `group1`, `group2`, and `corres` (`group1` and `group2` are `NA`
#'   when `x` is ungrouped)
#' @rdname tidy_gt_evaladmix
#' @export
#' @examples
#' # the anolis lizards of Prates et al. (2018), from tidypopgen, grouped by
#' # genetic cluster: Eastern Amazonia (Eam), Western Amazonia (Wam) and
#' # Atlantic Forest (AF)
#' vcf_path <- system.file("extdata", "anolis",
#'   "punctatus_t70_s10_n46_filtered.recode.vcf.gz",
#'   package = "tidypopgen"
#' )
#' anole_gt <- tidypopgen::gen_tibble(vcf_path,
#'   backingfile = tempfile("anolis_"),
#'   quiet = TRUE
#' )
#' meta_path <- system.file("extdata", "anolis", "punctatus_n46_meta.csv",
#'   package = "tidypopgen"
#' )
#' anole_gt <- dplyr::left_join(anole_gt, utils::read.csv(meta_path),
#'   by = "id"
#' )
#' anole_gt <- dplyr::group_by(anole_gt, pop)
#' anole_adm <- gt_radmix(anole_gt, k = 2:3, seed = 1)
#' ev_k2 <- gt_evaladmix(anole_gt, anole_adm, k = 2)
#' # mean residual correlations within and between groups
#' tidy(ev_k2)
#' # residual correlations of all the pairs of individuals
#' tidy(ev_k2, type = "individuals")
tidy.gt_evaladmix <- function(x, type = c("groups", "individuals"), ...) {
  rlang::check_dots_empty()
  type <- match.arg(type)
  corres <- x$corres

  if (type == "groups") {
    if (is.null(x$group)) {
      stop(
        "'type = \"groups\"' requires a grouped 'gt_evaladmix' object ",
        "(use 'type = \"individuals\"' instead)",
        call. = FALSE
      )
    }
    grp_vec <- x$group
    grp_chr <- as.character(grp_vec)
    grp_levels <- if (is.factor(grp_vec)) {
      levels(droplevels(grp_vec))
    } else {
      unique(grp_chr)
    }
    n_grp <- length(grp_levels)
    idx_list <- lapply(grp_levels, function(g) which(grp_chr == g))
    n_out <- n_grp * (n_grp + 1L) / 2L
    g1 <- character(n_out)
    g2 <- character(n_out)
    means <- rep(NA_real_, n_out)
    counts <- integer(n_out)
    pos <- 1L
    for (a in seq_len(n_grp)) {
      ia <- idx_list[[a]]
      for (b in seq.int(a, n_grp)) {
        g1[pos] <- grp_levels[a]
        g2[pos] <- grp_levels[b]
        if (a == b) {
          sub <- corres[ia, ia, drop = FALSE]
          vals <- sub[upper.tri(sub)]
        } else {
          vals <- as.vector(corres[ia, idx_list[[b]], drop = FALSE])
        }
        vals_ok <- vals[!is.na(vals)]
        counts[pos] <- length(vals_ok)
        if (length(vals_ok) > 0L) {
          means[pos] <- mean(vals_ok)
        }
        pos <- pos + 1L
      }
    }
    return(tibble::tibble(
      group1 = g1,
      group2 = g2,
      mean_corres = means,
      n_pairs = counts
    ))
  }

  # Upper-triangle individual pairs
  ut <- which(upper.tri(corres), arr.ind = TRUE)
  ids <- if (!is.null(x$id)) x$id else seq_len(nrow(corres))
  if (!is.null(x$group)) {
    grp1 <- x$group[ut[, 1L]]
    grp2 <- x$group[ut[, 2L]]
  } else {
    grp1 <- rep(NA_character_, nrow(ut))
    grp2 <- rep(NA_character_, nrow(ut))
  }
  tibble::tibble(
    id1 = ids[ut[, 1L]],
    id2 = ids[ut[, 2L]],
    group1 = grp1,
    group2 = grp2,
    corres = corres[ut]
  )
}
