#' Plot a `gt_evaladmix` correlation of residuals matrix
#'
#' Draws a heatmap of the pairwise correlation of residuals from
#' [gt_evaladmix()], following the visual design of `evalAdmix::plotCorRes()`
#' (Garcia-Erill and Albrechtsen 2020) in native `ggplot2`. When the object is
#' grouped, the upper-right triangle displays individual pairwise residual
#' correlations and the lower-left triangle displays mean residual correlations
#' within and between groups; when ungrouped, the full symmetric matrix is
#' shown. Optionally stacks a matching-order admixture barplot directly above
#' the heatmap (`with_barplot = TRUE`).
#'
#' @details Positive residual correlations (red) indicate pairs of individuals
#'   or populations sharing unmodelled ancestry or cryptic relatedness; values
#'   near zero (white) indicate a well-specified model; negative correlations
#'   (blue) indicate individuals that are more distinct than expected under the
#'   fitted model. Values beyond `[-max_z, max_z]` are clamped to the colour
#'   scale limits.
#'
#' @references Garcia-Erill G, Albrechtsen A (2020) Evaluation of model fit
#'   of inferred admixture proportions. Molecular Ecology Resources, 20(4),
#'   936-949. doi: https://doi.org/10.1111/1755-0998.13171
#'
#' @param object a [`gt_evaladmix`] object
#' @param max_z positive numeric scalar giving the symmetric colour scale
#'   limit `[-max_z, max_z]`. If `NULL` (the default), chosen automatically
#'   from the 99th percentile of absolute off-diagonal correlations (rounded
#'   up to the nearest 0.05, clamped to `[0.1, 1]`)
#' @param arrange_by_group boolean; if `TRUE` (the default) and `object` is
#'   grouped, individuals are grouped into contiguous blocks by `object$group`
#' @param arrange_by_indiv boolean; if `TRUE` (the default), individuals are
#'   ordered (within each group when `arrange_by_group = TRUE`) by their
#'   dominant ancestral cluster and decreasing ancestry proportion in that
#'   cluster
#' @param with_barplot boolean; if `TRUE`, stacks a matching-order admixture
#'   bar plot above the correlation heatmap using `patchwork` (defaults to
#'   `FALSE`)
#' @param ... not used (must be empty)
#' @returns a `ggplot` object (or a `patchwork` object when
#'   `with_barplot = TRUE`)
#' @rdname autoplot_gt_evaladmix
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
#' # at K = 2, Eam and AF share one cluster, and their residuals are
#' # correlated
#' autoplot(gt_evaladmix(anole_gt, anole_adm, k = 2), with_barplot = TRUE)
#' # at K = 3, the residual correlations are close to 0
#' autoplot(gt_evaladmix(anole_gt, anole_adm, k = 3))
autoplot.gt_evaladmix <- function(
  object,
  max_z = NULL,
  arrange_by_group = TRUE,
  arrange_by_indiv = TRUE,
  with_barplot = FALSE,
  ...
) {
  rlang::check_dots_empty()
  check_flag(arrange_by_group, "arrange_by_group")
  check_flag(arrange_by_indiv, "arrange_by_indiv")
  check_flag(with_barplot, "with_barplot")
  if (!is.null(max_z)) {
    max_z_ok <- is.numeric(max_z) && length(max_z) == 1L &&
      is.finite(max_z) && max_z > 0
    if (!max_z_ok) {
      stop("'max_z' should be NULL or a single positive number", call. = FALSE)
    }
  }

  corres <- object$corres
  n <- nrow(corres)
  has_group <- !is.null(object$group)
  q_mat <- as.matrix(object$Q)

  # Determine display order of individuals
  if (arrange_by_indiv) {
    dom_k <- max.col(q_mat, ties.method = "first")
    dom_val <- q_mat[cbind(seq_len(n), dom_k)]
  }
  if (has_group && arrange_by_group) {
    grp_vec <- object$group
    if (is.factor(grp_vec)) {
      grp_rank <- as.integer(grp_vec)
    } else {
      grp_chr <- as.character(grp_vec)
      grp_rank <- match(grp_chr, unique(grp_chr))
    }
    ord <- if (arrange_by_indiv) {
      order(grp_rank, dom_k, -dom_val)
    } else {
      order(grp_rank, seq_len(n))
    }
  } else if (arrange_by_indiv) {
    ord <- order(dom_k, -dom_val)
  } else {
    ord <- seq_len(n)
  }

  mat <- corres[ord, ord, drop = FALSE]
  disp <- mat

  # When grouped, replace the lower-left triangle (row > col) with pairwise
  # group mean residual correlations, matching evalAdmix::plotCorRes()
  grp_ord <- if (has_group) as.character(object$group[ord]) else NULL
  if (has_group) {
    grp_levels <- unique(grp_ord)
    n_grp <- length(grp_levels)
    grp_id <- match(grp_ord, grp_levels)
    grp_means <- matrix(NA_real_, nrow = n_grp, ncol = n_grp)
    for (a in seq_len(n_grp)) {
      ia <- which(grp_id == a)
      for (b in seq.int(a, n_grp)) {
        if (a == b) {
          sub <- mat[ia, ia, drop = FALSE]
          vals <- sub[upper.tri(sub)]
        } else {
          ib <- which(grp_id == b)
          vals <- as.vector(mat[ia, ib, drop = FALSE])
        }
        vals_ok <- vals[!is.na(vals)]
        if (length(vals_ok) > 0L) {
          m <- mean(vals_ok)
          grp_means[a, b] <- m
          grp_means[b, a] <- m
        }
      }
    }
    # Fill lower triangle (row > col) with the group-pair means
    low_idx <- which(lower.tri(disp), arr.ind = TRUE)
    disp[low_idx] <- grp_means[cbind(
      grp_id[low_idx[, 1L]],
      grp_id[low_idx[, 2L]]
    )]
  }

  # Choose a symmetric colour scale ceiling when not supplied
  if (is.null(max_z)) {
    off <- mat[upper.tri(mat)]
    off_ok <- abs(off[is.finite(off)])
    if (length(off_ok) == 0L) {
      max_z <- 0.1
    } else {
      q99 <- stats::quantile(off_ok, 0.99, names = FALSE)
      max_z <- min(1, max(0.1, ceiling(q99 * 20) / 20))
    }
  }

  # Clamp display values to [-max_z, max_z], preserving NA on the diagonal
  disp_clamped <- pmin(pmax(disp, -max_z), max_z)

  # Build long grid for geom_raster(); column-major order gives y = row, x = col
  df <- tibble::tibble(
    x = rep(seq_len(n), each = n),
    y = rep(seq_len(n), times = n),
    val = as.vector(disp_clamped)
  )

  heat_plt <- ggplot2::ggplot(
    df,
    ggplot2::aes(x = .data$x, y = .data$y, fill = .data$val)
  ) +
    ggplot2::geom_raster() +
    ggplot2::scale_fill_gradient2(
      low = "#2166ac",
      mid = "white",
      high = "#b2182b",
      midpoint = 0,
      limits = c(-max_z, max_z),
      na.value = "grey90",
      name = "Residual\ncorrelation"
    ) +
    ggplot2::coord_fixed() +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank()
    )

  # Add group dividers and centred group labels when grouped
  divs <- numeric(0)
  if (has_group) {
    runs <- rle(grp_ord)
    ends <- cumsum(runs$lengths)
    starts <- c(1L, ends[-length(ends)] + 1L)
    mids <- (starts + ends) / 2
    labels <- runs$values
    if (length(ends) > 1L) {
      divs <- ends[-length(ends)] + 0.5
      heat_plt <- heat_plt +
        ggplot2::geom_vline(
          xintercept = divs,
          colour = "grey30",
          linewidth = 0.3
        ) +
        ggplot2::geom_hline(
          yintercept = divs,
          colour = "grey30",
          linewidth = 0.3
        )
    }
    heat_plt <- heat_plt +
      ggplot2::scale_x_continuous(
        breaks = mids,
        labels = labels,
        expand = c(0, 0)
      ) +
      ggplot2::scale_y_reverse(
        breaks = mids,
        labels = labels,
        expand = c(0, 0)
      ) +
      ggplot2::labs(x = "Group", y = "Group") +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1)
      )
  } else {
    heat_plt <- heat_plt +
      ggplot2::scale_x_continuous(expand = c(0, 0)) +
      ggplot2::scale_y_reverse(expand = c(0, 0)) +
      ggplot2::labs(x = "Individual", y = "Individual")
  }

  if (!with_barplot) {
    return(heat_plt)
  }

  # Build a matching-order admixture stacked barplot above the heatmap
  k <- ncol(q_mat)
  q_ord <- q_mat[ord, , drop = FALSE]
  bar_df <- tibble::tibble(
    indiv = rep(seq_len(n), times = k),
    cluster = factor(rep(seq_len(k), each = n), levels = seq_len(k)),
    prop = as.vector(q_ord)
  )

  bar_plt <- ggplot2::ggplot(
    bar_df,
    ggplot2::aes(x = .data$indiv, y = .data$prop, fill = .data$cluster)
  ) +
    ggplot2::geom_col(
      width = 1,
      position = ggplot2::position_stack(reverse = TRUE)
    ) +
    tidypopgen::scale_fill_distruct() +
    ggplot2::scale_y_continuous(breaks = c(0, 0.5, 1)) +
    # set the limits in the coordinates, which zoom, rather than in the
    # scales, which would drop a bar whose proportions sum to slightly more
    # than 1 (from rounding)
    ggplot2::coord_cartesian(
      xlim = c(0.5, n + 0.5),
      ylim = c(0, 1),
      expand = FALSE
    ) +
    ggplot2::labs(x = NULL, y = "Ancestry") +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      legend.position = "none"
    )

  if (length(divs) > 0L) {
    bar_plt <- bar_plt +
      ggplot2::geom_vline(
        xintercept = divs,
        colour = "black",
        linewidth = 0.3
      )
  }

  patchwork::wrap_plots(bar_plt, heat_plt, ncol = 1, heights = c(0.25, 1))
}
