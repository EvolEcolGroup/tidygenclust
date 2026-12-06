#' Tidy a `gt_clumppling` object
#'
#' Extract the modes of a [`gt_clumppling`] object, or their ancestry
#' proportions, as tibbles.
#'
#' Modes are labelled by their K and their rank within K (e.g. "K3M2" is the
#' second mode with K = 3). Modes are ranked by decreasing number of
#' replicates, so that mode 1 is the major mode of each K.
#'
#' @param x a [`gt_clumppling`] object
#' @param matrix the information to extract, one of "modes" (the default, all
#'   the modes), "major_modes" (the major mode of each K), "Q_modes" (or
#'   "q_modes", the ancestry proportions of all the modes) and
#'   "Q_major_modes" (or "q_major_modes", those of the major modes)
#' @param ... not used (must be empty)
#' @returns for "modes" and "major_modes", a [tibble::tibble] with the K
#'   (`k`), the rank within K (`m`) and the label (`label`) of each mode. For
#'   "Q_modes" and "Q_major_modes", a list of tibbles named after the modes,
#'   each with one row per individual and cluster: the index of the
#'   individual (`id`), the cluster (`q`, as text) and the ancestry proportion
#'   (`percentage`, between 0 and 1).
#' @examples
#' # the runs of ADMIXTURE for K = 2 to 5 of the Cape Verde example of
#' # clumppling, aligned into modes
#' capeverde <- readRDS(
#'   system.file("extdata", "capeverde_admix.rds", package = "tidygenclust")
#' )
#' clump_res <- gt_clumppling(capeverde, seed = 1)
#'
#' # the modes, with their K, their rank within K and their label
#' tidy(clump_res, matrix = "modes")
#'
#' # the ancestry proportions of the major modes, one tibble per mode
#' q_major <- tidy(clump_res, matrix = "Q_major_modes")
#' names(q_major)
#' q_major[["K3M1"]]
#' @rdname tidy_gt_clumppling
#' @export
tidy.gt_clumppling <- function(
  x,
  matrix = c(
    "modes",
    "major_modes",
    "Q_modes",
    "q_modes",
    "Q_major_modes",
    "q_major_modes"
  ),
  ...
) {
  rlang::check_dots_empty()
  matrix <- match.arg(matrix)
  if (matrix == "modes") {
    # the K and the rank of each mode are parsed from its label (e.g. "K3M2")
    all_modes <- names(x$aligned_modes)
    tibble::tibble(
      k = as.numeric(mode_k(all_modes)),
      m = as.numeric(mode_rank(all_modes)),
      label = all_modes
    )
  } else if (matrix == "major_modes") {
    # the major mode of each K is its first (largest) mode
    tidy(x, matrix = "modes") %>% dplyr::filter(.data$m == 1)
  } else if (matrix == "Q_modes" || matrix == "q_modes") {
    # one long tibble per mode (see tidy_q()), named after the mode
    lapply(x$aligned_modes, tidy_q)
  } else if (matrix == "Q_major_modes" || matrix == "q_major_modes") {
    # the same, for the first mode (rank 1) of each K
    lapply(x$aligned_modes[tidy(x, matrix = "major_modes")$label], tidy_q)
  }
}

# Tidy the Q matrix of a mode (a data.frame with columns V1, V2, ..., one per
# cluster) into a long tibble with one row per individual and cluster, and
# columns 'id' (the index of the individual, taken from the row names, so
# that it is kept when the object is subsetted by individuals), 'q' (the
# cluster number, as a string) and 'percentage' (the membership)
tidy_q <- function(x) {
  q_tbl <- x %>%
    tibble::as_tibble() %>%
    # rename V1, V2, ... to .Q1, .Q2, ...
    dplyr::rename_with(~ sub("^V", ".Q", .x)) %>%
    dplyr::mutate(id = as.integer(rownames(x))) %>%
    # one row per individual and cluster
    tidyr::pivot_longer(
      cols = dplyr::starts_with(".Q"),
      names_to = "q",
      values_to = "percentage"
    ) %>%
    # keep only the cluster number (e.g. ".Q2" becomes "2")
    dplyr::mutate(q = sub("^\\.Q", "", .data$q))
  q_tbl
}

# the K and the rank of modes, parsed from their labels (e.g. 12 and 3 for
# "K12M3"); matching the text "K1" would also select K10, K11, ...
mode_k <- function(label) as.integer(sub("^K(\\d+)M\\d+$", "\\1", label))
mode_rank <- function(label) as.integer(sub("^K\\d+M(\\d+)$", "\\1", label))
