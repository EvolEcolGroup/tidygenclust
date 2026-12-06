#' Align replicate runs of a clustering algorithm with clumppling
#'
#' `gt_clumppling()` aligns the clusters of replicate runs of a clustering
#' algorithm (e.g. ADMIXTURE or STRUCTURE), groups the runs with the same K
#' into modes, and aligns the modes across values of K, with the method of
#' clumppling (Liu, Kopelman and Rosenberg 2024). It is a native R and C++
#' port of the python package clumppling (version 2.0.10, by Xiran Liu;
#' <https://github.com/PopGenClustering/Clumppling>), and gives the same
#' results without the need for Python. If you use this function, please cite
#' Liu, Kopelman and Rosenberg (2024).
#'
#' @details The algorithm has three steps:
#'   1. all pairs of replicates with the same K are aligned, finding the
#'      matching of clusters that minimises the squared distance between
#'      their memberships;
#'   2. replicates with the same K are grouped into modes by community
#'      detection on the network of their alignment costs; each mode is
#'      summarised by a representative replicate (the one with the smallest
#'      cost to the others) or by the average of its replicates;
#'   3. modes are aligned across K (merging two clusters of the larger K when
#'      two values of K differ by one), and their clusters are reordered so
#'      that they are consistent across K.
#'
#'   The port solves the alignment of each pair of runs, an integer linear
#'   program in clumppling, exactly as an equivalent assignment problem (with
#'   an implementation of the Hungarian algorithm adapted from
#'   cp-algorithms), and its community detection uses ports of the
#'   implementations that clumppling uses through cdlib (python-louvain and
#'   markov_clustering) or the 'igraph' package. The licences of the ported
#'   code are in the file `COPYRIGHTS` of the package
#'   (`system.file("COPYRIGHTS", package = "tidygenclust")`).
#'
#'   ## Input
#'
#'   The replicates are the Q matrices of a `gt_admix` object, as returned by
#'   the clustering functions of 'tidypopgen' (e.g.
#'   `tidypopgen::gt_admixture()`) and 'tidygenclust' (e.g. [gt_radmix()]);
#'   Q files can be read into a `gt_admix` object with
#'   `tidypopgen::read_q_files()`. Replicates with the same K are numbered in
#'   the order in which they appear in `x`, and Q matrices with K = 1 are
#'   ignored (with a message). All the Q matrices must have the same
#'   individuals (rows), memberships in \[0, 1\], and rows that sum to 1 (to
#'   within about 1e-5, as in clumppling): memberships that were rounded
#'   (e.g. by STRUCTURE) should be rescaled first.
#'
#'   To label groups (e.g. populations) in the plots of
#'   [`autoplot()`][autoplot.gt_clumppling()], the individuals of each group
#'   must be adjacent in `x` (see `tidypopgen::gt_admix_reorder_q()`).
#'
#'   ## Community detection
#'
#'   The modes of a value of K are the communities of a network whose nodes
#'   are its replicates, and whose edges are weighted by the similarity
#'   between replicates: their alignment costs, rescaled so that the most
#'   similar pair has weight 1 and the most dissimilar pair weight 0 (no
#'   edge). The methods of `cd_method` are those of clumppling:
#'   - "louvain": the Louvain method (Blondel et al. 2008), as in
#'     python-louvain, with resolution `cd_res`;
#'   - "markov_clustering": Markov clustering (van Dongen 2000), with the
#'     parameters of cdlib; "custom" is the example of a custom method of
#'     clumppling, Markov clustering with a pruning threshold of 0.2;
#'   - "leiden", "infomap", "label_propagation" and "walktrap": the methods of
#'     the 'igraph' package, which must be installed. As in clumppling (which
#'     calls them through cdlib), "infomap" uses the weights of the edges,
#'     while "leiden", "label_propagation" and "walktrap" only use their
#'     presence.
#'
#'   `cd_method` can also be a function that takes the matrix of similarities
#'   between the replicates (with ones on the diagonal) and returns a vector
#'   of community labels, one per replicate.
#'
#'   Community detection is not run when its result is clear: replicates form
#'   a single mode if all their pairwise costs are below `comm_min`, and one
#'   mode each if they are all above `comm_max` (two replicates form a single
#'   mode only if their cost is below `comm_min`). With `test_comm = TRUE`,
#'   they also form a single mode if a Tracy-Widom test finds no community
#'   structure in the network.
#'
#'   ## Differences from clumppling
#'
#'   The only random step is community detection. For the default "louvain"
#'   method, the C++ implementation follows python-louvain, but random
#'   numbers are drawn from R's generator: the modes are the same as in
#'   python unless the community structure is ambiguous, but the same seed
#'   does not give the same random choices in R and python. When a mode
#'   includes replicates with identical Q matrices, the representative of the
#'   mode can also differ from that of python (it is then an identical
#'   replicate), as their costs only differ by rounding errors.
#'
#'   ## Example data
#'
#'   The example data (`capeverde_admix.rds` and `chicken_admix.rds` in
#'   `extdata`) are the example datasets of clumppling: runs of ADMIXTURE on
#'   the Cape Verde data of Verdu et al. (2017), and runs of STRUCTURE on the
#'   chicken data of Rosenberg et al. (2001).
#'
#' @references X. Liu, N. M. Kopelman, N. A. Rosenberg (2024) Clumppling:
#'   cluster matching and permutation program with integer linear programming.
#'   Bioinformatics 40(1): btad751. doi:
#'   https://doi.org/10.1093/bioinformatics/btad751
#'
#'   V. D. Blondel, J.-L. Guillaume, R. Lambiotte, E. Lefebvre (2008) Fast
#'   unfolding of communities in large networks. Journal of Statistical
#'   Mechanics: Theory and Experiment 2008(10): P10008. doi:
#'   https://doi.org/10.1088/1742-5468/2008/10/P10008
#'
#'   S. van Dongen (2000) Graph clustering by flow simulation. PhD thesis,
#'   University of Utrecht.
#'
#'   N. A. Rosenberg, T. Burke, K. Elo, M. W. Feldman, P. J. Freidlin,
#'   M. A. M. Groenen, J. Hillel, A. Mäki-Tanila, M. Tixier-Boichard,
#'   A. Vignal, K. Wimmers, S. Weigend (2001) Empirical evaluation of genetic
#'   clustering methods using multilocus genotypes from 20 chicken breeds.
#'   Genetics 159(2): 699-713.
#'
#'   P. Verdu, E. M. Jewett, T. J. Pemberton, N. A. Rosenberg, M. Baptista
#'   (2017) Parallel trajectories of genetic and linguistic admixture in a
#'   genetically admixed creole population. Current Biology 27(16):
#'   2529-2535.
#'
#' @param x a `gt_admix` object with Q matrices for at least two values of K
#'   (see "Input" in the details)
#' @param use_rep boolean; if `TRUE` (the default), each mode is summarised by
#'   its representative replicate (the one with the smallest total cost to
#'   the others); if `FALSE`, by the average of its replicates, once aligned
#' @param merge boolean; if `TRUE` (the default), modes whose values of K
#'   differ by one are aligned by merging two clusters of the larger K
#'   (summing their memberships); if `FALSE`, each cluster of the larger K is
#'   matched on its own, as when K differ by more than one
#' @param cd_method the community detection method that groups replicates
#'   into modes: one of "louvain" (the default), "leiden", "infomap",
#'   "markov_clustering", "label_propagation", "walktrap" and "custom", or a
#'   function (see "Community detection" in the details). "louvain",
#'   "markov_clustering", "custom" and "infomap" use the similarities between
#'   replicates as edge weights; "leiden", "label_propagation" and "walktrap"
#'   only use the presence of edges.
#' @param use_best_pair boolean; if `TRUE` (the default), the order of the
#'   clusters is carried across K through the best aligned pair of modes of
#'   each pair of consecutive values of K; if `FALSE`, through their major
#'   modes
#' @param seed an optional integer, the seed of R's random number generator
#'   for community detection (e.g. "louvain"); the previous state of the
#'   generator is restored on exit. Defaults to `NULL` (no seed is set).
#' @param output_path deprecated and ignored (with a warning): results are
#'   returned as R objects rather than written to files
#' @param cd_res a positive number, the resolution of the "louvain" method
#'   (defaults to 1); ignored by the other methods
#' @param test_comm boolean; if `TRUE`, replicates form a single mode when a
#'   Tracy-Widom test finds no community structure among them (defaults to
#'   `FALSE`)
#' @param comm_min,comm_max non-negative cost thresholds (default to 1e-6
#'   and 1e-2): replicates form a single mode if all their pairwise costs are
#'   below `comm_min`, and one mode each if they are all above `comm_max`
#' @returns an object of class `gt_clumppling`, a list with elements:
#' - `aligned_modes` a list of data.frames, one per mode, with the
#'   memberships of the individuals (rows) to the clusters (columns `V1`,
#'   `V2`, ...), whose order is consistent across K. It is named after the
#'   modes (e.g. "K3M2" for the second mode with K = 3), sorted by K and then
#'   by decreasing number of replicates.
#' - `cost_acrossK` a list with the alignment cost of each pair of modes with
#'   the same K or with consecutive values of K, named after the two modes
#'   (e.g. "K2M1-K3M2", the mode with the smaller K first)
#' - `mode_replicates` a list with the replicates of each mode (their numbers
#'   among the replicates with the same K), named after the modes
#' - `K_range` the values of K (an integer vector)
#' - `N` the number of individuals
#' - `mode_stats` a data.frame with, for each mode (`Mode`), its
#'   representative replicate (`Representative`, e.g. "5_K3R1" for the first
#'   replicate with K = 3, the fifth Q matrix once sorted by K), its number
#'   of replicates (`Size`), the average alignment cost between pairs of its
#'   replicates (`Cost`) and their average similarity (`Performance`, the
#'   average of 1 - sqrt(cost)); single replicates have a cost of 0 and a
#'   performance of 1
#' @export
#' @examples
#' capeverde <- readRDS(
#'   system.file("extdata", "capeverde_admix.rds", package = "tidygenclust")
#' )
#' clump_res <- gt_clumppling(capeverde, seed = 1)
#' clump_res$mode_stats
gt_clumppling <- function(
  x,
  use_rep = TRUE,
  merge = TRUE,
  cd_method = "louvain",
  use_best_pair = TRUE,
  seed = NULL,
  output_path = NULL,
  cd_res = 1,
  test_comm = FALSE,
  comm_min = 1e-6,
  comm_max = 1e-2
) {
  # output_path is kept only to warn code written for the versions that
  # called python, which wrote the results to files
  if (!is.null(output_path)) {
    warning(
      "'output_path' is deprecated and ignored: clumppling results are ",
      "returned as R objects and are no longer written to files"
    )
  }
  # cd_method is either the name of a supported method or a user function
  # (see clumppling_cd_default())
  is_method_name <- is.character(cd_method) && length(cd_method) == 1 &&
    cd_method %in% clumppling_cd_methods
  valid_method <- is.function(cd_method) || is_method_name
  if (!valid_method) {
    stop(
      "'cd_method' must be one of ",
      paste(clumppling_cd_methods, collapse = ", "), ", or a function"
    )
  }
  # the other options are single values: NA or non-finite values would make
  # community detection fail in obscure ways (a non-finite resolution made
  # louvain loop forever)
  for (flag in c("use_rep", "merge", "use_best_pair", "test_comm")) {
    check_flag(get(flag), flag)
  }
  # (a single finite number)
  is_number <- function(value) {
    is.numeric(value) && length(value) == 1 && is.finite(value)
  }
  if (!is_number(cd_res) || cd_res <= 0) {
    stop("'cd_res' must be a single positive number")
  }
  thresholds_ok <- is_number(comm_min) && is_number(comm_max) &&
    comm_min >= 0 && comm_max >= 0
  if (!thresholds_ok) {
    stop("'comm_min' and 'comm_max' must be single non-negative numbers")
  }

  # x holds the replicates (Q files are not read here)
  if (!inherits(x, "gt_admix")) {
    stop(
      "'x' must be a gt_admix object (Q files can be read with ",
      "tidypopgen::read_q_files())"
    )
  }
  if (length(x$Q) < 2) {
    stop("'x' must contain more than one Q matrix")
  }
  # validate and rescale the Q matrices, drop those with K = 1, and name them
  # as clumppling does (e.g. "5_K3R1"), grouped by K
  q_data <- clumppling_prepare_q_list(x$Q)

  # the seed is set only now (and the RNG state restored when this function
  # exits), so that it only affects community detection
  if (!is.null(seed)) {
    clumppling_local_seed(seed)
  }
  clump_run <- clumppling_run(q_data,
    cd_method = cd_method, cd_res = cd_res, test_comm = test_comm,
    comm_min = comm_min, comm_max = comm_max, merge = merge,
    use_rep = use_rep, use_best_pair = use_best_pair
  )

  # now create the output object, with the same structure as the one
  # returned by previous versions of tidygenclust (which called python)
  # the aligned Q matrix of each mode as a data.frame (columns V1, V2, ...),
  # named after the mode (e.g. "K3M2")
  clump_res <- list()
  clump_res$aligned_modes <- lapply(clump_run$aligned_modes, as.data.frame)
  names(clump_res$aligned_modes) <- clump_run$mode_names
  clump_res$cost_acrossK <- clump_run$cost_acrossK

  # for each mode, get the replicates (the replicate id is the number after R
  # in the name of the replicate, e.g. 5_K3R1)
  mode_alignment <- clump_run$mode_alignment
  replicate_id <- as.integer(sub(".*R(\\d+)$", "\\1", mode_alignment$Replicate))
  clump_res$mode_replicates <- split(
    replicate_id,
    factor(mode_alignment$Mode, levels = clump_run$mode_names)
  )

  clump_res$K_range <- clump_run$K_range
  clump_res$N <- as.integer(clump_run$N)
  clump_res$mode_stats <- clump_run$mode_stats

  class(clump_res) <- "gt_clumppling"
  return(clump_res)
}

#' Set the random seed until the calling function exits
#'
#' Sets the seed of R's random number generator, and restores its previous
#' state (or absence of state) when the calling function exits.
#' @param seed an integer
#' @param envir the frame of the calling function
#' @returns NULL (invisibly)
#' @keywords internal
#' @noRd
clumppling_local_seed <- function(seed, envir = parent.frame()) {
  global_env <- globalenv()
  old_seed <- global_env[[".Random.seed"]]
  restore <- function() {
    if (is.null(old_seed)) {
      if (exists(".Random.seed", envir = global_env, inherits = FALSE)) {
        rm(".Random.seed", envir = global_env)
      }
    } else {
      global_env[[".Random.seed"]] <- old_seed
    }
  }
  # on.exit() registers its expression in the frame it is evaluated in, so
  # it is called (with do.call()) in the calling frame, as withr does. The
  # call embeds the function itself, as `restore` is not visible from the
  # calling frame
  do.call(on.exit, list(as.call(list(restore)), add = TRUE), envir = envir)
  set.seed(seed)
  invisible(NULL)
}

#' Subset a `gt_clumppling` object
#'
#' Keep some values of K (with their modes), a block of individuals, or both,
#' of a [`gt_clumppling`] object, e.g. to plot them as an inset.
#'
#' Subsetting by individuals keeps the modes, their statistics and costs
#' computed on all the individuals (and [`autoplot()`][autoplot.gt_clumppling()]
#' warns about it): to find the modes of a subset of individuals, subset the
#' `gt_admix` object and run [gt_clumppling()] again.
#'
#' @param x a [`gt_clumppling`] object
#' @param k an optional vector of values of K to keep: values of `x$K_range`
#'   that follow each other in it, in increasing order (e.g. `c(17, 19)` if
#'   `K_range` is 17, 19 and 21). Defaults to `NULL` (all values of K).
#' @param indivs an optional vector of the indices of the individuals to
#'   keep: consecutive and increasing (a block of individuals, see
#'   `tidypopgen::gt_admix_reorder_q()`). Defaults to `NULL` (all
#'   individuals).
#' @returns a `gt_clumppling` object with the modes of the values of K in `k`
#'   and the individuals in `indivs`
#' @examples
#' # the runs of ADMIXTURE for K = 2 to 5 of the Cape Verde example of
#' # clumppling, aligned into modes
#' capeverde <- readRDS(
#'   system.file("extdata", "capeverde_admix.rds", package = "tidygenclust")
#' )
#' clump_res <- gt_clumppling(capeverde, seed = 1)
#'
#' # the modes with K = 3 and 4
#' clump_k34 <- subset_gt_clumppling(clump_res, k = c(3, 4))
#' autoplot(clump_k34, type = "modes")
#'
#' # the Cape Verdean individuals only, e.g. for an inset (their modes are
#' # still those of all the individuals, and autoplot() warns about it)
#' cape_verdeans <- which(capeverde_pops == "Cape Verdean")
#' clump_cv <- subset_gt_clumppling(clump_res, indivs = cape_verdeans)
#' clump_cv$N
#' @export
subset_gt_clumppling <- function(x, k = NULL, indivs = NULL) {
  if (!is.null(indivs)) {
    indivs <- as.integer(indivs)
    # (an empty vector would pass the checks below, with warnings from min()
    # and max(), and give an object without individuals)
    if (length(indivs) == 0) {
      stop("indivs must not be empty")
    }
    # indivs must be consecutive values from min to max (a block of
    # individuals); sort() drops NAs, so the first test also rejects them
    if (!identical(indivs, sort(indivs)) || !all(diff(indivs) == 1)) {
      stop(
        "indivs values must be strictly increasing and consecutive from min ",
        "to max. If your individuals are not consecutive, please reorder your ",
        "individuals using gt_admix_reorder_q() and re-run gt_clumppling."
      )
    }
    # (indexing beyond the individuals would silently give rows of NA)
    if (min(indivs) < 1 || max(indivs) > x$N) {
      stop("indivs values must be between 1 and N (", x$N, ")")
    }

    # keep the rows of these individuals in the Q matrix of every mode (with
    # their row names, the original indices, used as ids by tidy_q()); the
    # modes, their statistics and costs remain those of all the individuals
    x$N <- length(indivs)
    x$aligned_modes <- lapply(
      x$aligned_modes,
      function(mat) {
        mat[indivs, , drop = FALSE]
      }
    )

    # add an attribute to indicate this gt_clumppling has been subset by indiv
    attr(x, "subset_indivs") <- TRUE
  }

  if (!is.null(k)) {
    k <- as.integer(k)
    # k must be values of K_range that follow each other in it, in increasing
    # order (with gaps in K_range, e.g. 17, 19, 21, k = c(17, 19) is
    # consecutive), so that the modes that are kept are aligned to each other
    k_pos <- match(k, x$K_range)
    if (length(k) == 0 || anyNA(k_pos)) {
      stop(
        "k values must be values of K in K_range (",
        paste(x$K_range, collapse = ", "), ")"
      )
    }
    if (any(diff(k_pos) != 1)) {
      stop(
        "k values must be consecutive from min to max, among the values of ",
        "K in K_range"
      )
    }
    # the K of each mode, from its name (see mode_k())
    keep_modes <- mode_k(names(x$aligned_modes)) %in% k
    x$K_range <- x$K_range[x$K_range %in% k]
    x$aligned_modes <- x$aligned_modes[keep_modes]
    x$mode_replicates <- x$mode_replicates[keep_modes]
    # (gt_clumppling objects made by tidygenclust before version 0.1.5, of
    # mid-October 2026, have no mode_stats)
    if (!is.null(x$mode_stats)) {
      x$mode_stats <- x$mode_stats[mode_k(x$mode_stats$Mode) %in% k, ,
        drop = FALSE
      ]
    }
    # costs are named after the two modes they compare (e.g. "K4M1-K5M2"):
    # keep those between modes that are kept
    cost_modes <- strsplit(names(x$cost_acrossK), "-", fixed = TRUE)
    keep_costs <- vapply(cost_modes, function(m) all(mode_k(m) %in% k),
      logical(1)
    )
    x$cost_acrossK <- x$cost_acrossK[keep_costs]
  }

  return(x)
}
