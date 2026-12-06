#' fastmixture algorithm for population genetics clustering
#'
#' This function runs fastmixture, a python package that estimates ancestry
#' proportions with the model of ADMIXTURE, with accelerated EM updates on
#' mini-batches of loci, starting from a randomised SVD of the genotypes. If
#' you use this function, make sure that you cite the paper by Santander,
#' Refoyo Martinez and Meisner (2024).
#'
#' This function returns a `gt_admix` object that can be plotted with
#' `autoplot`, and tidied with `tidy` methods from the `tidypopgen` package.
#' Cross-validation is not performed by default (`cv = NULL`); if you want to
#' include cross-validation you can set `cv` to the number of folds, a value
#' greater than 1 (e.g. 5 for 5-fold cross-validation). fastmixture holds out
#' whole individuals rather than genotypes, so its cross-validation errors
#' can be compared between values of `k`, but not with those of
#' [gt_radmix()] or ADMIXTURE.
#'
#' `fastmixture` is an optional tool, which is not needed by the rest of
#' `tidygenclust` (see [gt_radmix()] for a native implementation of
#' the ADMIXTURE model). Install it with
#' `tgc_tools_install(tools = "fastmixture")`, or add it to an existing
#' `ctidygenclust` conda environment with [tgc_fastmixture_install()] (only
#' on Linux at the moment, see [tgc_tools_install()]).
#'
#' @references Santander CG, Refoyo Martinez A, Meisner J (2024) Faster
#'   model-based estimation of ancestry proportions. Peer Community Journal,
#'   4, e115. doi: https://doi.org/10.24072/pcjournal.503
#'
#' @param x either a [`tidypopgen::gen_tibble`], or the prefix of a set of
#'   PLINK files (the path of the .bed file without its extension)
#' @param k the number of ancestral components (clusters), either a single value
#'   or a vector, each greater than 1
#' @param n_runs the number of repeats for each k value (1)
#' @param threads the number of threads to use (1)
#' @param seed the random seed (defaults to 42): a vector of length
#'   `n_runs`, with one seed per run (the same seeds are used for each value
#'   of `k`), or a single seed, used for the first run and incremented for
#'   the following ones
#' @param iter the maximum number of iterations (1000)
#' @param tole the tolerance: the fit stops when the log-likelihood, divided
#'   by the number of observed genotypes, increases by less than `tole`
#'   between convergence checks (1e-9). While several mini-batches are used,
#'   the same test halves their number instead: the fit only stops once a
#'   single batch is left
#' @param batches the initial number of mini-batches (32)
#' @param supervised the path of a file with the population of each
#'   individual for a supervised fit, one integer per line, in the order of
#'   the individuals of `x`: 0 for an individual whose ancestry is
#'   estimated, or the ancestral component (1 to `k`) of an individual whose
#'   ancestry is fixed (NULL, an unsupervised fit)
#' @param check the number of iterations between convergence checks (5)
#' @param power the number of power iterations of the randomised SVD (11)
#' @param chunk the number of SNPs in chunk operations (8192)
#' @param subsample the fraction of SNPs subsampled for the SVD and the ALS
#'   (0.7)
#' @param min_subsample the minimum number of SNPs subsampled for the SVD and
#'   the ALS (50000)
#' @param max_subsample the maximum number of SNPs subsampled for the SVD and
#'   the ALS (500000)
#' @param als_iter the maximum number of iterations of the alternating least
#'   squares (ALS) that turn the SVD into starting values (1000)
#' @param als_tole the tolerance of the ALS, on the root mean square change of
#'   P between iterations (1e-4)
#' @param no_freqs boolean; if `TRUE` (the default), the P matrices are not
#'   returned
#' @param random_init boolean; if `TRUE`, the fits start from random values
#'   (defaults to `FALSE`). By default, as in the fastmixture program, the
#'   parameters are initialised from a randomised SVD of the genotypes
#'   (followed by alternating least squares), which needs all the loci to be
#'   polymorphic; random starting values can take much longer to converge
#' @param safety deprecated and ignored: fastmixture turns on its safety
#'   updates by itself when an update is unstable
#' @param cv the number of cross-validation folds, greater than 1 (NULL, no
#'   cross-validation); only for unsupervised fits
#' @param cv_tole the tolerance of the fits of the cross-validation, in the
#'   same units as `tole` (1e-7)
#' @returns an object of class `gt_admix` (see [tidypopgen::gt_admixture()]):
#'   a list with the value of k of each run (`k`), their Q matrices (`Q`),
#'   cross-validation errors (`cv`, if `cv` is set) and P matrices (`P`,
#'   unless `no_freqs`), the name of the algorithm (`algorithm`) and, for a
#'   `gen_tibble`, the ids of the individuals (`id`) and, if it is grouped,
#'   their group (`group`). The runs are in the order of `k`, and then of the
#'   seeds. As for [gt_radmix()], the P matrices give the frequency of the
#'   alternate allele of each locus (for PLINK files, of the first allele in
#'   the bim file).
#' @examples
#' \donttest{
#' # fastmixture is optional: this example only runs if it is installed (see
#' # tgc_tools_install(), only on Linux at the moment)
#' if (!is.na(tgc_tools_version()$fastmixture)) {
#'   # the lizard Anolis punctatus, an example dataset of tidypopgen
#'   vcf_path <- system.file("extdata", "anolis",
#'     "punctatus_t70_s10_n46_filtered.recode.vcf.gz",
#'     package = "tidypopgen"
#'   )
#'   anole_gt <- tidypopgen::gen_tibble(vcf_path,
#'     quiet = TRUE, backingfile = tempfile("anolis_")
#'   )
#'   anole_fm <- gt_fastmixture(anole_gt, k = 2:3, seed = 1)
#'   anole_fm$Q[[2]]
#'
#'   # choose K by cross-validation
#'   anole_fm_cv <- gt_fastmixture(anole_gt, k = 2:4, seed = 1, cv = 5)
#'   autoplot(anole_fm_cv, type = "cv")
#' }
#' }
#' @export

gt_fastmixture <- function(
  x,
  k,
  n_runs = 1,
  threads = 1,
  seed = 42,
  iter = 1000,
  tole = 1e-9,
  batches = 32,
  supervised = NULL,
  check = 5,
  power = 11,
  chunk = 8192,
  subsample = 0.7,
  min_subsample = 50000,
  max_subsample = 500000,
  als_iter = 1000,
  als_tole = 1e-4,
  no_freqs = TRUE,
  random_init = FALSE,
  safety = NULL,
  cv = NULL,
  cv_tole = 1e-7
) {
  # 'safety' is no longer passed to fastmixture, which turns on its safety
  # updates by itself: it is only accepted, with a warning, so that old code
  # keeps working
  if (!is.null(safety)) {
    warning(
      "'safety' is deprecated and ignored: fastmixture turns on its safety ",
      "updates by itself when an update is unstable"
    )
  }
  # check the arguments before starting python (fastmixture needs K > 1)
  check_count(k, "k", min = 2, scalar = FALSE,
    message = "'k' should be a vector of integers greater than 1"
  )
  check_count(n_runs, "n_runs")
  check_count(threads, "threads")
  # the flags must be TRUE or FALSE: NA would fail in if() below with an
  # obscure error, or reach python
  for (flag in c("no_freqs", "random_init")) {
    check_flag(get(flag), flag)
  }
  # one seed per run: the same seeds are reused for every value of k. A
  # single seed (e.g. the default) is used for the first run, and
  # incremented for the following ones
  if (!is.numeric(seed) || length(seed) == 0 || any(!is.finite(seed))) {
    stop("'seed' should only contain numbers")
  }
  if (length(seed) == 1 && n_runs > 1) {
    seed <- seed + seq_len(n_runs) - 1
  }
  if (length(seed) != n_runs) {
    stop("'seed' should be a single number or a vector of length 'n_runs'")
  }

  # the python wrapper reads either a set of PLINK files (from their prefix)
  # or the backing file of a gen_tibble. The latter is the raw .bk file of
  # the FBM, which has no header, so its dimensions are passed as well. The
  # FBM can hold more individuals and loci than the gen_tibble, in a
  # different order: filtering, reordering and select_loci() only change the
  # indices of the gen_tibble into the FBM (its rows for the individuals, in
  # the genotypes column, and its columns for the loci, in `big_index`), so
  # these indices are passed too (0-based, for python)
  fbm_dim <- NULL
  rows <- NULL
  cols <- NULL
  group <- NULL
  if (inherits(x, "character")) {
    bfile <- x
    plink <- TRUE
  } else if (inherits(x, "gen_tbl")) {
    bfile <- tidypopgen::gt_get_file_names(x)[2]
    fbm <- attr(x$genotypes, "fbm")
    fbm_dim <- as.integer(c(fbm$nrow, fbm$ncol))
    rows <- as.integer(vctrs::vec_data(x$genotypes)) - 1L
    cols <- as.integer(tidypopgen::show_loci(x)$big_index) - 1L
    plink <- FALSE
    # the group of each individual, stored in the result: it is taken now,
    # so that a gen_tibble grouped by several variables fails before the
    # fits rather than after them
    group <- gt_single_group(x)
  } else {
    stop(
      paste0(
        "data must be a gen_tibble, or a character string ",
        "with the prefix of the plink files"
      )
    )
  }

  # the number of folds of the cross-validation, which fastmixture only
  # runs in unsupervised mode
  if (!is.null(cv)) {
    check_count(cv, "cv", min = 2,
      message = "cv must be a single integer greater than 1"
    )
  }
  if (!is.null(supervised) && !is.null(cv)) {
    stop("Cross-validation only works with unsupervised mode")
  }

  # activate the conda environment and import the python wrapper (this
  # fails with an informative error if fastmixture is not installed)
  py_rfastmixture <- .ensure_fastmixture_python()

  # create a namespace object with all the inputs: the python wrapper is
  # derived from the main function of fastmixture, which takes the parsed
  # command line arguments (an argparse Namespace)
  argparse <- reticulate::import("argparse")

  # initialise the list that stores the results (k is filled in after the
  # fits), with the cross-validation errors and the P matrices only if they
  # are requested
  adm_list <- list(
    k = NULL,
    Q = list()
  )
  if (!is.null(cv)) {
    adm_list$cv <- numeric()
  }
  if (!no_freqs) {
    adm_list$P <- list()
  }

  # Populate adm_list object: one run for each combination of k and seed,
  # with all the runs of a given k stored consecutively (index is the
  # position of the run in the lists of Q and P matrices)
  index <- 1
  for (this_k in as.integer(k)) {
    for (this_rep in seq_len(n_runs)) {
      # the fields of the namespace are the command line options of
      # fastmixture, plus `plink`, `fbm_dim`, `rows` and `cols`, which say
      # where the genotypes are read from; integer arguments are converted
      # explicitly, as python's argparse would do (R numbers are passed to
      # python as floats), and the cross-validation settings are None
      # without cross-validation
      rfastmixture_args <- argparse$Namespace(
        bfile = bfile,
        K = this_k,
        threads = as.integer(threads),
        seed = as.integer(seed[this_rep]),
        iter = as.integer(iter),
        tole = tole,
        batches = as.integer(batches),
        supervised = supervised,
        check = as.integer(check),
        power = as.integer(power),
        chunk = as.integer(chunk),
        subsample = subsample,
        min_subsample = as.integer(min_subsample),
        max_subsample = as.integer(max_subsample),
        als_iter = as.integer(als_iter),
        als_tole = als_tole,
        no_freqs = no_freqs,
        random_init = random_init,
        plink = plink,
        fbm_dim = fbm_dim,
        rows = rows,
        cols = cols,
        projection = NULL,
        cv = if (is.null(cv)) NULL else as.integer(cv),
        cv_tole = if (is.null(cv)) NULL else cv_tole
      )
      fastmixture_res <- py_rfastmixture$fastmixture_run(
        args = rfastmixture_args
      )

      # the python function returns Q alone, or a tuple (a list in R) of Q,
      # P (unless no_freqs) and the cross-validation results (if cv, a dict
      # with the average and standard deviation of the error over folds,
      # always the last element): Q alone is wrapped in a list, so that Q is
      # always the first element and P the second
      if (no_freqs && is.null(cv)) {
        fastmixture_res <- list(fastmixture_res)
      }
      adm_list$Q[[index]] <- tidypopgen::q_matrix(fastmixture_res[[1]])
      if (!no_freqs) {
        adm_list$P[[index]] <- as.matrix(fastmixture_res[[2]])
      }
      if (!is.null(cv)) {
        cv_res <- fastmixture_res[[length(fastmixture_res)]]
        adm_list$cv <- c(adm_list$cv, cv_res$avg)
      }
      index <- index + 1
    }
  }
  # the value of k of each run (the number of columns of its Q matrix)
  adm_list$k <- sapply(adm_list$Q, ncol)

  # return list, as a gt_admix object (like tidypopgen::gt_admixture())
  class(adm_list) <- c("gt_admix", class(adm_list))

  # add metadata if x is a gen_tibble (the group was taken before the fits)
  if (inherits(x, "gen_tbl")) {
    adm_list$id <- x$id
    if (!is.null(group)) {
      adm_list$group <- group
    }
  }

  # add info on algorithm
  adm_list$algorithm <- "fastmixture"

  return(adm_list)
}

# Check that fastmixture is installed, activate its conda environment, and
# return the python wrapper module (inst/python/py_rfastmixture.py)
.ensure_fastmixture_python <- function() {
  envname <- tgc_conda_env()
  if (!tgc_tool_installed("fastmixture")) {
    stop(
      "gt_fastmixture() needs the python package 'fastmixture', an optional ",
      "tool that is not installed. Install it with ",
      "tgc_tools_install(tools = \"fastmixture\") or, if the conda ",
      "environment '", envname, "' already exists, with ",
      "tgc_fastmixture_install()"
    )
  }
  # use the python of the conda environment (an error if python has already
  # been started with a different environment in this session)
  reticulate::use_condaenv(envname, required = TRUE)
  # the python in use, for the error message
  cfg <- reticulate::py_config()
  if (!reticulate::py_module_available("fastmixture")) {
    stop(
      "Python environment selected but 'fastmixture' is not importable.\n",
      "Current python: ", cfg$python
    )
  }
  # import the python module only now, as fastmixture is an optional tool
  # (importing it when the package is loaded would fail if python had
  # already been started without fastmixture)
  reticulate::import_from_path(
    module = "py_rfastmixture",
    path = system.file("python", package = "tidygenclust")
  )
}
