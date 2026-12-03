# Tests of gt_clumppling(), comparing it with the results of the python
# implementation of clumppling stored in
# fixtures/clumppling_python_reference.rds (see
# data-raw/clumppling/regenerate_python_fixtures.R), and of the methods for
# gt_clumppling objects

ref <- clumppling_test_py_reference()
capeverde <- clumppling_test_capeverde()

# the modes implied by community labels (0-based, one per replicate of each K)
communities_to_modes <- function(communities) {
  modes <- list()
  for (k_label in names(communities)) {
    comm <- as.integer(communities[[k_label]])
    for (m in sort(unique(comm))) {
      modes[[paste0(k_label, "M", m + 1)]] <- which(comm == m)
    }
  }
  modes
}

test_that("gt_clumppling reproduces the python implementation", {
  res <- gt_clumppling(capeverde, seed = 42)
  expect_same_clumppling(res, ref$capeverde_list)
  # the aligned modes are identical to python's up to rounding
  expect_equal(res$aligned_modes, ref$capeverde_list$aligned_modes,
    tolerance = 1e-14
  )
})

test_that("options of gt_clumppling reproduce the python implementation", {
  expect_same_clumppling(
    gt_clumppling(capeverde, use_rep = FALSE, seed = 42),
    ref$capeverde_avg,
    fingerprint = TRUE
  )
  expect_same_clumppling(
    gt_clumppling(capeverde, use_best_pair = FALSE, seed = 42),
    ref$capeverde_major,
    fingerprint = TRUE
  )
  expect_same_clumppling(
    gt_clumppling(capeverde, merge = FALSE, seed = 42),
    ref$capeverde_nomerge,
    fingerprint = TRUE
  )
})

test_that("STRUCTURE results with non-consecutive K match python", {
  # python read the original STRUCTURE files, whose rows (rounded to 3
  # decimals) are rescaled to sum to 1 in the gt_admix object.
  # The replicates with K = 17 and K = 19 do not have a clear community
  # structure: their modes depend on the random numbers used by louvain,
  # which differ between R and python. Those of K = 21 do not (they matched
  # python for each of 30 seeds)
  chicken <- clumppling_test_chicken()
  py_modes <- ref$chicken$mode_replicates
  res <- gt_clumppling(chicken, seed = 1)
  expect_identical(res$K_range, c(17L, 19L, 21L))
  expect_identical(
    res$mode_replicates[grep("^K21", names(res$mode_replicates))],
    py_modes[grep("^K21", names(py_modes))]
  )
  # given python's modes for every K, the rest (representatives, alignment
  # within and across K, statistics) is deterministic: community detection,
  # which is called once per K in increasing order, returns the 0-based
  # labels of python's modes
  py_labels <- lapply(paste0("^K", res$K_range, "M"), function(prefix) {
    modes <- py_modes[grep(prefix, names(py_modes))]
    labels <- integer(sum(lengths(modes)))
    for (m in seq_along(modes)) {
      labels[modes[[m]]] <- m - 1L
    }
    labels
  })
  n_calls <- 0
  local_mocked_bindings(clumppling_detect_communities = function(...) {
    n_calls <<- n_calls + 1
    py_labels[[n_calls]]
  })
  expect_same_clumppling(gt_clumppling(chicken), ref$chicken,
    fingerprint = TRUE
  )
})

test_that("K values with a single replicate match the python implementation", {
  anole_admix <- tidypopgen::read_q_files(
    testthat::test_path("..", "data", "anole_q")
  )
  res <- gt_clumppling(anole_admix)
  expect_same_clumppling(res, ref$anole)
  expect_equal(res$aligned_modes, ref$anole$aligned_modes, tolerance = 1e-14)
})

test_that("shuffled individuals and runs with K = 1 match python", {
  shuffled <- clumppling_test_shuffled()
  args <- list(
    default = list(),
    avg_major = list(use_rep = FALSE, use_best_pair = FALSE),
    nomerge = list(merge = FALSE)
  )
  for (i in names(args)) {
    msgs <- capture_messages(
      res <- do.call(gt_clumppling, c(list(shuffled, seed = 1), args[[i]]))
    )
    expect_identical(msgs, c(
      "Ignored Q matrix 1 with K=1.\n", "Ignored Q matrix 42 with K=1.\n"
    ))
    expect_same_clumppling(res, ref$capeverde_shuffled[[i]],
      fingerprint = TRUE
    )
  }
})

test_that("community detection methods give the same modes as python", {
  methods <- c(
    "markov_clustering", "infomap", "label_propagation", "walktrap"
  )
  for (method in methods) {
    if (method != "markov_clustering") {
      skip_if_not_installed("igraph")
    }
    res <- gt_clumppling(capeverde, cd_method = method, seed = 1)
    py_modes <- communities_to_modes(lapply(
      ref$capeverde_within_k,
      function(x) x$communities[[paste0(method, "_False")]]
    ))
    expect_identical(lapply(res$mode_replicates, as.integer), py_modes,
      info = method
    )
  }
  # with the test for community structure (test_comm)
  res <- gt_clumppling(capeverde, test_comm = TRUE, seed = 42)
  py_modes <- communities_to_modes(lapply(
    ref$capeverde_within_k,
    function(x) x$communities[["louvain_True"]]
  ))
  expect_identical(res$mode_replicates, py_modes)
  # a custom function, here putting all the replicates in one mode
  res <- gt_clumppling(capeverde, cd_method = function(adj) {
    rep(1, nrow(adj))
  })
  expect_named(res$aligned_modes, c("K2M1", "K3M1", "K4M1", "K5M1"))
  expect_identical(res$mode_stats$Size, c(50, 50, 50, 50))
})

test_that("the seed makes results reproducible, and is restored", {
  q_sub <- clumppling_test_admix(capeverde$Q[c(1:10, 151:160)])
  set.seed(123)
  seed_before <- .Random.seed
  res <- gt_clumppling(q_sub, seed = 1)
  expect_identical(.Random.seed, seed_before)
  expect_identical(gt_clumppling(q_sub, seed = 1), res)
  withr::with_preserve_seed({
    rm(".Random.seed", envir = globalenv())
    gt_clumppling(q_sub, seed = 1)
    expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
  })
})

test_that("gt_clumppling checks its inputs", {
  expect_error(
    gt_clumppling(clumppling_test_admix(capeverde$Q[1])),
    "'x' must contain more than one Q matrix"
  )
  expect_error(
    # Q matrices are ordered by run and then by K, so these are two runs
    # with the same K
    gt_clumppling(clumppling_test_admix(capeverde$Q[c(1, 5)])),
    "At least two K values are required for alignment across K: K=2"
  )
  # Q files are read by tidypopgen, and lists of Q matrices are not accepted
  expect_error(gt_clumppling(42), "'x' must be a gt_admix object")
  expect_error(gt_clumppling(capeverde$Q), "'x' must be a gt_admix object")
  expect_error(
    gt_clumppling(testthat::test_path("..", "data", "anole_q")),
    "tidypopgen::read_q_files"
  )
  expect_error(
    gt_clumppling(capeverde, cd_method = "kmeans"),
    "'cd_method' must be one of"
  )
  expect_warning(
    gt_clumppling(
      clumppling_test_admix(capeverde$Q[c(1, 51)]),
      output_path = tempfile()
    ),
    "'output_path' is deprecated"
  )
})

# the methods for gt_clumppling objects
clump_res <- gt_clumppling(capeverde, seed = 42)
# the arguments of autoplot() for each type of plot
plot_types <- list(
  list(type = "modes_within_k", k = 3),
  list(type = "major_modes"),
  list(type = "all_modes"),
  list(type = "modes")
)

test_that("gt_clumppling works as expected", {
  expect_true(inherits(clump_res, "gt_clumppling"))
  # known number of indivs in capeverde data
  expect_true(clump_res$N == 399)
  # known k values in capeverde data
  expect_true(all(clump_res$K_range == c(2, 3, 4, 5)))
  expect_true(all(c(
    "N", "K_range", "mode_replicates", "cost_acrossK",
    "aligned_modes", "mode_stats"
  ) %in%
    names(clump_res)))

  get_modes <- tidy(clump_res, matrix = "modes")
  expect_identical(get_modes$label, names(clump_res$aligned_modes))
  get_major_modes <- tidy(clump_res, matrix = "major_modes")
  expect_identical(nrow(get_major_modes), 4L)
  get_q_modes <- tidy(clump_res, matrix = "q_modes")
  expect_identical(nrow(get_q_modes$K5M1), 399L * 5L)
  get_q_major_modes <- tidy(clump_res, matrix = "q_major_modes")
  expect_length(get_q_major_modes, 4)

  # Plotting the results
  for (args in plot_types) {
    expect_plot_renders(do.call(autoplot, c(list(clump_res), args)))
    # with the populations stored in the gt_admix object
    expect_plot_renders(
      do.call(autoplot, c(list(clump_res, group = capeverde$group), args))
    )
  }
})

test_that("subsetting gt_clumppling", {
  # subsets of individuals warn that the modes are those of all the
  # individuals; subsets of K do not
  subsets <- list(
    list(indivs = 1:100),
    list(k = 2:4),
    list(indivs = 1:100, k = 2:4)
  )
  for (subset in subsets) {
    sub_clump_res <- do.call(
      subset_gt_clumppling, c(list(clump_res), subset)
    )
    for (args in plot_types) {
      plot_sub <- function() do.call(autoplot, c(list(sub_clump_res), args))
      if (is.null(subset$indivs)) {
        expect_no_warning(plt <- plot_sub())
      } else {
        expect_warning(
          plt <- plot_sub(),
          "modes will not be representative of this subset"
        )
      }
      expect_plot_renders(plt)
    }
  }

  expect_error(
    subset_gt_clumppling(clump_res, k = c(2, 4)),
    "k values must be consecutive from min to max"
  )

  expect_error(
    subset_gt_clumppling(clump_res, k = c(4, 3, 2)),
    "k values must be consecutive from min to max"
  )

  expect_error(
    subset_gt_clumppling(clump_res, indivs = c(1, 3, 5)),
    "indivs values must be strictly increasing and consecutive"
  )

  expect_error(
    subset_gt_clumppling(clump_res, indivs = c(5, 4, 3)),
    "indivs values must be strictly increasing and consecutive"
  )

  # (an empty vector used to give an object without individuals)
  expect_error(
    subset_gt_clumppling(clump_res, indivs = integer(0)),
    "indivs must not be empty"
  )
})

test_that("subsetting gt_clumppling by k also subsets mode_stats", {
  sub_clump_res <- subset_gt_clumppling(clump_res, k = 2:4)
  expect_identical(sub_clump_res$mode_stats$Mode,
                   names(sub_clump_res$aligned_modes))
})

test_that("clusters keep their colour and position across K, for K >= 10", {
  # a single individual whose membership to cluster c is proportional to c,
  # so that each segment of the bar identifies its cluster by its height
  cluster_fills <- function(k) {
    q_tidied <- tibble::tibble(
      id = 1L, q = as.character(seq_len(k)),
      percentage = seq_len(k) / sum(seq_len(k))
    )
    bar <- ggplot2::layer_data(plot_q(q_tidied, "K", NULL))
    bar <- bar[order(bar$ymin), ]
    cluster <- round((bar$ymax - bar$ymin) * sum(seq_len(k)))
    # clusters are stacked in order, the first one at the bottom
    expect_identical(as.integer(cluster), seq_len(k))
    bar$fill
  }
  fill_11 <- cluster_fills(11)
  fill_12 <- cluster_fills(12)
  expect_identical(fill_12[1:11], fill_11)
  expect_identical(cluster_fills(3), fill_11[1:3])
})

test_that("the options of gt_clumppling are validated", {
  # a non-finite resolution used to make louvain loop forever
  for (bad in list(NA, NaN, Inf, -1, 0, c(1, 2), "1")) {
    expect_error(gt_clumppling(capeverde, cd_res = bad), "'cd_res' must be")
  }
  # (with the message of the other functions of the package)
  expect_error(
    gt_clumppling(capeverde, merge = "no"), "'merge' should be TRUE or FALSE"
  )
  expect_error(
    gt_clumppling(capeverde, use_rep = NA), "'use_rep' should be TRUE or FALSE"
  )
  expect_error(
    gt_clumppling(capeverde, use_best_pair = c(TRUE, FALSE)),
    "'use_best_pair' should be TRUE or FALSE"
  )
  expect_error(
    gt_clumppling(capeverde, test_comm = 1),
    "'test_comm' should be TRUE or FALSE"
  )
  expect_error(
    gt_clumppling(capeverde, comm_min = NA),
    "'comm_min' and 'comm_max'"
  )
  expect_error(
    gt_clumppling(capeverde, comm_max = -1),
    "'comm_min' and 'comm_max'"
  )
})

test_that("subsetting by k selects the right values of K", {
  # all the values of K: nothing is removed
  expect_identical(subset_gt_clumppling(clump_res, k = 2:5), clump_res)
  # values of K that are not in K_range
  expect_error(
    subset_gt_clumppling(clump_res, k = 7:8),
    "values of K in K_range"
  )
  # an object with K = 2, 3, 4 and 20 (K = 5 renamed): k = 2 must not select
  # K = 20 (whose names also start with "K2")
  rename_k <- function(nm) gsub("K5M", "K20M", nm)
  res_20 <- clump_res
  names(res_20$aligned_modes) <- rename_k(names(res_20$aligned_modes))
  names(res_20$mode_replicates) <- rename_k(names(res_20$mode_replicates))
  res_20$mode_stats$Mode <- rename_k(res_20$mode_stats$Mode)
  names(res_20$cost_acrossK) <- rename_k(names(res_20$cost_acrossK))
  res_20$K_range <- c(2L, 3L, 4L, 20L)
  sub_res <- subset_gt_clumppling(res_20, k = 2:3)
  expect_identical(names(sub_res$aligned_modes), c("K2M1", "K3M1"))
  expect_identical(names(sub_res$mode_replicates), c("K2M1", "K3M1"))
  expect_identical(sub_res$mode_stats$Mode, c("K2M1", "K3M1"))
  expect_setequal(
    names(sub_res$cost_acrossK),
    c("K2M1-K3M1", "K2M1-K2M1", "K3M1-K3M1")
  )
  expect_identical(sub_res$K_range, 2:3)
  # values of K with a gap are consecutive in K_range
  sub_res <- subset_gt_clumppling(res_20, k = c(4, 20))
  expect_identical(sub_res$K_range, c(4L, 20L))
  expect_identical(
    names(sub_res$aligned_modes),
    c("K4M1", "K4M2", "K20M1", "K20M2", "K20M3")
  )
  cost_names <- names(sub_res$cost_acrossK)
  expect_true(all(grepl("^K(4|20)M\\d+-K(4|20)M\\d+$", cost_names)))
  expect_error(
    subset_gt_clumppling(res_20, k = c(3, 20)),
    "k values must be consecutive"
  )
})

test_that("subsetting by individuals checks their indices", {
  expect_error(
    subset_gt_clumppling(clump_res, indivs = 390:420),
    "between 1 and N \\(399\\)"
  )
  expect_error(
    subset_gt_clumppling(clump_res, indivs = 0:10),
    "between 1 and N"
  )
  sub_res <- subset_gt_clumppling(clump_res, indivs = 390:399)
  expect_identical(sub_res$N, 10L)
  expect_false(anyNA(sub_res$aligned_modes[[1]]))
})

test_that("plots of subsets of individuals are aligned with their groups", {
  sub_res <- subset_gt_clumppling(clump_res, indivs = 301:399)
  sub_group <- capeverde$group[301:399]
  plt <- suppressWarnings(
    autoplot(sub_res, type = "all_modes", group = sub_group)
  )
  # the bars of the first mode, and the boundaries between groups
  bars <- ggplot2::layer_data(plt[[1]], 1)
  boundaries <- ggplot2::layer_data(plt[[1]], 2)
  expect_identical(range(bars$x), c(1, 99))
  group_ends <- cumsum(table(factor(sub_group, levels = unique(sub_group))))
  expect_equal(boundaries$x, unname(group_ends) + 0.5)
})

test_that("groups can be factors", {
  pops <- capeverde$group
  group_factor <- factor(pops, levels = sort(unique(pops)))
  # the same boundaries between groups as with a character vector
  for (type in c("all_modes", "major_modes")) {
    plt_factor <- autoplot(clump_res, type = type, group = group_factor)
    plt_char <- autoplot(clump_res, type = type, group = pops)
    expect_identical(
      ggplot2::layer_data(plt_factor[[1]], 2),
      ggplot2::layer_data(plt_char[[1]], 2)
    )
  }
  # the other plots can be drawn
  plt <- autoplot(clump_res, type = "modes", group = group_factor)
  expect_no_error(patchwork::patchworkGrob(plt))
  plt <- autoplot(clump_res,
    type = "modes_within_k", k = 4, group = group_factor
  )
  expect_no_error(patchwork::patchworkGrob(plt))
})

test_that("modes_within_k checks k", {
  expect_error(
    autoplot(clump_res, type = "modes_within_k", k = 7),
    "one of the values of K in K_range \\(2, 3, 4, 5\\)"
  )
  expect_error(
    autoplot(clump_res, type = "modes_within_k", k = c(4, 5)),
    "one of the values of K"
  )
  expect_error(
    autoplot(clump_res, type = "modes_within_k"),
    "k must be provided"
  )
  # all the modes of K = 5
  plt <- autoplot(clump_res, type = "modes_within_k", k = 5)
  expect_length(plt$patches$plots, 2)
})

test_that("the modes plot works with a single value of K", {
  sub_res <- subset_gt_clumppling(clump_res, k = 4)
  expect_no_warning(plt <- autoplot(sub_res, type = "modes"))
  expect_no_error(patchwork::patchworkGrob(plt))
})

test_that("invalid groups give clear errors", {
  expect_error(
    autoplot(clump_res, type = "all_modes", group = rev(capeverde$group)[
      c(seq(1, 399, by = 2), seq(2, 399, by = 2))
    ]),
    "\\(they should be in consecutive blocks, one per group\\)$"
  )
  expect_error(
    autoplot(clump_res, type = "all_modes", group = capeverde$group[-1]),
    "'group' should be of the same length"
  )
  # after a subset of the individuals, the groups of the subset are needed
  # (the error used to say "the original data")
  sub_res <- subset_gt_clumppling(clump_res, indivs = 1:100)
  expect_error(
    autoplot(sub_res, group = capeverde$group),
    "as the number of individuals of the object (object$N)",
    fixed = TRUE
  )
})

test_that("all the plots are drawn with a single mode per K", {
  one_mode <- gt_clumppling(capeverde, cd_method = function(adj) {
    rep(1, nrow(adj))
  })
  for (args in plot_types) {
    expect_plot_renders(do.call(autoplot, c(list(one_mode), args)))
    expect_plot_renders(
      do.call(autoplot, c(list(one_mode, group = capeverde$group), args))
    )
  }
})

test_that("all the plots are drawn with K >= 10", {
  chicken_res <- gt_clumppling(clumppling_test_chicken(), seed = 1)
  plot_types[[1]]$k <- 19
  for (args in plot_types) {
    expect_plot_renders(do.call(autoplot, c(list(chicken_res), args)))
  }
})
