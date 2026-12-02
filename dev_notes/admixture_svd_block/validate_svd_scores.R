# Compares the corrections of the SVD start of gt_radmix() for missing data
# (svd_scores, svd_weights; svd_weights was then dropped: run it with the
# tidygenclust of the tag archive/svd-weights) on the ADMIXTURE set of
# tidygenf's Southern Arc article: 5,242 AADR individuals (94%
# pseudohaploid), 379,851 SNPs after tidypopgen's pseudohaploid LD pruning.
#
# Usage, from tidygenf's vignettes/articles directory, with AADR_DIR set to
# the folder of the AADR downloads (see run_validate.sh):
#   Rscript validate_svd_scores.R <run_chunks.R> <output dir> <n_cores>
#
# Builds the ADMIXTURE set with the chunks of the article (from setup to
# prune, without the PCA), then fits K = 8 and K = 9 from init = "svd_block"
# with each combination of svd_scores and svd_weights (seed 42, the seed of
# the article, so that all share the SVD), then from 3 random starts at
# K = 9 (those at K = 8 were run in November: best -281,271,057). Writes
# results.csv (one row per fit, appended as the fits end) and q.rds (the Q
# matrices).
args <- commandArgs(trailingOnly = TRUE)
source(args[1])
out_dir <- args[2]
fit_cores <- as.integer(args[3])
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

run_chunks("southern_arc.Rmd.orig", "setup", "prune",
  skip = c("fig1ab", "ho", "pca", "fig1c")
)

# the source populations of the qpAdm model of the article, and Ganj Dareh
sources <- c(
  "TUR_Marmara_Barcin_N", "SRB_Iron_Gates_HG", "CHG", "IRN_Ganj_Dareh_N",
  "EHG", "Levant_PPN"
)
ids <- admixture_gt$id
right_base <- sa_meta$right_base[match(ids, sa_meta$id)]

# One fit, summarised: log-likelihoods of the start and of the fit,
# iterations, time, and for each source population the component with the
# largest mean proportion in its individuals, with that proportion
fit_one <- function(k, init, scores = "simple", weights = FALSE, seed = 42) {
  t0 <- proc.time()[["elapsed"]]
  adm <- if (init == "random") {
    gt_radmix(admixture_gt, k = k, seed = seed, n_cores = fit_cores)
  } else {
    gt_radmix(admixture_gt,
      k = k, init = "svd_block", svd_scores = scores,
      svd_weights = weights, seed = seed, n_cores = fit_cores
    )
  }
  elapsed <- proc.time()[["elapsed"]] - t0
  log <- adm$log[[1]]
  start_ll <- as.numeric(sub(
    "^Initial loglikelihood: ", "",
    grep("^Initial loglikelihood", log, value = TRUE)[1]
  ))
  q <- unclass(adm$Q[[1]])
  comp <- vapply(sources, function(s) {
    m <- colMeans(q[right_base %in% s, , drop = FALSE])
    sprintf("Q%d %.2f", which.max(m), max(m))
  }, character(1))
  row <- data.frame(
    k = k, init = init, scores = if (init == "random") NA else scores,
    weights = if (init == "random") NA else weights, seed = seed,
    loglik = adm$loglik, start_loglik = start_ll,
    n_iter = length(grep("^Iteration", log)), converged = adm$converged,
    minutes = round(elapsed / 60, 2),
    unfitted = sum(grepl("kept their uncorrected", log)),
    t(comp),
    check.names = FALSE
  )
  list(row = row, q = q, log = log)
}

out_csv <- file.path(out_dir, "results.csv")
# (the Q matrices of the fits so far)
store <- new.env()
store$qs <- list()
add_fit <- function(res, name) {
  utils::write.table(res$row, out_csv,
    sep = ",", row.names = FALSE,
    col.names = !file.exists(out_csv), append = TRUE
  )
  store$qs[[name]] <- res$q
  saveRDS(store$qs, file.path(out_dir, "q.rds"))
  writeLines(res$log, file.path(out_dir, paste0("log_", name, ".txt")))
  print(res$row)
}

for (k in c(8, 9)) {
  for (scores in c("simple", "least_squares", "plink")) {
    for (weights in c(FALSE, TRUE)) {
      name <- paste0("k", k, "_", scores, if (weights) "_weights")
      cat(format(Sys.time()), name, "\n")
      add_fit(fit_one(k, "svd_block", scores, weights), name)
    }
  }
}
for (seed in 1:3) {
  name <- paste0("k9_random_", seed)
  cat(format(Sys.time()), name, "\n")
  add_fit(fit_one(9, "random", seed = seed), name)
}
cat(format(Sys.time()), "done\n")
