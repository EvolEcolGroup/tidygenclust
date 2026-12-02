# Why does the SVD start of gt_radmix() miss the EHG component on the AADR?
# Two experiments on the ADMIXTURE set of tidygenf's Southern Arc article
# (5,242 individuals, 379,851 SNPs; branch svd_shrinkage), at K = 8 and 9,
# from the randomised SVD with least squares scores (seed 42, as in
# validate_svd_scores.R):
#
# 1. 30 ALS solutions instead of 3 (each from random allele frequencies):
#    their log-likelihoods, and whether each gives the EHG individuals a
#    component of their own (not that of the Iron Gates hunter-gatherers)
#    and splits the Africans (Yoruba and Ju|'hoan in different components);
# 2. the ALS refined with element-wise weights from the current fit
#    (radmix_als_cpp(elementwise = 2), 5 iterations from each of the first
#    3 unweighted solutions).
#
# Then fits from: the best of the first 3 unweighted solutions (the default
# start), the best of 30, the best refined one, and the best solution with
# an EHG component and one African component, if any.
#
# Usage, from tidygenf's vignettes/articles directory, with AADR_DIR set
# (see run_explore_als.sh):
#   Rscript explore_als.R <run_chunks.R> <output dir> <n_cores>
args <- commandArgs(trailingOnly = TRUE)
source(args[1])
out_dir <- args[2]
fit_cores <- as.integer(args[3])
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

run_chunks("southern_arc.Rmd.orig", "setup", "prune",
  skip = c("fig1ab", "ho", "pca", "fig1c")
)
ns <- asNamespace("tidygenclust")
ids <- admixture_gt$id
meta <- sa_meta[match(ids, sa_meta$id), ]
data <- ns$radmix_stream_mode(tidygenclust::gt_radmix_data(admixture_gt))

# the structure of a Q matrix (individuals x K): the dominant component of
# the EHG and Iron Gates individuals, and of Yoruba and Ju|'hoan, and the
# largest mean proportion of the least used component in any population
dominant <- function(q, rows) which.max(colMeans(q[rows, , drop = FALSE]))
structure_of <- function(q) {
  pops <- split(seq_len(nrow(q)), meta$label)
  pops <- pops[lengths(pops) >= 3]
  pop_means <- t(vapply(pops, function(r) colMeans(q[r, , drop = FALSE]),
                        numeric(ncol(q))))
  c(
    ehg_own = dominant(q, meta$right_base %in% "EHG") !=
      dominant(q, meta$right_base %in% "SRB_Iron_Gates_HG"),
    africa_split = dominant(q, meta$label %in% "Yoruba.DG") !=
      dominant(q, meta$label %in% "Ju_hoan_North.DG"),
    weakest = min(apply(pop_means, 2, max))
  )
}

write_row <- function(row, file) {
  utils::write.table(row, file.path(out_dir, file),
    sep = ",", row.names = FALSE,
    col.names = !file.exists(file.path(out_dir, file)), append = TRUE
  )
  print(row)
}

fit_from <- function(k, q, p, label) {
  t0 <- proc.time()[["elapsed"]]
  fit <- ns$radmix_fit(data,
    k = k, init_q = t(q), init_p = t(p), max_iter = 1000, rtol = 1e-8,
    step_tol = Inf, n_cores = fit_cores
  )
  st <- structure_of(fit$q)
  write_row(data.frame(
    k = k, start = label, loglik = fit$loglik,
    n_iter = length(grep("^Iteration", fit$log)),
    minutes = round((proc.time()[["elapsed"]] - t0) / 60, 2),
    ehg_own = as.logical(st[["ehg_own"]]),
    africa_split = as.logical(st[["africa_split"]]),
    weakest = round(st[["weakest"]], 3)
  ), "fits.csv")
}

for (k in c(8, 9)) {
  set.seed(42)
  fac <- ns$radmix_block_svd_factors(data,
    rank = k + 5, n_cores = fit_cores, n_power = 3
  )
  fac <- ns$radmix_svd_scores(data, fac, "least_squares", n_cores = fit_cores)
  # the inputs of the ALS, as radmix_svd_start()
  za <- cbind(0.5 * fac$z, fac$f)
  ua <- cbind(fac$u, 1)
  w <- 1 / pmax(fac$f * (1 - fac$f), 1e-3)
  w <- w / mean(w)
  RhpcBLASctl::blas_set_num_threads(1)
  # 30 unweighted solutions (the first 3 are those of gt_radmix(seed = 42))
  set.seed(42)
  sols <- vector("list", 30)
  for (s in seq_along(sols)) {
    init_p <- matrix(stats::runif(data$n_loci * k), data$n_loci, k)
    t0 <- proc.time()[["elapsed"]]
    als <- ns$radmix_als_cpp(za, ua, w, init_p, 1000, 1e-4, fit_cores)
    als$loglik <- ns$radmix_loglik_cpp(data, als$q, als$p, fit_cores)
    sols[[s]] <- als
    st <- structure_of(t(als$q))
    write_row(data.frame(
      k = k, solution = s, weights = "none", loglik = als$loglik,
      n_iter = als$n_iter,
      seconds = round(proc.time()[["elapsed"]] - t0, 1),
      ehg_own = as.logical(st[["ehg_own"]]),
      africa_split = as.logical(st[["africa_split"]]),
      weakest = round(st[["weakest"]], 3)
    ), "als.csv")
  }
  # the refined solutions, from the first 3
  refined <- vector("list", 3)
  for (s in 1:3) {
    t0 <- proc.time()[["elapsed"]]
    als <- ns$radmix_als_cpp(za, ua, w, t(sols[[s]]$p), 5, 1e-4, fit_cores,
      elementwise = 2L
    )
    als$loglik <- ns$radmix_loglik_cpp(data, als$q, als$p, fit_cores)
    refined[[s]] <- als
    st <- structure_of(t(als$q))
    write_row(data.frame(
      k = k, solution = s, weights = "elementwise", loglik = als$loglik,
      n_iter = als$n_iter,
      seconds = round(proc.time()[["elapsed"]] - t0, 1),
      ehg_own = as.logical(st[["ehg_own"]]),
      africa_split = as.logical(st[["africa_split"]]),
      weakest = round(st[["weakest"]], 3)
    ), "als.csv")
  }
  ll <- vapply(sols, function(a) a$loglik, numeric(1))
  best3 <- which.max(ll[1:3])
  best30 <- which.max(ll)
  fit_from(k, sols[[best3]]$q, sols[[best3]]$p, "best of 3")
  if (best30 != best3) {
    fit_from(k, sols[[best30]]$q, sols[[best30]]$p, "best of 30")
  }
  ll_ref <- vapply(refined, function(a) a$loglik, numeric(1))
  b <- which.max(ll_ref)
  fit_from(k, refined[[b]]$q, refined[[b]]$p, "best refined")
  # the best solution with an EHG component and one African component
  ok <- vapply(sols, function(a) {
    st <- structure_of(t(a$q))
    st[["ehg_own"]] == 1 && st[["africa_split"]] == 0
  }, logical(1))
  if (any(ok)) {
    s <- which(ok)[which.max(ll[ok])]
    fit_from(k, sols[[s]]$q, sols[[s]]$p, paste("best with EHG, solution", s))
  }
}
cat(format(Sys.time()), "done\n")
