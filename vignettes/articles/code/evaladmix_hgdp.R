# The analyses of the whole HGDP shown in the second part of the article
# evaladmix.Rmd (in the parent directory of this script): gt_radmix() for
# K = 2 to 10, the convergence of the runs, gt_evaladmix() at each K, and a
# PCA within each region (about 7 minutes on 8 cores of a desktop). The
# results are written to data/evaladmix, from which the article reads them;
# the article also shows the code of the chunks of this script (the sections
# that start with a "## ---- label" line, read with knitr::read_chunk()).
#
# The script analyses the HGDP data written to data/hgdp/hgdp_evaladmix.bed
# (1,043 individuals, filtered and LD pruned with r^2 adjusted for
# population structure) by code/evaladmix_data.R, which must be run first.
# Run this script once, from the directory of the article
# (vignettes/articles); the number of cores can be set with the environment
# variable EVALADMIX_CORES (8 by default):
#
#   cd vignettes/articles
#   Rscript code/evaladmix_hgdp.R

## ---- hgdp-setup ----
library(tidygenclust)
library(tidypopgen)
results_dir <- file.path("data", "evaladmix")
dir.create(results_dir, showWarnings = FALSE)
n_cores <- as.integer(Sys.getenv("EVALADMIX_CORES", "8"))
# the backing files of the gen_tibble (removed at the end); gen_tibble()
# would rename them if they already existed
gt_dir <- file.path("data", "hgdp", "gt_evaladmix")
unlink(gt_dir, recursive = TRUE)
dir.create(gt_dir)
# the time taken by each step, in seconds
timings <- list()

## ---- hgdp-read ----
hgdp <- gen_tibble(
  file.path("data", "hgdp", "hgdp_evaladmix.bed"),
  backingfile = file.path(gt_dir, "hgdp"),
  quiet = TRUE
)
# the population and region of each individual (stored with the article
# "Benchmarking gt_radmix()");
# the regions are ordered roughly along the routes of the dispersal of
# modern humans out of Africa, and the populations alphabetically within
# each region
individuals <- read.csv(
  file.path("data", "admixture_benchmark", "individuals.csv")
)
regions <- c(
  "Africa", "Middle_East", "Europe", "Central_South_Asia", "East_Asia",
  "Oceania", "America"
)
population_levels <- individuals |>
  distinct(population, region) |>
  mutate(region = factor(region, levels = regions)) |>
  arrange(region, population) |>
  pull(population)
hgdp <- hgdp |>
  left_join(individuals, by = "id") |>
  mutate(
    population = factor(population, levels = population_levels),
    region = factor(region, levels = regions)
  ) |>
  arrange(population) |>
  group_by(population)

## ---- hgdp-fit ----
# runs from random starts at each K (seeds 1, 2, ...), until three runs reach
# the same solution as the best run (or 20 runs), and the 5-fold
# cross-validation error of the best run at each K
timings$fit <- system.time(
  hgdp_adm <- gt_radmix(
    hgdp,
    k = 2:10, n_runs = 20, n_conv = 3, seed = 1, crossval = TRUE,
    n_cores = n_cores
  )
)[["elapsed"]]
# how each run compares with the best run at its K
hgdp_conv <- gt_admix_conv(hgdp_adm)

## ---- hgdp-evaladmix ----
# the residual correlations of the best run (by log-likelihood) at each K
timings$evaladmix <- system.time(
  hgdp_eval <- lapply(
    2:10,
    function(k) gt_evaladmix(hgdp, hgdp_adm, k = k, n_cores = n_cores)
  )
)[["elapsed"]]
names(hgdp_eval) <- 2:10
# the summary of the residual correlations of each population at each K
eval_summary <- bind_rows(lapply(hgdp_eval, summary), .id = "k")

## ---- hgdp-pca ----
# a PCA within each region, on the loci that are polymorphic in that region,
# with the missing genotypes imputed with the most common genotype (the
# imputed genotypes are only used by the PCA)
hgdp <- gt_impute_simple(hgdp, method = "mode")
timings$pca <- system.time(
  pca_region <- lapply(regions, function(this_region) {
    region_gt <- hgdp |>
      ungroup() |>
      filter(region == this_region)
    region_gt <- region_gt |>
      select_loci_if(loci_maf(genotypes) > 0)
    region_pca <- gt_pca(region_gt, k = 4, n_cores = n_cores)
    list(
      scores = augment(region_pca, data = region_gt) |>
        select(id, population, region, .fittedPC1:.fittedPC4),
      variance = tidy(region_pca, matrix = "eigenvalues") |>
        mutate(region = this_region)
    )
  })
)[["elapsed"]]

## ---- hgdp-save ----
# one row per run: its K, its index within K, log-likelihood and
# cross-validation error
hgdp_fits <- tibble::tibble(
  k = hgdp_adm$k,
  run = ave(hgdp_adm$k, hgdp_adm$k, FUN = seq_along),
  loglik = hgdp_adm$loglik,
  cv = hgdp_adm$cv,
  converged = hgdp_adm$converged
)
write.csv(hgdp_fits, file.path(results_dir, "hgdp_fits.csv"),
  row.names = FALSE
)
write.csv(hgdp_conv, file.path(results_dir, "hgdp_conv.csv"),
  row.names = FALSE
)
write.csv(eval_summary, file.path(results_dir, "hgdp_eval_summary.csv"),
  row.names = FALSE
)
write.csv(
  bind_rows(lapply(pca_region, `[[`, "scores")),
  file.path(results_dir, "hgdp_pca_region.csv"),
  row.names = FALSE
)
write.csv(
  bind_rows(lapply(pca_region, `[[`, "variance")),
  file.path(results_dir, "hgdp_pca_variance.csv"),
  row.names = FALSE
)
# the full gt_evaladmix objects at K = 5 and K = 10, for the heatmaps of the
# article, with the residual correlations rounded to 3 decimals to keep the
# files small
for (k in c("5", "10")) {
  hgdp_eval[[k]]$corres <- round(hgdp_eval[[k]]$corres, 3)
  saveRDS(
    hgdp_eval[[k]],
    file.path(results_dir, paste0("hgdp_eval_k", k, ".rds")),
    compress = "xz"
  )
}
# the machine, software and time taken
cpu_info <- readLines("/proc/cpuinfo")
cpu <- sub(".*: ", "", grep("^model name", cpu_info, value = TRUE)[1])
session <- tibble::tibble(
  cpu = cpu,
  n_cores = n_cores,
  r_version = R.version.string,
  tidygenclust = as.character(utils::packageVersion("tidygenclust")),
  tidypopgen = as.character(utils::packageVersion("tidypopgen")),
  date = format(Sys.Date()),
  fit_s = timings$fit,
  evaladmix_s = timings$evaladmix,
  pca_s = timings$pca
)
write.csv(session, file.path(results_dir, "hgdp_session.csv"),
  row.names = FALSE
)
unlink(gt_dir, recursive = TRUE)
