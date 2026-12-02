# Times the SVD start of gt_radmix() on genotype likelihoods: the allele
# frequencies, the products X b and X' b, and the whole randomised SVD.
# Usage: Rscript bench_gl.R <A|B> <library> <data .rds> <output dir> <cores>
#   <run label>
# A = tidygenclust dev (radmix_gl_*), B = svd_block (radmix_dosage_*,
# radmix_block_svd_factors). Appends the times to <output dir>/times.csv
# and saves the results of each version once, for comparison.
args <- commandArgs(trailingOnly = TRUE)
version <- args[1]
n_cores <- as.integer(args[5])
library(tidygenclust, lib.loc = args[2])
ns <- asNamespace("tidygenclust")
d <- readRDS(args[3])
data <- c(
  list(kind = "gl_source", version = 1L),
  ns$radmix_gl_dense_source_cpp(d$e1, d$e2, d$obs),
  list(n_indiv = nrow(d$e1), n_loci = ncol(d$e1),
       e1 = d$e1, e2 = d$e2, obs = d$obs)
)
if (version == "A") {
  freq_fn <- ns$radmix_gl_freq_cpp
  prod_fn <- ns$radmix_gl_dosage_prod_cpp
  svd_fn <- ns$radmix_gl_svd_factors
} else {
  freq_fn <- ns$radmix_dosage_freq_cpp
  prod_fn <- ns$radmix_dosage_prod_cpp
  svd_fn <- ns$radmix_block_svd_factors
}
el <- function(t) unname(t[["elapsed"]])
rank <- 13
n_vec <- rank + 10
set.seed(1)
omega <- matrix(stats::rnorm(data$n_loci * n_vec), data$n_loci, n_vec)
q <- qr.Q(qr(matrix(stats::rnorm(data$n_indiv * n_vec), data$n_indiv,
                    n_vec)))
t_freq <- el(system.time(f <- freq_fn(data, n_cores)))
t_xb <- t_xtb <- numeric(3)
for (r in 1:3) {
  t_xb[r] <- el(system.time(xb <- prod_fn(data, f, omega, FALSE, n_cores)))
  t_xtb[r] <- el(system.time(xtb <- prod_fn(data, f, q, TRUE, n_cores)))
}
set.seed(3)
t_svd <- el(system.time(sv <- svd_fn(data, rank, n_cores, 3)))
times <- data.frame(
  run = args[6], version = version, freq = t_freq, xb = stats::median(t_xb),
  xtb = stats::median(t_xtb), svd = t_svd
)
out_csv <- file.path(args[4], "times.csv")
utils::write.table(times, out_csv, sep = ",", row.names = FALSE,
                   col.names = !file.exists(out_csv), append = TRUE)
out_rds <- file.path(args[4], paste0("results_", version, ".rds"))
if (!file.exists(out_rds)) {
  saveRDS(list(f = f, xb = xb, xtb = xtb, sv = sv), out_rds)
}
print(times)
