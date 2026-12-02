# Simulates the genotype likelihoods for the GL timing of the SVD start
# (tidygenclust dev against svd_block): 2,000 admixed individuals (K = 8)
# at 100,000 loci, 5% missing genotypes, Poisson(2) reads per genotype.
# Usage: Rscript gen_gl.R <helper-radmix-data.R> <output .rds>
args <- commandArgs(trailingOnly = TRUE)
source(args[1])
sim <- radmix_simulate_admixed(n = 2000, m = 100000, k = 8, missing = 0.05,
                               seed = 1)
set.seed(2)
ll <- radmix_simulate_gl(sim$genotypes, depth = 2)
rm(sim)
# as radmix_test_gl(): likelihoods relative to 0 copies, clamped at 32 nats
mx <- pmax(ll[, , 1], ll[, , 2], ll[, , 3])
x <- lapply(1:3, function(gg) pmax(ll[, , gg] - mx, -32))
rm(ll, mx)
d <- list(
  e1 = exp(x[[2]] - x[[1]]),
  e2 = exp(x[[3]] - x[[1]]),
  obs = !(x[[1]] == x[[2]] & x[[1]] == x[[3]])
)
saveRDS(d, args[2], compress = FALSE)
cat("missing:", mean(!d$obs), "\n")
