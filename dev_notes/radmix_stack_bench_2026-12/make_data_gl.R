# Simulated genotype likelihoods for the benchmark of the stacked admixer
# branches against dev (dev_notes/radmix_stack_bench_2026-12), as gl_tibbles
# (tidypopgl, gl16 backing file).
#
# Genotypes: 1,000 individuals x 100,000 loci from K = 5 ancestral
# populations (Balding-Nichols, Fst 0.1, ancestral frequencies uniform in
# [0.05, 0.95]), admixture proportions Dirichlet(0.5), 1% of the genotypes
# missing; the same genotypes (seed 1) for every depth.
# Reads: Poisson with the mean depth of each individual (all the same, or
# uniform in [a, b] for "mixed" depth), alternate-allele reads binomial with
# an error rate of 0.01 (as radmix_simulate_gl() of the tests and admixer's
# simgl). Likelihoods are written to a beagle file (normalised, 6
# significant digits), imported with tidypopgl::gl_tibble() and saved; the
# beagle file is then deleted.
#
# Usage: Rscript make_data_gl.R <data dir> <name> <depth: d or a-b> <seed>
#   e.g. Rscript make_data_gl.R data gl_d2 2 12
args <- commandArgs(trailingOnly = TRUE)
data_dir <- normalizePath(args[1])
name <- args[2]
depth_range <- as.numeric(strsplit(args[3], "-", fixed = TRUE)[[1]])
read_seed <- as.integer(args[4])
n_indiv <- 1000
n_loci <- 100000
k <- 5
fst <- 0.1
err <- 0.01
missing <- 0.01
chunk <- 10000

# genotypes (the same for every depth)
set.seed(1)
q <- matrix(stats::rgamma(n_indiv * k, 0.5), n_indiv, k)
q <- q / rowSums(q)
p_anc <- stats::runif(n_loci, 0.05, 0.95)
p <- matrix(
  stats::rbeta(
    k * n_loci,
    rep(p_anc * (1 - fst) / fst, each = k),
    rep((1 - p_anc) * (1 - fst) / fst, each = k)
  ),
  k, n_loci
)
geno <- matrix(stats::rbinom(n_indiv * n_loci, 2, q %*% p), n_indiv, n_loci)
geno[sample(length(geno), round(missing * length(geno)))] <- NA
saveRDS(list(q = q), file.path(data_dir, paste0(name, "_truth.rds")))
rm(p)
invisible(gc())

# the mean depth of each individual
set.seed(read_seed)
depth <- if (length(depth_range) == 1) {
  rep(depth_range, n_indiv)
} else {
  stats::runif(n_indiv, depth_range[1], depth_range[2])
}

beagle <- file.path(data_dir, paste0(name, ".beagle"))
writeLines(paste("1", n_loci * 100 + 1000, 0, 60, 61, sep = "\t"),
           file.path(data_dir, paste0(name, ".fai")))
writeLines(paste(c("marker", "allele1", "allele2",
                   rep(paste0("ind", seq_len(n_indiv)), each = 3)),
                 collapse = "\t"), beagle)
for (j0 in seq(1, n_loci, by = chunk)) {
  js <- j0:min(n_loci, j0 + chunk - 1)
  g <- geno[, js, drop = FALSE]
  nn <- length(g)
  dp <- matrix(stats::rpois(nn, rep(depth, length(js))), n_indiv)
  dp[is.na(g)] <- 0
  g0 <- ifelse(is.na(g), 0, g)
  alt <- matrix(stats::rbinom(nn, dp, g0 / 2 * (1 - err) +
                                (1 - g0 / 2) * err), n_indiv)
  # log-likelihoods of 0, 1 and 2 alternate alleles, normalised to sum to 1
  ll <- array(0, c(n_indiv, length(js), 3))
  for (gg in 0:2) {
    pa <- gg / 2 * (1 - err) + (1 - gg / 2) * err
    ll[, , gg + 1] <- alt * log(pa) + (dp - alt) * log(1 - pa)
  }
  mx <- pmax(ll[, , 1], ll[, , 2], ll[, , 3])
  lk <- exp(ll - as.vector(mx))
  lk <- lk / as.vector(lk[, , 1] + lk[, , 2] + lk[, , 3])
  # one row per locus: the three likelihoods of each individual in turn
  vals <- t(matrix(aperm(signif(lk, 6), c(3, 1, 2)), ncol = length(js)))
  out <- data.table::data.table(
    marker = sprintf("1_%d", as.integer(js * 100)), allele1 = 0L,
    allele2 = 3L, vals
  )
  data.table::fwrite(out, beagle, sep = "\t", append = TRUE,
                     col.names = FALSE, nThread = 4)
}
rm(geno, ll, lk, vals, out)
invisible(gc())
system2("gzip", c("-1", "-f", beagle))
message(name, ": beagle file written, mean depth ", round(mean(depth), 2))

gl <- tidypopgl::gl_tibble(
  beagle = paste0(beagle, ".gz"),
  backingfile = file.path(data_dir, name), quiet = TRUE
)
tidypopgl::gl_save(gl, quiet = TRUE)
unlink(paste0(beagle, ".gz"))
message(name, ": gl_tibble saved, ", nrow(gl), " individuals")
