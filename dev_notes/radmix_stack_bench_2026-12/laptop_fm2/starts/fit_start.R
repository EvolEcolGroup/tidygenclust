# One gt_radmix() fit of the HGDP at K = 10 from given starting values, or
# the export of gt_radmix()'s own start (after EM priming) to binary files.
#
# Usage: Rscript fit_start.R key=value ...
#   lib     library with the build of tidygenclust
#   data    the .gt file
#   mode    fit (from <start>_P.bin and <start>_Q.bin) or export (the
#           start of a random fit with this seed, max_iter = 0, written
#           to <start>_P.bin and <start>_Q.bin)
#   start   prefix of the binary files (float64, row-major, P loci x K and
#           Q individuals x K, P as fastmixture2 counts the alleles)
#   flip    1 if gt_radmix() counts the other allele (P is then 1 - P)
#   seed, threads, label, out (CSV the row is appended to), rds
args <- commandArgs(trailingOnly = TRUE)
opt <- list(flip = "0", threads = "4", seed = "1")
for (a in args) {
  kv <- strsplit(a, "=", fixed = TRUE)[[1]]
  opt[[kv[1]]] <- paste(kv[-1], collapse = "=")
}
.libPaths(c(opt$lib, .libPaths()))
suppressPackageStartupMessages(library(tidygenclust))
x <- tidypopgen::gt_load(opt$data)
k <- 10L
n_indiv <- nrow(x)
n_loci <- tidypopgen::count_loci(x)
flip <- opt$flip == "1"
threads <- as.integer(opt$threads)
read_bin <- function(file, n_row) {
  v <- readBin(file, "double", n = n_row * k)
  matrix(v, nrow = n_row, ncol = k, byrow = TRUE)
}
write_bin <- function(m, file) writeBin(as.vector(t(m)), file)

if (opt$mode == "export") {
  fit <- gt_radmix(x, k = k, seed = as.integer(opt$seed), n_cores = threads,
                   max_iter = 0)
  p <- fit$P[[1]]
  if (flip) p <- 1 - p
  write_bin(p, paste0(opt$start, "_P.bin"))
  write_bin(fit$Q[[1]], paste0(opt$start, "_Q.bin"))
  cat("exported", opt$start, "initial loglik",
      sub(".*: ", "", grep("^Initial", fit$log[[1]], value = TRUE)), "\n")
} else {
  q0 <- read_bin(paste0(opt$start, "_Q.bin"), n_indiv)
  p0 <- read_bin(paste0(opt$start, "_P.bin"), n_loci)
  if (flip) p0 <- 1 - p0
  max_iter <- if (is.null(opt$max_iter)) 1000L else as.integer(opt$max_iter)
  t0 <- proc.time()[["elapsed"]]
  fit <- gt_radmix(x, k = k, init_q = q0, init_p = p0, n_cores = threads,
                   max_iter = max_iter)
  seconds <- proc.time()[["elapsed"]] - t0
  log <- fit$log[[1]]
  it <- grep("^Iteration [0-9]+:", log, value = TRUE)
  row <- data.frame(
    label = opt$label, start = basename(opt$start), seconds = seconds,
    n_iter = length(it),
    n_rejected = sum(!grepl("basic = not computed", it)),
    initial = sub(".*: ", "", grep("^Initial", log, value = TRUE)),
    loglik = fit$loglik[[1]],
    date = format(Sys.time(), "%F %T")
  )
  if (!is.null(opt$out)) {
    utils::write.table(row, opt$out, sep = ",", row.names = FALSE,
                       col.names = !file.exists(opt$out), append = TRUE)
  }
  if (!is.null(opt$rds)) saveRDS(list(log = log, row = row), opt$rds)
  print(row)
}
