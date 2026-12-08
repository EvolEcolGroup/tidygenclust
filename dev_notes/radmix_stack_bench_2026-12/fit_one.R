# One timed fit of gt_radmix() for the benchmark of the stacked admixer
# branches against dev (dev_notes/radmix_stack_bench_2026-12). Each fit runs
# in its own R process, with one build of tidygenclust first on the library
# path, so that builds can be alternated.
#
# Usage: Rscript fit_one.R key=value ...
#   lib      library holding the build of tidygenclust
#   build    its label (A, B, C)
#   deps     library with the dependencies (tidypopgen 1.1.0, tidypopgl dev)
#   data     .gt (gen_tibble) or .gl (gl_tibble) file
#   case     label of the case (data, K, threads and options)
#   k, seed, threads
#   cpus     label of the cores used (e.g. 8P, 1P, 8E, all24)
#   init     random (default), svd_block
#   cv       0 (default) or 1 (5-fold cross-validation)
#   curv     complete (default) or observed (genotype likelihoods only)
#   rep      repeat number of this build, case and seed
#   out      CSV file the row of results is appended to
#   qdir     folder for the Q matrix and the log of the fit (an RDS file)
# Only the call of gt_radmix() is timed (wall clock); loading the data is
# not. Peak memory is the high-water mark of the resident set of the process.
args <- commandArgs(trailingOnly = TRUE)
opt <- list(
  init = "random", cv = "0", curv = "complete", rep = "1", cpus = ""
)
for (a in args) {
  kv <- strsplit(a, "=", fixed = TRUE)[[1]]
  opt[[kv[1]]] <- paste(kv[-1], collapse = "=")
}
.libPaths(c(opt$lib, opt$deps, .libPaths()))
k <- as.integer(opt$k)
seed <- as.integer(opt$seed)
threads <- as.integer(opt$threads)
crossval <- opt$cv == "1"
is_gl <- grepl("\\.gl$", opt$data)
load_before <- strsplit(readLines("/proc/loadavg"), " ")[[1]][1]

suppressPackageStartupMessages(library(tidygenclust))
x <- if (is_gl) {
  suppressPackageStartupMessages(library(tidypopgl))
  tidypopgl::gl_load(opt$data, quiet = TRUE)
} else {
  tidypopgen::gt_load(opt$data)
}
fit_args <- list(
  x = x, k = k, seed = seed, n_cores = threads, init = opt$init,
  crossval = crossval
)
if (is_gl) fit_args$gl_curvature <- opt$curv

t0 <- proc.time()[["elapsed"]]
fit <- do.call(gt_radmix, fit_args)
seconds <- proc.time()[["elapsed"]] - t0

log <- fit$log[[1]]
iter_lines <- grep("^Iteration [0-9]+:", log, value = TRUE)
# an iteration whose quasi-Newton point (and, on the stack, its damped
# retries) was rejected computes the log-likelihood of the plain updates
n_rejected <- sum(!grepl("basic = not computed", iter_lines))
qn_line <- grep("^Quasi-Newton: ", log, value = TRUE)
n_damped <- if (length(qn_line) == 1) {
  as.integer(sub(".*rejected, ([0-9]+) accepted after damping.*", "\\1",
                 qn_line))
} else {
  NA_integer_
}
kkt_line <- grep("^Optimality check", log, value = TRUE)
kkt <- if (length(kkt_line) == 1) {
  as.numeric(regmatches(
    kkt_line, gregexpr("[0-9.]+(e[-+][0-9]+)?", kkt_line)
  )[[1]])
} else {
  c(NA_real_, NA_real_)
}
status <- readLines("/proc/self/status")
peak_mb <- as.numeric(
  gsub("[^0-9]", "", grep("^VmHWM", status, value = TRUE))
) / 1024

row <- data.frame(
  case = opt$case, build = opt$build,
  version = as.character(utils::packageVersion("tidygenclust")),
  data = basename(opt$data), k = k, seed = seed, threads = threads,
  cpus = opt$cpus, init = opt$init, cv = crossval,
  curv = if (is_gl) opt$curv else NA_character_, rep = as.integer(opt$rep),
  seconds = seconds, n_iter = length(iter_lines), n_rejected = n_rejected,
  n_damped = n_damped, loglik = fit$loglik[1],
  converged = fit$converged[1],
  cv_error = if (crossval) fit$cv[1] else NA_real_,
  kkt_p = kkt[1], kkt_q = kkt[2], peak_mb = round(peak_mb),
  load_before = load_before, date = format(Sys.time(), "%F %T")
)
utils::write.table(row, opt$out,
  sep = ",", row.names = FALSE,
  col.names = !file.exists(opt$out), append = TRUE
)
dir.create(opt$qdir, showWarnings = FALSE, recursive = TRUE)
saveRDS(
  list(q = unclass(as.matrix(fit$Q[[1]])), log = log, row = row),
  file.path(opt$qdir, sprintf(
    "%s_%s_s%d_r%s.rds", opt$case, opt$build, seed, opt$rep
  ))
)
cat(sprintf(
  "%s %s seed %d rep %s: %.2f s, %d iterations (%d rejected), loglik %.6f\n",
  opt$case, opt$build, seed, opt$rep, seconds, length(iter_lines),
  n_rejected, fit$loglik[1]
))
